#!/usr/bin/env python3
"""Check two independently projected allele tables for reciprocal assembly agreement.

Only VERIFY records agree in state and both coordinates, with unique,
high-identity contextual support in both directions. Assemblies of the
same species are technical replicates, never additional outgroup votes.
"""
import argparse
import csv
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import tevox_locate as loc
from tevox_bridge_check import write
from tevox_reciprocal import IDENTIFIER, records

VERSION = '0.5.0-alpha.22'
W = 2000
KEYS = 'locus_id genome_id contig start end strand state'.split()
META = 'query locus_id genome_id status sha256'.split()


def load(selection):
    genome, path = selection
    if not IDENTIFIER.fullmatch(genome):
        raise ValueError('invalid assembly identifier')
    data = {}
    for r in records(path):
        if r['genome_id'] != genome:
            continue
        lid = r['locus_id']
        size = int(r['end']) - int(r['start'])
        if (lid in data or r.get('state') != ('F' if size else 'J')
                or not IDENTIFIER.fullmatch(r['contig'])):
            raise ValueError('duplicate locus, bad contig or inconsistent geometry at '+lid)
        data[lid] = r
    return data


def positions(source, calls, fasta, query):
    """Write raw forward intervals. Predicted orientations are tested later."""
    by_contig = defaultdict(list)
    for lid,r in calls.items():
        by_contig[r['contig']].append(lid)
    components = []
    meta = []
    with query.open('wb') as stream:
        for name,dna in loc.fasta_records(fasta):
            components.append(sha256(dna).digest())
            for lid in sorted(by_contig.pop(name, [])):
                row = calls[lid]
                x,y = int(row['start']),int(row['end'])
                if y > len(dna):
                    raise ValueError('site outside '+name)
                if x < W or y+W > len(dna):
                    meta.append((lid,lid,source,'EDGE','.'))
                    continue
                seq = dna[x-W:y+W]
                if seq[W-64:-W+64].translate(None,b'ACGT'):
                    meta.append((lid,lid,source,'GAP','.'))
                    continue
                stream.write(b'>'+lid.encode()+b'\n'+seq+b'\n')
                meta.append((lid,lid,source,'QUERY',sha256(seq).hexdigest()))
    if by_contig:
        raise ValueError('missing contig '+min(by_contig))
    return meta, sha256(bytes().join(sorted(components))).digest()


def match(row, body):
    n = 2*W+body
    q0,q1 = int(row[2]),int(row[3])
    if row[4]=='-':
        q0,q1 = n-q1,n-q0
    eqx = next(s[5:] for s in row[12:] if s.startswith('cg:Z:'))
    # In either orientation use positions 1-2 kb from the nearest cut.
    sides = [0,0]
    for a,b,_,op,_ in loc.steps(eqx,q0,q1,int(row[7]),int(row[8])):
        if op=='=':
            for i,(start,end) in enumerate(((0,1000),(n-1000,n))):
                sides[i] += max(0,min(b,end)-max(a,start))
    return sides


def transfer(source, target, rows):
    """A secondary alignment with two convincing proximal flanks vetoes a call."""
    body = int(source['end'])-int(source['start'])
    hits = []
    for row in rows:
        h = loc.trace(row,body,max(body,10),W)
        if h:
            hits.append((h,row))
    missing = ('.',)*4
    if not hits:
        return ('NO_SPAN', *missing)
    if len(hits)!=1:
        return ('COMPETITOR', *missing)
    h,row = hits[0]
    left,right = match(row,body)
    if not h['primary'] or not 40 <= h['mapq'] < 255 or min(left,right)<900:
        return ('WEAK',left,right,'.','.')
    if h['state']=='?':
        return ('UNCERTAIN',left,right,'.','.')
    if (h['contig']!=target['contig'] or
            (h['strand']=='+')!=(source['strand']==target['strand'])):
        return ('DISPLACED',left,right,'.','.')
    da,db = (h[k]-int(target[k]) for k in ('start','end'))
    reason = 'MATCH'
    if h['state']!=target['state'] or max(abs(da),abs(db))>5:
        reason = 'BOUNDARY'
    return reason,left,right,da,db


def evaluate(out, names, tables, paired):
    valid, meta = {'QUERY','GAP','EDGE'}, {}
    with (out/'queries.tsv').open() as f:
        reader = csv.DictReader(f,delimiter='\t')
        if reader.fieldnames!=META:
            raise ValueError('unexpected query header')
        for r in reader:
            k = r['genome_id'], r['locus_id']
            if (k in meta or k[0] not in names or k[1] not in paired or
                    r['query']!=k[1] or r['status'] not in valid):
                raise ValueError('unexpected query metadata')
            meta[k] = r['status']
    if len(meta)!=2*len(paired):
        raise ValueError('incomplete query metadata')
    audit, status = [], defaultdict(list)
    for i,g in enumerate(names):
        hits = defaultdict(list)
        with (out/f'transfer{i}.paf').open() as stream:
            for row in csv.reader(stream,delimiter='\t'):
                if len(row)<12 or meta.get((g,row[0]))!='QUERY':
                    raise ValueError('unexpected alignment')
                hits[row[0]].append(row)
        for lid in sorted(paired):
            result = (meta[g,lid],'.','.','.','.')
            if result[0]=='QUERY':
                result = transfer(tables[i][lid],tables[1-i][lid],hits[lid])
            audit.append((lid,g,*result))
            status[lid].append(result[0])
    write(out/'audit.tsv','locus_id source status outer_left outer_right delta_start delta_end',audit)
    summary = []
    for lid in sorted(set(tables[0]) | set(tables[1])):
        a,b = [t.get(lid,{}).get('state','?') for t in tables]
        states = status.get(lid,['.','.'])
        if '?' in (a,b):
            reason = 'RIGHT_ONLY' if a=='?' else 'LEFT_ONLY'
        elif a!=b:
            reason = 'STATE_CONFLICT'
        elif states==['MATCH','MATCH']:
            reason = 'VERIFY'
        elif set(states) & {'DISPLACED','BOUNDARY'}:
            reason = 'DISCORDANT'
        else:
            reason = 'UNRESOLVED'
        summary.append((lid,a,b,*states,reason))
    write(out/'concordance.tsv','locus_id left_state right_state forward reverse decision',summary)
    print('Cross-assembly decisions',dict(Counter(s[-1] for s in summary)))


def run(args,out):
    names = [args.left[0],args.right[0]]
    if names[0]==names[1]:
        raise ValueError('use distinct assembly labels')
    tables = [load(args.left),load(args.right)]
    paired = set(tables[0]) & set(tables[1])
    write(out/'index.tsv','side '+' '.join(KEYS),
          ((i,*(t[lid][k] for k in KEYS)) for i,t in enumerate(tables) for lid in sorted(t)))
    if args.replay:
        if (args.replay/'index.tsv').read_bytes()!=(out/'index.tsv').read_bytes():
            raise ValueError('input calls differ from recorded run')
        for file in ('queries.tsv','transfer0.paf','transfer1.paf'):
            shutil.copyfile(args.replay/file,out/file)
    else:
        paths = dict(args.fasta)
        if (len(args.fasta)!=2 or set(paths)!=set(names)
                or paths[names[0]].samefile(paths[names[1]])):
            raise ValueError('supply a distinct FASTA for each assembly')
        meta,seen = [],set()
        with TemporaryDirectory(dir=out) as tmp:
            for i,g in enumerate(names):
                query = Path(tmp)/'query.fa'
                rows,digest = positions(g,{k:tables[i][k] for k in paired},paths[g],query)
                if digest in seen:
                    raise ValueError('identical assembly sequences')
                seen.add(digest)
                meta.extend(rows)
                with (out/f'transfer{i}.paf').open('wb') as f:
                    if query.stat().st_size:
                        subprocess.run(['minimap2','-x','asm10','-c','--eqx','-p0.35','-N20',
                                        '-t',str(args.jobs),paths[names[1-i]],query],stdout=f,check=True)
        write(out/'queries.tsv',' '.join(META),sorted(meta))
    evaluate(out,names,tables,paired)


def main():
    p = argparse.ArgumentParser(prog='tevox-concordance',description=__doc__)
    p.add_argument('--left',required=True,type=loc.named,metavar='ASSEMBLY=CALLS.tsv')
    p.add_argument('--right',required=True,type=loc.named,metavar='ASSEMBLY=CALLS.tsv')
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--fasta',type=loc.named,action='append',metavar='ASSEMBLY=FASTA')
    mode.add_argument('--replay',type=Path)
    args = p.parse_args()
    if args.jobs<1 or args.output.exists():
        p.error('use a new directory and positive job count')
    try:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            out = Path(tmp)/'result'
            out.mkdir()
            run(args,out)
            out.rename(args.output)
    except (OSError, ValueError, IndexError, KeyError, csv.Error, subprocess.CalledProcessError) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()
