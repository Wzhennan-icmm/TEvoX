#!/usr/bin/env python3
"""Screen aligned allele columns for short TE homology. Never infers insertion polarity.

Search both strands of an annotated library, calibrating each complete search
with dinucleotide-preserving permutations of intact multi-group columns.
Only review leads are emitted. Use independent evidence to verify each locus.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import math
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import tevox_mosaic as mo
from tevox_relic import VETO, identifier, write

VERSION = '0.5.0-alpha.16'
BASES = 'ACGT'
FIELDS = ('locus_id profile n_loci size groups audit reference strand qs qe rs re '
          'score runner_score veto_score runner_ref veto_ref entropy aligned_groups '
          'draws ge').split()
SUMMARY = FIELDS + ['p', 'p_adjusted', 'decision']
MODES = ('joint', 'single')
AUDITS = ('CLEAR', 'MISSING', 'EXCLUDED', 'CROSSES_BOUNDARY')


def column(votes):
    """Log2 P(groups | reference base) / P(groups | uniform ancestral base)."""
    counts = Counter(x for x in votes if x in BASES)
    if not counts:
        return (0,)*4
    # A group votes once. Work in units of a common mismatched probability.
    peak = max(counts.values())
    w = [(0.87*3/0.13)**(counts[x]-peak) for x in BASES]
    return tuple(round(100*math.log2(4*(.06+.76*v/sum(w)))) for v in w)


def profiles(data, single):
    seq, _, mapping = mo.reconstruct(data)
    cols = [defaultdict(list) for _ in seq]
    first = min(data)
    primary = ['N']*len(seq)
    for s,(g,_,b,_) in sorted(data.items()):
        for x,i in zip(b,mapping[s]):
            if i>=0:
                cols[i][g].append(x)
                if s==first:
                    primary[i]=x
    votes = [{g:mo.ballot(v)[0] for g,v in col.items()} for col in cols]
    return votes, [column([x]) for x in primary] if single else [column(c.values()) for c in votes]


def audit(path, loci):
    if not path:
        return dict.fromkeys(loci, 'MISSING')
    # A stale summary from a different boundary placement can have exactly
    # the same locus names and counts. Bind it to the native and host digests.
    expected={}
    for k,data in loci.items():
        for sample,(g,left,body,right) in data.items():
            expected[k,sample,'native']=(g,mo.digest(body))
            expected[k,sample,'host']=(g,mo.digest(left+body+right))
    for _,k,kind,sample,g,_,digest,_,_ in mo.rows(path.with_name('queries.tsv'),mo.QUERIES):
        if kind!='joint' and expected.pop((k,sample,kind),None)!=(g,digest):
            raise ValueError('mosaic audit sequence mismatch at '+k)
    if expected:
        raise ValueError('incomplete mosaic audit')
    checked = {}
    with path.open() as f:
        r = csv.DictReader(f, delimiter='\t')
        if r.fieldnames!=mo.SUMMARY:
            raise ValueError('need a tevox-mosaic summary.tsv for --audit')
        for row in r:
            k = row['locus_id']
            if k not in loci or k in checked or len(loci[k])!=int(row['samples']):
                raise ValueError('audit mismatch at '+k)
            if int(row['excluded_refs']) or row['status']=='EXCLUDED':
                checked[k]='EXCLUDED'
            elif int(row['crossing_sources']) or row['status']=='CROSSES_BOUNDARY':
                checked[k]='CROSSES_BOUNDARY'
            else:
                checked[k]='CLEAR'
    if checked.keys()!=loci.keys():
        raise ValueError('missing audited locus')
    return checked


def fasta(path):
    name,seq = None,[]
    seen = set()
    with path.open() as f:
        for line in f:
            if not line.strip():
                continue
            if line.startswith('>'):
                if name:
                    yield name,''.join(seq)
                fields=line[1:].split()
                if not fields or not identifier(fields[0]) or fields[0] in seen:
                    raise ValueError('bad or repeated reference identifier')
                name,seq=fields[0],[]
                seen.add(name)
            else:
                s=line.strip().upper()
                if not name or set(s)-set('ACGTNRYKMSWBDHV'):
                    raise ValueError('invalid reference sequence')
                seq.append(s)
    if not name:
        raise ValueError('empty library')
    yield name,''.join(seq)


def support(cols, subject):
    counts, matches = Counter(),Counter()
    for c,x in zip(cols,subject):
        for g,y in c.items():
            if y in BASES:
                counts[g]+=1
                matches[g]+=x==y
    return sum(n>=16 and 10*matches[g]>=7*n for g,n in counts.items())


def scan(args):
    loci=mo.alleles(args.alleles)
    audits=audit(args.audit,loci)
    exclude=set(args.exclude_refs.read_text().splitlines())
    executable=args.scanner
    if not executable:
        root=Path(__file__).resolve().parent
        choices=[root/'tevox-ultrashort-scan',root.parent/'build'/'tevox-ultrashort-scan']
        executable=next((s for s in choices if s.is_file()),'tevox-ultrashort-scan')
    meta={}
    with TemporaryDirectory(dir=args.output) as tmp:
        inp=Path(tmp)/'scan.txt'
        with inp.open('w') as f:
            for name,seq in fasta(args.library):
                if not seq:
                    raise ValueError('empty reference')
                print('R',name,int(name in exclude or bool(VETO.search(name))),seq,file=f)
                exclude.discard(name)
            if exclude:
                raise ValueError('unknown excluded references')
            for k,data in sorted(loci.items()):
                votes,weights=profiles(data,args.single)
                meta[k]=votes,len({v[0] for v in data.values()})
                seed=int(hashlib.sha256(('ultra16:'+k).encode()).hexdigest()[:8],16)
                print('Q',k,seed,len(votes),*(x for w in weights for x in w),file=f)
        with inp.open() as f:
            output=subprocess.check_output([executable],stdin=f,text=True)
    features=[]
    for line in output.splitlines():
        k,score,alt,veto,reps,ge,ref,z,a,b,r,body,altref,vetoref=line.split()
        cols,groups=meta.pop(k)
        a,b,r=int(a),int(b),int(r)
        features.append([k,MODES[args.single],len(loci),len(cols),groups,audits[k],
                         ref,z,a,b,r,r+b-a,score,alt,veto,altref,vetoref,mo.complexity(body),
                         support(cols[a:b],body),reps,ge])
    if meta:
        raise ValueError('truncated scanner result')
    write(args.output/'features.tsv',FIELDS,features)


def decision(row, adjusted):
    if row['audit'] in ('EXCLUDED','CROSSES_BOUNDARY'):
        return row['audit']
    score=row['score']
    if row['veto_score'] and row['veto_score']>=score-500:
        return 'EXCLUDED_COMPETITOR'
    if not score:
        return 'NO_SEED'
    if adjusted>.05:
        return 'BACKGROUND'
    if row['runner_score'] and row['runner_score']>=score-500:
        return 'COMPETING'
    n=row['qe']-row['qs']
    if n<16 or 5*n<2*row['size']:
        return 'LOW_COVERAGE'
    if row['entropy']<3:
        return 'LOW_COMPLEXITY'
    if row['aligned_groups']<2:
        return 'UNCONFIRMED'
    if row['audit']!='CLEAR':
        return 'UNAUDITED'
    if row['reference'].lower().endswith('#unknown'):
        return 'UNCLASSIFIED'
    return 'HOMOLOGY_REVIEW'


def replay(out):
    with (out/'features.tsv').open() as f:
        reader=csv.DictReader(f,delimiter='\t')
        if reader.fieldnames!=FIELDS:
            raise ValueError('invalid ultrashort feature header')
        rows=list(reader)
    if (not rows or len({r['locus_id'] for r in rows})!=len(rows)
            or len({r['profile'] for r in rows})!=1):
        raise ValueError('duplicate, mixed or empty feature panel')
    summary=[]
    for r in rows:
        if None in r or not all(r.values()):
            raise ValueError('incomplete features')
        for key in 'n_loci size groups qs qe rs re score runner_score veto_score aligned_groups draws ge'.split():
            r[key]=int(r[key])
        r['entropy']=float(r['entropy'])
        n,ge=r['draws'],r['ge']
        hit=r['score']>0
        if not (r['profile'] in MODES and r['n_loci']==len(rows)
                and identifier(r['locus_id']) and r['audit'] in AUDITS
                and 0<=r['aligned_groups']<=r['groups'] and r['groups']>0
                and 1<=r['size']<=8192 and 0<=r['entropy']<=6
                and 0<=r['qs']<=r['qe']<=r['size'] and 0<=r['rs']<=r['re']
                and r['qe']-r['qs']==r['re']-r['rs']
                and (r['qe']>r['qs'])==hit and (r['strand'] in ('+','-') if hit else r['strand']=='.')
                and (identifier(r['reference']) if hit else r['reference']=='.')
                and not VETO.search(r['reference']) and 0<=r['runner_score']<=r['score']
                and r['veto_score']>=0 and 8<=n<=8191 and 0<=ge<=8 and (n==8191 or ge==8)):
            raise ValueError('inconsistent ultrashort features at '+r['locus_id'])
        # Besag-Clifford sequential Monte Carlo rank. Count ties against the hit.
        p=8/n if ge==8 else (1+ge)/(1+n)
        adjusted=min(1,p*len(rows))
        summary.append([r[k] for k in FIELDS]+[f'{p:.9g}',f'{adjusted:.9g}',decision(r,adjusted)])
    write(out/'summary.tsv',SUMMARY,summary)
    return Counter(r[-1] for r in summary)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--alleles',type=Path,help='oriented tevox-mosaic alleles.tsv')
    p.add_argument('--library',type=Path,help='all references including vetoes')
    p.add_argument('--exclude-refs',type=Path,help='one vetoed reference ID per line')
    p.add_argument('--audit',type=Path,help='matching mosaic summary.tsv beside queries.tsv, required for review')
    p.add_argument('--scanner',type=Path,help='path to tevox-ultrashort-scan')
    p.add_argument('--single',action='store_true',help='benchmark only, use first sample by name on the joint alignment')
    p.add_argument('--replay',type=Path,help='rescore a previous features.tsv directory')
    p.add_argument('--output',type=Path,required=True,help='new output directory')
    args=p.parse_args()
    fresh=args.alleles,args.library,args.exclude_refs
    if (args.replay and any((*fresh,args.single,args.scanner,args.audit))) or (not args.replay and not all(fresh)):
        p.error('use --replay alone or supply --alleles, --library and --exclude-refs')
    try:
        args.output.mkdir(parents=True)
        if args.replay:
            shutil.copyfile(args.replay/'features.tsv',args.output/'features.tsv')
        else:
            scan(args)
        print(dict(replay(args.output)))
    except (OSError,ValueError,KeyError,TypeError,subprocess.CalledProcessError) as e:
        p.error(str(e))


if __name__=='__main__':
    main()
