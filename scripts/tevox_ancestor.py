#!/usr/bin/env python3
"""Reconstruct projected ancestral flanks and test unresolved multihop endpoints."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import tevox_bridge as br
import tevox_bridge_check as check
import tevox_locate as loc
import tevox_multihop as multi
import tevox_reciprocal as ret

VERSION = '0.5.0-alpha.21'
W = 1200
PANEL = 'locus_id genome_id contig start end strand group ancestors'.split()
FIELDS = 'query locus_id source kind width digest'.split()
MODEL = 'locus_id node pivot called changed mean_posterior donors'.split()


def read_panel(args):
    _, typical = loc.templates(args.templates)
    groups = {}
    for row in br.rows(args.groups, ['genome_id','group_id']):
        g = br.check_name(row['genome_id'])
        if g in groups:
            raise ValueError('repeated group entry')
        groups[g] = br.check_name(row['group_id'])
    stage = args.run / f'stage{args.stage}'
    external = stage/'coordinates.tsv'
    points, _ = ret.prepare(args.templates, external)
    inner = {g for _,g in points}
    if inner & groups.keys():
        raise ValueError('original sources cannot be external genomes')
    pool = {}
    for r in ret.records(external, external=True):
        k = r['locus_id'], r['genome_id']
        if k[1] not in groups:
            raise ValueError('missing intermediate group')
        pool[k] = dict(r, depth=1, immediate='.', intermediates='.')
    prior_keys = set()
    for i in range(1,args.stage):
        for r in br.rows(args.run/f'stage{i}'/'calls.tsv', multi.OUTPUT):
            k = r['locus_id'], r['genome_id']
            if k in prior_keys or k not in pool or any(r[f]!=pool[k][f] for f in loc.CALL_COLUMNS):
                raise ValueError('prior stage differs from coordinate index')
            if any((k[0],h) not in pool or h==k[1] for h in multi.names(r['intermediates'])):
                raise ValueError('unknown or circular intermediate')
            if int(r['stage'])!=i or not multi.names(r['immediate'])<=multi.names(r['intermediates']):
                raise ValueError('stage or path mismatch')
            prior_keys.add(k)
            pool[k] = r
    for (lid,g),r in pool.items():
        if any(int(pool[lid,h]['depth'])>=int(r['depth']) for h in multi.names(r['intermediates'])):
            raise ValueError('inconsistent path depth')
    points.update(pool)
    targets = set(args.target)
    genomes = {g for _,g in points}
    if (not targets <= groups.keys() or len(targets)!=len(args.target) or
            {groups[t] for t in targets} & {groups[g] for _,g in pool}):
        raise ValueError('target missing, duplicated or represented in training groups')
    if args.fasta:
        paths = dict(args.fasta)
        if (len(paths)!=len(args.fasta) or len({p.resolve() for p in paths.values()})!=len(paths)
                or not genomes | targets <= paths.keys()):
            raise ValueError('need distinct FASTAs for template, intermediate and target genomes')
    # A new assembly has no prior decisions. Explicitly disallow this
    # mode for an existing target, even if all its old calls were vetoed.
    unseen = getattr(args, 'unseen_targets', False)
    old, rejected = {}, set()
    for r in br.rows(stage/'calls.tsv',multi.OUTPUT):
        key = r['locus_id'],r['genome_id']
        if key[1] in targets:
            if unseen or key in old or key[0] not in typical:
                raise ValueError('unexpected baseline row')
            old[key] = r
    for r in br.rows(stage/'audit.tsv', ['locus_id','genome_id','status']):
        if unseen and r['genome_id'] in targets:
            raise ValueError('prior audit exists for new target')
        if r['status']=='CONFLICT':
            rejected.add((r['locus_id'],r['genome_id']))
    seen = set()
    for r in br.rows(stage/'forward'/'audit.tsv', ['locus_id','genome_id','decision','direct_status']):
        key = r['locus_id'],r['genome_id']
        if key in seen:
            raise ValueError('duplicate forward audit')
        seen.add(key)
        if any(x in r['decision']+' '+r['direct_status'] for x in
               ('CONFLICT','COMPETITOR','DUPLICATE','DISPLACED','MASKED')):
            rejected.add(key)
    if unseen and any(g in targets for _,g in seen):
        raise ValueError('prior forward audit exists for new target')
    if not unseen and not all((lid,g) in seen for lid in typical for g in targets):
        raise ValueError('incomplete multihop audit for requested targets')
    return typical,points,groups,pool,old,rejected


def reconstruct(args, out, points, groups, temp):
    paths = dict(args.fasta)
    wanted = defaultdict(lambda:defaultdict(list))
    for (lid,g),r in points.items():
        wanted[g][r['contig']].append((lid,r))
    source = defaultdict(dict)
    table = bytes.maketrans(b'ACGTN', b'TGCAN')
    for g, subset in sorted(wanted.items()):
        for contig, dna in loc.fasta_records(paths[g]):
            for lid,row in subset.pop(contig,[]):
                x, y = int(row['start']), int(row['end'])
                if y>len(dna):
                    raise ValueError('source outside contig')
                if x<W or y+W>len(dna):
                    continue
                seq = bytes(dna[x-W:y+W])
                if row['strand']=='-':
                    seq = seq.translate(table)[::-1]
                if set(seq)-set(b'ACGTN') or b'N' in seq[W-64:-W+64]:
                    continue
                source[lid][g]=seq
        if subset:
            raise ValueError('missing source contig '+min(subset))
    data, result = temp/'input', temp/'projections'
    with data.open('wb') as panel:
        for lid, donors in sorted(source.items()):
            for g,seq in sorted(donors.items()):
                group = '1'+groups[g] if g in groups else '0'
                panel.write(f'{lid}\t{g}\t{group}\t'.encode()+seq[:W][::-1]+b'\t'+seq[-W:]+b'\n')
    with data.open('rb') as infile, result.open('wb') as pred:
        subprocess.run([args.aligner],stdin=infile,stdout=pred,check=True)
    meta, models = [], []
    queries = temp/'query.fa'
    with (out/'roots.fa').open('w') as roots, queries.open('wb') as query:
        def add(lid,g,kind,seq):
            name = f'q{len(meta):08d}'
            query.write(('>'+name+'\n').encode()+seq+b'\n')
            meta.append((name,lid,g,kind,len(seq)-2*W,sha256(seq).hexdigest()))
        for lid, donors in sorted(source.items()):
            for g,seq in sorted(donors.items()):
                add(lid,g,'native',seq)
        with result.open() as stream:
            for lid,node,pivot,n,changed,confidence,side in csv.reader(stream,delimiter='\t'):
                if len(side)!=2*W or set(side)-set('ACGTN') or node not in ('root','outer'):
                    raise ValueError('bad ancestral flank')
                print('>'+lid+'.'+node,side,sep='\n',file=roots)
                donors = [g for g in sorted(source[lid]) if node=='outer' or g not in groups]
                models.append((lid,node,pivot,n,changed,confidence,br.joined(donors)))
                seq = side.encode()
                if min(W-flank.count(b'N') for flank in (seq[:W],seq[W:]))<360:
                    continue
                # Both states are tested. The long core is an observed sequence,
                # never a reconstruction or an assertion about ancestral state.
                add(lid,node,'probe',seq)
                full = [g for g in donors if len(source[lid][g])>2*W]
                if full:
                    full.sort(key=lambda g: ((g in groups)!=(node=='outer'),g))
                    add(lid,node,'probe',seq[:W]+source[lid][full[0]][W:-W]+seq[W:])
    check.write(out/'queries.tsv',' '.join(FIELDS), meta)
    check.write(out/'ancestry.tsv',' '.join(MODEL), models)
    return queries


def map_queries(args,query,out):
    for g in sorted(args.target):
        with (out/(g+'.log')).open('wb') as log, (out/(g+'.paf.gz')).open('wb') as raw:
            cmd = ['minimap2','-x','asm20','-k12','-w5','-A2','-B3','-O6,24','-E2,1','-m35',
                   '-n3','-s60','-p0.35','-N15','--eqx','-c','-t',str(args.jobs),
                   dict(args.fasta)[g],query]
            with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=2) as compressed:
                with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log) as child:
                    shutil.copyfileobj(child.stdout,compressed)
                    child.stdout.close()
                    if child.wait():
                        raise subprocess.CalledProcessError(child.returncode,cmd)
        print('mapped',g,flush=True)


def prepare(args,out):
    panel = read_panel(args)
    typical,points,groups,pool,old,rejected = panel
    check.write(out/'lineage.tsv',' '.join(PANEL),
                ((lid,g,r['contig'],r['start'],r['end'],r['strand'],groups.get(g,'.'),
                  r.get('intermediates','.')) for (lid,g),r in sorted(points.items())))
    if args.replay:
        if (args.replay/'lineage.tsv').read_bytes()!=(out/'lineage.tsv').read_bytes():
            raise ValueError('changed reference panel')
        for name in ('queries.tsv','ancestry.tsv'):
            shutil.copyfile(args.replay/name,out/name)
    else:
        with TemporaryDirectory(dir=out) as tmp:
            query = reconstruct(args,out,points,groups,Path(tmp))
            print('reconstructed',len(typical),'loci',flush=True)
            map_queries(args,query,out)
    return panel


def parser():
    p = argparse.ArgumentParser(prog='tevox-ancestor',description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--templates',action='append',required=True,type=Path)
    p.add_argument('--run',type=Path,required=True,help='completed tevox-multihop run')
    p.add_argument('--stage',type=int,default=2)
    p.add_argument('--groups',type=Path,required=True)
    p.add_argument('--target',action='append',required=True,help='one target genome')
    p.add_argument('--unseen-targets',action='store_true',
                   help='project to new assemblies absent from every audit in this stage')
    p.add_argument('--mask',type=loc.named,action='append',default=[])
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--aligner',default='tevox-ancestor-scan',help='ancestral projection executable')
    files = p.add_mutually_exclusive_group(required=True)
    files.add_argument('--fasta',type=loc.named,action='append',default=[])
    files.add_argument('--replay',type=Path,help='directory of prior projection and return files')
    p.add_argument('--output',type=Path,required=True)
    return p


def assess(alignments, typical, mask, groups):
    """The inferred query must agree with, and cannot replace, observed DNA."""
    hits, raw = [], []
    for meta, row in alignments:
        h = loc.trace(row,int(meta['width']),typical)
        if h:
            h = br.refine(row,h,W,typical)
            hits.append(dict(h,kind=meta['kind'],source=meta['source'],query=meta['query']))
        if meta['kind']=='native':
            raw.append((meta['source'],row))
    known = [h for h in hits if h['primary'] and 40<=h['mapq']<255 and h['state']!='?']
    native = [h for h in known if h['kind']=='native']
    probes = [h for h in known if h['kind']=='probe']
    if not native:
        return 'NO_OBSERVED_SPAN',None
    if not probes:
        return 'NO_ANCESTRAL_SPAN',None
    state = native[0]['state']
    if any(h['state']!=state for h in known):
        return 'STATE_CONFLICT',None
    if not any(h['native']==state for h in native):
        return 'NO_NATIVE',None
    if len({h['query'] for h in known})!=len(known) or not loc.colocated(known):
        return 'MULTIPLE',None
    # Endpoint estimation uses observed sources only, never reconstructed bases.
    def bound(k):
        return sorted(h[k] for h in native)[(len(native)-1)//2]
    call = dict(start=bound('start'),end=bound('end'),strand=native[0]['strand'],
                state=state,contig=native[0]['contig'],mask='.')
    if any(h['state'] not in (state,'?') or h['strand']!=call['strand']
           or h['contig']!=call['contig'] or any(h[k] is not None and abs(h[k]-call[k])>5
                   for k in ('start','end')) for h in hits):
        return 'COMPETITOR',None
    if any(mask(h['contig'],h['start'],h['end']) for h in known):
        return 'MASKED',None
    # Two observed sources must independently support the same neighborhood.
    # Distal bands may be split, but have to pass on both sides of the cut.
    sides = defaultdict(set)
    for g,row in raw:
        for h in loc.distal(row,W,call):
            if h['status']!='MATCH':
                return 'DISTAL_CONFLICT',None
            sides[g].add(h['side'])
    supporters = {h['source'] for h in native}
    flanks = {g for g in sides if len(sides[g])==2}
    units = {(g in groups,groups.get(g,g)) for g in supporters | flanks}
    if len(units)<2 or not {'L','R'}<=set().union(*sides.values()):
        return 'SHORT_CONTEXT',None
    node = 'root' if any(h['source']=='root' for h in probes) else 'outer'
    return 'CHECK',dict(call,node=node,observed=br.joined(supporters),
                        bilateral=br.joined(flanks),strong=int(len(supporters)>1))


EXTRA = ('node','observed','bilateral')


def nominate(args, out, panel):
    typical,points,groups,pool,old,rejected = panel
    meta = {}
    for m in br.rows(out/'queries.tsv',FIELDS):
        q,lid,g = m['query'],m['locus_id'],m['source']
        if (q in meta or lid not in typical or int(m['width'])<0 or m['kind'] not in ('native','probe')
                or (m['kind']=='native' and (lid,g) not in points)
                or (m['kind']=='probe' and g not in ('root','outer'))):
            raise ValueError('invalid query metadata')
        meta[q] = m
    models = {(r['locus_id'],r['node']):multi.names(r['donors'])
              for r in br.rows(out/'ancestry.tsv',MODEL)}
    result, decisions = {}, {}
    masks = dict(args.mask)
    for t in sorted(args.target):
        check_mask = loc.mask_index(masks.get(t))
        data = defaultdict(list)
        with gzip.open((args.replay or out)/(t+'.paf.gz'),'rt') as f:
            for row in csv.reader(f,delimiter='\t'):
                m = meta[row[0]]
                if len(row)<12 or int(row[1])!=2*W+int(m['width']):
                    raise ValueError('invalid forward alignment')
                data[m['locus_id']].append((m,row))
        for lid in sorted(typical):
            k = lid,t
            if k in old or k in rejected:
                decisions[k] = 'BASELINE' if k in old else 'PRIOR_VETO'
                continue
            status,row = assess(data[lid],typical[lid],check_mask,groups)
            decisions[k] = status
            if not row:
                continue
            if row['start'] < 0 or (row['end']==row['start'])!=(row['state']=='J') or row['end']<row['start']:
                decisions[k] = 'INCONSISTENT_BOUNDARIES'
                continue
            observed = multi.names(row['observed'])
            contributors = observed | multi.names(row['bilateral']) | models[lid,row['node']]
            mids = contributors & groups.keys()
            ancestors = mids.union(*(multi.names(pool[lid,g]['intermediates']) for g in mids))
            inner = contributors - mids
            sources = inner.union(*(multi.names(pool[lid,g]['sources']) for g in ancestors))
            if len(sources)<2:
                decisions[k]='INSUFFICIENT'
                continue
            depth = 1+max((int(pool[lid,g]['depth']) for g in mids),default=0)
            result[k]=dict(row,locus_id=lid,genome_id=t,method='ANCESTOR',
                           intermediates=br.joined(ancestors),immediate=br.joined(mids),
                           bridge_groups=br.joined(groups[g] for g in ancestors),
                           sources=br.joined(sources),direct_sources=br.joined(observed-groups.keys()),
                           stage=args.stage,depth=depth)
    multi.save(out/'candidates.tsv',multi.OUTPUT+EXTRA,result.values())
    return result,decisions


def evaluate(args,out,panel):
    _,_,groups,pool,old,_ = panel
    candidates,decisions = nominate(args,out,panel)
    rt = out/'return'
    rt.mkdir()
    check.verify(argparse.Namespace(templates=args.templates,calls=out/'candidates.tsv',
        bridges=args.run/f'stage{args.stage}'/'coordinates.tsv',level='path',jobs=args.jobs,
        fasta=[g+'='+str(p) for g,p in args.fasta],sensitive_return=True,
        replay=args.replay/'return' if args.replay else None),rt)
    tracks = defaultdict(dict)
    for h in br.rows(rt/'tracks.tsv',('query','ref','paired','three')):
        tracks[h['query']][h['ref']]=h
    extra, review = {}, {}
    for record in br.rows(rt/'audit.tsv',('query','locus_id','genome_id','path')):
        key = record['locus_id'], record['genome_id']
        row = candidates[key]
        evidence = tracks[record['query']]
        matched = {g for g,h in evidence.items() if h['paired']=='MATCH'}
        allowed = multi.complete(row,pool,matched)
        if any(h['three']=='CONFLICT' for h in evidence.values()):
            decisions[key]='RETURN_CONFLICT'
        elif record['path']=='SUPPORTED' and allowed:
            decisions[key]='ACCEPT'
            extra[key]=row
        else:
            decisions[key]='UNRESOLVED' if allowed else 'BROKEN_PATH'
            # The relay remains a separate sensitivity analysis.
            from tevox_relay import relay
            if relay(row,pool,groups,evidence)[0]=='REVIEW':
                decisions[key]='REVIEW'
                review[key]=row
    for name, calls in [('calls',extra),('review',review)]:
        multi.save(out/(name+'.tsv'),multi.OUTPUT+EXTRA,(calls[k] for k in sorted(calls)))
    combined = old.copy()
    combined.update(extra)
    multi.save(out/'combined.tsv',multi.OUTPUT,(combined[k] for k in sorted(combined)))
    check.write(out/'audit.tsv','locus_id genome_id decision',
                ((*k,decisions[k]) for k in sorted(decisions)))
    print('decisions',Counter(decisions.values()))


def main():
    p = parser()
    args = p.parse_args()
    if args.stage<1 or args.jobs<1 or args.output.exists():
        p.error('use a fresh output directory and positive stage and job count')
    if len(dict(args.mask))!=len(args.mask) or set(dict(args.mask))-set(args.target):
        p.error('duplicate mask or unknown target')
    try:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            out = Path(tmp)/'result'
            out.mkdir()
            panel = prepare(args,out)
            evaluate(args,out,panel)
            out.rename(args.output)
    except (OSError, KeyError, IndexError, TypeError, ValueError, csv.Error, subprocess.CalledProcessError) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()
