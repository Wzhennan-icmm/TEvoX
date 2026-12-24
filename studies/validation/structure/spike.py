"""Fixed, independent host-transcript spike experiment. No sequence files."""
from collections import defaultdict
from pathlib import Path
from random import Random
import os
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_purify as purify
import transcripts as tx

SEED=20260520
TRUTH='reference group gene transcript product direction tx_start tx_end junction length start end'.split()
DETAIL='reference group gene status truth_bp overlap_bp masked_bp outside_bp'.split()
DIAG='reference status target_gene_supported qualified_yakuba qualified_erecta shared_name'.split()


def sample(records,seq,prior,out,*,seed=SEED,excluded=()):
    rng=Random(seed)
    seen={r[2] for r in tx.read(prior/'models.tsv.gz',tx.MODELS) if r[0]=='yakuba'}
    seen.update(excluded)
    choices={}
    for name,record in records.items():
        gene=record[2]
        if gene in seen or not purify.product_key(record[-1]):
            continue
        coords=tx.parse(record[5])
        joins=[]
        offset=0
        for (a,b),(c,d) in zip(coords,coords[1:]):
            offset+=b-a
            if min(b-a,d-c)>=24 and max(c-b,a-d)>=20:
                joins.append(offset)
        if not joins:
            continue
        size=sum(tx.intervals(record)[0])
        if size>=300:
            rank=(-size,name,joins)
            choices[gene]=min(rank,choices.get(gene,rank))
    print('eligible genes',len(choices),flush=True)
    genes=rng.sample(sorted(choices),48)
    selected={choices[g][1] for g in genes}
    dna={k:v for k,v in (entry.splitlines() for entry in seq.decode().split('>')[1:]) if k in selected}
    truth=[]
    refs=[]
    def random_dna(n):
        return ''.join(rng.choices('ACGT',k=n))
    fasta=bytearray()
    for i,g in enumerate(genes):
        _,name,joins=choices[g]
        rec=records[name]
        x=rng.choice(joins)
        a,b=max(0,x-375),min(x+375,len(dna[name]))
        sizes=[d-c for c,d in tx.parse(rec[5])]
        j=sizes.index(max(sizes))
        u=sum(sizes[:j])
        v=u+min(750,sizes[j])
        for group,left,right,join,body in [
                ('spliced',a,b,x,dna[name][a:b]),
                ('single',u,v,'.',dna[name][u:v]),
                ('random','.','.','.',random_dna(b-a))]:
            k=f'{group}_{i+1:02d}'
            z=rng.choice('+-')
            if z=='-':
                body=body.translate(str.maketrans('ACGT','TGCA'))[::-1]
            target=random_dna(200)+body+random_dna(200)
            truth.append([k,group,g,name,rec[-1],z,left,right,join,len(target),200,len(target)-200])
            refs.append([k,len(target),purify.digest(target),k,'+',0])
            fasta.extend(('>'+k+'\n'+target+'\n').encode())
    tx.write(out/'references.tsv',purify.REFS,refs)
    tx.write(out/'truth.tsv',TRUTH,truth)
    return fasta


def live(base,prior,out,*,seed=SEED,excluded=()):
    out.mkdir(parents=True)
    features=[]
    models=[]
    with os.fdopen(os.memfd_create('synthetic'), 'wb') as fd:
        for sp in ('yakuba','erecta'):
            records,seq,_=tx.build(base/'a9/genomes',sp)
            if sp=='yakuba':
                fd.write(sample(records,seq,prior,out,seed=seed,excluded=excluded))
                fd.flush()
            fd.seek(0)
            data=subprocess.check_output([*tx.CMD,f'/proc/self/fd/{fd.fileno()}','-'],
                                         input=seq,pass_fds=(fd.fileno(),))
            seen=set()
            for line in data.decode().splitlines():
                name,n,a,b,z,ref,m,x,y,num,size,mq,*tags=line.split('\t')
                if int(size)<60:
                    continue
                cigar=next(t[5:] for t in tags if t.startswith('cg:Z:'))
                seen.add(name)
                features.append((ref,x,y,z,sp,name,a,b,cigar))
            models.extend(records[name] for name in sorted(seen))
            print(sp,len(seen),flush=True)
            del seq,records
    tx.write(out/'models.tsv.gz',tx.MODELS,models)
    tx.write(out/'alignments.tsv.gz',tx.RAW,features)


def diagnostics(src,out,calls):
    # Post hoc summaries only. Neither names nor evidence alter scoring.
    support=defaultdict(set)
    for r in purify.table(out/'evidence.tsv',purify.MASK):
        for i in ('1','2'):
            support[r['reference']].add((r['species'+i],r['gene'+i]))
    names=defaultdict(set)
    sizes={r['reference']:int(r['length']) for r in purify.table(out/'references.tsv',purify.REFS)}
    for r in purify.table(out/'hits.tsv.gz',purify.HITS):
        k=r['reference']
        purify.check_hit(r,sizes[k])
        if purify.qualify(r):
            names[k,r['species']].add(purify.product_key(r['product']))
    rows=[]
    for row in purify.table(src/'truth.tsv',TRUTH):
        if row['group']!='spliced':
            continue
        k=row['reference']
        a,b=names[k,'yakuba'],names[k,'erecta']
        ok=int(('yakuba',row['gene']) in support[k])
        labels=[' | '.join(sorted(x)) or '.' for x in (a,b,a&b)]
        rows.append([k,calls[k],ok,*labels])
    tx.write(out/'diagnostics.tsv',DIAG,rows)


def score(src,out):
    out.mkdir(parents=True,exist_ok=True)
    tx.score(src,out)
    if src!=out:
        (out/'references.tsv').write_bytes((src/'references.tsv').read_bytes())
    purify.score(out,out)
    calls={r['reference']:r['status'] for r in purify.table(out/'summary.tsv',purify.SUMMARY)}
    intervals=defaultdict(list)
    for r in purify.table(out/'masks.tsv',purify.RANGES):
        intervals[r['reference']].append((int(r['start']),int(r['end'])))
    detail=[]
    counts=defaultdict(lambda:[0]*9)
    genes=defaultdict(set)
    for r in purify.table(src/'truth.tsv',TRUTH):
        group,k=r['group'],r['reference']
        a,b,n=[int(r[x]) for x in ('start','end','length')]
        if not (0<a<b<n and r['gene'] not in genes[group]):
            raise ValueError('bad spike truth')
        genes[group].add(r['gene'])
        positive=group=='spliced'
        true=(b-a) if positive else 0
        overlap=masked=0
        for x,y in intervals[k]:
            masked+=y-x
            if positive:
                overlap+=max(0,min(b,y)-max(a,x))
        outside=masked-overlap
        detail.append([k,group,r['gene'],calls[k],true,overlap,masked,outside])
        delta=[1,masked>0,overlap>0,positive and 2*overlap>=true,true,overlap,n-true,outside,outside>0]
        counts[group]=[x+y for x,y in zip(counts[group],delta)]
    if set(genes)!={'spliced','single','random'} or not (len(genes['spliced'])==48 and
            genes['spliced']==genes['single']==genes['random']) or len(calls)!=len(detail):
        raise ValueError('incomplete spike panel')
    tx.write(out/'detail.tsv',DETAIL,detail)
    header='group genes masked_genes any_tp half_tp truth_bp tp_bp negative_bp fp_bp fp_references'.split()
    tx.write(out/'metrics.tsv',header,([g,*v] for g,v in sorted(counts.items())))
    diagnostics(src,out,calls)
    print((out/'metrics.tsv').read_text(),end='')


if __name__=='__main__':
    out=Path(sys.argv[-1])
    if sys.argv[1]=='live':
        live(*map(Path,sys.argv[2:]))
        score(out,out)
    elif sys.argv[1]=='score':
        score(Path(sys.argv[-2]),out)
    else:
        raise SystemExit('expected live BASE PRIOR OUT or score BUNDLE OUT')
