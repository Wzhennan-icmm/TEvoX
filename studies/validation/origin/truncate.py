"""Diagnostic truncations of naturally diverged paired fragments from the chromosome survey."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import sys
from protein import read,write


def prepare(renew,out):
    out.mkdir()
    with (renew/'full.fa').open() as f:
        by_id = {h[1:].strip():next(f).strip() for h in f}
    truth,inputs = [],[]
    # No overlapping repeated lengths for the same candidate and no targeting
    # of conserved subintervals. Keep the original outer 120 bp flanks.
    records=sorted(read(renew/'fit/decisions.tsv'),key=lambda r:sha256(r['locus_id'].encode()).digest())
    for r in records:
        k = r['locus_id']
        if r['historical_match']!='0' or r['homology']!='REVIEW' or not k.startswith('R'):
            continue
        pair = {s:by_id[k+'.'+s] for s in ('yakuba','erecta')}
        if any(len(x)<2100 or set(x[880:-880])-set('ACGT') for x in pair.values()):
            continue
        if abs(len(pair['yakuba'])-len(pair['erecta']))>10:
            continue
        n = (20,24,30,40)[len(truth)%4]
        truth.append((k,n,r['reference']))
        for s,x in pair.items():
            i = (len(x)-n)//2
            inputs.append((k,s,s,x[880:1000],x[i:i+n],x[-1000:-880]))
        if len(truth)==80:
            break
    write(out/'labels.tsv','locus_id length prior',truth)
    write(out/'alleles.tsv','locus_id sample group left body right',inputs)


def annotate(renew,gff,path):
    """Annotate the first reference, including FlyBase IDs without # tags."""
    clades={}
    with gff.open() as f:
        for line in f:
            if line.startswith('#') or line.count('\t')<8:
                continue
            fields=line.strip().split('\t')
            attrs=dict(x.split('=',1) for x in fields[8].split(';') if '=' in x)
            if fields[0]==attrs.get('ID') and 'type' in attrs:
                clades[fields[0]]=attrs['type']+'/'+attrs.get('subtype','.')
    tests={r['locus_id']:r for r in read(path/'labels.tsv')}
    active={(r['locus_id'],r['reference']) for mode in ('joint','single')
            for r in read(path/mode/'summary.tsv')}
    ids=sorted({ref for k,ref in active}|{r['prior'] for r in tests.values()})
    write(path/'types.tsv','reference label', ((x,clades.get(x,x.partition('#')[2] or '.')) for x in ids))
    matches=[]
    with (renew/'library.raw').open() as f:
        for line in f:
            fields=line.split('\t')
            k,species=fields[0].split('.')
            ref=fields[1]
            if (k,ref) not in active:
                continue
            length,a,b=map(int,fields[2:5])
            n=int(tests[k]['length'])
            start=(length-n)//2
            covered=max(0,min(b,start+n)-max(a-1,start))
            matches.append((k,ref,species,b-a+1,covered,fields[8]))
    write(path/'long_hits.tsv','locus_id reference species span overlap evalue',sorted(matches))


def score(path,out):
    tally=Counter()
    labelmap={r['reference']:r['label'] for r in read(path/'types.tsv')}
    eligible_hits={(r['locus_id'],r['reference'],r['species']) for r in read(path/'long_hits.tsv')
                   if int(r['span'])>=80 and int(r['overlap'])>=16 and float(r['evalue'])<=1e-10}
    details=[]
    for mode in ('joint','single'):
        tested={r['locus_id']:r for r in read(path/mode/'summary.tsv')}
        for label in read(path/'labels.tsv'):
            r=tested.pop(label['locus_id'])
            same=int(r['reference']==label['prior'])
            eligible=int(r['decision']=='HOMOLOGY_REVIEW')
            a,b=labelmap[r['reference']],labelmap[label['prior']]
            family=int(a==b and '/' in a and not a.endswith('/.'))
            longer=int(all((r['locus_id'],r['reference'],g) in eligible_hits for g in ('yakuba','erecta')))
            details.append((mode,r['locus_id'],label['length'],label['prior'],b,r['reference'],a,
                            r['decision'],same,family,longer))
            for length in ('all',label['length']):
                for i,v in enumerate((1,same,family,eligible,same*eligible,family*eligible,longer,longer*eligible)):
                    tally[mode,length,i]+=v
        if tested:
            raise ValueError('extra loci')
    write(out/'details.tsv','mode locus_id length prior previous_class top candidate_class decision same_id same_class longer',details)
    write(out/'rates.tsv','mode length total same_top same_class reviewed same_reviewed same_class_reviewed long_match long_match_reviewed',
          ((m,l,*(tally[m,l,i] for i in range(8))) for m in ('joint','single') for l in ('20','24','30','40','all')))


if __name__=='__main__':
    {'prepare':prepare,'score':score,'annotate':annotate}[sys.argv[1]](*map(Path,sys.argv[2:]))
