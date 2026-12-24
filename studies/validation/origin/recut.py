"""Reassess 11 paired introns and U000824 across distant groups on transcript boundaries."""
from collections import defaultdict
from pathlib import Path
import sys
from protein import read, write, parse, records
from splice16 import CARRIERS, rc, fasta_records

FOCUS = 'U000824'
OUTGROUPS = ('droAna2','elegans2','rhopaloa','eugracilis','ficusphila','takahashii')


def alignment(x,y):
    """Global similarity of splice-trimmed interiors. No local or strand maximization."""
    prev = [-2*j for j in range(len(y)+1)]
    for i,a in enumerate(x):
        row = [-2*(i+1)]
        for j,b in enumerate(y):
            row.append(max(prev[j]+(2 if a==b else -1),prev[j+1]-2,row[-1]-2))
        prev = row
    return prev[-1]


def prepare(splice, models, refs, outer, newer, fly, out):
    out.mkdir()
    groups = {'yakGCF':'yakuba','ereGCF':'erecta', 'rhopaloa':'elegans','elegans2':'elegans'}
    positions = {(r['locus_id'],r['genome']):r for r in read(splice/'per_taxon.tsv')}
    db = defaultdict(lambda:defaultdict(list))
    for (locus,genome),r in positions.items():
        if genome in CARRIERS:
            db[genome][r['contig']].append((locus,int(r['start']),int(r['end']),r['strand']))
    for t in read(splice/'transfer.tsv'):
        g = t['genome']
        if t['locus_id']==FOCUS and g in OUTGROUPS and t['status'] in ('SAME','SHIFT'):
            r = positions[FOCUS,g]
            db[g][r['contig']].append((FOCUS,int(t['start']),int(t['end']),r['strand']))
    if set(db)!=set(CARRIERS)|set(OUTGROUPS):
        raise ValueError('incomplete panel')
    pool, seq = defaultdict(list), {}
    for genome,targets in db.items():
        if genome in CARRIERS:
            stem = CARRIERS[genome]
            file = refs/(stem+'.fna.gz')
            introns = defaultdict(set)
            for h,aa in records(models/(stem+'_translated_cds.faa.gz')):
                m = parse(h,len(aa))
                if m:
                    for n,(a,b) in m[3].items():
                        if b-a==55:
                            introns[m[0]].add((a,b,m[1],n%3))
        else:
            file = next(p for p in (outer/(genome+'.fa.gz'),newer/(genome+'.fa.gz'),fly/(genome+'.fa')) if p.exists())
        for c,dna in fasta_records(file):
            if genome in CARRIERS:
                for a,b,strand,phase in sorted(introns.get(c,set())):
                    body = dna[a:b].decode()
                    if strand=='-':
                        body=rc(body)
                    if (body.startswith('GT') and body.endswith('AG') and not set(body)-set('ACGT')
                            and not any(k==FOCUS and abs(i-a)<50000 for k,i,_,_ in targets.get(c,[]))):
                        pool[genome].append((phase,body))
            for k,a,b,strand in targets.get(c,[]):
                window = dna[a-120:b+120].decode()
                if strand=='-':
                    window=rc(window)
                if len(window)!=b-a+240 or window[120:122]!='GT' or window[-122:-120]!='AG':
                    raise ValueError((genome,k))
                seq[k,genome] = (window[:120],window[120:-120],window[-120:])
    data = []
    for (k,g),record in sorted(seq.items()):
        if g in CARRIERS:
            data.append((k,g,groups[g],*record))
        if k==FOCUS:
            data.append((k+'pan',g,groups.get(g,g),*record))
    write(out/'alleles.tsv','locus_id sample group left body right',sorted(data))
    scores = []
    for g in sorted(pool):
        for other in OUTGROUPS:
            ref = seq[FOCUS,other][1][6:-6]
            value = alignment(seq[FOCUS,g][1][6:-6],ref)
            vals = [(phase,alignment(x[6:-6],ref)) for phase,x in pool[g]]
            for scope in ('all','phase0'):
                null = [s for phase,s in vals if not phase or scope=='all']
                scores.append((other,g,scope,len(ref),value,len(null),sum(s>=value for s in null)))
    write(out/'interiors.tsv','species carrier scope interior_bp score controls ge',scores)


def score(path,out):
    out.mkdir(exist_ok=True)
    results = defaultdict(dict)
    for r in read(path/'interiors.tsv'):
        results[r['scope'],r['species']][r['carrier']]=(1+int(r['ge']))/(1+int(r['controls']))
    rows = []
    for (scope,species),p in sorted(results.items()):
        joint = max(p.values())
        rows.append((scope,species,*(f'{p[g]:.7g}' for g in ('yakGCF','ereGCF')),
                     f'{min(1,joint*len(OUTGROUPS)):.7g}'))
    write(out/'ranks.tsv','scope species yak_tail ere_tail joint_adjusted',rows)


if __name__=='__main__':
    {'prepare':prepare,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))
