"""Disjoint genome transfer challenge with the unchanged continuity scanner."""
from collections import defaultdict, Counter
from hashlib import sha256
from pathlib import Path
import sys

from marina_live import NEAR, FAR, CHROM, orient, rows, write, project, proxies, WINDOWS, ANCHORS
from continuity_external import EXT, fasta, run, HEADER


def make(fly,previous,dest,extra=None):
    third = extra is not None
    ranking = 'union21' if third else 'blind21'
    offset_seed = 'offset21' if third else 'cut21'
    dm_gap,far_gap = (50000,50000) if third else (100000,601)
    maps = {FAR:project(fly,FAR)}
    grid = {c:sorted(i for g,i in maps[FAR] if g==c) for c in CHROM}
    for g in ('droSim1','droSec1'):
        maps[g] = project(fly,g,grid)
    valid = set.intersection(*(set(z) for z in maps.values()))
    data = {g:dict(fasta(fly/(g+'.fa'))) for g in [*NEAR,FAR]}
    occupied = defaultdict(list)
    for r in rows(previous/'external.tsv'):
        occupied[r['species'],r['contig']].append(int(r['cut']))
    if third:
        for r in rows(extra/'external.tsv'):
            occupied[r['species'],r['contig']].append(int(r['cut']))
    records = []
    for c in CHROM:
        order = sorted((i for chrom,i in valid if c==chrom),
                       key=lambda i:sha256(f'{ranking}:{c}:{i}'.encode()).digest())
        for cohort in EXT[::2]:
            used = 0
            for x in order:
                count = maps[FAR][c,x][-1]
                if cohort=='divergent' and (count=='.' or not 40<=count<=51):
                    continue
                if any(abs(z-x)<dm_gap for z in occupied['dm6',c]):
                    continue
                target,_,cut,_ = maps[FAR][c,x]
                if any(abs(z-cut)<far_gap for z in occupied[FAR,target]):
                    continue
                locs = {'dm6':(c,'+',x,72),**{g:p[c,x] for g,p in maps.items()}}
                seqs = [data[g][t][j-300:j+300] for g,(t,z,j,n) in locs.items()]
                if any(len(s)!=600 or set(s)-set('ACGT') for s in seqs):
                    continue
                used+=1
                occupied['dm6',c].append(x)
                occupied[FAR,target].append(cut)
                k = f'{c}_{x}'
                offset = 216+int(sha256(f'{offset_seed}:{c}:{x}'.encode()).hexdigest(),16)%49
                records.extend([[cohort,k,g,*loc,offset] for g,loc in locs.items()])
                if used==12:
                    break
    write(dest/'external.tsv',HEADER,records)
    print(Counter(r[0] for r in records if r[2]=='dm6'),flush=True)
    summary = []
    for cohort in EXT[::2]:
        donors,targets,broken,expected = [],[],[],{}
        for p,k,g,c,z,j,n,offset in records:
            if p!=cohort:
                continue
            s = orient(data[g][c][j-300:j+300],z)
            if g!=FAR:
                donors.append((k,g,s[:300],s[300:]))
                continue
            query = s[300-offset:780-offset]
            insert = s[-48:] if offset>=240 else s[:48]
            targets.append((k,g,'window',0,'+',query))
            broken.append((k,g,'window',0,'+',query[:offset]+insert+query[offset:]))
            expected[k] = offset
        for name,windows in [(cohort,targets),(cohort+'_break',broken)]:
            run('continuity',dest,name,donors,windows,999)
            for r in rows(dest/name/'summary.tsv'):
                summary.append([name,r['locus_id'],expected[r['locus_id']] if name==cohort else '.',
                                r['candidate'],r['decision']])
    write(dest/'comparisons.tsv','panel locus_id expected new_candidate new'.split(),summary)


def measure(root,out,extra=None):
    out.mkdir()
    make(root/'fly',root/'a19/TEvoX-validation/continuity',out,extra)
    windows,truth,paths = proxies(root/'fly',out,False)
    names = {k:f'B{i:03d}' for i,k in enumerate(sorted({r[0] for r in truth}),1)}
    for row in windows+truth+paths:
        row[0] = names[row[0]]
    write(out/'windows.tsv',WINDOWS,windows)
    write(out/'anchors.tsv',ANCHORS,[])
    write(out/'truth.tsv','locus_id sample panel bridges expected alpha19_offset alpha19'.split(),truth)
    write(out/'coordinates.tsv','locus_id sample contig strand cut center_matches sha256'.split(),paths)


if __name__=='__main__':
    measure(*map(Path,sys.argv[1:]))
