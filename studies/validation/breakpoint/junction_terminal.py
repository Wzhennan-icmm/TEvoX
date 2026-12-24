"""Compatibility of externally predicted intact ends with the fitted MARINA cut.

Use the erecta left end and yakuba right end only. The complementary
ends are not assumed intact, so their profile scores remain unconstrained.
"""
from pathlib import Path
import sys
import csv
from collections import defaultdict

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_breakpoint as bp


def measure(path,out):
    samples = bp.windows(path,200,42)
    hosts = ['dm6','droSim1','droSec1']
    anchor = samples[hosts[0]]
    y,e = 'droYak2','droEre1'
    cols = [(y,0),(y,1),(e,0),(e,1)]
    if any(s.strand!='+' for s in samples.values()):
        raise ValueError('expected direct orientation on the old assembly windows')
    # Signed offsets from each RepeatMasker extreme. These are independent
    # empirical offsets from two non-focal templates, not universal TIR sizes.
    contacts = [(samples[e],samples[e].start-11-2),(samples[y],samples[y].end+15)]
    matches = [sum(a==b for a,b in zip(w.dna[i:i+2],'TA')) for w,i in contacts]
    rows = []
    for model in ('base','mild','strict'):
        opts = (200,42,bp.MODELS[model])
        maps = {k:bp.transfer(bp.profile(samples[k],anchor,*opts)) for k in hosts}
        fits = {(c,h):bp.profile(samples[c],samples[h],*opts) for c in [y,e] for h in hosts}
        for u in sorted(set.intersection(*(set(v) for v in maps.values()))):
            scores = {}
            for c,side in cols:
                scores[c,side] = {i-42:sum(fits[c,h][maps[h][u]][side][i] for h in hosts)
                                  for i in range(85)}
            peak = sum(max(scores[c,side].values()) for c,side in cols)
            for slot in range(3):
                le,ry = -13+slot,15+slot
                score = (max(scores[y,0].values())+scores[y,1][ry]+scores[e,0][le]+max(scores[e,1].values()))
                site = all(slot in bp.ta(samples[h].dna,samples[h].start+maps[h][u]-42) for h in hosts)
                rows.append((model,anchor.coordinate(anchor.start+u-42),slot,le,ry,
                             peak,score,int(site),*matches))
    bp.write(out/'terminal_features.tsv',('model cut slot left_erecta right_yakuba optimum constrained '
                                          'host_ta erecta_matches yakuba_matches').split(),rows)


def score(data,out):
    parts = defaultdict(list)
    with (data/'terminal_features.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            parts[r['model']].append(r)
    rows = []
    for m in ('base','mild','strict'):
        peak = max(int(r['optimum']) for r in parts[m])
        for slot in range(3):
            choices = [r for r in parts[m] if int(r['slot'])==slot and r['host_ta']=='1']
            if not choices:
                continue
            best = max(int(r['constrained']) for r in choices)
            for r in choices:
                if int(r['constrained'])==best:
                    rows.append((m,slot,r['cut'],r['left_erecta'],r['right_yakuba'],best,peak-best,
                                 r['erecta_matches'],r['yakuba_matches']))
    bp.write(out/'terminal.tsv',('model ta_assigned_left cut left_erecta right_yakuba score loss '
                                 'erecta_matches yakuba_matches').split(),rows)


if __name__=='__main__':
    {'measure':measure,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))
