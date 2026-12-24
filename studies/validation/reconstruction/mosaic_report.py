"""Disjoint score summaries by panel, preserving historical panel overlaps."""
from collections import Counter,defaultdict
import csv
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_relic import write


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter='\t')


def report(archive,out):
    panels = {r['locus_id']:r['panel'] for r in read(archive/'positions.tsv')}
    native = defaultdict(set)
    for r in read(out/'sim/audit.tsv'):
        if r['check']=='BASELINE':
            native[r['locus_id']].add(r['value'])
    expected = {r['locus_id']:(r['mode'],r['source']) for r in read(archive/'truth.tsv')}
    hz,summary,acc = [],defaultdict(Counter),defaultdict(Counter)
    for mode,ids in [('sim',expected),('real',panels)]:
        data = {r['locus_id']:r for r in read(out/mode/'summary.tsv')}
        if data.keys()!=ids.keys():
            raise ValueError('locus list mismatch')
        for k,r in sorted(data.items()):
            panel = panels[k] if mode=='real' else expected[k][0]
            key = (mode,panel)
            summary[key]['total'] += 1
            summary[key][r['status']] += 1
            summary[key]['hits'] += int(r['top_ref']!='.')
            summary[key]['baseline'] += int(int(r['strong_native_groups'])>=2)
            summary[key]['secure'] += int(r['secure'])
            summary[key]['columns'] += int(r['size'])
            if mode=='sim':
                source = expected[k][1]
                joint = r['status']=='HOMOLOGY_REVIEW' and r['top_ref']==source
                simple = source in native[k]
                acc[panel]['joint'] += int(joint)
                acc[panel]['native'] += int(simple)
                acc[panel]['joint_only'] += int(joint and not simple)
                acc[panel]['native_only'] += int(simple and not joint)
                hz.append((k,panel,int(simple),int(joint),r['status'],r['top_ref']))
    fields = ['total','columns','secure','hits','baseline','CROSSES_BOUNDARY','EXCLUDED','SHORT',
              'NO_MATCH','WEAK','ONE_LINEAGE','COMPETING','NO_CONFIRMATION','UNSUPPORTED_COLUMNS','HOMOLOGY_REVIEW']
    write(out/'scores.tsv',['mode','panel']+fields,([m,p]+[counts[f] for f in fields]
                                                  for (m,p),counts in sorted(summary.items())))
    write(out/'outcomes.tsv','locus_id mode native_source joint_source status ref'.split(),hz)
    write(out/'accuracy.tsv','mode total native joint joint_only native_only'.split(),
          ([p,summary['sim',p]['total']]+[counts[f] for f in ['native','joint','joint_only','native_only']]
           for p,counts in sorted(acc.items())))


if __name__=='__main__':
    report(*map(Path,sys.argv[1:]))
