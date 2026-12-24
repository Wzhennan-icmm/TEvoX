"""Compare one-to-one reciprocal coding support with matching product names."""
import csv
from pathlib import Path
import shutil
import sys

import spike
from tevox_purify import ORTHOLOGS, write, score


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def risks(folder):
    return {(r['species'],r['gene']) for r in table(folder/'caution.tsv')}


def compare(src,run):
    observed = set()
    data = []
    for name,measure,align in [('real','purify','transcripts'),
                               ('pilot','spike','follow'),('blind','hold','hold')]:
        out = run/'paired'/name
        out.mkdir(parents=True)
        source = src/measure
        pairs = run/('hold_pairs' if name=='blind' and run!=src else align)
        warnings = risks(pairs)|risks(run/'transcripts')
        write(out/'orthologs.tsv',ORTHOLOGS,
              (['yakuba',r['yakuba'],'erecta',r['erecta']] for r in table(pairs/'rbh.tsv')
               if ('yakuba',r['yakuba']) not in warnings and ('erecta',r['erecta']) not in warnings))
        if name=='real':
            for f in ('references.tsv','hits.tsv.gz'):
                shutil.copyfile(source/f,out/f)
            score(out,out)
            print('Original vs CDS-pair masks identical:',
                  (source/'masks.tsv').read_bytes()==(out/'masks.tsv').read_bytes())
            continue
        spike.score(source,out)
        if (source/'truth.tsv').read_bytes()!=(src/align/'truth.tsv').read_bytes():
            raise ValueError('pair truth mismatch')
        for method,folder in [('names',run/measure),('paired',out)]:
            data.extend([[name,method,*r.values()] for r in table(folder/'metrics.tsv')])
        details = [table(f/'detail.tsv') for f in (run/measure,out)]
        genes = {r['gene'] for r in details[0]}
        if len(genes)!=48 or observed & genes:
            raise ValueError('reused genes in test panels')
        observed.update(genes)
        changes = []
        for a,b in zip(*details):
            if a['reference']!=b['reference'] or a['gene']!=b['gene']:
                raise ValueError('unaligned challenge rows')
            if a['group']=='spliced':
                changes.append([a['gene'],a['truth_bp'],a['overlap_bp'],b['overlap_bp'],
                                a['outside_bp'],b['outside_bp']])
        write(out/'changes.tsv','gene bases named paired named_outside paired_outside'.split(),changes)
    write(run/'paired/metrics.tsv',['panel','method',*table(out/'metrics.tsv')[0]],data)


if __name__=='__main__':
    compare(*map(Path,sys.argv[1:]))
