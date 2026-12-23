"""Rebuild chain calls, summarize collisions and compare previous projection calls."""
from argparse import ArgumentParser
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'scripts'))
from tevox_copy import Region, digest, placements, finalize


SAMPLES = {'GCA_047112585':'droYak2','GCA_047116545':'droEre1',
           'GCF_016746365':'droYak2','GCF_003286155':'droEre1'}
RAW = ('PASS','SOURCE_COLLISION','TARGET_COLLISION')


def keyed(path):
    with path.open() as f:
        rows = list(csv.DictReader(f,delimiter='\t'))
    result = {r['locus_id']:r for r in rows}
    if len(result)!=len(rows):
        raise ValueError('duplicate ID in '+str(path))
    return result


def table(path,rows):
    with path.open('x',newline='') as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def replay(data,sample,out,bed_name=None):
    path = data/sample
    run = json.loads((path/'run.json').read_text())
    bed = data/(bed_name or SAMPLES[sample]+'.bed')
    if digest(bed) not in run['inputs'].values():
        raise ValueError('source BED changed')
    for name,checksum in run['outputs'].items():
        if name!='tools.log' and digest(path/name)!=checksum:
            raise ValueError('archived file changed: '+name)
    with bed.open() as f:
        intervals = {lid:Region(c,int(a),int(b)) for c,a,b,lid in csv.reader(f,delimiter='\t')}
    forward = placements(path,'forward',intervals)
    bodies = keyed(path/'body.tsv')
    if [n for n,(hit,_,_) in forward.items() if hit]!=list(bodies):
        raise ValueError('forward placements differ from body check')
    checks,qualified = {},{}
    for lid,r in bodies.items():
        hit = forward[lid][0]
        if hit!=Region(r['contig'],int(r['start']),int(r['end']),r['strand']):
            raise ValueError('inconsistent projected region')
        checks[lid] = r['identity'],r['status']
        if r['status']=='OK':
            if not .8<=float(r['identity'])<=1:
                raise ValueError('inconsistent identity')
            qualified[lid] = hit
    reverse = placements(path,'reverse',qualified)
    folder = out/sample
    folder.mkdir()
    counts = finalize(intervals,forward,checks,reverse,folder)
    if counts!=run['counts']:
        raise ValueError('counts changed for '+sample)
    for name in ['audit.tsv','chains.tsv']:
        if digest(folder/name)!=digest(path/name):
            raise ValueError('unexpected change in '+sample+'/'+name)


def report(data,out,old):
    panel = keyed(data/'panel.tsv')
    hosts = {lid for lid,r in panel.items() if r['host']=='1'}
    if len(hosts)!=24 or len(panel)!=289:
        raise ValueError('incomplete panel')
    cells = {}
    for sample in SAMPLES:
        cells[sample] = keyed(data/sample/'audit.tsv')
        prior = keyed(old/sample/'audit.tsv')
        if prior.keys()!=hosts or cells[sample].keys()!=panel.keys():
            raise ValueError('wrong panel')
        for lid,r in panel.items():
            r['old_'+sample] = prior[lid]['status'] if lid in prior else '.'
            r[sample] = cells[sample][lid]['status']
    for row in panel.values():
        row['raw'] = sum(row[k] in RAW for k in SAMPLES)
        row['pass'] = sum(row[k]=='PASS' for k in SAMPLES)
    rows = list(panel.values())
    table(out/'pairs.tsv',rows)
    metrics = []
    for tag,group in [('prior24',[r for r in rows if r['host']=='1']),
                      ('other265',[r for r in rows if r['host']=='0']),
                      ('dual57',[r for r in rows if r['labels']=='TWO_LABELS']),
                      ('all289',rows)]:
        for sample in SAMPLES:
            curr = [cells[sample][r['locus_id']] for r in group]
            distinct = {(r['contig'],r['start'],r['end']) for r in curr if r['status'] in RAW}
            metrics.append(dict(panel=tag,sample=sample,total=len(group),
                previous=sum(r['old_'+sample]=='PASS' for r in group) if tag=='prior24' else '.',
                forward=sum(r['contig']!='.' for r in curr),
                reciprocal=sum(r['status'] in RAW for r in curr),distinct=len(distinct),
                accepted=sum(r['status']=='PASS' for r in curr)))
        metrics.append(dict(panel=tag,sample='all_four',total=len(group),
            previous=sum(all(r['old_'+s]=='PASS' for s in SAMPLES) for r in group) if tag=='prior24' else '.',
            forward=sum(all(cells[s][r['locus_id']]['contig']!='.' for s in SAMPLES) for r in group),
            reciprocal=sum(r['raw']==4 for r in group),distinct='.',
            accepted=sum(r['pass']==4 for r in group)))
    table(out/'summary.tsv',metrics)


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--previous',type=Path)
    p.add_argument('--replay',action='store_true')
    args = p.parse_args()
    if args.replay:
        for sample in SAMPLES:
            replay(args.data,sample,args.out)
        replay(args.data/'controls','copy',args.out,'loci.bed')
    report(args.data,args.out,args.previous or args.data/'previous')
