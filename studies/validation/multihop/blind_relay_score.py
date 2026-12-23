"""Score additional observations independently from default multi-stage placements."""
from argparse import ArgumentParser
from pathlib import Path
from blind_generate import save
from blind_score import read,evaluate,paired


def score(root,d_root,relays,dest):
    metrics,detail,deltas = [],[],[]
    fields = 'locus_id genome_id contig strand state start end'
    for panel in 'ABCD':
        folder = (d_root if panel=='D' else root)/panel
        truth = read(folder/'truth.tsv',fields+' valid tier case seeds bin')
        if len(truth)!=(96 if panel=='A' else 288)*3:
            raise ValueError('unexpected panel size')
        base = read(folder/'base'/'calls.tsv',fields)
        multi = read(folder/'multi'/'calls.tsv',fields+' immediate depth')
        extra = read(relays/panel/'relay'/'candidates.tsv',fields+' immediate depth')
        if set(multi)&set(extra) or (set(multi)|set(extra)|set(base))-set(truth):
            raise ValueError('duplicate or unknown supplemental candidate')
        for (lid,g),row in extra.items():
            for via in set(row['immediate'].split(','))&set('UV'):
                if g!='Z' or (lid,via) not in multi:
                    raise ValueError('dependency on an unverified observation')
        routes = {}
        for method,calls,targets in [('base',base,'Z'),('multi',multi,'UVZ'),
                                     ('extra',extra,'UVZ'),('union',{**multi,**extra},'UVZ')]:
            for g in targets:
                rows,routes[method,g] = evaluate(panel,method,g,truth,calls,detail)
                metrics.extend(rows)
        for old in ('base','multi'):
            for row in paired(panel,routes[old,'Z'],routes['union','Z']):
                deltas.append((panel,old,'union',*row[3:]))
    dest.mkdir(parents=True)
    columns = ('panel method target group label n valid called correct exact negative_calls '
               'false_J false_F precision_pct recall_pct F1_pct negative_pct correct_depth3 correct_via_UV')
    save(dest/'metrics.tsv',columns,metrics)
    save(dest/'overview.tsv',columns,(r for r in metrics if r[4] in ('all','distant')))
    save(dest/'detail.tsv','panel method locus_id target outcome contig strand start end state depth immediate',detail)
    save(dest/'paired.tsv','panel old new metric delta_pp low95_pp high95_pp defined_draws',deltas)


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('original',type=Path)
    p.add_argument('additional',type=Path)
    p.add_argument('predictions',type=Path)
    p.add_argument('output',type=Path)
    args = p.parse_args()
    score(args.original,args.additional,args.predictions,args.output)
