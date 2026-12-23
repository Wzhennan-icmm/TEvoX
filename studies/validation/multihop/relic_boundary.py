"""Count shared terminal and external flank BLASTN intervals for the full element."""
from argparse import ArgumentParser
from pathlib import Path
import csv
from copy_summary import keyed, table


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('output',type=Path)
    args = p.parse_args()
    leads = keyed(args.data/'copy-leads.tsv')
    if [k for k,r in leads.items() if r['n_pass']=='4']!=['TEL125447']:
        raise ValueError('unexpected four-way panel')
    with (args.data/'local.tsv').open() as f:
        hits = [r for r in csv.DictReader(f,delimiter='\t') if r['locus_id']=='TEL125447' and int(r['body'])]
    peak = max(hits,key=lambda row:float(row['bitscore']))
    with (args.data/'copia.tsv').open() as f:
        whole = list(csv.DictReader(f,delimiter='\t'))
    def spans(label):
        return {(int(r['ere_start']),int(r['ere_end']),r['strand']) for r in whole if r['query']==label}
    lhs, rhs = spans('left_repeat'), spans('right_repeat')
    table(args.output,[dict(locus_id='TEL125447',local_columns=peak['length'],local_identity=peak['pident'],
                            left=len(lhs),right=len(rhs),shared_terminal=len(lhs&rhs),
                            left_host=len(spans('left_host')),right_host=len(spans('right_host')))])


if __name__=='__main__':
    main()
