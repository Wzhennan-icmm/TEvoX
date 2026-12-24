"""Report exact interruption diagnostics on local hits in a tevox-period panel."""
import argparse
from pathlib import Path
from interruptions import inspect, evaluate, fasta, write, FIELDS, OUTPUT


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('alleles','library','period','output'):
        p.add_argument('--'+name,type=Path,required=True)
    args = p.parse_args()
    try:
        root = args.period.resolve()
        rows = list(inspect(root.name,args.alleles,dict(fasta(args.library)),root.parent))
        calls = [[*r[:-1],*evaluate(*r[4:])] for r in rows]
        args.output.mkdir(parents=True)
        write(args.output/'counts.tsv',FIELDS,rows)
        write(args.output/'interruptions.tsv',OUTPUT,calls)
        print('Follow-up only. Local tails do not account for hit selection.')
    except (ValueError,OSError,KeyError) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()
