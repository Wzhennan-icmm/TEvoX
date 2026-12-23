"""Independent chromosome alignment check after GCA projections, if WGA is available."""
import argparse
import gzip
from pathlib import Path
from copy_host import pairs, coords, counts, table
from copy_summary import digest


def matches(rows, calls):
    for row in rows:
        if not 30<=int(row[11])<=254 or 'tp:A:P' not in row:
            continue
        for key,(y,e) in calls.items():
            if (row[0],row[5])!=(y['contig'],e['contig']):
                continue
            a,b = coords(y)
            c,d = coords(e)
            if (int(row[2])>a-1200 or int(row[3])<b+1200 or
                    int(row[7])>c-1200 or int(row[8])<d+1200):
                continue
            yield key,row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--paf',type=Path, help='initial extraction from completed compressed WGA')
    args = p.parse_args()
    calls = pairs(args.data)
    selected = args.data/'chromosome.paf.gz'
    if args.paf:
        if args.paf.stat().st_size==0:
            raise ValueError('whole-genome alignment has not completed')
        with gzip.open(args.paf,'rt') as f,gzip.open(selected,'xt') as out:
            last = None
            for _,row in matches((line.rstrip().split('\t') for line in f),calls):
                if row is last:
                    continue
                last = row
                out.write('\t'.join(row)+'\n')
        (args.data/'chromosome.sha256').write_text(digest(args.paf)+'  ye.paf.gz\n')
    evidence = {k:[] for k in calls}
    with gzip.open(selected,'rt') as f:
        for k,row in matches((line.rstrip().split('\t') for line in f),calls):
            y,e = calls[k]
            value = counts(row,coords(y),coords(e))
            if value is not None:
                evidence[k].append(value)
    records = []
    for k,hits in evidence.items():
        values = hits[0] if len(hits)==1 else []
        ok = bool(values and min(values[1:3])>=70 and min(values[::3])>=280)
        records.append(dict(locus_id=k,spans=len(hits),exact=','.join(map(str,values)) or '.',host=int(ok)))
    table(args.output,records)


if __name__=='__main__':
    main()
