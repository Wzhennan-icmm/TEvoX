"""Independent check of the encompassing Copia block and terminal annotations."""
import argparse
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from copy_summary import table
from tevox_orthology import sequences

LEFT, START, END, RIGHT = 23726001,23726196,23730027,23730222
MID = (23612256+23612673)//2
WING = 15000


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('genomes', type=Path)
    p.add_argument('out', type=Path)
    args = p.parse_args()
    yf, = args.genomes.glob('GCA_047112585.*.fa')
    ef, = args.genomes.glob('GCA_047116545.*.fa')
    y = sequences(yf)['CM105142.1']
    e = sequences(ef)['CM120427.1']
    regions = dict(left_repeat=(LEFT,START),internal=(START,END),right_repeat=(END,RIGHT),
                   complete=(LEFT,RIGHT),left_host=(LEFT-1200,LEFT),right_host=(RIGHT,RIGHT+1200),
                   whole=(LEFT-1200,RIGHT+1200))
    fields = 'qseqid qstart qend sstart send length pident bitscore evalue'
    results = []
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        (directory/'e.fa').write_bytes(b'>erecta\n'+e[MID-WING:MID+WING]+b'\n')
        with (directory/'y.fa').open('wb') as f:
            for k,(a,b) in regions.items():
                f.write(b'>'+k.encode()+b'\n'+y[a:b]+b'\n')
        cmd = ['blastn','-task','blastn','-query',str(directory/'y.fa'),'-subject',str(directory/'e.fa'),
               '-word_size','7','-dust','yes','-reward','1','-penalty','-1','-gapopen','3',
               '-gapextend','2','-evalue','.01','-outfmt','6 '+fields]
        for line in subprocess.run(cmd,capture_output=True,text=True,check=True).stdout.splitlines():
            k,x,z,s,t,n,ident,score,expect = line.split()
            a,b = regions[k]
            s,t = int(s),int(t)
            results.append(dict(query=k,region_start=a,region_end=b,yak_start=a+int(x)-1,yak_end=a+int(z),
                                ere_start=MID-WING+min(s,t)-1,ere_end=MID-WING+max(s,t),strand='+' if t>s else '-',
                                columns=n,identity=ident,bits=score,evalue=expect))
    table(args.out,results)


if __name__=='__main__':
    main()
