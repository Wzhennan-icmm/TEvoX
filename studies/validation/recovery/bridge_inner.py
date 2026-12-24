"""Genome scan of proximal right context, and TE annotation of the residual intervals."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from bridge_measure import fasta, path

SPANS = {'dm6':(2807,3340),'suzukii':(2819,3353),'biarmipes':(2823,3903),'takahashii':(2831,3253)}
OTHER = ['eugracilis','ficusphila','rhopaloa','elegans2','kikkawai','droAna2']
FMT = '6 qseqid sseqid qstart qend sstart send bitscore pident length evalue'


def measure(base,out):
    seq = dict(fasta(base/'a17/split/outer.fa'))
    with TemporaryDirectory() as tmp:
        probe = Path(tmp)/'q.fa'
        blast = ['blastn','-task','blastn','-query',probe,'-dust','yes','-reward','1',
                 '-penalty','-1','-gapopen','3','-gapextend','2','-max_hsps','8',
                 '-max_target_seqs','8','-outfmt',FMT]
        with probe.open('w') as f:
            for t,(a,b) in SPANS.items():
                print('>'+t,seq[t][a:b],file=f,sep='\n')
        with (out/'library.tsv').open('w') as dest:
            for key,lib in [('raw','a15/mosaic/raw3/library.fa'),('veto','a13/renew/excluded.fa')]:
                data = subprocess.check_output(blast+['-subject',base/lib,'-word_size','7','-evalue','1e-5'],text=True)
                for row in data.splitlines():
                    print(key,row,sep='\t',file=dest)
        with probe.open('w') as f:
            for t,a,b in [('dm6',3400,5450),('suzukii',3400,5450),('takahashii',3320,5350)]:
                print('>'+t,seq[t][a:b],file=f,sep='\n')
        with (out/'locations.tsv').open('w') as dest:
            for t in OTHER+['dm6','suzukii','biarmipes','takahashii']:
                file = path(base,t)
                with subprocess.Popen(['gzip','-cd',file] if file.suffix=='.gz' else ['cat',file],
                                      stdout=subprocess.PIPE) as stream:
                    data = subprocess.check_output(blast+['-subject','-','-word_size','11','-evalue','1e-8'],
                                                   stdin=stream.stdout,text=True)
                    if stream.wait():
                        raise IOError('assembly stream failed')
                for row in data.splitlines():
                    print(t,row,sep='\t',file=dest)
                print(t,'DONE',sep='\t',file=dest,flush=True)


if __name__=='__main__':
    measure(*map(Path,sys.argv[1:]))
