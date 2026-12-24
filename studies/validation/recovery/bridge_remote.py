"""Transfer the nonlocal D. ficusphila right arm to four unresolved assemblies."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from bridge_measure import fetch,path,fasta
from bridge_inner import FMT
from bridge_return import tables

EXTRA = ['eugracilis','rhopaloa','elegans2','droAna2']


def live(base,out):
    _,hits = tables(out)
    genes = [(c,a,b) for t,k,c,a,b,z in hits if t=='ficusphila' and k=='in' and z=='+']
    if len(genes)!=1:
        raise ValueError('expected the disjoint ficusphila block')
    with TemporaryDirectory() as tmp:
        probe = Path(tmp)/'q.fa'
        left = dict(fasta(base/'a17/split/outer.fa'))['dm6'][1450:2600]
        probe.write_text('>ficusphila\n'+fetch(path(base,'ficusphila'),*genes[0])+'\n>left\n'+left+'\n')
        blast = ['blastn','-task','blastn','-query',probe,'-dust','yes','-reward','1',
                 '-penalty','-1','-gapopen','3','-gapextend','2','-max_hsps','12',
                 '-max_target_seqs','12','-outfmt',FMT,'-subject','-','-word_size','9','-evalue','1e-8']
        with (out/'alternate.tsv').open('w') as dest:
            for t in EXTRA:
                file = path(base,t)
                with subprocess.Popen(['gzip','-cd',file] if file.suffix=='.gz' else ['cat',file],
                                      stdout=subprocess.PIPE) as stream:
                    data = subprocess.check_output(blast,stdin=stream.stdout,text=True)
                    if stream.wait():
                        raise IOError('assembly stream failed')
                for row in data.splitlines():
                    print(t,row,sep='\t',file=dest)
                print(t,'DONE',sep='\t',file=dest,flush=True)


if __name__=='__main__':
    live(*map(Path,sys.argv[1:]))
