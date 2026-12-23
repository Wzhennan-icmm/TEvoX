"""Run blinded calls from template lengths and precomputed EQX alignments."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ancient'))
from crossings import OUT, score
from indels import TAXA
from matching import run

SCANNER = HERE.parents[2]/'scripts/tevox_locate.py'


def predict(folder, version, out, scanner=SCANNER):
    templates = folder/'input/templates.tsv'
    alignments = {k:folder/k/(OUT+'.paf.gz') for k in ['k15','k11']}
    out.mkdir(parents=True)
    if version == 'old':
        # Synthetic target has no TE annotations, equivalent to no masking.
        empty = out/'empty'
        empty.mkdir()
        for genome in TAXA:
            (empty/(genome+'.bed')).touch()
        for k, path in alignments.items():
            base = out/k
            score(path.parent,empty,base,templates,original=True)
            run(empty,base/'audit.tsv',base/'matching.tsv')
    else:
        before = hashlib.sha256(scanner.read_bytes()).hexdigest()
        (out/'program.sha256').write_text(before+'  scripts/tevox_locate.py\n')
        for label, seeds in [('k15',['k15']),('k11',['k11']),('both',['k15','k11'])]:
            argv = [sys.executable,'-B',scanner,'--templates',templates,'--output',out/label]
            argv.append('--require-distal' if version=='distal' else '--allow-local')
            for seed in seeds:
                argv += ['--paf', OUT+'='+str(alignments[seed])]
            subprocess.run(argv,check=True)
        if before != hashlib.sha256(scanner.read_bytes()).hexdigest():
            raise ValueError('locator changed during prediction')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('version',choices=['old','local','distal'])
    parser.add_argument('out',type=Path)
    parser.add_argument('--scanner', type=Path, default=SCANNER)
    args = parser.parse_args()
    predict(args.folder,args.version,args.out,args.scanner)
