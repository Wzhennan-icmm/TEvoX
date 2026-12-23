"""Compact terminal replays, single-pivot control, truth and audit tables."""
from pathlib import Path
import gzip
from shutil import copyfile
import sys
from blind_inputs import snapshot
from blind_metrics import run


def pack(src, archive):
    archive.mkdir(parents=True)
    copyfile(src/'frozen.sha256', archive/'frozen.sha256')
    for panel in 'ABCDE':
        files, dest = src/panel,archive/panel
        snapshot(files, dest)
        copyfile(files/'latent.tsv.gz', dest/'latent.tsv.gz')
        with gzip.GzipFile(str(dest/'roots.tmp.gz'), 'xb', mtime=0) as f:
            f.write((files/'prediction/roots.fa').read_bytes())
        for sub in ('prediction','tip','relay'):
            for file in (files/sub).rglob('*'):
                if file.is_file() and (file.suffix in {'.paf','.tsv'} or file.name=='Z.paf.gz'):
                    target = dest/file.relative_to(files)
                    target.parent.mkdir(parents=True,exist_ok=True)
                    copyfile(file, target)
        (dest/'roots.tmp.gz').rename(dest/'prediction/roots.fa.gz')
    run(archive,archive/'scored','ABCDE')


if __name__=='__main__':
    pack(*map(Path, sys.argv[1:]))
