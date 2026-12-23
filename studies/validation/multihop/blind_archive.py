"""Prepare or expand compact offline inputs for simulating sequential projections."""
import argparse
import gzip
from pathlib import Path
import shutil

INPUT = ('templates.tsv','bridges.tsv','groups.tsv','truth.tsv','inputs.sha256')
EXPECTED = ('base/calls.tsv','base-forward/calls.tsv','base/audit.tsv','single/calls.tsv',
            'multi/calls.tsv','multi/dependencies.tsv')


def prepare(folder,out,pack):
    out.mkdir(parents=True)
    for name in INPUT:
        shutil.copyfile(folder/name,out/name)
    for g in 'UVZ':
        for k in (15,11):
            name = f'{g}.k{k}.paf.gz'
            shutil.copyfile(folder/name,out/name)
    if pack:
        for name in EXPECTED:
            (out/name).parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(folder/name,out/name)
    for stage in ('single/stage1','multi/stage1','multi/stage2'):
        src,dst = folder/stage,out/stage
        for sub in ('forward','return'):
            (dst/sub).mkdir(parents=True)
        for name in ('coordinates.tsv','groups.tsv','return/index.tsv'):
            shutil.copyfile(src/name,dst/name)
        for name in ('audit.tsv','candidates.tsv','calls.tsv','forward/audit.tsv','forward/calls.tsv',
                     'return/audit.tsv','return/tracks.tsv'):
            if pack:
                shutil.copyfile(src/name,dst/name)
        for sub in ('forward','return'):
            paths = list((src/sub).glob('*.paf' if pack else '*.paf.gz'))
            if not paths:
                raise ValueError('missing archived PAFs')
            for path in paths:
                if pack:
                    dest = dst/sub/(path.name+'.gz')
                    with gzip.GzipFile(str(dest),'wb',compresslevel=4,mtime=0) as f:
                        f.write(path.read_bytes())
                else:
                    with gzip.open(path,'rb') as f:
                        (dst/sub/path.stem).write_bytes(f.read())


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['pack','unpack'])
    p.add_argument('folder',type=Path)
    p.add_argument('output',type=Path)
    args = p.parse_args()
    prepare(args.folder,args.output,args.action=='pack')
