"""Generate the frozen copy controls or score saved per-call audits."""
from argparse import ArgumentParser
from pathlib import Path
import random
import subprocess
import sys

from copy_summary import HERE, keyed, table

TYPES = ('single','near_decoy','one_side_decoy','duplicate','isolated','broken','gap','replacement')


def generate(folder):
    folder.mkdir(parents=True)
    rng = random.Random(481290)
    def dna(n):
        return rng.randbytes(n).translate(bytes(b'ACGT'[i%4] for i in range(256)))
    truth = []
    with (folder/'source.fa').open('wb') as src, (folder/'target.fa').open('wb') as dst, (
          folder/'loci.bed').open('w') as bed:
        for mode in TYPES:
            for j in range(32):
                lid = mode+str(j)
                n = rng.randint(280,700)
                a = (50000-n)//2
                b = a+n
                s = dna(50000)
                src.write(f'>{lid}\n'.encode()+s+b'\n')
                print(lid,a,b,lid,sep='\t',file=bed)
                if mode in ('near_decoy','one_side_decoy','isolated'):
                    x = a-(11200 if mode=='one_side_decoy' else 1200)
                    y = b+1200
                    dst.write(f'>decoy_{lid}\n'.encode()+dna(x)+s[x:y]+dna(50000-y)+b'\n')
                t = bytearray(s)
                if mode in TYPES[:3]:
                    for i in rng.sample(range(50000),500):
                        t[i] = rng.choice([c for c in b'ACGT' if c!=t[i]])
                elif mode=='duplicate':
                    dst.write(f'>twin_{lid}\n'.encode()+s+b'\n')
                elif mode=='broken':
                    t[:a-1200] = dna(a-1200)
                elif mode=='gap':
                    t[b+1350:b+1450] = b'N'*100
                elif mode=='replacement':
                    t[a:b] = dna(n)
                sign = rng.choice('+-')
                if sign=='-':
                    t = t.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
                    a,b = 50000-b,50000-a
                if mode!='isolated':
                    dst.write(f'>host_{lid}\n'.encode()+t+b'\n')
                truth.append(dict(locus_id=lid,mode=mode,positive=int(mode in TYPES[:3]),
                                  contig='host_'+lid,start=a,end=b,strand=sign))
    table(folder/'truth.tsv',truth)
    for tool in ['remap','copy']:
        cmd = HERE.parents[2]/'scripts'/('tevox_'+tool+'.py')
        subprocess.run([sys.executable,'-B',cmd,'--source',folder/'source.fa','--target',folder/'target.fa',
                        '--bed',folder/'loci.bed','--output',folder/tool,'--threads','1'],check=True)


def score(folder,out):
    truth = keyed(folder/'truth.tsv')
    metrics = []
    for method in ('remap','copy'):
        obs = keyed(folder/method/'audit.tsv')
        if obs.keys()!=truth.keys():
            raise ValueError('missing control')
        for mode in TYPES:
            n = correct = wrong = 0
            for lid,r in truth.items():
                if r['mode']!=mode:
                    continue
                n += 1
                hit = obs[lid]
                if hit['status']!='PASS':
                    continue
                if (r['positive']=='1' and hit['contig']==r['contig'] and hit['strand']==r['strand']
                        and all(abs(int(hit[k])-int(r[k]))<=10 for k in ['start','end'])):
                    correct += 1
                else:
                    wrong += 1
            if n!=32:
                raise ValueError('incomplete control class')
            metrics.append(dict(method=method,mode=mode,total=n,correct=correct,wrong=wrong,
                                abstained=n-correct-wrong))
    table(out/'challenge.tsv',metrics)


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--generate',action='store_true')
    args = p.parse_args()
    if args.generate:
        generate(args.folder)
    score(args.folder,args.out)
