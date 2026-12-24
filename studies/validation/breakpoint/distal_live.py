"""Prepare the host scan independently from annotated TE bounds."""
from pathlib import Path
import csv
import random
import sys
import subprocess
import tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_host import DONORS, WINDOWS, write
from tevox_ultrashort import fasta
NEAR = dict(dm6=16087746,droSim1=15420866,droSec1=8180492)
FAR = 'biarmipes suzukii takahashii eugracilis ficusphila elegans2 rhopaloa kikkawai droAna2'.split()


def run(name,folder,donors,windows,reps):
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        write(d/'donors',DONORS,donors)
        write(d/'targets',WINDOWS,windows)
        subprocess.run([sys.executable,'-B','scripts/tevox_host.py','--donors',d/'donors',
                        '--windows',d/'targets','--draws',str(reps),'--output',folder/name],check=True)


def main(archive,folder):
    folder.mkdir()
    seq = dict(fasta(archive/'outer.fa'))
    with (archive/'outer.tsv').open() as f:
        windows = {r['target']:r for r in csv.DictReader(f,delimiter='\t')}
    if set(seq)!=set(windows) or any(len(s)!=6000 for s in seq.values()):
        raise ValueError('expect alpha.17 oriented 6 kb windows')
    sites = {g:pos-int(windows[g]['a']) for g,pos in NEAR.items()}
    def probe(k,g,pos):
        return k,g,seq[g][pos-48:pos],seq[g][pos:pos+48]
    def target(k,t):
        r = windows[t]
        return k,t,r['contig'],int(r['a'])+1800,r['strand'],seq[t][1800:4200]
    controls = [(g,'near',pos) for g,pos in NEAR.items()]
    run('near',folder,[probe(g,s,p) for g in NEAR for s,p in sites.items() if s!=g],
        [target(g,g) for g in NEAR],499)
    run('far',folder,[probe('MARINA',g,p) for g,p in sites.items()],
        [target('MARINA',g) for g in FAR],499)
    run('long',folder,[probe('MARINA',g,p) for g,p in sites.items()],
        [target('MARINA',g) for g in ('droYak2','droEre1')],499)
    # Simulated matched pairs: same three diverged donors for a true join and
    # a broken join. No use of observed MARINA coordinates in these simulations.
    rng = random.Random(180417)
    def dna(n):
        return ''.join(rng.choices('ACGT',k=n))
    def mutate(s,p):
        return ''.join(rng.choice('ACGT'.replace(c,'')) if rng.random()<p else c for c in s)
    probes,targets = [],[]
    for div in (10,20,30):
        for i in range(12):
            k = 'sim%02d.%02d'%(div,i)
            p = rng.randrange(84,156)
            a = dna(240)
            for g in range(3):
                b = mutate(a,.04)
                probes.append((k,'ref'+str(g),b[p-48:p],b[p:p+48]))
            t = mutate(a,div/100)
            targets.append((k,'join','chr',0,'+',t))
            targets.append((k,'broken','chr',0,'+',t[:p]+dna(60)+t[p:]))
            targets.append((k,'duplicate','chr',0,'+',t+dna(16)+t))
            controls.extend([(k,'join',p),(k,'broken',-1),(k,'duplicate',-1)])
    write(folder/'truth.tsv','locus_id target cut'.split(),controls)
    for label in ('join','broken','duplicate'):
        run(label,folder,probes,[t for t in targets if t[1]==label],999)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
