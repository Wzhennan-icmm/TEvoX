"""Full-arm and two-allele PAF measurements at expanded repeat boundaries."""
from collections import defaultdict
from pathlib import Path
import sys
import subprocess
import hashlib

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'pangraph'))
from copies_measure import assembly, read, write, fasta_records, rc
from testsites_live import FIELDS

W=1500
GCF='GCF_016746365.2'
PRIMARY={GCF:'yakuba','GCA_047112585.1':'yakuba','GCF_003286155.1':'erecta',
         'GCA_047116545.1':'erecta','droYak2':'yakuba','droEre1':'erecta'}
FLY='droYak2 droEre1 dm6 droSim1 droSec1 droAna2'.split()
OTHER='santomea teissieri orena biarmipes eugracilis ficusphila suzukii takahashii'.split()
EXTRA='elegans2 kikkawai rhopaloa'.split()
TARGETS=list(PRIMARY)+OTHER[:3]+FLY[2:]+OTHER[3:]+EXTRA


def reference(b,name):
    if name in FLY:return b/'fly'/(name+'.fa')
    if name in OTHER:return b/'a9/polarity'/(name+'.fa.gz')
    if name in EXTRA:return b/'a15/genomes'/(name+'.fa.gz')
    return assembly(b,name)


def extract(ref,work):
    for c,s in fasta_records(ref):
        for x in work.pop(c,[]):
            yield c,s,x
    if work:raise ValueError('unmapped contig')


def probe(b,d):
    meta=b/'a21/TEvoX-validation'
    ok={r['key']:r['status'] for r in read(meta/'core/review.tsv')}
    tasks=defaultdict(list)
    for r in read(meta/'outer/sites.tsv'):
        tasks[r['contig']].append(r)
    records=[]
    probes={}
    for c,s,r in extract(reference(b,GCF),tasks):
        a,u=int(r['start'])+1,int(r['end'])-1
        k=r['key']
        seq=s[a-W:u+W].decode()
        if len(seq)!=W*2+u-a or seq[W-1:W+1]!=seq[-W-1:-W+1]:
            raise ValueError('wrong native junction')
        left,right=seq[:W],seq[-W:]
        records.append([k,c,a,u,r['strand'],ok[k],hashlib.sha256(seq.encode()).hexdigest()])
        probes.update({k+'L':left,k+'R':right,k+'N':seq,k+'J':left+right})
    write(d/'sites.tsv','locus_id contig first second strand status sha256'.split(),sorted(records))
    return probes


def align(b,t,probes,sink):
    cmd=['minimap2','-t','1','-x','asm20','-c','--eqx','-k','11','-w','5','-N','30',
         '-m','40','-s','40','-p','0.4','-A','2','-B','3','-O','5,25','-E','2,1',
         '-z','400,200',reference(b,t),'-']
    data=''.join('>'+k+'\n'+q+'\n' for k,q in probes.items())
    records=[]
    for line in subprocess.check_output(cmd,input=data,text=True,stderr=subprocess.DEVNULL).splitlines():
        row=line.split('\t')
        if int(row[10])<500:continue
        records.append([*row[:12],next(v[5:] for v in row[12:] if v.startswith('cg:Z:'))])
    write(sink,FIELDS,records)
    print(t,len(records),flush=True)


def main(b,d):
    d.mkdir(exist_ok=True)
    rows=[]
    probes=probe(b,d)
    for t in TARGETS:
        ref=reference(b,t)
        h=hashlib.sha256()
        with ref.open('rb') as f:
            for x in iter(lambda:f.read(2**20),b''):h.update(x)
        rows.append([t,PRIMARY.get(t,t),ref.relative_to(b),h.hexdigest()])
        align(b,t,probes,d/(t+'.tsv.gz'))
    write(d/'references.tsv','assembly species path sha256'.split(),rows)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
