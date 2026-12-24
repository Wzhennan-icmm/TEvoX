"""Explore library-independent matches to previously annotated copies."""
from collections import defaultdict,Counter
import csv
import hashlib
from pathlib import Path
import random
import re
import subprocess
import tempfile
import sys
from mosaic_report import read
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_relic import VETO, write
from tevox_denovo import fasta


def scan(alleles,consensus,old,scanner,archive):
    for ext,expected in [('fa','5537bc99a9552c225d59135faafce58e4ccd4e937a38352db7e3a3b66214b80b'),
                         ('tsv','eb3e84f1a56457f8e96de78182480d78ed1c1c9160669d02d52181b99db2354d')]:
        if hashlib.sha256((old/('bodies.'+ext)).read_bytes()).hexdigest()!=expected:
            raise ValueError('wrong historical bodies')
    rng = random.Random(809)
    def shuffled(match):
        a = list(match[0])
        rng.shuffle(a)
        return ''.join(a)
    names,seqs = [],[]
    for k,b in sorted(fasta(consensus).items()):
        if k.startswith(('U','S')):
            for j in range(5):
                seqs.append(re.sub('[ACGT]+',shuffled,b.decode()) if j else b.decode())
                names.append((k,'shuffle'+str(j) if j else 'joint'))
    for r in read(alleles):
        if r['locus_id'].startswith(('U','S')):
            names.append((r['locus_id'],r['sample']))
            seqs.append(r['body'])
    with tempfile.TemporaryFile() as tmp, subprocess.Popen(
            [str(scanner)],stdin=subprocess.PIPE,stdout=tmp) as proc:
        proc.stdin.write((''.join(line+'\n' for line in [str(len(seqs))]+seqs)).encode())
        with (old/'bodies.fa').open('rb') as f:
            # Stream in constant memory. Avoid simultaneous input and output
            # pipe backpressure by redirecting hits to a temporary file.
            for line in f:
                proc.stdin.write(line)
        proc.stdin.close()
        if proc.wait()!=0:
            raise ValueError('word scan failed')
        tmp.seek(0)
        hits = [line.decode().split() for line in tmp]
    with (old/'bodies.tsv').open() as f:
        hosts = {r[0]:r[1:6] for r in csv.reader(f,delimiter='\t')}
    result = [(*names[int(i)],h,*hosts[h],n) for i,h,n in hits]
    write(archive/'short-hits.tsv','locus_id sample copy genome contig start end label bp'.split(),sorted(result))


def score(archive,out):
    positions = {(r['locus_id'],r['sample']):r for r in read(archive/'positions.tsv')}
    locus = {k:r['panel'] for (k,s),r in positions.items() if k.startswith(('U','S'))}
    valid = defaultdict(list)
    for r in read(archive/'short-hits.tsv'):
        k = r['locus_id']
        host = positions.get((k,r['genome']))
        if (host and host['contig']==r['contig'] and int(host['start'])-50000<=int(r['end'])
                and int(host['end'])+50000>=int(r['start'])):
            continue
        if not VETO.search(r['label']):
            valid[k].append(r)
    metrics = defaultdict(Counter)
    lines=[]
    for k,panel in sorted(locus.items()):
        for n in (14,16,18,20):
            labels = defaultdict(lambda:defaultdict(list))
            for r in valid[k]:
                if int(r['bp'])>=n:
                    labels[r['label']][r['sample']].append(r)
            stat = metrics[panel,n]
            stat['total']+=1
            names = set()
            native = set()
            leads = set()
            for label,by_sample in labels.items():
                distant = set()
                for sample,hits in by_sample.items():
                    names.add(sample)
                    one = hits[0]
                    if any(r['genome']!=one['genome'] or r['contig']!=one['contig'] for r in hits) or (
                            max(int(r['start']) for r in hits)-min(int(r['end']) for r in hits)>50000):
                        distant.add(sample)
                groups = {positions[k,s]['group'] for s in distant if (k,s) in positions}
                if len(groups)>=2:
                    native.add(label)
                    if 'joint' in distant:
                        leads.add(label)
            for tag,val in [('joint','joint' in names),('shuffled',sum(s.startswith('shuffle') for s in names)),
                            ('native',bool(native)),('lead',bool(leads))]:
                stat[tag]+=int(val)
            lines.append((k,n,int('joint' in names),','.join(sorted(native)) or '.',','.join(sorted(leads)) or '.'))
    write(out/'short-loci.tsv','locus_id bp joint native_labels joint_labels'.split(),lines)
    fields = ['total','joint','shuffled','native','lead']
    write(out/'short.tsv',['panel','bp']+fields,([p,n]+[c[k] for k in fields] for (p,n),c in sorted(metrics.items())))


if __name__=='__main__':
    {'scan':scan,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))
