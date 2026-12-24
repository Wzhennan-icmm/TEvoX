"""Check the return of nonadjacent downstream hits, local repeats and TE context."""
from collections import defaultdict
import csv
import sys
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from bridge_measure import fetch, path, fasta
from bridge_inner import FMT, OTHER

TARGETS = ['biarmipes','suzukii','takahashii'] + OTHER


def tables(src):
    with (src/'outer.tsv').open() as f:
        win = {r['target']:r for r in csv.DictReader(f,delimiter='\t')}
    hits = defaultdict(list)
    with (src/'global.tsv').open() as f:
        for line in f:
            t,q,n,qs,qe,st,c,size,a,b,m,span,mq = line.split()
            if q=='dm6_6550' and 40<=int(mq)<255 and int(span)>=500:
                hits[t,'out'].append((int(m),c,int(a),int(b),st))
    done = set()
    with (src/'locations.tsv').open() as f:
        for line in f:
            if line.strip().endswith('DONE'):
                done.add(line.split()[0])
                continue
            t,q,c,qs,qe,a,b,bits,pct,span,e = line.split()
            if q=='dm6' and int(span)>=180:
                x,y = int(a),int(b)
                hits[t,'in'].append((float(bits),c,min(x,y)-1,max(x,y),'+' if x<y else '-'))
    if not set(TARGETS)<=done:
        raise ValueError('incomplete genome scan')
    records = []
    for t in TARGETS:
        r = win[t]
        left,right = int(r['a']),int(r['b'])
        pos = (left+1450,left+2600) if r['strand']=='+' else (right-2600,right-1450)
        records.append((t,'left',r['contig'],*pos,r['strand']))
        for k in ['in','out']:
            if hits[t,k]:
                _,c,x,y,z = max(hits[t,k])
                records.append((t,k,c,x,y,z))
    return win,records


def prep(base,root,out):
    win,records = tables(out)
    seq = dict(fasta(root/'ext.fa'))
    with (root/'returns.fa').open('w') as dest:
        for t,k,c,a,b,z in records:
            r = win[t]
            start = int(r['a'])-(9000 if r['strand']=='+' else 30000)
            if r['contig']==c and start<=a<b<=start+45000 and r['strand']==z:
                s = seq[t]
                body = s[a-start:b-start] if z=='+' else s[45000-b+start:45000-a+start]
            else:
                body = fetch(path(base,t),c,a,b)
                if z=='-':
                    body = body.translate(str.maketrans('ACGT','TGCA'))[::-1]
            if len(body)!=b-a:
                raise ValueError('wrong fragment')
            print('>'+t+'_'+k,body,sep='\n',file=dest)
    blast = ['blastn','-task','blastn','-dust','yes','-reward','1','-penalty','-1','-gapopen','3',
             '-gapextend','2','-max_hsps','16','-max_target_seqs','30','-outfmt',FMT]
    with (out/'return.tsv').open('w') as dest:
        subprocess.run(blast+['-subject',path(base,'dm6'),'-word_size','11','-evalue','1e-8',
                              '-query',root/'returns.fa'],check=True,stdout=dest)
    src = base/'a17/split'
    with (out/'tandem.tsv').open('w') as dest:
        for row in subprocess.check_output(blast+['-subject',src/'outer.fa','-query',src/'outer.fa',
                                                '-word_size','7','-evalue','1e-5'],text=True).splitlines():
            q,t,l,r,x,y,*_ = row.split()
            if q=='biarmipes' and t in ['biarmipes','suzukii'] and int(l)<3906 and int(r)>2825 and (q!=t or int(l)<int(x)):
                print(row,file=dest)
    with (root/'unresolved.fa').open('w') as dest:
        with (out/'brackets.tsv').open() as f:
            for r in csv.DictReader(f,delimiter='\t'):
                if r['route']=='combined' and r['min_hsp']=='400' and r['target'] in TARGETS:
                    t = r['target']
                    a,b = int(r['target_left']),int(r['target_right'])
                    print('>'+t,seq[t][a+9000:b+9000],sep='\n',file=dest)
    with (out/'bodies.tsv').open('w') as dest:
        for key,lib in [('raw','a15/mosaic/raw3/library.fa'),('veto','a13/renew/excluded.fa'),
                        ('copies','a17/split/marina_copies.fa'),('body','a17/split/marina_body.fa')]:
            for dust in ('yes','no'):
                cmd = blast.copy()
                cmd[cmd.index('yes')] = dust
                rows = subprocess.check_output(cmd+['-subject',base/lib,'-query',root/'unresolved.fa',
                                            '-word_size','7','-evalue','1e-5'],text=True)
                for line in rows.splitlines():
                    print(key,dust,line,sep='\t',file=dest)
                print(key,dust,'DONE',sep='\t',file=dest,flush=True)


if __name__=='__main__':
    prep(*map(Path,sys.argv[1:]))
