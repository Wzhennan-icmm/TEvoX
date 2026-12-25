"""Condition on observed bodies and keep both termini intact under a shuffled interior."""
from collections import Counter,defaultdict
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
from family_context import contexts
from family_profile import alignment,mode,panel
from family_scan import FIELDS,geometry,write,sha,read


def shuffle(rng,seq):
    graph=defaultdict(list)
    for a,b in zip(seq,seq[1:]):graph[a].append(b)
    for edges in graph.values():rng.shuffle(edges)
    stack,out=[seq[0]],[]
    while stack:
        if graph[stack[-1]]:stack.append(graph[stack[-1]].pop())
        else:out.append(stack.pop())
    result=''.join(reversed(out))
    if (Counter(zip(seq,seq[1:]))!=Counter(zip(result,result[1:])) or
        seq[0]!=result[0] or seq[-1]!=result[-1]):raise ValueError('bad shuffle')
    return result


def run(b,d):
    rng=random.Random(229017)
    rows=alignment(b,d)
    probes=[]
    with TemporaryDirectory(dir=d.parent) as temp:
        q,targets=Path(temp)/'queries.fa',Path(temp)/'targets.fa'
        with targets.open('w') as f:
            for r,l,s,h in contexts(b,d):
                print('>'+r['id'],l[-40:]+s+h[:40],sep='\n',file=f)
        with q.open('w') as f:
            for species in ('yakuba','santomea'):
                seq=mode([rows[r['id']] for r in panel(d) if r['species']==species]).replace('-','').replace('?','N')
                for i in range(51):
                    key=f'{species}{i:02d}'
                    probe=seq if not i else seq[:30]+shuffle(rng,seq[30:-30])+seq[-30:]
                    print('>'+key,probe,sep='\n',file=f)
                    probes.append([key,species,int(i>0),len(probe),sha(probe)])
        cmd=['blastn','-query',q,'-subject',targets,'-task','blastn','-dust','no','-word_size','7',
             '-evalue','0.01','-max_target_seqs','1000','-outfmt',
             '6 qseqid sseqid qstart qend sstart send nident length evalue bitscore btop']
        hits=[]
        for line in subprocess.check_output(cmd,text=True).splitlines():
            k,c,a,z,x,y,m,n,e,v,t=line.split()
            x,y=int(x),int(y)
            # No discarded HSP can supply the required 40 paired bases.
            if int(z)-int(a)+1>=40:
                hits.append([k,c,int(a)-1,int(z),min(x,y)-1,max(x,y),'+' if x<y else '-',m,n,e,v,geometry(t)])
        write(d/'shuffled.tsv.gz',FIELDS,hits)
        write(d/'queries.tsv','id species shuffled length sha256'.split(),probes)
        print('Negative control hits',len(hits))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
