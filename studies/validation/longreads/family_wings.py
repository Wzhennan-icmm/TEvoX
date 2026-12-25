"""Search both wings against the full clean library, including excluded entries."""
from family_context import contexts,hsp,ALIGN,TemporaryDirectory,Path,sys,read,write
from collections import defaultdict


def measure(b,d):
    lib=b/'a20/clean'
    families={r['reference']:r['family'] for r in read(lib/'references.tsv')}
    deny=set((lib/'exclude.txt').read_text().splitlines())
    with TemporaryDirectory(dir=d.parent) as tmp:
        q=Path(tmp)/'wings.fa'
        with q.open('w') as f:
            for r,l,s,h in contexts(b,d):
                print('>'+r['id']+'L',l,'>'+r['id']+'R',h,sep='\n',file=f)
        # Reduce by merged family, wing, orientation and thresholded adjacency.
        groups=defaultdict(list)
        for r in hsp(q,lib/'library.fa','1e-10','11'):
            key,ref=r[:2]
            if int(r[7])<75 or int(r[6])*4<3*int(r[7]):continue
            gap=(1000-int(r[3])) if key.endswith('L') else (int(r[2])-1)
            groups[key,families[ref],int(r[4])<int(r[5]),gap<=20,ref in deny].append(r)
        rows=[]
        for k,rows_k in sorted(groups.items()):
            best=max(rows_k,key=lambda r:(float(r[9]),r[1]))
            rows.append([*best,k[1],int(k[-1])])
        write(d/'wings.tsv.gz',ALIGN+['family','veto'],rows)


if __name__=='__main__':
    measure(*map(Path,sys.argv[1:]))
