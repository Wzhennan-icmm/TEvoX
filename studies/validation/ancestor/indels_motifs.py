"""Diagnostic terminal structure and gene context in annotation-free long alleles."""
from collections import defaultdict,Counter
from pathlib import Path
import sys
from indels_qc import RC,entropy,sequences
from indels_pairs import read,table
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"references"))
from polarity_genes import score,TRACKS,SOURCE


def motifs(dna,a,b):
    rows=[]
    for n in range(5,13):
        for cut in range(a-n,a+1):
            shift=cut-a
            target=dna[cut:cut+n]
            if len(set(target))<3 or target!=dna[b+shift:b+shift+n]:
                continue
            body=dna[cut+n:b+shift]
            tir=body[:10]==body[-10:].translate(RC)[::-1]
            ltr=len(body)>=60 and body[:20]==body[-20:]
            mode='TIR' if tir and len(body)>=30 else 'DIRECT' if ltr else 'NONE'
            if mode!='NONE':
                end=body[:10 if mode=='TIR' else 20]
                if len(set(end))<3 or entropy(end)<2.0:
                    mode='NONE'
            rows.append((target.decode(),mode,shift))
    return rows


def run(folder,fly,outer):
    info=defaultdict(dict)
    probes=list(read(folder/'all'/'positions.tsv'))
    all_hits=[]
    for g,prefix in [('droYak2','yak'),('droEre1','ere')]:
        db=sequences(fly/(g+'.fa'))
        for r in probes:
            if r['genome_id']!=g: continue
            k=r['locus_id']
            info[k].update({prefix+'_'+col:r[col] for col in ('contig','start','end')})
            a,b=int(r['start']),int(r['end'])
            dna=bytes(db[r['contig']][a-20:b+20])
            if r['strand']=='-':
                dna=dna.translate(RC)[::-1]
            for hit in motifs(dna,20,b-a+20):
                all_hits.append((k,g,*hit))
        del db
    table(folder/'motifs.tsv','locus_id genome_id direct_repeat mode shift',all_hits)
    genes=[]
    for source,track in TRACKS:
        path=outer/(SOURCE[source]+'.'+track+'.txt.gz')
        for row in score(list(info.items()),source,path):
            if row[-2]:
                genes.append((track,*row))
    table(folder/'genes.tsv','track locus_id source transcript gene length exon_overlap cds_overlap',genes)
    print('exon overlap',len({r[1] for r in genes}),'coding',len({r[1] for r in genes if r[-1]}))


def summarize(d,w):
    genes=defaultdict(list)
    repeats=defaultdict(lambda:defaultdict(list))
    for r in read(d/'genes.tsv'):
        genes[r['locus_id']].append((int(r['exon_overlap']),int(r['cds_overlap'])))
    for r in read(d/'motifs.tsv'):
        repeats[r['locus_id']][r['genome_id']].append((r['direct_repeat'],r['mode']))
    rows=[]
    for r in read(d/'screen.tsv'):
        if r['status'] not in ('SINGLE','MULTIPLE'): continue
        k=r['locus_id']
        a,b=(set(repeats[k][g]) for g in ('droYak2','droEre1'))
        shared={x for x,m in a} & {x for x,m in b}
        both=sorted({m for x,m in a & b if m!='NONE'})
        ex,coding=[max((z[i] for z in genes[k]),default=0) for i in (0,1)]
        rows.append((k,r['status'],r['prior'],max(map(len,shared),default=0),','.join(both) or '.',ex,coding))
    table(w/'context.tsv','locus_id panel prior duplicate_length architecture exon_bp cds_bp',rows)
    print('terminal',Counter((r[1],r[3]>0,r[4]) for r in rows))


if __name__=='__main__':
    if len(sys.argv)==4:
        run(*map(Path,sys.argv[1:]))
    else:
        summarize(*map(Path,sys.argv[1:]))
