"""Test transfer on continuous flanks and compare putative cross-outgroup cuts."""
from collections import defaultdict
import csv
import sys
import subprocess
from pathlib import Path
from distal_live import NEAR, FAR, fasta, run, write


def hits(path):
    cmd = ['blastn','-task','blastn','-query',str(path),'-subject',str(path),
           '-word_size','7','-dust','yes','-reward','1','-penalty','-1','-gapopen','3',
           '-gapextend','2','-evalue','1e-5','-max_hsps','12','-max_target_seqs','30',
           '-outfmt','6 qseqid sseqid qstart sstart qend send length qseq sseq']
    maps = defaultdict(list)
    for line in subprocess.check_output(cmd,text=True).splitlines():
        q,s,a,b,x,y,n,u,v = line.split()
        if q==s or int(y)<=int(b) or int(n)<400:
            continue
        i,j = int(a)-1,int(b)-1
        offsets = []
        for p,t in zip(u,v):
            if p!='-' and t!='-':
                offsets.append((i,j))
            i+=p!='-'
            j+=t!='-'
        maps[q,s].append(dict(offsets))
    return maps


def transfer(maps,q,t,i):
    if q==t:
        return i
    choices = []
    for m in maps[q,t]:
        if i in m and all(m.get(i+h)==m[i]+h for h in range(-4,4)):
            choices.append(m[i])
    if len(set(choices))!=1:
        return None
    return choices[0]


def locate(maps,q,t,i):
    pos = transfer(maps,q,t,i)
    if pos is None or transfer(maps,t,q,pos)!=i:
        return None
    return pos


def live(src,dest):
    maps = hits(src/'outer.fa')
    seq = dict(fasta(src/'outer.fa'))
    with (src/'outer.tsv').open() as f:
        meta = {r['target']:r for r in csv.DictReader(f,delimiter='\t')}
    # Two upstream and one downstream landmarks, selected without host scores.
    # A missing long outer alignment is not a negative control.
    donors,windows,truth,broken = [],[],[],[]
    for t in FAR:
        for site in (1950,2460,3750):
            mapped = {g:locate(maps,'dm6',g,site) for g in [*NEAR,t]}
            if None in mapped.values():
                continue
            k = t+'_'+str(site)
            for g in NEAR:
                i = mapped[g]
                donors.append((k,g,seq[g][i-48:i],seq[g][i:i+48]))
            j = mapped[t]
            cut = 360+site%113
            x = seq[t][j-cut:j-cut+840]
            if len(x)!=840:
                raise ValueError('window too short')
            windows.append((k,t,'window',0,'+',x))
            # An actual 96-bp fragment from the other end of the same assembly window.
            broken.append((k,t,'window',0,'+',x[:cut]+seq[t][100:196]+x[cut:]))
            truth.append((k,t,site,j,cut))
    write(dest/'markers.tsv','locus_id target dm6_offset target_offset test_cut'.split(),truth)
    run('markers',dest,donors,windows,999)
    run('interrupted',dest,donors,broken,999)
    with (dest/'far/summary.tsv').open() as f:
        cuts = {r['target']:int(r['candidate']) for r in csv.DictReader(f,delimiter='\t')}
    pos = {k:(x-int(meta[k]['a']) if meta[k]['strand']=='+' else int(meta[k]['b'])-x)
           for k,x in cuts.items()}
    rows = []
    for i,q in enumerate(FAR):
        for s in FAR[i+1:]:
            a = locate(maps,q,s,pos[q])
            b = locate(maps,s,q,pos[s])
            rows.append([q,s,pos[q],pos[s],a if a is not None else '.',b if b is not None else '.'])
    write(dest/'cross.tsv','query target q_cut t_cut from_q from_t'.split(),rows)


if __name__=='__main__':
    live(*map(Path,sys.argv[1:]))
