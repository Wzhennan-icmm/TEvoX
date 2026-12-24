"""Assess physical contiguity and exact anchor recurrence in the source assemblies."""
from pathlib import Path
from hashlib import sha256
import sys
from marina_live import rows,orient,LONG,NEAR,write,fasta_records

LOCUS = ('target group assembly contig strand start end lo hi left_hits right_hits '
         'window_hits span_ns window_ns window_sha256 span_sha256').split()
COPY = 'target segment contig start end strand'.split()
SCORE = 'target group span physical_window left_hits right_hits window_hits status'.split()


def occurrences(assembly,probes):
    for contig,raw in fasta_records(assembly):
        for k,dna in probes.items():
            for z in '+-':
                query = orient(dna,z).encode()
                j = raw.find(query)
                while j>=0:
                    yield k,contig,j,j+len(query),z
                    j = raw.find(query,j+1)


def measure(root,out):
    old = root/'a19/TEvoX-validation/bridge/brackets.tsv'
    spans = {r['target']:r for r in rows(old)
             if r['min_hsp']=='400' and r['route']=='combined' and r['target'] not in LONG|set(NEAR)}
    original = root/'a17/split'
    panels = {k:v.decode() for k,v in fasta_records(original/'outer.fa')}
    layout = {r['target']:r for r in rows(original/'outer.tsv')}
    meta,copies = [],[]
    for name in (*sorted(spans),'elegansHK'):
        k = name if name!='elegansHK' else 'elegans2'
        grp = 'suzukii_group' if k in ('biarmipes','suzukii') else k
        if name=='droAna2':
            assembly = root/'fly/droAna2.fa'
        elif name in ('elegans2','rhopaloa','kikkawai'):
            assembly = root/'a15/genomes'/(name+'.fa.gz')
        else:
            remote = 'elegans' if name=='elegansHK' else name
            assembly = root/'a9/polarity'/(remote+'.fa.gz')
        s = panels[k]
        c = layout[k]
        x,y = (int(spans[k][i]) for i in ('target_left','target_right'))
        if not (0<x-51<x<y<y+51<len(s)):
            raise ValueError(k)
        probes = {'left':s[x-51:x],'right':s[y:y+51],'window':s}
        matches = list(occurrences(assembly,probes))
        if name==k and ('window',c['contig'],int(c['a']),int(c['b']),c['strand']) not in matches:
            raise ValueError('source assembly does not contain reported segment at '+k)
        copies.extend([[name,*hit] for hit in matches])
        hits = [sum(r[0]==label for r in matches) for label in probes]
        meta.append([name,grp,assembly.relative_to(root),c['contig'],c['strand'],c['a'],c['b'],x,y,
                     *hits,s[x:y].count('N'),s.count('N'),sha256(s.encode()).hexdigest(),
                     sha256(s[x:y].encode()).hexdigest()])
        print(name,hits,flush=True)
    write(out/'source.tsv',LOCUS,meta)
    write(out/'copies.tsv',COPY,copies)
    verify(out,out)


def verify(src,out):
    records = list(rows(src/'source.tsv'))
    if len(records)!=10 or len(set(r['target'] for r in records))!=10:
        raise ValueError('incomplete sample inventory')
    hits = list(rows(src/'copies.tsv'))
    if len(set(tuple(h.values()) for h in hits))!=len(hits):
        raise ValueError('repeated segment')
    result = []
    for r in records:
        t = r['target']
        subset = [h for h in hits if h['target']==t]
        points = [(h['segment'],h['contig'],int(h['start']),int(h['end']),h['strand']) for h in subset]
        n = [sum(h[0]==kind for h in points) for kind in ('left','right','window')]
        if n!=[int(r[x+'_hits']) for x in ('left','right','window')]:
            raise ValueError('counts inconsistent at '+t)
        if t!='elegansHK' and ('window',r['contig'],int(r['start']),int(r['end']),r['strand']) not in points:
            raise ValueError('missing source window')
        x,y = int(r['lo']),int(r['hi'])
        for kind,c,a,b,z in points:
            if kind!='window':
                continue
            if z not in ('+','-') or b-a!=6000 or a<0:
                raise ValueError('unexpected window geometry')
            for tag,l,h in [('left',x-51,x),('right',y,y+51)]:
                lo,hi = (a+l,a+h) if z=='+' else (b-h,b-l)
                if (tag,c,lo,hi,z) not in points:
                    raise ValueError('window and flank disagreement at '+t)
        physical = int(n[2]>0 and int(r['window_ns'])==0)
        if not physical:
            status = 'UNRESOLVED'
        elif n!=[1,1,1]:
            status = 'REPEATED'
        else:
            status = 'EXACT_WINDOW'
        result.append([t,r['group'],y-x,physical,*n,status])
    write(out/'assembly.tsv',SCORE,result)


if __name__=='__main__':
    {'measure':measure,'replay':verify}[sys.argv[1]](*map(Path,sys.argv[2:]))
