"""Project observed short paths independently, keeping changed-word donors separate."""
from collections import defaultdict
from pathlib import Path
import sys
from orth_map import read,write,W,extract,reference,align,rc
from orth_project import qualified,check
from orth_audit import terminal
from testsites_score import count

ERE='GCF_003286155.1'
SOURCES=['santomea','teissieri',ERE]
DEST=['orena','dm6',ERE,'santomea','teissieri','droSim1','droSec1']


def panel(d):
    keep={r['id'] for r in read(d/'audit.tsv') if r['two_short_review']=='1'}
    selected={(r['id'],r['target']) for r in read(d/'four_arms.tsv') if r['id'] in keep and
              ((r['baseline']=='SHORT' and r['exact']=='1') or
               (r['baseline']=='WORD_CHANGED' and r['target']==ERE))}
    return {(r['locus_id'],r['assembly']):r for r in read(d/'extra.tsv')
            if (r['locus_id'],r['assembly']) in selected}


def query(samples,keys):
    q={}
    for name,seq in samples.items():
        seqs=dict(L=seq[:W],R=seq[W:],J=seq)
        q.update({name+z:seqs[z] for z in keys})
    return q


def windows(b,t,entries):
    jobs=defaultdict(list)
    for k,r in entries.items():jobs[r['contig']].append((k,r))
    for c,s,(k,r) in extract(reference(b,t),jobs):
        p=int(r['start'])
        if p<W or p+W>len(s):continue
        text=s[p-W:p+W].decode()
        if r['strand']=='-':text=rc(text)
        yield k,text


def forward(b,d):
    src=panel(d)
    samples={}
    for t in SOURCES:
        group={k+'_'+t:r for (k,a),r in src.items() if a==t}
        samples.update(windows(b,t,group))
    if len(samples)!=len(src):raise ValueError('missing source windows')
    for t in DEST:
        q={k:x for k,x in samples.items() if k.split('_')[1]!=t}
        align(b,t,query(q,'LRJ'),d/('bridge_'+t+'.tsv.gz'))


def transfers(d,out):
    rows=[]
    for t in DEST:
        hits=qualified(d/('bridge_'+t+'.tsv.gz'))
        for k,a in sorted(panel(out)):
            if a==t:continue
            name=k+'_'+a
            _,_,c,z,x,y,state,p,l,r,_,arms,n=check(name,t,hits,0)
            arm=[0,0]
            if state=='SHORT':
                cut=x if z=='+' else -x
                arm=[terminal(hits,name,j,cut) if hits.get(name+j,())[:2]==(c,z) else 0 for j in 'LR']
            rows.append([k,a,t,c,z,x,state,p,l,r,arms,n,*arm])
    write(out/'transfers.tsv',('id source target contig strand start span same_pair left48 right48 '
                               'arms proximal left_tip right_tip').split(),rows)


def backward(b,d):
    transfers(d,d)
    targets=list(read(d/'transfers.tsv'))
    obs=defaultdict(dict)
    quality=[]
    for t in DEST:
        entries={r['id']+'_'+r['source']+'_'+t:r for r in targets if r['target']==t and r['span']=='SHORT'}
        if not entries:continue
        for name,q in windows(b,t,entries):
            source=entries[name]['source']
            quality.append([name,int(not set(q[W-12:W+12])-set('ACGT'))])
            obs[source][name]=q
    write(d/'bridge_quality.tsv',['name','valid'],quality)
    for t,data in obs.items():
        align(b,t,query(data,'LR'),d/('return_'+t+'.tsv.gz'))


def assess(d,out):
    info=panel(out)
    reverse={t:qualified(d/('return_'+t+'.tsv.gz')) for t in SOURCES if (d/('return_'+t+'.tsv.gz')).exists()}
    quality={r['name']:int(r['valid']) for r in read(d/'bridge_quality.tsv')}
    rows=[]
    for r in read(out/'transfers.tsv'):
        if r['span']!='SHORT':continue
        k,a,t=r['id'],r['source'],r['target']
        name=k+'_'+a+'_'+t
        prev=info[k,a]
        sign=1 if prev['strand']=='+' else -1
        cut=sign*int(prev['start'])
        hits=reverse.get(a,{})
        left,right=[terminal(hits,name,j,cut) if hits.get(name+j,())[:2]==(prev['contig'],prev['strand'])
                    else 0 for j in 'LR']
        proximal=all(name+j in hits and count(hits[name+j][2],start,start+48)>=30
                     for j,start in [('L',W-48),('R',0)])
        complete=(quality.pop(name,0)==1 and proximal and min(left,right,int(r['left_tip']),int(r['right_tip']))==12
                  and r['proximal']=='2')
        rows.append([k,a,t,r['contig'],r['start'],r['same_pair'],left,right,int(complete)])
    if quality:raise ValueError('unknown target records')
    write(out/'bridge.tsv','id source target contig cut same_pair back_L back_R exact'.split(),rows)


if __name__=='__main__':
    {'forward':forward,'backward':backward,'score':assess,'transfer':transfers}[sys.argv[1]](*map(Path,sys.argv[2:]))
