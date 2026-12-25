"""Test actual base identities and alternate-reference mappings of the re-extracted spots."""
from pathlib import Path
from collections import Counter,defaultdict
import gzip
import hashlib
import subprocess
import sys
from links import key,mx,tr
from host_score import project,read,write,WIDTH
from host_phase import contiguous

YAK='droYak2'
GCF='GCF_016746365.2'
FIELDS='id query evidence decision'.split()
COLS=FIELDS+'side position gca_agrees call'.split()


def panel(root,second=False):
    if second:
        return {r['query']:r for r in tr.table(root/'batch/observations.tsv',mx.OBS)
                if r['sample']=='SAMN20511701' and r['id'] in ['F0014','F0023','F0024']
                and r['decision']=='KEEP'}
    return {r['query']:r for r in tr.table(root/'reads/main/observations.tsv',mx.OBS)
            if r['id'] in ['F0014','F0023','F0024'] and r['evidence'] in ('LONG','SHORT')
            and r['decision']!='ORIENTATION'}


def measure(root,base,d,second=False):
    src=root/'reads'
    dest=root/('repeat_bases' if second else 'bases')
    dest.mkdir()
    meta=panel(root,second)
    records={key(r):r for r in tr.table(src/'map.tsv.gz',tr.ALIGN) if r['primary']=='P'}
    hashes={r['id']:r['sha256'] for r in read(base/'a22/TEvoX-validation/reads/SRR12277927/spots.tsv.gz')}
    if second:
        records={}
        hashes={}
        for folder in sorted((root/'batch').glob('SRR*')):
            if not folder.is_dir():continue
            for r in tr.table(folder/'map.tsv.gz',tr.ALIGN):
                if r['primary']=='P':
                    r['query']=folder.name+'.'+r['query']
                    records[key(r)]=r
            for r in read(folder/'spots.tsv'):hashes[folder.name+'.'+r['id']]=r['sha256']
    seqs={}
    for q in sorted(meta):
        x=gzip.decompress((d/(q+'.gz')).read_bytes())
        if hashlib.sha256(x).hexdigest()!=hashes[q]:raise ValueError('wrong spot')
        seqs[q]=x
    write(dest/'spots.tsv',['query','sha256'],([q,hashes[q]] for q in seqs))
    paths={r['assembly']:base/r['path'] for r in read(root/'host/references.tsv')}
    sites=mx.intervals(src/'targets.tsv')
    def chromosome(tag,name):
        return next(s for c,s in mx.genome(paths[tag]) if c==name)
    modern=chromosome(GCF,'NC_052530.2')
    old=chromosome(YAK,'chr3R')
    maps={r['query'][:5]:project(r) for r in read(root/'host/maps.tsv.gz')
          if r['assembly']==YAK and r['query'].endswith('J') and r['contig']=='chr3R'
          and r['strand']=='+' and int(r['mapq'])>=30}
    markers=list(read(root/'host/markers.tsv'))
    calls=[]
    for q,m in meta.items():
        k=m['id']
        if k=='F0014':continue
        c,a,b=sites[k]
        r=records[key(m)]
        seq=seqs[q]
        if r['strand']=='-':
            seq=seq.translate(mx.REV)[::-1]
            off=len(seq)-int(r['qend'])
        else:off=int(r['qstart'])
        hits=tr.project(r,a-2000,b+2000)
        for mark in markers:
            if mark['id']!=k:continue
            side=mark['side']
            pos=int(mark['position'])
            j=pos-(a if side=='L' else b)+WIDTH
            alt=old[maps[k][j][0]]
            if alt==modern[pos] or alt not in b'ACGT':raise ValueError('bad substitution marker')
            call='.'
            if contiguous(hits,pos,1):
                basecall=seq[off+hits[pos][0]]
                if (basecall==modern[pos])!=hits[pos][1]:raise ValueError('read/CIGAR mismatch')
                call='GCF' if basecall==modern[pos] else 'droYak2' if basecall==alt else 'other'
            calls.append([*(m[f] for f in FIELDS),side,pos,mark['gca_matches_gcf'],call])
    write(dest/'markers.tsv',COLS,calls)
    buf=b''.join(b'>'+q.encode()+b'\n'+seq+b'\n' for q,seq in seqs.items())
    for tag in (YAK,'GCA_047112585.1'):
        cmd=['minimap2','-t','2','-x','map-pb','-c','--eqx','-N','10','-p','0.5',paths[tag],'-']
        data=subprocess.check_output(cmd,input=buf)
        write(dest/(tag+'.tsv.gz'),tr.ALIGN,([r[k] for k in tr.ALIGN] for r in tr.paf(data.decode().splitlines())))


if __name__=='__main__' and sys.argv[1]=='live':
    measure(*map(Path,sys.argv[2:]))


def evaluate(root,dest,second=False):
    dest.mkdir(exist_ok=True)
    src=root/('repeat_bases' if second else 'bases')
    meta=panel(root,second)
    coords={(r['assembly'],r['id']):(r['contig'],int(r['start']),int(r['end']))
            for r in read(root/'host/audit.tsv') if r['id'] in ('F0023','F0024')
            and r['assembly'] in (YAK,'GCA_047112585.1')}
    for r in read(root/'pao/nested.tsv'):
        tag=r['target']
        if tag=='GCA_047112585':tag+='.1'
        coords[tag,'F0014']=(r['contig'],int(r['core_start'])-1,int(r['core_end'])+1)
    if set(meta)!={r['query'] for r in read(src/'spots.tsv')}:raise ValueError('spot set')
    bases=defaultdict(Counter)
    seen=set()
    tags={(r['id'],r['position']):r for r in read(root/'host/markers.tsv')}
    for r in read(src/'markers.tsv'):
        q,k,pos=r['query'],r['id'],r['position']
        if ((q,pos) in seen or tags[k,pos]['gca_matches_gcf']!=r['gca_agrees']
                or any(r[f]!=meta[q][f] for f in FIELDS)):
            raise ValueError('marker mismatch')
        seen.add((q,pos))
        if r['gca_agrees']=='1':bases[q][r['call']]+=1
    if len(seen)!=sum(sum(j==r['id'] for j,_ in tags) for r in meta.values()):
        raise ValueError('incomplete markers')
    summary=[]
    decisions=[]
    by_query=defaultdict(dict)
    for tag in (YAK,'GCA_047112585.1'):
        paths=defaultdict(list)
        for r in tr.table(src/(tag+'.tsv.gz'),tr.ALIGN):
            q=r['query']
            c,a,b=coords[tag,meta[q]['id']]
            if (r['contig']==c and r['primary']=='P' and int(r['tstart'])<=a and int(r['tend'])>=b
                    and 30<=int(r['mapq'])<255):
                paths[q].append(r)
        for q,m in sorted(meta.items()):
            k=m['id']
            c,a,b=coords[tag,k]
            state='NO_UNIQUE_PATH'
            wide=mq='.'
            if len(paths[q])==1:
                r=paths[q][0]
                mq=r['mapq']
                stats=tr.score(r,a,b)
                wide=stats[7]
                state=stats[-1]
                if state=='OPPOSING_LENGTH':
                    n=coords['GCA_047112585.1',k][2]-coords['GCA_047112585.1',k][1]
                    if a==b and abs(wide-n)<=n*.20:state='LONG_SPAN'
                    elif a<b and abs(stats[6])<=25 and 10*stats[8]<=b-a:state='SHORT_SPAN'
            by_query[q][tag]=state
            decisions.append([*(m[f] for f in FIELDS),tag,c,a,b,mq,wide,state])
    for q,m in sorted(meta.items()):
        s=bases[q]
        calls=[by_query[q][tag] for tag in (YAK,'GCA_047112585.1')]
        ok=all(state in (m['evidence'],m['evidence']+'_SPAN') for state in calls)
        summary.append([*(m[f] for f in FIELDS),s['GCF'],s[YAK],s['other'],s['.'],*calls,int(ok)])
    write(dest/'reciprocal.tsv',FIELDS+'reference contig first second mapq wide state'.split(),decisions)
    write(dest/'confirmation.tsv',FIELDS+'gcf_marker old_marker other missing old_state gca_state both'.split(),summary)


if __name__=='__main__' and sys.argv[1]=='replay':
    evaluate(*map(Path,sys.argv[2:]))
if __name__=='__main__' and sys.argv[1]=='replicate':
    measure(*map(Path,sys.argv[2:]),second=True)
if __name__=='__main__' and sys.argv[1]=='repeat_score':
    evaluate(*map(Path,sys.argv[2:]),second=True)
