"""Classify Pao-centered homologs, then independently test both flanks outside Pao."""
from nest_measure import SAMPLES,Path,sys,read,write,defaultdict,classify,project,GCF,L
from outer_score import LONG
from testsites_score import count,near

HEAD='target source left_hits right_hits contig strand first last span homolog verdict'.split()


def score(src,out):
    reference={r['query']:r for r in read(src/'sources.tsv')}
    names=sorted({name[:-1] for name in reference})
    rows=defaultdict(list)
    for r in read(src/'maps.tsv.gz'):
        rows[r['target']].append(r)
    if set(rows)!=set(SAMPLES):raise ValueError('incorrect assembly set')
    profiles,arms,summary=[],[],[]
    for target in SAMPLES:
        good=[]
        hits=defaultdict(list)
        for r in rows[target]:
            name=r['query']
            d=project(r)
            n=int(r['matches'])
            if name not in ('full','short'):
                if int(r['mapq'])>=30 and n*4>=3*int(r['span']) and len(d)>=1000:
                    hits[name].append((r,d))
                continue
            verdict=classify(r)
            if verdict[-1]=='UNRESOLVED':continue
            if r['missing']!='0':raise ValueError('missing central support')
            left=count(d,0,674)
            b=890 if name=='full' else 676
            right=count(d,b,b+1000)
            profiles.append([target,*verdict,left,right,r['center_sha']])
            good.append((r,verdict[-1],verdict[-3]))
        checks=[]
        for tag in names:
            l,r=hits[tag+'L'],hits[tag+'R']
            row=[target,tag,len(l),len(r),'.','.','.','.','.','.','NO_UNIQUE_ARMS']
            if len(l)==len(r)==1:
                (a,x),(b,y)=l[0],r[0]
                row[-1]='DISCORDANT'
                if (a['contig'],a['strand'])==(b['contig'],b['strand']):
                    z=a['strand']
                    p=near(x,L,True)
                    q=near(y,0,False)
                    u,v=x[max(x)][0]+1,y[min(y)][0]
                    first,last=(u,v) if z=='+' else (-v,-u)
                    if last>first:
                        row[4:9]=[a['contig'],z,first,last,last-first]
                        row[-1]='DISTAL_ONLY'
                        found=[(h,s) for h,s,cut in good if h['contig']==a['contig'] and first<cut<last]
                        if len(found)==1:
                            h,s=found[0]
                            row[-2]=s
                            same=reference[tag+'L']['orientation']==h['strand']
                            if (p is not None and q is not None and same==(z=='+') and
                                abs(first-int(h['tstart']))<=20 and abs(last-int(h['tend']))<=20):
                                row[-1]='BOTH_EDGES'
            checks.append(row)
        arms.extend(checks)
        summary.append([target,len({(h['contig'],p) for h,s,p in good if s=='LONG_LIKE'}),
                        len({(h['contig'],p) for h,s,p in good if s=='SHORT_LIKE'}),
                        sum(s=='SHORT_LIKE' and int(h['mapq'])>=30 for h,s,p in good),
                        next(r[-1] for r in checks if r[1]=='F0014'),
                        sum(r[-1]=='BOTH_EDGES' and r[-2]=='SHORT_LIKE' for r in checks)])
    write(out/'copies.tsv',['target',*LONG,'left674','right1000','center_sha'],profiles)
    write(out/'flanks.tsv',HEAD,arms)
    write(out/'summary.tsv','target with_core short short_mapq30 F0014_edges matched_short_edges'.split(),summary)
    print((out/'summary.tsv').read_text())


if __name__=='__main__':
    score(*map(Path,sys.argv[1:]))
