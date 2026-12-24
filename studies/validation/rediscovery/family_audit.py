"""Audit direct, blocked and contained links without promoting them to tree states."""
from collections import Counter,defaultdict
import csv
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_families as tf


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def fragment_contacts(refs,pairs,clusters,flagged):
    # Consider every plausible shorter-to-longer assignment; a single link
    # cannot collapse clusters. Keep all losing alternatives as vetoes.
    members=defaultdict(set)
    for k,(family,strand,n) in clusters.items():
        members[family].add(k)
    candidates=defaultdict(set)
    edges=defaultdict(set)
    for (a,b),hits in pairs.items():
        if refs[a].length>refs[b].length:
            a,b=b,a
        x,y=refs[a],refs[b]
        if x.length<160 or y.length*2<3*x.length:
            continue
        if not any(c>=9000 and 10*p>=9*x.length for p,c,_ in hits.values()):
            continue
        f,s,_=clusters[a]
        g,t,_=clusters[b]
        candidates[f].add(g)
        if (len(hits)!=2 or len({z for k,z in hits})!=1 or not tf.compatible(x.classification,y.classification)
                or not tf.high_complexity(x) or not tf.high_complexity(y)
                or not all(c>=9000 and 10*p>=9*x.length for p,c,_ in hits.values())):
            continue
        sign=next(iter(hits))[1]
        orientation='-' if (s,t,sign).count('-')%2 else '+'
        edges[f,g,orientation].add((a,b))

    def species(f):
        return {refs[k].species for k in members[f]}-{'.'}

    rows=[]
    for f,targets in sorted(candidates.items()):
        z='.'
        if len(targets)!=1:
            result='MULTIPLE'
        else:
            g=next(iter(targets))
            if f in flagged or g in flagged:
                result='VETO'
            else:
                valid=[s for s in ('+','-') if len(edges[f,g,s])==len(members[f])*len(members[g])]
                if len(valid)!=1:
                    result='PARTIAL'
                else:
                    z=valid[0]
                    result='UNIQUE_CONTACT'
        taxa=species(f)|set().union(*(species(g) for g in targets))
        rows.append((f,','.join(sorted(targets)),result,z,len(members[f]),','.join(sorted(taxa)) or '.'))
    return rows


def run(data,out):
    refs,pairs=tf.restore(data)
    links={(a,b):tf.classify(refs,a,b,h) for (a,b),h in pairs.items()}
    clusters=tf.cluster(refs,links)
    reasons=tf.quarantine(refs,links,clusters)
    families=defaultdict(set)
    for k,(f,z,n) in clusters.items():
        families[f].add(k)
    assignment=fragment_contacts(refs,pairs,clusters,reasons)
    tf.write(out/'fragment-contacts.tsv','fragment longer result strand size species'.split(),assignment)
    # Compare a connected-component collapse against direct support.
    adj=defaultdict(set)
    for (a,b),(status,*_) in links.items():
        if status=='DIRECT':
            adj[a].add(b)
            adj[b].add(a)
    seen=set()
    ncc=total=0
    for k in refs:
        if k in seen:
            continue
        ncc+=1
        frontier=[k]
        seen.add(k)
        n=0
        while frontier:
            u=frontier.pop()
            n+=1
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    frontier.append(v)
        total+=n*(n-1)//2
    stats={'references':len(refs),'families':len(families),'connected_components':ncc,
           'connected_pairs':total,'unsubstantiated_connected_pairs':total-sum(len(a) for a in adj.values())//2,
           'within_cluster_pairs':sum(len(v)*(len(v)-1)//2 for v in families.values()),
           'opposite':sum(z=='-' for f,z,n in clusters.values()),'quarantined':len(reasons)}
    for scope in ('all','clear','veto'):
        parts=[v for f,v in families.items() if scope=='all' or (scope=='veto')==(f in reasons)]
        taxa=[{refs[k].species for k in v}-{'.'} for v in parts]
        stats[scope+'_clusters']=len(parts)
        stats[scope+'_multiple']=sum(len(v)>1 for v in parts)
        stats[scope+'_multispecies']=sum(len(v)>1 for v in taxa)
        stats[scope+'_yakuba_erecta']=sum({'Dyak','Dere'}<=v for v in taxa)
    stats.update(Counter('pair_'+r[0] for r in links.values()))
    stats.update(Counter('reason_'+x for x in reasons.values()))
    stats.update(Counter('fragment_'+x[2] for x in assignment))
    stats['fragment_cross']=sum(r=='UNIQUE_CONTACT' and ',' in sp for f,g,r,z,n,sp in assignment)
    stats['fragment_yakuba_erecta']=sum(r=='UNIQUE_CONTACT' and 'Dyak' in sp and 'Dere' in sp for f,g,r,z,n,sp in assignment)
    tf.write(out/'family-metrics.tsv',['metric','value'],sorted(stats.items()))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
