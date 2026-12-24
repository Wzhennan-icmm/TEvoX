#!/usr/bin/env python3
"""Consolidate mutually aligned TE references, keeping incompatible and partial hits separate.

An output family is a conservative sequence cluster, not proof of insertion or orthology.
"""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import math
from pathlib import Path
import re
from shutil import copyfile
import subprocess
from typing import NamedTuple

from tevox_relic import VETO, identifier, write

VERSION = '0.5.0-alpha.17'
BLAST = '6 qseqid sseqid qlen slen qstart qend sstart send nident length gaps bitscore evalue'
REFS = 'reference species classification name seed length acgt entropy sha256'.split()
HITS = 'query subject strand identical columns gaps'.split()
MEMBERS = 'reference family excluded species classification name strand size reason sha256'.split()
LINKS = 'first second relation strand paired identity_bp cover_bp same_family'.split()
RENAMES = {'LTR/Bel-Pao':'LTR/Pao', 'LINE/Jockey':'LINE/I-Jockey', 'LINE/Loa':'LINE/R1-LOA',
           'DNA/Helitron':'RC/Helitron', 'DNA/Transib':'DNA/CMC-Transib', 'DNA/MuDR':'DNA/MULE-MuDR',
           'DNA/Tc1-Mariner':'DNA/TcMar'}


class Ref(NamedTuple):
    species: str
    classification: str
    name: str
    seed: str
    length: int
    acgt: int
    entropy: float
    digest: str


def compatible(a,b):
    if a in ('.','Unknown') or b in ('.','Unknown'):
        return True
    a,b=RENAMES.get(a,a),RENAMES.get(b,b)
    if (a=='DNA/TcMar' and b.startswith('DNA/TcMar-')) or (b=='DNA/TcMar' and a.startswith('DNA/TcMar-')):
        return True
    # Only missing subtype is permissive. Two supplied subtypes must agree.
    return a==b or a.startswith(b+'/') or b.startswith(a+'/')


def sequences(path):
    seen=set()
    key=None
    with path.open() as f:
        for line in f:
            if not line.strip():
                continue
            if line.startswith('>'):
                if key:
                    yield key,''.join(seq)
                fields=line[1:].split()
                if not fields or not identifier(fields[0]) or fields[0] in seen:
                    raise ValueError('invalid or repeated FASTA ID')
                key=fields[0]
                seen.add(key)
                seq=[]
            elif not key or set(line.strip().upper())-set('ACGTNRYKMSWBDHV'):
                raise ValueError('invalid library FASTA')
            else:
                seq.append(line.strip().upper())
    if not key:
        raise ValueError('empty library')
    yield key,''.join(seq)


def names(path):
    labels={}
    if not path:
        return labels
    with path.open() as f:
        for line in f:
            if line.startswith('##FASTA'):
                break
            if not line.strip() or line.startswith('#'):
                continue
            parts=line.rstrip('\n').split('\t')
            if len(parts)!=9:
                raise ValueError('expected GFF3')
            fields=dict(x.split('=',1) for x in parts[8].split(';') if '=' in x)
            if fields.get('ID')==parts[0]:
                key=parts[0]
                if key in labels:
                    raise ValueError('duplicate primary GFF record '+key)
                label=fields.get('name',fields.get('Name','.'))
                top=fields.get('type','?')
                sub=fields.get('subtype','?')
                cl='Unknown' if top=='?' else top+('/'+sub if sub!='?' else '')
                labels[key]=label,cl
    return labels


def metadata(library,exclude,gff):
    labels=names(gff)
    blocked=set(exclude.read_text().splitlines())
    refs={}
    blocked_hashes=set()
    complement=str.maketrans('ACGTNRYKMSWBDHV','TGCANYRMKSWVHDB')
    for k,s in sequences(library):
        if not s:
            raise ValueError('empty sequence: '+k)
        name,cl=labels.get(k,('.',k.partition('#')[2] or 'Unknown'))
        if not cl or not name:
            raise ValueError('empty label at '+k)
        species=name.partition('\\')[0] if '\\' in name else (k.split('.')[0] if '.' in k else '.')
        reason='LIST' if k in blocked else ('NAME' if VETO.search(k) or VETO.search(name) else '.')
        if reason!='.':
            blocked_hashes.update(sha256(x.encode()).hexdigest() for x in (s,s[::-1].translate(complement)))
        counts=Counter(s[i:i+3] for i in range(len(s)-2) if s[i] in 'ACGT'
                       and s[i+1] in 'ACGT' and s[i+2] in 'ACGT')
        total=sum(counts.values())
        entropy=-sum((v/total)*math.log2(v/total) for v in counts.values())
        refs[k]=Ref(species,cl,name,reason,len(s),sum(s.count(b) for b in 'ACGT'),round(entropy,6),
                    sha256(s.encode()).hexdigest())
    if not blocked<=refs.keys():
        raise ValueError('unrecognized exclusion ID')
    # Protect even a sub-80 bp or low-complexity exact alias. Such an
    # identity alone need not qualify the two references for a family merge.
    for k,r in refs.items():
        if r.seed=='.' and r.digest in blocked_hashes:
            refs[k]=r._replace(seed='IDENTICAL')
    return refs


def rank(n,columns,gaps):
    return (n*10000//columns,columns-gaps,n,columns,gaps)


def reduce_hits(lines,refs):
    # Retain the strongest single high-coverage HSP per ordered pair and strand.
    # A one-sided hit can quarantine a fragment but cannot unite sequence clusters.
    hits={}
    seen=set()
    for line in lines:
        q,s,ql,sl,a,b,c,d,n,length,gaps,bits,evalue=line.split()
        if q==s:
            seen.add(q)
            continue
        ql,sl,a,b,c,d,n,length,gaps=map(int,(ql,sl,a,b,c,d,n,length,gaps))
        if ql!=refs[q].length or sl!=refs[s].length or a>b:
            raise ValueError('invalid reference length or query direction')
        paired=length-gaps
        if paired<80 or 5*n<4*length or 5*paired<4*min(ql,sl):
            continue
        if float(evalue)>1e-8 or n>paired or not (0<a<=b<=ql and 0<min(c,d)<=max(c,d)<=sl):
            raise ValueError('invalid alignment')
        key=(q,s,'+' if c<d else '-')
        r=(5*paired>=4*max(ql,sl),*rank(n,length,gaps))
        if key not in hits or hits[key]<r:
            hits[key]=r
    if not seen and any(high_complexity(r) and r.length>=80 for r in refs.values()):
        raise ValueError('no self-alignment for a searchable library')
    return [(*key,*v[-3:]) for key,v in sorted(hits.items())]


def scan(args):
    refs=metadata(args.library,args.exclude_refs,args.curated_gff)
    write(args.output/'references.tsv',REFS,((k,*r) for k,r in sorted(refs.items())))
    cmd=[str(args.blastn),'-task','blastn','-query',str(args.library),'-subject',str(args.library),
         '-word_size','11','-dust','yes','-soft_masking','true','-max_target_seqs',str(max(5,len(refs))),
         '-max_hsps','4','-evalue','1e-8','-perc_identity','78','-outfmt',BLAST]
    with subprocess.Popen(cmd,stdout=subprocess.PIPE,text=True) as proc:
        rows=reduce_hits(proc.stdout,refs)
        if proc.wait():
            raise ValueError('BLASTN failed')
    write(args.output/'alignments.tsv',HITS,rows)


def table(path,fields):
    with path.open(newline='') as f:
        reader=csv.reader(f,delimiter='\t')
        if next(reader,None)!=fields:
            raise ValueError('invalid header in '+str(path))
        for row in reader:
            if len(row)!=len(fields) or not all(row):
                raise ValueError('incomplete row in '+str(path))
            yield row


def restore(folder):
    refs={}
    for k,g,cl,name,seed,n,acgt,h,digest in table(folder/'references.tsv',REFS):
        n,acgt,h=int(n),int(acgt),float(h)
        if (not identifier(k) or k in refs or seed not in ('.','NAME','LIST','IDENTICAL') or
                (seed=='.' and (VETO.search(k) or VETO.search(name))) or n<=0 or not 0<=acgt<=n
                or not 0<=h<=6 or not re.fullmatch('[0-9a-f]{64}',digest)):
            raise ValueError('invalid metadata at '+k)
        refs[k]=Ref(g,cl,name,seed,n,acgt,h,digest)
    if not refs:
        raise ValueError('empty reference table')
    pairs=defaultdict(dict)
    for a,b,z,n,columns,gaps in table(folder/'alignments.tsv',HITS):
        n,columns,gaps=int(n),int(columns),int(gaps)
        first,second=sorted((a,b))
        hits=pairs[first,second]
        lengths=[refs[r].length for r in (first,second)]
        paired=columns-gaps
        if (a==b or z not in ('+','-') or (a,z) in hits or gaps<0 or
                not 80<=paired<=min(lengths) or not 0<=n<=paired or 5*n<4*columns
                or 5*paired<4*min(lengths) or 2*paired+gaps>sum(lengths)):
            raise ValueError('invalid hit between '+a+' and '+b)
        hits[a,z]=(paired,n*10000//columns,paired*10000//max(lengths))
    return refs,pairs


def high_complexity(x):
    return x.entropy>=3.5 and 100*x.acgt>=95*x.length and x.classification!='Satellite'


def classify(refs,a,b,hits):
    full={key:value for key,value in hits.items() if value[2]>=8000}
    rev=[s for s in ('+','-') if (a,s) in full and (b,s) in full]
    if not rev:
        status='ASYMMETRIC' if full else 'CONTAINED'
        return (status,'.',*max(hits.values()))
    if len({s for k,s in full})!=1:
        return ('AMBIGUOUS','.',*max(full.values()))
    strand=rev[0]
    status='DIRECT'
    if not all(high_complexity(refs[k]) for k in (a,b)):
        status='SIMPLE'
    elif not compatible(refs[a].classification,refs[b].classification):
        status='CLASS_CONFLICT'
    return (status,strand,*(min(field) for field in zip(*full.values())))


def cluster(refs,links):
    adjacent=defaultdict(dict)
    ordered=[]
    for (a,b),(state,strand,paired,identity,cov) in links.items():
        if state=='DIRECT':
            adjacent[a][b]=adjacent[b][a]=int(strand=='-')
            ordered.append((-identity*cov,-identity,-paired,a,b))
    groups={k:{k:0} for k in refs}
    for _,_,_,a,b in sorted(ordered):
        left,right=groups[a],groups[b]
        if left is right:
            continue
        flip=left[a]^right[b]^adjacent[a][b]
        if not all(adjacent[u].get(v)==(x^y^flip) for u,x in left.items() for v,y in right.items()):
            continue
        for v,y in right.items():
            left[v]=y^flip
            groups[v]=left
    result={}
    for k in sorted(groups):
        if k in result:
            continue
        group=groups[k]
        anchor=min(group,key=lambda a:(refs[a].name=='.',-refs[a].length,a))
        for a in group:
            result[a]=(anchor,'-' if group[a]^group[anchor] else '+',len(group))
    return result


def quarantine(refs,links,groups):
    reasons={k:r.seed for k,r in refs.items() if r.seed!='.'}
    # Only full-length contacts can propagate through other full-length contacts.
    # Orientation or classification conflicts never erase a possible veto.
    graph=defaultdict(set)
    for (a,b),r in links.items():
        if r[0]!='CONTAINED':
            graph[a].add(b)
            graph[b].add(a)
    pending=list(reasons)
    while pending:
        k=pending.pop()
        for v in graph[k]:
            if v not in reasons:
                reasons[v]='ALIAS'
                pending.append(v)
    # One-sided contacts stop after one step, then quarantine the entire family.
    direct=set(reasons)
    for a,b in links:
        if a in direct and b not in direct:
            reasons[b]='FRAGMENT'
        if b in direct and a not in direct:
            reasons[a]='FRAGMENT'
    blocked={groups[k][0] for k in reasons}
    for k in refs:
        if groups[k][0] in blocked:
            reasons.setdefault(k,'FAMILY')
    return reasons


def report(folder):
    refs,pairs=restore(folder)
    links={(a,b):classify(refs,a,b,h) for (a,b),h in pairs.items()}
    groups=cluster(refs,links)
    reasons=quarantine(refs,links,groups)
    rows=[]
    counts=Counter()
    sources=defaultdict(set)
    for k,r in sorted(refs.items()):
        f,strand,n=groups[k]
        rows.append((k,f,int(k in reasons),r.species,r.classification,r.name,strand,n,reasons.get(k,'.'),r.digest))
        sources[f].add(r.species)
        counts[f]+=1
    write(folder/'members.tsv',MEMBERS,rows)
    write(folder/'pairs.tsv',LINKS,((a,b,*v,int(groups[a][0]==groups[b][0])) for (a,b),v in sorted(links.items())))
    write(folder/'families.tsv','family size excluded species'.split(),
          ((f,counts[f],int(f in reasons),','.join(sorted(species))) for f,species in sorted(sources.items())))
    return len(refs),len(counts),len(reasons)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--library',type=Path,help='FASTA with distinct reference IDs')
    p.add_argument('--exclude-refs',type=Path,help='one blocked ID per line')
    p.add_argument('--curated-gff',type=Path,help='optional GFF3 with primary ID, name, type, subtype')
    p.add_argument('--blastn',type=Path,help='path to BLAST+ blastn')
    p.add_argument('--replay',type=Path,help='directory with references.tsv and alignments.tsv')
    p.add_argument('--output',type=Path,required=True,help='new output directory')
    a=p.parse_args()
    if a.replay and any((a.library,a.exclude_refs,a.curated_gff,a.blastn)):
        p.error('replay does not use raw inputs')
    if not a.replay and not (a.library and a.exclude_refs):
        p.error('specify --library and --exclude-refs or use --replay')
    try:
        a.output.mkdir(parents=True)
        if a.replay:
            for file in ('references.tsv','alignments.tsv'):
                copyfile(a.replay/file,a.output/file)
        else:
            a.blastn=a.blastn or 'blastn'
            scan(a)
        print('References: %d, families: %d, quarantined references: %d'%report(a.output))
    except (ValueError,OSError,KeyError,csv.Error) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()
