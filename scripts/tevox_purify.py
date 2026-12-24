#!/usr/bin/env python3
"""Mask supported host transcript segments while preserving excluded competitors.

Use a signed reference membership and transcript alignments measured on
this same library. The original inputs are read-only. Positions are
zero-based and half-open on each reference.
"""
import argparse
from collections import defaultdict, Counter
import csv
import gzip
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

from tevox_relic import identifier, write, VETO
from tevox_ultrashort import fasta, membership

VERSION = '0.5.0-alpha.21'
ORTHOLOGS = 'species1 gene1 species2 gene2'.split()
HITS = 'reference start end strand species gene transcript identity aligned cds exons junctions product'.split()
REFS = 'reference length sha256 family strand excluded'.split()
MASK = 'reference start end product species1 gene1 transcript1 species2 gene2 transcript2 strand'.split()
RANGES = 'reference start end decoy'.split()
SUMMARY = 'reference length family excluded hits strong_genes blocks masked_bp status'.split()
MEMBERS = 'reference family strand size excluded sha256'.split()
TRANSPOSON = re.compile(
    r'transpos|retroviral|retrovirus|retroelement|polyprotein|endogenous virus|'
    r'gypsy|reverse transcriptase|rna.directed dna|integrase|recombinase|gag.pol|'
    r'pol poly|rna.dependent dna|\b(?:gag|copia|pol|LINE|LTR|ERV|P.element|'
    r'bel.pao|mariner|transposable|retrotransposon)\b',re.I)
UNCERTAIN = re.compile(r'hypothetical|uncharacteri[sz]ed|unknown|low.quality|unnamed|'
                       r'predicted protein|\b(?:LOC|CG)\d+|^\W*$',re.I)


def table(path,fields):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:
        t = csv.DictReader(f,delimiter='\t')
        if t.fieldnames!=fields:
            raise ValueError('expected columns '+' '.join(fields))
        for r in t:
            if None in r or not all(v and v.strip() and '\n' not in v for v in r.values()):
                raise ValueError('incomplete row in '+str(path))
            yield r


def product_key(product):
    text = ' '.join(product.casefold().split())
    text = re.sub(r'^(?:predicted: )?(?:protein )?', '',text)
    text = re.sub(r' isoform [a-z0-9_.-]+$', '',text)
    if (len(text)<3 or not re.search('[a-z]',text)
            or TRANSPOSON.search(product) or UNCERTAIN.search(product)):
        return None
    return text


def check_hit(r,size):
    for name in ('start','end','aligned','cds','exons','junctions'):
        r[name] = int(r[name])
    r['identity'] = float(r['identity'])
    if (not 0<=r['start']<r['end']<=size or r['strand'] not in ('+','-') or
            not all(identifier(r[x]) for x in ['species','gene','transcript']) or
            not 0<=r['identity']<=100 or not 0<=r['cds']<=r['aligned']<=r['end']-r['start'] or
            r['aligned']==0 or not 0<=r['junctions']<max(1,r['exons']) or r['exons']<0):
        raise ValueError('invalid transcript alignment at '+r['reference'])


def qualify(r):
    return (r['aligned']>=150 and r['identity']>=85 and r['cds']>=90 and
            r['exons']>=2 and r['junctions']>=1 and product_key(r['product']) is not None)


def gene_links(path):
    # A gene may have one partner in each other species.
    links,seen = defaultdict(set),{}
    for r in table(path,ORTHOLOGS):
        a,b = (r['species1'],r['gene1']),(r['species2'],r['gene2'])
        if a[0]==b[0] or not all(identifier(x) for x in a+b):
            raise ValueError('bad pair in '+str(path))
        for u,v in ((a,b),(b,a)):
            if (u,v[0]) in seen:
                raise ValueError('duplicate or ambiguous partner for '+u[1])
            seen[u,v[0]] = v[1]
            links[u].add(tuple(sorted((u,v))))
    return links


def decide(key,rows,links=None):
    matching = defaultdict(list)
    risk = False
    for r in rows:
        if qualify(r):
            if links is None:
                matching[product_key(r['product']),r['strand']].append(r)
            else:
                for pair in links.get((r['species'],r['gene']),()):
                    matching[pair,r['strand']].append(r)
        if r['cds']>=90 and r['identity']>=85:
            risk = True
    evidence = set()
    for (name,z),hits in matching.items():
        for a,b in combinations(sorted(hits,key=lambda h:h['species']),2):
            if a['species']==b['species'] or max(a['identity'],b['identity'])<93:
                continue
            lo,hi = max(a['start'],b['start']),min(a['end'],b['end'])
            if hi-lo<120 or 10*(hi-lo)<7*min(x['end']-x['start'] for x in (a,b)):
                continue
            label = name if links is None else ' / '.join(sorted(
                {product_key(a['product']),product_key(b['product'])}))
            evidence.add((key,lo,hi,label,*(x[c] for x in (a,b)
                           for c in ('species','gene','transcript')),z))
    merged = []
    for _,a,b,*rest in sorted(evidence):
        if merged and a<=merged[-1][1]:
            merged[-1][1] = max(merged[-1][1],b)
        else:
            merged.append([a,b])
    genes = len({(x['species'],x['gene']) for group in matching.values() for x in group})
    status = 'MASK' if merged else 'REVIEW' if risk else 'NO_SIGNAL'
    return status,genes,merged,sorted(evidence)


def digest(seq):
    return sha256(seq.encode()).hexdigest()


def inventory(library,families,exclude):
    seqs = dict(fasta(library))
    blocked = set(exclude.read_text().splitlines())
    groups = membership(families,blocked)
    if groups.keys()!=seqs.keys() or not blocked<=seqs.keys():
        raise ValueError('family or exclusion mismatch')
    rows = []
    for k,s in seqs.items():
        m = groups[k]
        if not s or digest(s)!=m['sha256']:
            raise ValueError('stale family digest at '+k)
        rows.append([k,len(s),digest(s),m['family'],m['strand'],int(k in blocked)])
    return seqs,rows


def read_refs(path):
    refs = {}
    for r in table(path,REFS):
        k = r['reference']
        r['length'] = int(r['length'])
        if (not identifier(k) or k in refs or r['length']<1 or r['strand'] not in ('+','-')
                or r['excluded'] not in ('0','1') or (VETO.search(k) and r['excluded']!='1')
                or not re.fullmatch('[a-f0-9]{64}',r['sha256'])):
            raise ValueError('invalid inventory record at '+k)
        refs[k] = r
    if not refs:
        raise ValueError('empty inventory')
    for r in refs.values():
        rep = refs.get(r['family'])
        if (rep is None or rep['family']!=r['family'] or rep['strand']!='+'
                or rep['excluded']!=r['excluded']):
            raise ValueError('inconsistent signed family at '+r['reference'])
    return refs


def segment(seq,spans):
    """Keep the original coordinate system and only the supported intervals in the decoy."""
    masked = list(seq)
    shadow = ['N']*len(seq)
    for a,b in spans:
        masked[a:b] = 'N'*(b-a)
        shadow[a:b] = seq[a:b]
    return ''.join(masked),''.join(shadow)


def export(out,seqs,refs,masks,decoys):
    split = {refs[k]['family'] for k in masks}
    sizes = Counter(r['family'] for r in refs.values())
    members,blocked = [],[]
    with (out/'library.fa').open('w') as f:
        for k,s in seqs.items():
            r = refs[k]
            family = r['family']
            single = family in split
            if k in masks:
                s,shadow = segment(s,masks[k])
                decoy = decoys[k]
                print('>'+decoy,shadow,sep='\n',file=f)
                members.append([decoy,decoy,'+',1,1,digest(shadow)])
                blocked.append(decoy)
            print('>'+k,s,sep='\n',file=f)
            members.append([k,k if single else family,'+' if single else r['strand'],
                            1 if single else sizes[family],r['excluded'],digest(s)])
            if r['excluded']=='1':
                blocked.append(k)
    write(out/'members.tsv',MEMBERS,members)
    (out/'exclude.txt').write_text(''.join(k+'\n' for k in sorted(blocked)))


def score(source,out,seqs=None):
    refs = read_refs(source/'references.tsv')
    path = source/'orthologs.tsv'
    links = gene_links(path) if path.exists() else None
    hits = defaultdict(list)
    for r in table(source/'hits.tsv.gz',HITS):
        k = r['reference']
        if k not in refs:
            raise ValueError('unknown hit reference '+k)
        check_hit(r,refs[k]['length'])
        hits[k].append(r)
    intervals,proof,rows,masks,decoys = [],[],[],{},{}
    for i,(k,item) in enumerate(refs.items()):
        status,n,covered,pairs = decide(k,hits[k],links)
        proof.extend(pairs)
        if item['excluded']=='1':
            status,covered = 'PRESERVE_VETO',[]
        if covered:
            shadow = 'TEvoX_host_%07d'%i
            if shadow in refs:
                raise ValueError('reserved reference collision '+shadow)
            masks[k],decoys[k] = covered,shadow
            intervals.extend([k,a,b,shadow] for a,b in covered)
        rows.append([k,item['length'],item['family'],item['excluded'],len(hits[k]),n,
                     len(covered),sum(b-a for a,b in covered),status])
    write(out/'evidence.tsv',MASK,proof)
    write(out/'masks.tsv',RANGES,intervals)
    write(out/'summary.tsv',SUMMARY,rows)
    if seqs is not None:
        if list(seqs)!=list(refs) or any(len(s)!=refs[k]['length'] or digest(s)!=refs[k]['sha256']
                                        for k,s in seqs.items()):
            raise ValueError('library digest or order differs from inventory')
        export(out,seqs,refs,masks,decoys)
    return Counter(row[-1] for row in rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--library',type=Path,help='original FASTA, also accepted with replay to regenerate masks')
    p.add_argument('--host',action='append',nargs=3,metavar=('SPECIES','FASTA','GFF3'),
                   help='measure transcript hits from an assembly and mRNA annotations via minimap2. '
                        'Repeat for each host species in place of --hits')
    p.add_argument('--hits',type=Path,help='TSV or TSV.gz with '+' '.join(HITS))
    p.add_argument('--families',type=Path,help='signed members.tsv from tevox-families')
    p.add_argument('--exclude-refs',type=Path)
    p.add_argument('--orthologs',type=Path,help='require curated one-to-one gene pairs in place of equal '
                   'product names. TSV with '+' '.join(ORTHOLOGS))
    p.add_argument('--replay',type=Path,help='feature directory with references.tsv and hits.tsv.gz')
    p.add_argument('--output',type=Path,required=True)
    args = p.parse_args()
    raw = args.hits,args.host,args.families,args.exclude_refs
    if args.replay:
        if any(raw):
            p.error('use --replay with optional --library or --orthologs')
    elif not all((args.families,args.exclude_refs,args.library)) or bool(args.hits)==bool(args.host):
        p.error('provide library, families, exclusions and either --hits or multiple --host entries')
    if args.host:
        ids = {s for s,_,_ in args.host}
        if len(ids)<2 or len(ids)!=len(args.host) or not all(map(identifier,ids)):
            p.error('need at least two distinct host species, one entry per species')
    try:
        if args.output.exists() or args.output.is_symlink():
            raise ValueError('use a new output directory')
        args.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            out = Path(tmp)/'output'
            out.mkdir()
            if args.orthologs:
                shutil.copyfile(args.orthologs,out/'orthologs.tsv')
            elif args.replay and (args.replay/'orthologs.tsv').exists():
                shutil.copyfile(args.replay/'orthologs.tsv',out/'orthologs.tsv')
            if args.replay:
                seqs = dict(fasta(args.library)) if args.library else None
                for f in ('references.tsv','hits.tsv.gz'):
                    shutil.copyfile(args.replay/f,out/f)
            else:
                seqs,meta = inventory(args.library,args.families,args.exclude_refs)
                write(out/'references.tsv',REFS,meta)
                if args.host:
                    from tevox_transcripts import measure
                    hosts = [(sp,Path(fa),Path(gff)) for sp,fa,gff in args.host]
                    measure(args.library,hosts,out)
                else:
                    with gzip.open(out/'hits.tsv.gz','wt') as gz:
                        w = csv.writer(gz,delimiter='\t',lineterminator='\n')
                        w.writerow(HITS)
                        w.writerows(r.values() for r in table(args.hits,HITS))
            counts = score(out,out,seqs)
            out.rename(args.output)
        print('Reference quarantine only.',dict(counts))
    except (ValueError,OSError,EOFError,csv.Error,subprocess.CalledProcessError) as e:
        p.error(str(e))


if __name__=='__main__':
    main()
