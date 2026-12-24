"""Measure the registered loci under one reference and linked sample paths."""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'structure'))
sys.path.insert(0,str(here.parent/'recovery'))
from ancestral_live import NEAR, LONG, rows, real
from continuity_external import project, CHROM
from tevox_relic import write
from tevox_locate import fasta_records
from tevox_structural import WINDOWS, ANCHORS

BRIDGES = ('droYak2','droEre1')
FAR = 'droAna2'


def orient(seq,strand):
    if strand=='+':
        return seq
    return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]


def proxies(fly,old,full_panel=True):
    """Do not filter or move any of the existing target cuts."""
    loci = defaultdict(dict)
    grid = defaultdict(list)
    base = {(r['panel'],r['locus_id']):r for r in rows(old/'comparisons.tsv')}
    for r in rows(old/'external.tsv'):
        k,g = r['locus_id'],r['species']
        chrom,x = k.split('_')
        if g=='dm6':
            grid[chrom].append(int(x))
        loci[k][g] = r['contig'],r['strand'],int(r['cut']),r['paired_matches']
        loci[k]['meta'] = r['panel'],int(r['offset'])
    if (full_panel and len(loci)!=96) or set(grid)!=set(CHROM):
        raise ValueError('expected a complete four-arm panel')
    for sites in grid.values():
        sites.sort()
    for g in BRIDGES:
        for (c,i),link in project(fly,g,grid).items():
            loci[f'{c}_{i}'][g] = link
    dna = defaultdict(dict)
    for g in (*NEAR,FAR,*BRIDGES):
        targets = defaultdict(list)
        for k,r in loci.items():
            if g in r:
                c,z,x,match = r[g]
                targets[c].append((k,z,x))
        for contig,raw in fasta_records(fly/(g+'.fa')):
            for k,z,x in targets[contig]:
                seq = orient(raw[x-300:x+300].decode(),z)
                if len(seq)==600 and not set(seq)-set('ACGT'):
                    dna[k][g] = seq
    windows,truth,paths = [],[],[]
    for k,r in sorted(loci.items()):
        name,offset = r['meta']
        for g,seq in dna[k].items():
            c,z,x,match = r[g]
            if str(match)!='.' and sum(x==y for x,y in zip(dna[k]['dm6'][264:336],seq[264:336]))!=int(match):
                raise ValueError('inconsistent proxy sequence')
            paths.append([k,g,c,z,x,match,sha256(seq.encode()).hexdigest()])
        if not set([*NEAR,FAR])<=set(dna[k]):
            raise ValueError('incomplete proxy')
        remote = dna[k][FAR]
        full = remote[300-offset:780-offset]
        insert = remote[-48:] if offset>=240 else remote[:48]
        for g in (*NEAR,*BRIDGES):
            if g not in dna[k]:
                continue
            c,z,x,n = r[g]
            group = 'sim_group' if g in ('droSec1','droSim1') else 'target_group' if g in BRIDGES else g
            windows.append([k,g,group,'pivot' if g=='dm6' else 'near' if g in NEAR else 'bridge',
                            c,x-300,z,300,'OPEN',dna[k][g]])
        n = sum(g in dna[k] for g in BRIDGES)
        for panel,target,seq in [(name,'intact',full),(name+'_break','interrupted',
                                                   full[:offset]+insert+full[offset:])]:
            # Blind target center, no global anchors for proxy windows.
            windows.append([k,target,'ana','external','window',0,'+',len(seq)//2,'OPEN',seq])
            ref = base[panel,k]
            if str(ref['expected'])!=(str(offset) if target=='intact' else '.'):
                raise ValueError('proxy truth changed')
            truth.append([k,target,name,n,ref['expected'],ref['new_candidate'],ref['new']])
    return windows,truth,paths


def build(root,dest):
    dest.mkdir(parents=True)
    baseline = root/'a19/TEvoX-validation'
    w,a = real(root/'a17/split',baseline)
    windows,anchors = [],[]
    for row in w:
        if row[0]!='MARINA':
            continue
        if row[1] in LONG:
            row[3] = 'external'
            row[8] = 'FAIL'
        windows.append(row)
    anchors.extend(r for r in a if r[0]=='MARINA')
    proxy,truth,paths = proxies(root/'fly',baseline/'continuity')
    windows.extend(proxy)
    write(dest/'windows.tsv',WINDOWS,windows)
    write(dest/'anchors.tsv',ANCHORS,anchors)
    write(dest/'truth.tsv','locus_id sample panel bridges expected alpha19_offset alpha19'.split(),truth)
    write(dest/'coordinates.tsv','locus_id sample contig strand cut center_matches sha256'.split(),paths)
    print('Measured',len(windows),'windows including',sum(r[3]=='bridge' for r in windows),'bridge paths')


if __name__=='__main__':
    build(*map(Path,sys.argv[1:]))
