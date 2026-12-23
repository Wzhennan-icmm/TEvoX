"""Cross-check discovered repeats after nomination against TE, RNA, gene and gap intervals."""
from collections import defaultdict
from pathlib import Path
import csv
import sys
from denovo_score import table, write
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'references'))
from polarity_genes import score, TRACKS, SOURCE


def regions(d):
    locations=[]
    family={}
    for panel in ('extra','network'):
        for row in table(d/panel/'families.tsv'):
            if row['status']=='REPEAT_REVIEW':
                family[row['locus_id']]=row['group']
        for file in [d/'positions'/(panel+'.tsv'),d/panel/'decisions.tsv']:
            for r in table(file):
                k=r['locus_id']
                if k not in family or r.get('decision','DISPERSED')!='DISPERSED':
                    continue
                locations.append((family[k],k,r['genome_id'],r.get('rank','SOURCE'),
                                  r['contig'],int(r['start']),int(r['end'])))
    return locations


def inspect(d,out,fly,outer):
    records=regions(d)
    columns='group locus_id genome_id rank contig start end'
    write(out/'regions.tsv',columns,records)
    transcripts=[]
    for key,track in TRACKS:
        g=SOURCE[key]
        entries=[(j,{key+'_contig':c,key+'_start':x,key+'_end':y})
                 for j,(_,_,genome,_,c,x,y) in enumerate(records) if g==genome]
        for j,_,transcript,name,length,exon,cds in score(entries,key,outer/(g+'.'+track+'.txt.gz')):
            if exon:
                transcripts.append((*records[j],track,transcript,name,exon,cds))
    write(out/'transcripts.tsv',columns+' track transcript gene exon_overlap cds_overlap',transcripts)
    features=[]
    for g in ['droYak2','droEre1']:
        with (fly/(g+'.bed')).open() as f:
            for c,a,b,lid,_,_,family,kind in csv.reader(f,delimiter='\t'):
                for entry in records:
                    if entry[2]!=g or c!=entry[4]: continue
                    n=min(int(b),entry[6])-max(int(a),entry[5])
                    if n>0:
                        features.append((*entry,lid,family,kind,n))
    write(out/'repeats.tsv',columns+' feature family kind overlap',features)


def summarize(d,out):
    records=regions(d)
    if records!=[(r['group'],r['locus_id'],r['genome_id'],r['rank'],r['contig'],int(r['start']),int(r['end']))
                 for r in table(d/'regions.tsv')]:
        raise ValueError('follow-up regions changed')
    genes=defaultdict(list)
    repeats=defaultdict(list)
    panels=defaultdict(list)
    for r in table(d/'transcripts.tsv'):
        genes[r['locus_id'],r['genome_id'],r['rank']].append(r)
    for r in table(d/'repeats.tsv'):
        repeats[r['locus_id'],r['genome_id'],r['rank']].append(r)
    for panel in ['all','long','old']:
        for r in table(d/'positions'/(panel+'.tsv')):
            panels[r['genome_id'],r['contig']].append((int(r['start']),int(r['end']),r['locus_id']))
    rows=[]
    for group,k,g,j,c,x,y in records:
        key=(k,g,j)
        best=max(genes[key],key=lambda r:int(r['exon_overlap']),default=None)
        coding=max((int(r['cds_overlap']) for r in genes[key]),default=0)
        annotation=','.join(sorted({r['family'] for r in repeats[key]})) or '.'
        overlapping=','.join(sorted({lid for a,b,lid in panels[g,c] if x<b and y>a})) or '.'
        rows.append((group,k,g,j,c,x,y,best['gene'] if best else '.',best['exon_overlap'] if best else 0,
                     coding,annotation,overlapping))
    write(out/'review.tsv','group locus_id genome_id rank contig start end best_gene exon_bp max_cds_bp repeat_label gap_overlap',rows)
    print('review loci',len({r[1] for r in rows}),'review groups',len({r[0] for r in rows}),
          'positions with gap overlap',sum(row[-1]!='.' for row in rows))


if __name__=='__main__':
    data,out=map(Path,sys.argv[1:3])
    if len(sys.argv)==5:
        inspect(data,out,*map(Path,sys.argv[3:]))
    summarize(data,out)
