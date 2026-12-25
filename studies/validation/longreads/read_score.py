"""Recompute per-target read support using complete in-panel PAF records."""
import csv
from pathlib import Path
import re
import sys
from read_live import RUNS, FIELDS, read, write
from native_fetch import objects,BLOCK
import tevox_reads as tr


def verify(src,root,run,asm,expected):
    sites={r['locus_id']:(r['contig'],r['start'],r['end']) for r in read(root/'orth/extra.tsv')
           if r['assembly']==asm and r['allele'] in {'LONG','SHORT'}}
    observed={r['id']:(r['contig'],r['start'],r['end']) for r in read(src/'targets.tsv')}
    if sites!=observed:raise ValueError('inconsistent target coordinates')
    meta,=[r for r in read(root/'runs/longruns.tsv') if r['run_accession']==run]
    native='GCA_016746245.2' if asm=='santomea' else asm
    ref,=[r for r in read(root/'runs/assemblies.tsv') if r['assembly']==native]
    if (meta['relation']!='SAMPLE_PROJECT' or meta['assembly']!=native or
            meta['species']!=ref['species'] or meta['study_accession']!=ref['project'] or
            meta['sample_accession']!=ref['sample'] or expected>int(meta['read_count'])):
        raise ValueError('wrong project or sample')
    obs,=read(src/'counts.tsv')
    if (int(obs['spots'])!=expected or obs['run']!=run or obs['assembly']!=asm
            or int(obs['spots'])<int(obs['length800']) or int(obs['trimmed_bases'])>int(obs['bases'])):
        raise ValueError('unexpected sampling')
    obj,=objects(root/'metadata',run,'sra')
    if expected==int(meta['read_count']) and obs['bases']!=meta['base_count']:
        raise ValueError('incomplete base count')
    seen=set()
    for r in read(src/'chunks.tsv'):
        a,n=int(r['offset']),int(r['length'])
        if (a in seen or a<0 or a%BLOCK or n!=min(BLOCK,obj['size']-a) or n<=0
                or r['archive']!=run or not re.fullmatch('[0-9a-f]{64}',r['sha256'])):
            raise ValueError('bad source block')
        seen.add(a)
    if not seen or (run=='SRR10523781' and len(seen)!=(obj['size']+BLOCK-1)//BLOCK):
        raise ValueError('incomplete source manifest')
    groups={}
    lengths={}
    for r in read(src/'spots.tsv.gz'):
        q=r['id']
        row,hole,start,site=q.split('_')
        if (site not in sites or not 1<=int(row)<=expected or q in groups or
                min(int(start),int(hole))<0 or not re.fullmatch('[a-f0-9]{64}',r['sha256'])):
            raise ValueError('unexpected spot')
        groups[q]=run+'.'+hole
        lengths[q]=int(r['length'])
    if len(groups)!=int(obs['selected']):raise ValueError('missing spots')
    return groups,lengths


def run_one(root,out,run):
    csv.field_size_limit(8*1024*1024)
    asm,n=RUNS[run]
    src=root/'reads'/run
    groups,lengths=verify(src,root,run,asm,n)
    folder=out/run
    folder.mkdir(parents=True,exist_ok=True)
    def iterate():
        for r in tr.table(src/'map.tsv.gz',FIELDS):
            if lengths.get(r['query'])!=int(r['length']):
                raise ValueError('wrong read length')
            yield r
    print(run,tr.run(src/'targets.tsv',iterate(),folder,groups))


def combine(root,out):
    by={}
    for r in read(root/'orth/audit.tsv'):
        by[r['id']]=r
    header=('id representative source family_status component background exact_short '
            'run assembly allele spans independent plus minus opposed unresolved status').split()
    rows=[]
    for run,(asm,n) in RUNS.items():
        if not (out/run/'summary.tsv').is_file():continue
        for r in read(out/run/'summary.tsv'):
            k=r['id']
            t=by[k]
            rows.append([k,*(t[c] for c in header[1:7]),run,asm,*(r[c] for c in header[9:])])
    write(out/'evidence.tsv',header,sorted(rows))


if __name__=='__main__':
    base,out=map(Path,sys.argv[1:3])
    for name in sys.argv[3:]:run_one(base,out,name)
    combine(base,out)
