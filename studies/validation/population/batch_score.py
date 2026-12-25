"""Pool independent movies only within sample, never across samples or studies."""
from pathlib import Path
import json
import re
import sys
from links import mx,tr,links
from host_score import read,write

RUNS='SRR15312079 SRR15323435 SRR15323436 SRR15323437'.split()
FOCUS={'F0014','F0019','F0022','F0023','F0024','F0006','F0026'}
OLD='SAMN15573791'
NEW='SAMN20511701'


def records(root,src,run,meta,movies,digests):
    folder=src/run
    obs,=read(folder/'counts.tsv')
    if (obs['sample']!=NEW or meta['sample_accession']!=NEW or meta['study_accession']!='PRJNA751209'
        or obs['run']!=run or obs['bio_bases']!=meta['base_count'] or obs['spots']!=meta['read_count']
        or int(obs['bases'])<int(obs['bio_bases'])):
        raise ValueError('inconsistent SRA and ENA metadata')
    archive=json.loads((src/(run+'.json')).read_text())['result'][0]
    movie,=[r['name'].split('.bas.h5')[0] for r in archive['files'] if r['name'].endswith('.bas.h5')]
    if movie in movies or archive['bundle']!=run:raise ValueError('duplicated or wrong run')
    movies.add(movie)
    if {r['column'] for r in read(folder/'storage.tsv') if re.fullmatch('[a-f0-9]{32}',r['md5'])}!={
            'READ','CLIP_QUALITY_LEFT','CLIP_QUALITY_RIGHT','HOLE_NUMBER'}:
        raise ValueError('missing VDB column manifest')
    spots={}
    for r in read(folder/'spots.tsv'):
        q=r['id']
        if q in spots or not 1<=int(q.split('_')[0])<=int(obs['spots']):raise ValueError('wrong spot')
        spots[q]=r
    if len(spots)!=int(obs['selected']):raise ValueError('missing spots')
    seen={}
    for r in tr.table(folder/'map.tsv.gz',tr.ALIGN):
        q=r['query']
        if spots[q]['length']!=r['length']:raise ValueError('read length mismatch')
        digest=spots[q]['sha256']
        if digest in digests:continue
        if seen.setdefault(digest,q)!=q:continue
        r['query']=run+'.'+q
        yield r
    digests.update(r['sha256'] for r in spots.values())


def score(root,dest):
    dest.mkdir(parents=True,exist_ok=True)
    src=root/'batch'
    meta={r['run_accession']:r for r in read(root/'sample/tax7245.tsv')}
    digests={r['sha256'] for r in read(src/'discovery_hashes.tsv.gz')}
    movies=set()
    d=root/'reads'
    all_sites=mx.intervals(d/'targets.tsv')
    idx=mx.anchors(all_sites,d/'anchors.tsv')
    sites={k:all_sites[k] for k in FOCUS}
    old={r['query']:(r['sample'],r['molecule']) for r in read(d/'samples.tsv')}
    data=list(mx.measure(sites,idx,tr.table(d/'map.tsv.gz',tr.ALIGN),old))
    runs=[]
    all_maps=[]
    for run in RUNS:
        folder=src/run
        if not (folder/'selection.tsv').is_file():
            runs.append([run,'NOT_ASSAYED','.','.','.','.'])
            continue
        if mx.intervals(folder/'targets.tsv')!=sites:raise ValueError('inconsistent target list')
        mappings=list(records(root,src,run,meta[run],movies,digests))
        all_maps.extend(mappings)
        identifiers={r['query']:(NEW,run+'.'+r['query'].split('_')[1]) for r in mappings}
        obs,=read(folder/'counts.tsv')
        data.extend(mx.measure(sites,idx,mappings,identifiers))
        runs.append([run,'ASSAYED',obs['spots'],obs['bio_bases'],obs['selected'],len(identifiers)])
    write(dest/'runs.tsv','run state spots biological_bases selected mapped_to_interval'.split(),runs)
    print('Confirmed movies',len(movies))
    print(mx.score(sites,{OLD,NEW} if movies else {OLD},data,dest))
    selected=(r for r in read(dest/'observations.tsv') if r['sample']==NEW)
    links(root,dest,all_maps,selected)


if __name__=='__main__':score(*map(Path,sys.argv[1:]))
