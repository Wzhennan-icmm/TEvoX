"""Route whole panels without mixing selection assumptions or denominators."""
from collections import Counter,defaultdict
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory
from replicate_study import copies,read,write,tool
import tevox_ultrashort as u


def run(rows,dest,size,external=False):
    dest.mkdir()
    with TemporaryDirectory(dir=dest) as tmp:
        f = Path(tmp)/'panel'
        write(f,tool.INPUT,rows)
        tool.prepare(f,dest,external,size)
        tool.replay(dest)


def empirical(inputs,out):
    # Short-query-derived G and R nominations share one conservative
    # denominator. The L-series tests with masked centers are separate.
    result = out/'genomic'
    result.mkdir()
    tool.prepare(inputs/'panel.tsv.gz',result,False,1891)
    tool.replay(result)
    groups = defaultdict(list)
    for r in tool.records(inputs/'long.tsv.gz',tool.INPUT):
        groups[r[0][:2]].append(r)
    # A true long flank is external to the short segment. Projecting gaps
    # using that segment can still bias selection, so leave the flag off.
    run(groups['LR'],out/'longR',80)
    run(groups['LG'],out/'longG',1811)


def historical(source,out):
    alleles = u.mo.alleles(source/'alleles.tsv')
    library = dict(u.fasta(source/'library.fa'))
    truth = {r['locus_id']:r for r in read(source/'truth.tsv')}
    winners = {r['locus_id']:r for r in read(source/'base/features.tsv')}
    rows,log = defaultdict(list),[]
    comp = str.maketrans('ACGT','TGCA')
    for k,t in sorted(truth.items()):
        if t['source'] not in ('TE_UNIT','TRACT','TRACT10'):
            continue
        intended = 'model_'+k[1:]+'#DNA/Synthetic'
        assert len(library[intended])==int(t['length'])+192
        a,b = [x[2] for _,x in sorted(alleles[k].items())]
        w = winners[k]
        for mode in ('oracle','winner'):
            if mode=='oracle':
                ref,s,x,y,lo,hi = intended,t['strand'],96,96+len(a),0,len(a)
            else:
                ref,s = w['reference'],w['strand']
                x,y,lo,hi = [int(w[j]) for j in ('rs','re','qs','qe')]
            if ref=='.' or hi-lo<12:
                log.append([mode,k,t['source'],ref,0,'short_or_missing'])
                continue
            seq = library[ref][x:y]
            if s=='-':
                seq = seq.translate(comp)[::-1]
            if mode=='winner':
                cols,_ = u.profiles(alleles[k],False)
                bodies = [''.join(c.get(g,'-') for c in cols[lo:hi]) for g in ('a','b')]
            else:
                bodies = [a,b]
            if any(len(v)!=len(seq) for v in bodies):
                raise ValueError('historical reference mismatch')
            for g,v in zip(('a','b'),bodies):
                rows[mode].append([k,g,g,'.','query',v])
            # Use independent noisy descendants of the matched model.
            rng = random.Random(190715+int(k[1:]))
            for i,copy in enumerate(copies(rng,seq,.12,False)):
                ident = 'c'+str(i)
                rows[mode].append([k,ident,ident,ref,'copy',copy])
            log.append([mode,k,t['source'],ref,int(ref==intended and s==t['strand']),'assessed'])
    write(out/'legacy.tsv','mode locus_id source reference intended status'.split(),log)
    for name,records in rows.items():
        run(records,out/name,256)
    legacy_scores(out,out)


def legacy_scores(src,out):
    counts = defaultdict(Counter)
    for mode in ('oracle','winner'):
        results = {r['locus_id']:r for r in read(out/mode/'summary.tsv')}
        for t in read(src/'legacy.tsv'):
            if t['mode']!=mode:
                continue
            c = counts[mode,t['source']]
            c['n']+=1
            if t['status']=='assessed':
                r = results.pop(t['locus_id'])
                if t['reference']!=r['family']:
                    raise ValueError('wrong reference')
                c['tested']+=1
                c['priority']+=int(r['priority'])
                if t['intended']=='0':
                    c['other']+=int(r['priority'])
                c['panel']+=r['priority']=='1' and float(r['adjusted'])<=.05
        if results:
            raise ValueError('extra legacy row')
    if len(counts)!=6 or any(r['n']!=32 for r in counts.values()):
        raise ValueError('incomplete legacy strata')
    write(out/'legacy_counts.tsv','mode source n tested priority other_reference panel_threshold'.split(),
          [[a,b,c['n'],c['tested'],c['priority'],c['other'],c['panel']] for (a,b),c in sorted(counts.items())])


if __name__=='__main__':
    {'empirical':empirical,'historical':historical,'score':legacy_scores}[sys.argv[1]](*map(Path,sys.argv[2:]))
