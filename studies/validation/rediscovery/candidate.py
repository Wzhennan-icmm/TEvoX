"""Compare reference, historical and dispersed-copy evidence on genome nominations."""
from collections import Counter, defaultdict
from pathlib import Path
import gzip
import csv
import sys
from types import SimpleNamespace
from focus import read, write
from tevox_relic import VETO
from tevox_mosaic import strong, crossing

TAXA = ('yakuba','erecta')


def hits(d, label, lengths):
    with gzip.open(d/(label+'.tsv.gz'),'rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            k, g = r['query'].split('.')
            for col in ('length','qs','qe','rs','re'):
                r[col] = int(r[col])
            for col in ('evalue','identity','entropy','bits'):
                r[col] = float(r[col])
            n = lengths[k,g]
            if not (r['length']==n+(240 if label=='host' else 0) and
                    0<=r['qs']<r['qe']<=r['length'] and r['rs']<r['re'] and
                    r['evalue']<=1e-5 and r['strand'] in ('+','-')):
                raise ValueError('inconsistent '+label+' evidence at '+k)
            yield k, g, SimpleNamespace(**r)


def signed(h, m):
    return m['family']+('+' if h.strand==m['strand'] else '-')


def paired(pairs):
    return {key for key, sources in pairs.items() if set(sources)==set(TAXA)}


def registered(a, b):
    # Cluster labels are not a coordinate map. Require an actual same-member match.
    return (a.ref==b.ref and a.strand==b.strand and
            10*(min(a.re,b.re)-max(a.rs,b.rs)) >= 7*max(a.re-a.rs,b.re-b.rs))


def metrics(d, members, lengths, data):
    def record(k, mode, g, name):
        data[k][mode][name].add(g)
    for mode in ('core','sensitive','host'):
        for k,g,h in hits(d,mode,lengths):
            m = members[h.ref]
            if mode=='host':
                if crossing(h,lengths[k,g]):
                    record(k,'cross',g,h.ref)
                continue
            if m['excluded']=='1':
                if h.qe-h.qs>=24:
                    record(k,'quarantine',g,h.ref)
                continue
            key = signed(h,m)
            record(k,mode,g,key)
            if mode=='core':
                record(k,'raw',g,h.ref+h.strand)
                if strong(h,h.length):
                    record(k,'strong',g,key)
                    data[k]['hsps'][key,g].add((h.ref,h.strand,h.rs,h.re,h.bits))
    for k,g,h in hits(d,'history',lengths):
        if h.qe-h.qs>=24:
            record(k,'history',g,h.ref)
    for k,g,h in hits(d,'copies',lengths):
        if VETO.search(h.name):
            if h.qe-h.qs>=24:
                record(k,'label',g,h.name)
        else:
            record(k,'copies',g,h.name+h.strand)


def joined(xs):
    return ','.join(sorted(xs)) or '.'


def pair_score(data, key):
    def hsps(g):
        return [SimpleNamespace(ref=r,strand=z,rs=a,re=b,bits=bits)
                for r,z,a,b,bits in data['hsps'][key,g]]
    return max((min(a.bits,b.bits) for a in hsps('yakuba') for b in hsps('erecta')
                if registered(a,b)),default=0)


def score(src, out):
    out.mkdir()
    genome = src/'genome'
    members = {r['reference']:r for r in read(src/'family/real/members.tsv')}
    tiers = read(genome/'overlap/overlaps.tsv')+read(genome/'one/overlaps.tsv')
    lengths = {(r['locus_id'],r['sample']):int(r['bp']) for path in (genome,genome/'rescue',genome/'one')
               for r in read(path/'digests.tsv')}
    if set(lengths)!={(r['locus_id'],g) for r in tiers for g in TAXA} or len(tiers)*2!=len(lengths):
        raise ValueError('inconsistent discovery and overlap catalogs')
    data = defaultdict(lambda:defaultdict(lambda:defaultdict(set)))
    queries = {}
    for folder in ('candidate','unilateral'):
        d = src/folder
        for r in read(d/'lengths.tsv'):
            k = tuple(r['query'].split('.'))
            if k in queries or int(r['left'])!=120 or int(r['right'])!=120:
                raise ValueError('duplicate or malformed evidence')
            queries[k] = int(r['body'])
        metrics(d, members, lengths, data)
    if queries!=lengths:
        raise ValueError('different candidate manifest')
    full = {r['locus_id']:r for r in read(src/'deep_all/summary.tsv')}
    strict = {r['locus_id']:r for r in read(src/'deep/summary.tsv')}
    periods = {(r['locus_id'],r['sample']):r for r in read(src/'period.tsv')}
    if (set(strict)!={r['locus_id'] for r in tiers if r['tier']=='STRICT'} or
            set(full)!={r['locus_id'] for r in tiers if r['arm']!='one'} or
            lengths.keys()!=periods.keys()):
        raise ValueError('incomplete profile panel')
    for k,r in strict.items():
        if any(r[x]!=full[k][x] for x in r if x not in {'n_loci','p_adjusted','decision'}):
            raise ValueError('profile changes across panels')
    counts = Counter()
    results = []
    modes = 'raw core strong sensitive copies'.split()
    for r in tiers:
        k = r['locus_id']
        row = data[k]
        paired_hits = {m:paired(row[m]) for m in modes}
        veto = [m for m in ('quarantine','history','label') if row[m]]
        ranked = sorted(((pair_score(row,key),key) for key in paired_hits['strong']), reverse=True)
        aligned = [key for value,key in ranked if value>0]
        review = []
        if aligned and (len(ranked)<2 or ranked[0][0]-ranked[1][0]>8):
            if not aligned[0][:-1].lower().endswith('#unknown'):
                review.append('REGISTERED')
        if paired_hits['copies']:
            review.append('LABEL_ONLY')
        pr = full.get(k,{})
        if pr.get('decision')=='UNAUDITED':
            review.append('PROFILE')
        if veto:
            status = 'VETO'
        elif row['cross']:
            status = 'HOST'
        elif review:
            status = 'CHECK'
        elif paired_hits['sensitive'] or paired_hits['core']:
            status = 'WEAK'
        else:
            status = 'NO_SHARED_HIT'
        novel = not any(r[x]!='.' for x in ('U','R','MARINA'))
        y,e = (periods[k,g] for g in TAXA)
        repeat = y['period']==e['period'] and min(float(y['agreement']),float(e['agreement']))>=.65
        events = dict(total=True, no_overlap=novel, distant=r['within_50kb']=='.', veto=bool(veto),
                      host=bool(row['cross']), registered=bool(aligned), check=status=='CHECK',
                      period=repeat, historical=bool(row['history']), quarantined=bool(row['quarantine']))
        for name, matches in paired_hits.items():
            events[name] = bool(matches)
            events[name+'_unblocked'] = bool(matches and not veto)
        for level in (r['arm'],r['tier'],'ALL'):
            for name,flag in events.items():
                counts[level,name] += int(flag)
        results.append([k,r['arm'],r['tier'],*(lengths[k,g] for g in TAXA),r['U'],r['R'],r['MARINA'],
                        int(novel),int(r['within_50kb']=='.'),*(joined(paired_hits[x]) for x in modes),
                        joined(aligned),joined(veto),len(row['cross']),pr.get('family','.'),
                        pr.get('p_adjusted','.'),pr.get('decision','.'),strict.get(k,{}).get('p_adjusted','.'),
                        int(repeat),joined(review),status])
    write(out/'evidence.tsv',('locus_id arm tier yak_bp ere_bp old_U old_R marina no_overlap beyond_50kb '
          'shared_ref shared_family strong_pair sensitive_pair named_pair registered veto crossing_refs '
          'profile_family adjusted_p profile_decision strict_adjusted_p periodic leads verdict').split(),results)
    write(out/'counts.tsv',['subset','statistic','loci'],[(*k,v) for k,v in sorted(counts.items())])


if __name__ == '__main__':
    score(*map(Path,sys.argv[1:]))
