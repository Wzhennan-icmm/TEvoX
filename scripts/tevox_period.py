#!/usr/bin/env python3
"""Stress-test short TE homology against phase-preserving repeat backgrounds.

Retains complete joint profiles and the original panel denominator. A surviving
statistical lead still needs independent provenance, flanks and polarity.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import math
import re
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import tevox_ultrashort as u
from tevox_relic import write

VERSION = '0.5.0-alpha.23'
LIMIT = 12
ELIGIBLE = ('UNAUDITED','HOMOLOGY_REVIEW')
CHECK = ('score reference strand qs qe rs runner_score runner_ref raw_runner_score '
         'raw_runner_ref veto_score veto_ref').split()
OBS = ('locus_id allele_sha256 n_groups group_max_lag group_max_agreement '
       'group_lags reference_lag reference_agreement reference_lags '
       'matched_lags two_unit_lags ref_sha256 diagnostic').split()
RANK = 'locus_id period orbit_capped cap draws ge'.split()
HEAD = ('locus_id panel size reference family original_p_adjusted original '
        'tested periods limiting_period observed_max_adjusted_p bound repeat_alert '
        'phase_test review_class three_unit disposition').split()


def table(path, expected=None):
    with path.open() as f:
        reader = csv.DictReader(f,delimiter='\t')
        if expected and reader.fieldnames!=expected:
            raise ValueError('unexpected columns in '+str(path))
        for r in reader:
            if None in r or not all(r.values()):
                raise ValueError('incomplete row in '+str(path))
            yield r


def source(folder):
    # Recompute the first hurdle; ignore any hand-edited summary.
    with TemporaryDirectory() as tmp:
        p = Path(tmp)
        shutil.copyfile(folder/'features.tsv',p/'features.tsv')
        u.replay(p)
        rows = list(table(p/'summary.tsv'))
    if rows[0]['profile']!='joint' or 'family' not in rows[0]:
        raise ValueError('need joint tevox-ultrashort --families output')
    return {r['locus_id']:r for r in rows}


def rate(seq,units=3):
    """Descriptive repeat flags. Inferential multiplicity is handled separately."""
    n = len(seq)
    if n<3 or set(seq)-set(u.BASES):
        return 0,0.,set()
    expected = sum(c*(c-1) for c in Counter(seq).values())/(n*(n-1))
    h = [(sum(x==y for x,y in zip(seq,seq[k:]))/(n-k),k)
         for k in range(1,min(LIMIT,n//units)+1)]
    highest,k = max(h,key=lambda t:(t[0],-t[1]))
    return k,round(highest,6),{k for a,k in h if a>=.65 and a-expected>=.25 and (units==3 or n-k>=12)}


def show(items):
    return ','.join(str(x) for x in sorted(items)) or '.'


def observe(key,data,ref,extra):
    # Collapse replicate assemblies first. Longest allele, with lexical tie
    # break, prevents counting correlated assemblies as independent groups.
    per_group = {}
    token = hashlib.sha256()
    for sample,(group,left,body,right) in sorted(data.items()):
        token.update(('\t'.join([sample,group,left,body,right])+'\n').encode())
        per_group[group] = max((len(body),body),per_group.get(group,(0,'')))
    metrics = [rate(b) for _,b in per_group.values()]
    lag,agree,_ = max(metrics,key=lambda x:(x[1],-x[0]))
    repeat = Counter(k for _,_,lags in metrics for k in lags)
    ref_lag,ref_score,ref_lags = rate(ref)
    shared = {k for k,n in repeat.items() if n>=2 or k in ref_lags}
    # A two-unit match cannot support the three-unit test. Mark it
    # separately as a conservative source of uncertainty.
    broader = Counter(k for _,b in per_group.values() for k in rate(b,2)[2])
    ref_broader = rate(ref,2)[2]
    short = {k for k,n in broader.items() if n>=2 or k in ref_broader}-shared
    return [key,token.hexdigest(),len(metrics),lag,agree,show(repeat),ref_lag,ref_score,
            show(ref_lags),show(shared),show(short),u.mo.digest(ref),int(extra)]


def orbit(weights,k,ceiling):
    """Count distinct score matrices, saturating above the reporting cap."""
    size = 1
    for j in range(k):
        total = 0
        for n in Counter(weights[j::k]).values():
            size *= math.comb(total+n,n)
            if size>=ceiling:
                return ceiling
            total += n
    return size


def seeds(key,k):
    return int(hashlib.sha256(f'period18:{key}:{k}'.encode()).hexdigest()[:8],16)


def budget(n):
    return min(65535,max(1023,32*n-1))


def plan(key,weights,n):
    return {k:orbit(weights,k,max(65536,20*n))
            for k in range(1,min(LIMIT,len(weights)//3)+1)}


def order(sizes,n):
    if not sizes or min(min(sizes.values()),budget(n)+1)<20*n:
        return []
    # Search the smallest orbits first. Preassign a separate seed to each
    # lag; evaluation order affects cost but never the all-periods criterion.
    return sorted(sizes,key=lambda k:(sizes[k],-k))


def scan(args,out,baseline):
    loci = u.mo.alleles(args.alleles)
    if baseline.keys()!=loci.keys() or not set(args.inspect)<=loci.keys():
        raise ValueError('panel or diagnostic ID mismatch')
    n = len(loci)
    blocked = set(args.exclude_refs.read_text().splitlines())
    members = u.membership(args.families,blocked)
    library = dict(u.fasta(args.library))
    if members.keys()!=library.keys() or not blocked<=library.keys():
        raise ValueError('inconsistent family or exclusion IDs')
    text = []
    for key,seq in library.items():
        r = members[key]
        if not seq or r['sha256']!=u.mo.digest(seq):
            raise ValueError('stale family digest at '+key)
        text.append(f"F {key} {int(key in blocked)} {seq} {r['number']} {int(r['strand']=='-')}")
    obs,plans = [],{}
    for key,r in baseline.items():
        data = loci[key]
        cols,w = u.profiles(data,False)
        if int(r['size'])!=len(w) or int(r['groups'])!=len({g for g,*_ in data.values()}):
            raise ValueError('inconsistent profile at '+key)
        seq = ''
        if r['reference']!='.':
            member = members[r['reference']]
            if (member['family']!=r['family'] or member['size']!=r['family_size'] or
                    r['family_strand']!=('+' if member['strand']==r['strand'] else '-')):
                raise ValueError('changed group at '+key)
            seq = library[r['reference']][int(r['rs']):int(r['re'])]
            if r['strand']=='-':
                seq = seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
            a,b = int(r['qs']),int(r['qe'])
            if (len(seq)!=b-a or u.support(cols[a:b],seq)!=int(r['aligned_groups']) or
                    u.mo.complexity(seq)!=float(r['entropy'])):
                raise ValueError('stale body evidence at '+key)
        extra = key in args.inspect
        obs.append(observe(key,data,seq,extra))
        sizes = plan(key,w,n) if extra or r['decision'] in ELIGIBLE else {}
        plans[key] = sizes
        todo = order(sizes,n)
        vals = [key,len(w),budget(n),20*n,len(todo)]
        vals.extend(x for c in w for x in c)
        vals.extend(x for k in todo for x in (k,seeds(key,k)))
        text.append('Q '+' '.join(map(str,vals)))
    scanner = args.scanner
    if not scanner:
        root = Path(__file__).resolve().parent
        candidates = [root/'tevox-period-scan',root.parent/'build/tevox-period-scan']
        scanner = next((s for s in candidates if s.is_file()),'tevox-period-scan')
    output = subprocess.check_output([scanner],input='\n'.join(text)+'\n',text=True)
    measured = {}
    seen = set()
    for line in output.splitlines():
        kind,key,*f = line.split()
        if kind=='H' and key not in seen:
            if f!=[baseline[key][name] for name in CHECK]:
                raise ValueError('changed winner or competition at '+key)
            seen.add(key)
        elif kind=='P' and len(f)==3 and int(f[0]) in plans[key]:
            k = int(f[0])
            if (key,k) in measured:
                raise ValueError('duplicate period')
            measured[key,k] = f[1:]
        else:
            raise ValueError('malformed helper output')
    if seen!=set(baseline):
        raise ValueError('incomplete helper output')
    ranks = [[key,k,size,budget(n),*measured.get((key,k),('.','.'))]
             for key,periods in plans.items() for k,size in periods.items()]
    write(out/'observations.tsv',OBS,obs)
    write(out/'periods.tsv',RANK,ranks)


def check_observation(r,row):
    for field in ('allele_sha256','ref_sha256'):
        if not re.fullmatch('[0-9a-f]{64}',r[field]):
            raise ValueError('bad observation digest')
    if int(r['n_groups'])!=int(row['groups']):
        raise ValueError('changed group count')
    for feature in ('reference','group_max'):
        if (not 0<=int(r[feature+'_lag'])<=LIMIT or
                not 0<=float(r[feature+'_agreement'])<=1):
            raise ValueError('invalid lag summary')
    lags = {}
    for field in ('group_lags','reference_lags','matched_lags','two_unit_lags'):
        values = set() if r[field]=='.' else set(map(int,r[field].split(',')))
        if show(values)!=r[field] or any(k<1 or k>LIMIT for k in values):
            raise ValueError('invalid lag set')
        lags[field] = values
    if (not lags['matched_lags']<=lags['group_lags'] or
            lags['matched_lags'] & lags['two_unit_lags']):
        raise ValueError('inconsistent repeat annotation')


def evaluate(key,row,ranks,obs,n):
    risk = obs['matched_lags']!='.'
    size = int(row['size'])
    diagnostic = obs['diagnostic']=='1'
    lead = row['decision'] in ELIGIBLE
    tested = []
    expected = set(range(1,min(LIMIT,size//3)+1)) if lead or diagnostic else set()
    if set(ranks)!=expected or obs['diagnostic'] not in ('0','1'):
        raise ValueError('incomplete period set at '+key)
    sizes = {}
    for k,r in ranks.items():
        sizes[k] = int(r['orbit_capped'])
        if not 1<=sizes[k]<=max(65536,20*n) or int(r['cap'])!=budget(n):
            raise ValueError('bad orbit or cap at '+key)
    todo = order(sizes,n)
    stopped = False
    for k in todo:
        r = ranks[k]
        if stopped:
            continue
        t,ge = int(r['draws']),int(r['ge'])
        if ge not in (0,1) or not 1<=t<=budget(n) or (not ge and t!=budget(n)):
            raise ValueError('bad stopping rule at '+key)
        denom = t+1-ge
        tested.append((denom,k))
        stopped = denom<20*n
    done = {k for _,k in tested}
    if any(r['draws']!='.' or r['ge']!='.' for k,r in ranks.items() if k not in done):
        raise ValueError('unexpected draws at '+key)
    if not (lead or diagnostic):
        test = 'NOT_TESTED'
    elif not todo:
        test = 'UNDERPOWERED'
    elif stopped:
        test = 'COMPATIBLE'
    else:
        test = 'RESIDUAL'
    if tested:
        denominator,k = min(tested)
        adj = f'{min(1,n/denominator):.9g}'
        bound = 'COMPLETE' if len(tested)==len(sizes) else 'LOWER'
    else:
        adj = bound = '.'
        k = min(sizes,key=sizes.get) if sizes else '.'
    if not lead:
        result = 'UPSTREAM_STOP'
    elif test=='UNDERPOWERED':
        result = 'UNDERPOWERED'
    elif test=='COMPATIBLE':
        result = 'REPEAT_COMPATIBLE'
    elif risk:
        result = 'REPEAT_REVIEW'
    elif any(row[x].lower().endswith('#unknown') for x in ('family','reference')):
        result = 'UNCLASSIFIED'
    elif row['decision']=='UNAUDITED':
        result = 'UNAUDITED'
    else:
        result = 'RESIDUAL_REVIEW'
    guarded = result
    if obs['two_unit_lags']!='.' and result in ('RESIDUAL_REVIEW','UNAUDITED'):
        guarded = 'SHORT_REPEAT_REVIEW'
    review_class = guarded
    if guarded in ('SHORT_REPEAT_REVIEW','REPEAT_REVIEW','REPEAT_COMPATIBLE','UNDERPOWERED'):
        review_class = 'REPEAT_UNRESOLVED'
    return [key,n,size,row['reference'],row['family'],row['p_adjusted'],row['decision'],
            len(tested),len(sizes),k,adj,bound,int(risk),test,review_class,result,guarded]


def replay(out,baseline):
    obs = list(table(out/'observations.tsv',OBS))
    if [r['locus_id'] for r in obs]!=list(baseline):
        raise ValueError('observation keys differ from original panel')
    for r in obs:
        check_observation(r,baseline[r['locus_id']])
    ranks = defaultdict(dict)
    for r in table(out/'periods.tsv',RANK):
        key,k = r['locus_id'],int(r['period'])
        if key not in baseline or k in ranks[key]:
            raise ValueError('duplicate or unexpected rank')
        ranks[key][k] = r
    rows = [evaluate(k,baseline[k],ranks[k],r,len(obs)) for k,r in zip(baseline,obs)]
    write(out/'summary.tsv',HEAD,rows)
    return Counter(r[-1] for r in rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--alleles',type=Path,help='exact oriented allele panel used by tevox-ultrashort')
    p.add_argument('--library',type=Path,help='same FASTA, including all excluded references')
    p.add_argument('--exclude-refs',type=Path,help='same blocked IDs, one per line')
    p.add_argument('--families',type=Path,help='matching tevox-families members.tsv')
    p.add_argument('--ultrashort',type=Path,help='complete tevox-ultrashort joint family search directory')
    p.add_argument('--inspect',action='append',default=[],help='also test a stopped locus diagnostically')
    p.add_argument('--scanner',type=Path,help='tevox-period-scan executable')
    p.add_argument('--replay',type=Path,help='rescore archived features only')
    p.add_argument('--output',required=True,type=Path,help='new output directory')
    args = p.parse_args()
    raw = args.alleles,args.library,args.exclude_refs,args.families,args.ultrashort
    if (args.replay and any((*raw,args.inspect,args.scanner))) or (not args.replay and not all(raw)):
        p.error('use --replay alone or provide all five live inputs')
    try:
        if args.output.exists():
            raise ValueError('use a new output directory')
        args.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            out = Path(tmp)/'output'
            out.mkdir()
            shutil.copyfile((args.replay or args.ultrashort)/'features.tsv',out/'features.tsv')
            baseline = source(out)
            if args.replay:
                for name in ('observations.tsv','periods.tsv'):
                    shutil.copyfile(args.replay/name,out/name)
            else:
                scan(args,out,baseline)
            counts = replay(out,baseline)
            out.rename(args.output)
            print('Conditional review only.',dict(counts))
    except (OSError,KeyError,ValueError,TypeError,subprocess.CalledProcessError) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()
