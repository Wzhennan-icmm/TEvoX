#!/usr/bin/env python3
"""Compare coupled and separate insertion breakpoints on pre-oriented orthologous windows.

The first short sample by name supplies reporting coordinates. Refit after
holding out each comparator, changing the substitution/gap scores and
balancing closely related groups. An alignment fit cannot polarize an event.
"""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from math import factorial
from pathlib import Path
import shutil
from typing import NamedTuple

VERSION = '0.5.0-alpha.19'
INPUT = 'sample role group contig origin strand start end sequence'.split()
META = INPUT[:-1]+['length','sha256','flank','radius']
FEATURES = ('model omitted pivot cut report_cut projected carrier left_score right_score '
            'starts ends min_score target_TA both_TA micro_left micro_right').split()
FITS = ('model omitted pivot best_cut report_cut score separate_score loss next_margin '
        'within_one_substitution alternative_cuts status').split()
BOUNDS = ('model omitted pivot cut report_cut carrier starts ends target_TA both_TA '
          'micro_left micro_right delta').split()
# A gap of length n costs open + (n-1) * extend.
MODELS = {'base':(2,-3,6,1), 'mild':(2,-2,5,1), 'strict':(2,-4,8,2),
          'balanced':(2,-3,6,1)}


def write(path, fields, rows):
    with path.open('w', newline='') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(fields)
        w.writerows(rows)


def load(path, fields):
    with path.open(newline='') as f:
        table = csv.DictReader(f,delimiter='\t')
        if table.fieldnames!=fields:
            raise ValueError('unexpected columns in '+str(path))
        for r in table:
            if None in r or any(not x or x.strip()!=x for x in r.values()):
                raise ValueError('missing or malformed field')
            yield r


class Window(NamedTuple):
    name: str
    role: str
    group: str
    contig: str
    origin: int
    strand: str
    start: int
    end: int
    dna: str

    def coordinate(self,offset):
        return self.origin+(offset if self.strand=='+' else len(self.dna)-offset)


def windows(path, flank, radius):
    if not (8<=radius<=100 and radius+40<=flank<=500):
        raise ValueError('require radius 8..100 and radius+40 <= flank <= 500')
    samples = {}
    for r in load(path, INPUT):
        k,role,g,c,s,z,a,b,dna = (r[x] for x in INPUT)
        a,b,s = int(a),int(b),int(s)
        dna = dna.upper()
        if (k in samples or k=='.' or any(ch in k for ch in ',:;= ') or
                role not in ('long','short') or z not in ('+','-') or s<0 or
                (role=='short' and a!=b) or (role=='long' and b-a<=2*radius) or
                a-s<flank or s+len(dna)-b<flank or set(dna)-set('ACGT')):
            raise ValueError('invalid window or insufficient context at '+k)
        a,b = (a-s,b-s) if z=='+' else (s+len(dna)-b,s+len(dna)-a)
        samples[k] = Window(k,role,g,c,s,z,a,b,dna)
    for role in ('long','short'):
        selected = [w for w in samples.values() if w.role==role]
        if len({w.group for w in selected})<2 or len(selected)>8:
            raise ValueError('need at least two distinct groups and at most eight '+role+' windows')
        if role=='long' and len(selected)!=len({w.group for w in selected}):
            raise ValueError('use one carrier per long group')
    return samples


def side(a,b,flank,radius,params):
    """Affine semiglobal DP. Save only scores ending with a paired base.

    The distal end is free on one side. The proximal end must consume
    both sequences, preventing a free deletion across the tested junction.
    """
    match,mismatch,opening,extend = params
    n = flank+radius
    if len(a)!=n or len(b)!=n:
        raise ValueError('truncated flank')
    lo = flank-radius
    prev = [0]*(n+1)
    vertical = [-10**8]*(n+1)
    band = []
    for i,c in enumerate(a,1):
        curr = [0]*(n+1)
        row = []
        horizontal = -10**8
        for j,d in enumerate(b,1):
            diag = prev[j-1]+(match if c==d else mismatch)
            horizontal = max(horizontal-extend,curr[j-1]-opening)
            vertical[j] = max(vertical[j]-extend,prev[j]-opening)
            curr[j] = max(diag,horizontal,vertical[j])
            if i>=lo and j>=lo:
                row.append(diag)
        if row:
            band.append(row)
        prev = curr
    return list(zip(*band))


def profile(a,b,flank,radius,params):
    l = side(a.dna[a.start-flank:a.start+radius], b.dna[b.start-flank:b.start+radius],
             flank,radius,params)
    r = side(a.dna[a.end-radius:a.end+flank][::-1], b.dna[b.end-radius:b.end+flank][::-1],
             flank,radius,params)
    return [(x,y[::-1]) for x,y in zip(l,r[::-1])]


def transfer(p):
    """Require a unique mutually unambiguous paired cut on an optimal host path."""
    costs = [[x+y for x,y in zip(a,b)] for a,b in p]
    peak = max(map(max,costs))
    pairs = [(i,j) for i,row in enumerate(costs) for j,x in enumerate(row) if x==peak]
    first = Counter(i for i,j in pairs)
    second = Counter(j for i,j in pairs)
    return {i:j for i,j in pairs if first[i]==second[j]==1}


def ta(dna,x):
    # There are three ways for the cut to partition the two putative bases.
    return {s for s in (0,1,2) if dna[x-s:x-s+2]=='TA'}


def shared_bases(dna,i,j,direction):
    """Maximum exact local slide of the long gap, capped at 20 bases."""
    if direction==-1:
        i-=1
        j-=1
    for n in range(20):
        if dna[i]!=dna[j]:
            return n
        i+=direction
        j+=direction
    return 20


def show(numbers):
    return ','.join(map(str,sorted(set(numbers)))) or '.'


def evidence(samples,flank,radius):
    longs = sorted(w.name for w in samples.values() if w.role=='long')
    shorts = sorted(w.name for w in samples.values() if w.role=='short')
    axis = range(2*radius+1)
    # Score only these three grids. The group-balanced arm reuses base.
    for model in ['base','mild','strict']:
        params = MODELS[model]
        scores = {(k,t):profile(samples[k],samples[t],flank,radius,params)
                  for k in longs for t in shorts}
        bridges = {}
        for i,k in enumerate(shorts):
            bridges[k,k] = {x:x for x in axis}
            for t in shorts[i+1:]:
                links = transfer(profile(samples[t],samples[k],flank,radius,params))
                bridges[k,t] = links
                bridges[t,k] = {v:u for u,v in links.items()}
        runs = [(model,'.')]
        if model=='base':
            runs.append(('balanced','.'))
            if len(shorts)>=3:
                runs.extend((model,t) for t in shorts)
        for name,omit in runs:
            hosts = [t for t in shorts if t!=omit]
            pivot = hosts[0]
            # If the axis sample is held out it cannot affect cut selection.
            # Its projected coordinate is used for display only.
            groups = Counter(samples[t].group for t in hosts)
            divisor = factorial(max(groups.values()))
            weights = {t:divisor//groups[samples[t].group] if name=='balanced' else 1 for t in hosts}
            for x in axis:
                if any(x not in bridges[pivot,t] for t in hosts):
                    continue
                points = {t:bridges[pivot,t][x] for t in hosts}
                cut = samples[pivot].coordinate(samples[pivot].start+x-radius)
                back = bridges[pivot,shorts[0]].get(x)
                report = '.' if back is None else samples[shorts[0]].coordinate(samples[shorts[0]].start+back-radius)
                raw = {t:samples[t].start+u-radius for t,u in points.items()}
                ta_pos = set.intersection(*(ta(samples[t].dna,j) for t,j in raw.items()))
                mapped = ','.join(t+':'+str(samples[t].coordinate(j)) for t,j in raw.items())
                for k in longs:
                    w = samples[k]
                    values = []
                    offsets = []
                    weakest = 10**8
                    for h in (0,1):
                        fit = {t:scores[k,t][u][h] for t,u in points.items()}
                        sums = [sum(weights[t]*fit[t][i] for t in hosts) for i in axis]
                        peak = max(sums)
                        winners = [i for i,v in enumerate(sums) if v==peak]
                        values.append(peak)
                        offsets.append([(w.start if h==0 else w.end)+i-radius for i in winners])
                        weakest = min(weakest,min(fit[t][i] for i in winners for t in hosts))
                    left,right = offsets
                    a,b = (left,right) if w.strand=='+' else (right,left)
                    exact = any(ta_pos & ta(w.dna,i) & ta(w.dna,j) for i in left for j in right)
                    micro = [max(shared_bases(w.dna,i,j,d) for i in left for j in right) for d in (-1,1)]
                    yield (name,omit,pivot,cut,report,mapped,k,*values,
                           show(map(w.coordinate,a)),show(map(w.coordinate,b)),weakest,
                           int(bool(ta_pos)),int(exact),*micro)


def generate(path,out,flank,radius):
    samples = windows(path,flank,radius)
    def info(w):
        a,b = sorted((w.coordinate(w.start),w.coordinate(w.end)))
        return (w.name,w.role,w.group,w.contig,w.origin,w.strand,a,b,len(w.dna),
                sha256(w.dna.encode()).hexdigest(),flank,radius)
    write(out/'windows.tsv',META,[info(samples[k]) for k in sorted(samples)])
    write(out/'features.tsv',FEATURES,evidence(samples,flank,radius))


def indices(x):
    values = [int(v) for v in x.split(',')]
    if values!=sorted(set(values)):
        raise ValueError('invalid coordinate set')
    return values


def score(out):
    samples = {}
    radii = set()
    for r in load(out/'windows.tsv',META):
        k = r['sample']
        if k in samples or r['role'] not in ('long','short') or r['strand'] not in ('+','-'):
            raise ValueError('inconsistent metadata')
        samples[k] = r
        radii.add((int(r['flank']),int(r['radius'])))
    if len(radii)!=1:
        raise ValueError('missing or mixed coordinate settings')
    flank,radius = radii.pop()
    if not (8<=radius<=100 and radius+40<=flank<=500):
        raise ValueError('invalid search region')
    longs = sorted(k for k,r in samples.items() if r['role']=='long')
    shorts = sorted(k for k,r in samples.items() if r['role']=='short')
    if min(len(longs),len(shorts))<2 or max(len(longs),len(shorts))>8:
        raise ValueError('incomplete sample set')
    refits = [(m,'.') for m in MODELS]
    if len(shorts)>=3:
        refits.extend(('base',t) for t in shorts)
    data = {k:defaultdict(dict) for k in refits}
    for r in load(out/'features.tsv',FEATURES):
        model,omit = r['model'],r['omitted']
        k = r['carrier']
        x = int(r['cut'])
        pivot = next(t for t in shorts if t!=omit)
        if ((model,omit) not in data or r['pivot']!=pivot or k not in longs or
                abs(x-int(samples[pivot]['start']))>radius):
            raise ValueError('invalid feature key')
        arm = data[model,omit][x]
        if k in arm:
            raise ValueError('duplicate carrier score')
        a = samples[k]
        for field,column in (('start','starts'),('end','ends')):
            if any(abs(i-int(a[field]))>radius for i in indices(r[column])):
                raise ValueError('invalid breakpoint')
        for field in ('target_TA','both_TA'):
            if r[field] not in ('0','1'):
                raise ValueError('invalid TA feature')
        if int(r['both_TA'])>int(r['target_TA']):
            raise ValueError('inconsistent TA feature')
        if any(not 0<=int(r[key])<=20 for key in ('micro_left','micro_right')):
            raise ValueError('invalid microhomology')
        hosts = {name:int(coord) for name,coord in (p.split(':') for p in r['projected'].split(','))}
        if (hosts.keys()!=set(shorts)-{omit} or hosts[pivot]!=x or
                any(abs(n-int(samples[t]['start']))>radius for t,n in hosts.items()) or
                (shorts[0] in hosts and r['report_cut']!=str(hosts[shorts[0]]))):
            raise ValueError('inconsistent short positions')
        r['score'] = int(r['left_score'])+int(r['right_score'])
        arm[k] = r
    fits, bounds, profiles, replacements, solo_bounds = [],[],[],[],[]
    for (model,omit),grid in data.items():
        hosts = [t for t in shorts if t!=omit]
        pivot = hosts[0]
        if not grid:
            fits.append([model,omit,pivot]+['.']*(len(FITS)-4)+['NO_TRANSFER'])
            continue
        if any(sorted(v)!=longs or len({(r['projected'],r['report_cut'],r['target_TA'])
                  for r in v.values()})!=1 for v in grid.values()):
            raise ValueError('incomplete cut comparison')
        groups = Counter(samples[t]['group'] for t in hosts)
        total = (factorial(max(groups.values()))*len(groups) if model=='balanced' else len(hosts))
        match,mismatch,_,_ = MODELS[model]
        budget = (match-mismatch)*total
        peak = {k:max(v[k]['score'] for v in grid.values()) for k in longs}
        solo = sum(peak.values())
        coupled = {i:sum(r['score'] for r in v.values()) for i,v in grid.items()}
        best = max(coupled.values())
        winners = sorted(i for i,v in coupled.items() if v==best)
        near = [i for i,v in coupled.items() if best-v<=budget]
        margins = sorted(coupled.values(),reverse=True)
        margin = margins[0]-margins[1] if len(margins)>1 else '.'
        options = []
        for k in longs:
            points = show(i for i,v in grid.items() if v[k]['score']==peak[k])
            options.append(k+':'+points)
            for i,v in sorted(grid.items()):
                h = v[k]
                if h['score']==peak[k]:
                    solo_bounds.append((model,omit,pivot,i,h['report_cut'],k,h['starts'],h['ends'],
                                        h['target_TA'],h['both_TA'],h['micro_left'],h['micro_right'],0))
        # Sensitivity analysis for a concomitant loss of up to 20 short bases.
        # Branch sharing is unknown. Show both the raw fit and the effect of
        # charging a single event (one open and length-dependent extension).
        direction = 1 if samples[pivot]['strand']=='+' else -1
        for length in range(1,min(20,radius)+1):
            attempts = {}
            for i,v in grid.items():
                j = i+length*direction
                if j not in grid:
                    continue
                # Exclude ambiguous host gaps inside the proposed replacement.
                if any(i+x*direction not in grid for x in range(1,length)):
                    continue
                first = dict(tag.split(':') for tag in v[longs[0]]['projected'].split(','))
                last = dict(tag.split(':') for tag in grid[j][longs[0]]['projected'].split(','))
                if any((int(last[t])-int(first[t]))*(1 if samples[t]['strand']=='+' else -1)!=length
                       for t in hosts):
                    continue
                attempts[i,j] = sum(int(v[k]['left_score'])+int(grid[j][k]['right_score']) for k in longs)
            if attempts:
                gain = max(attempts.values())-best
                fee = MODELS[model][2]+(length-1)*MODELS[model][3]
                for (i,j),value in sorted(attempts.items()):
                    if value==best+gain:
                        replacements.append((model,omit,pivot,min(i,j),max(i,j),length,value,gain,fee,gain-fee))
        calls = []
        flags = set()
        for i,v in sorted(grid.items()):
            r = v[longs[0]]
            profiles.append((model,omit,pivot,i,r['report_cut'],r['projected'],coupled[i],best-coupled[i],
                             max(peak[k]-v[k]['score'] for k in longs)))
            if i not in winners:
                continue
            calls.append(r['report_cut'])
            hosts_map = {t:int(x) for t,x in (tag.split(':') for tag in r['projected'].split(','))}
            if any(abs(q-int(samples[t]['start']))==radius for t,q in hosts_map.items()):
                flags.add('EDGE')
            for k in longs:
                h = v[k]
                for col in ('start','end'):
                    positions = indices(h[col+'s'])
                    if len(positions)>1:
                        flags.add('TIED_ENDS')
                    if any(abs(x-int(samples[k][col]))==radius for x in positions):
                        flags.add('EDGE')
                # Require nontrivial support on both arms against every comparator.
                if int(h['min_score'])*5 < match*(flank-radius):
                    flags.add('WEAK_FLANK')
                bounds.append((model,omit,pivot,i,h['report_cut'],k,h['starts'],h['ends'],h['target_TA'],
                               h['both_TA'],h['micro_left'],h['micro_right'],peak[k]-h['score']))
        if len(winners)>1:
            flags.add('TIED_CUT')
        if len(grid)<3:
            flags.add('FEW_CUTS')
        if solo>best:
            agree = any(all(peak[k]-v[k]['score']<=budget for k in longs) for v in grid.values())
            flags.add('CONSTRAINED_ONLY' if agree else 'DISCORDANT_CUTS')
        fits.append((model,omit,pivot,show(winners),','.join(calls),best,solo,solo-best,margin,
                     show(near),';'.join(options),','.join(sorted(flags)) or 'COMMON_OPTIMUM'))
    write(out/'fits.tsv',FITS,fits)
    write(out/'bounds.tsv',BOUNDS,bounds)
    write(out/'separate.tsv',BOUNDS,solo_bounds)
    write(out/'replacement.tsv',('model omitted pivot start end span score gain single_gap_cost '
                                 'gain_after_one_gap').split(),replacements)
    write(out/'profiles.tsv','model omitted pivot cut report_cut projected score deficit max_carrier_loss'.split(),profiles)
    return fits[0][-1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument('--windows',type=Path,help='one locus, columns '+' '.join(INPUT))
    modes.add_argument('--replay',type=Path,help='score an existing windows.tsv and features.tsv pair')
    parser.add_argument('--flank',type=int,help='context per arm, default 200')
    parser.add_argument('--radius',type=int,help='maximum breakpoint refinement, default 42')
    parser.add_argument('--output',type=Path,required=True,help='fresh output directory')
    args = parser.parse_args()
    if args.replay and (args.flank is not None or args.radius is not None):
        parser.error('cannot change window settings in replay')
    try:
        args.output.mkdir(parents=True)
        if args.windows:
            generate(args.windows,args.output,200 if args.flank is None else args.flank,
                     42 if args.radius is None else args.radius)
        else:
            for name in ('windows.tsv','features.tsv'):
                shutil.copyfile(args.replay/name,args.output/name)
        print('Breakpoint comparison',score(args.output))
    except (OSError,KeyError,ValueError,csv.Error) as e:
        parser.error(str(e))


if __name__=='__main__':
    main()
