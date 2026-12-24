#!/usr/bin/env python3
"""Fit rooted ingroup trees using concordant outgroups and one vote per locus."""
import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from html import escape
import json
from pathlib import Path
import random
import re
from tempfile import TemporaryDirectory

from tevox_compatibility import _rooted, _insertion_pattern, _maxima

VERSION = '0.5.0-alpha.21'
MINIMUM = 3
SAFE = re.compile(r'[A-Za-z0-9_.-]+')


def table(path, columns=None):
    with path.open('r', encoding='utf-8-sig', newline='') as stream:
        reader = csv.reader(stream, delimiter='\t')
        header = next(reader, [])
        if (not header or len(set(header)) != len(header) or '' in header
                or (columns and header != columns)):
            raise ValueError(f'invalid header in {path}, expected {columns}')
        if not columns:
            yield header
        for row in reader:
            if len(row) != len(header) or any(not v or v != v.strip() for v in row):
                raise ValueError(f'invalid row in {path} at line {reader.line_num}')
            yield row


def write(path, header, rows):
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def labels(path, fields):
    result = {}
    for name, value in table(path, fields):
        if name in result or not SAFE.fullmatch(value) or value in ('.','-'):
            raise ValueError(f'invalid or duplicate assignment for {name} in {path}')
        result[name] = value
    return result


def from_calls(paths, calls, outer, bridges=None):
    """Join tevox-locate output to the exact ingroup template panel."""
    observed, points = defaultdict(dict), defaultdict(dict)
    inner = set()
    inputs = [(p,False) for p in paths]
    if bridges:
        inputs.append((bridges,True))
    inputs.append((calls,True))
    for path, external in inputs:
        reader = table(path)
        header = next(reader)
        required = {'locus_id','genome_id','contig','start','end'}
        if external:
            required.update(('state','sources'))
        if not required <= set(header):
            raise ValueError(f'missing allele or placement columns in {path}')
        for fields in reader:
            row = dict(zip(header,fields))
            if row.get('mask','.') != '.':
                continue
            k,g = row['locus_id'],row['genome_id']
            a,b = int(row['start']),int(row['end'])
            if (external != (g in outer) or g in observed[k] or not SAFE.fullmatch(k)
                    or not SAFE.fullmatch(g) or not 0 <= a <= b or row['contig'] in ('.','?')):
                raise ValueError(f'unexpected template or duplicate position for {k}/{g}')
            if external:
                if bridges and row.get('intermediates','.')!='.':
                    mids = set(row['intermediates'].split(','))
                    if path==bridges or not mids <= observed[k].keys() & outer.keys():
                        raise ValueError('nested or missing intermediate at '+k)
                if (row.get('method') in ('MIXED','BRIDGE') and
                        row.get('intermediates','.')=='.'):
                    raise ValueError('missing bridge dependency at '+k)
                sources = row['sources'].split(',')
                if (len(set(sources)) < 2 or len(sources) != len(set(sources))
                        or not set(sources) <= observed[k].keys()-outer.keys()
                        or not any(observed[k][src] == str(int(b>a)) for src in sources)
                        or row['state'] != ('F' if b > a else 'J')):
                    raise ValueError(f'inconsistent source panel or allele for {k}/{g}')
            else:
                inner.add(g)
            observed[k][g] = str(int(b>a))
            points[k][g] = row['contig'],a,b
    inner = tuple(sorted(inner))
    matrix = {k:{g:row.get(g,'?') for g in (*inner,*outer)} for k,row in observed.items()}
    for k,row in matrix.items():
        if not {'0','1'} <= {row[g] for g in inner}:
            raise ValueError('missing template state at '+k)
    return inner, matrix, points


def from_matrix(args, outer):
    reader = table(args.matrix)
    label, *taxa = next(reader)
    if (label != 'locus_id' or not set(outer) <= set(taxa)
            or not all(SAFE.fullmatch(t) for t in taxa)):
        raise ValueError('expected locus_id and safe taxon names including all outgroups')
    inner = tuple(sorted(set(taxa)-outer.keys()))
    matrix = {}
    for lid, *states in reader:
        if lid in matrix or set(states)-{'0','1','?'} or not SAFE.fullmatch(lid):
            raise ValueError('invalid or duplicate locus '+lid)
        matrix[lid] = dict(zip(taxa, states))
    if not matrix:
        raise ValueError('empty matrix')
    points = defaultdict(dict)
    for k, g, c, start, end in table(args.positions,
                                    ['locus_id','genome_id','contig','start','end']):
        a, b = int(start), int(end)
        if (k not in matrix or g in points[k] or matrix[k].get(g,'?') == '?'
                or not 0 <= a <= b or c in ('.','?')):
            raise ValueError(f'invalid or duplicate position for {k}/{g}')
        points[k][g] = c,a,b
    for k, calls in matrix.items():
        if set(points[k]) != {g for g,s in calls.items() if s != '?'}:
            raise ValueError('incomplete positions for '+k)
    return inner, matrix, points


def load(args):
    outer = labels(args.outgroups, ['genome_id','group_id'])
    bridges = getattr(args,'bridges',None)
    if args.matrix:
        if not args.positions or getattr(args, 'calls', None) or bridges:
            raise ValueError('matrix mode needs positions and no external calls file')
        inner, matrix, points = from_matrix(args,outer)
    else:
        if not args.calls or args.positions or args.mode != 'indel':
            raise ValueError('direct template input requires --calls, --mode indel and no --positions')
        inner, matrix, points = from_calls(args.templates,args.calls,outer,bridges)
    if not 3 <= len(inner) <= 7:
        raise ValueError('need 3 to 7 ingroup genomes')
    if not 1 <= args.min_groups <= len(set(outer.values())):
        raise ValueError('invalid minimum number of outgroup groups')
    seen = set()
    for lid in matrix:
        signature = tuple((g,points[lid][g]) for g in inner if g in points[lid])
        if signature and signature in seen:
            raise ValueError('duplicate ingroup placement at '+lid)
        seen.add(signature)
    families = {}
    if args.mode == 'insertion':
        if not args.families:
            raise ValueError('insertion mode requires a curated family table')
        values = labels(args.families, ['locus_id','family'])
        families = {k: re.sub(r'(?:_I(?:-INT)?|_LTR|-INT)$','',v.upper()) for k,v in values.items()}
        if (families.keys() != matrix.keys() or
                any(v in {'','UNKNOWN','NA','OTHER','UNCLASSIFIED','AMBIGUOUS','MIXED','NONE'} for v in families.values())):
            raise ValueError('need one identified family per insertion')
    elif args.families:
        raise ValueError('family labels are only for insertions')
    exclusions = defaultdict(set)
    if args.drops:
        for k, tag in table(args.drops, ['locus_id','drop_id']):
            if k not in matrix or not SAFE.fullmatch(tag) or k in exclusions[tag]:
                raise ValueError('invalid or duplicate deletion for '+k)
            exclusions[tag].add(k)
    return inner, outer, matrix, points, families, exclusions


def read_dependencies(args, matrix, outer):
    """A bridged observation can veto polarity but cannot raise its quorum."""
    path = getattr(args,'dependencies',None)
    if path and not args.matrix:
        raise ValueError('direct mode reads intermediates from the calls table')
    fields = ['locus_id','genome_id','intermediates']
    if path:
        data = table(path, fields)
    elif not args.matrix:
        records = table(args.calls)
        header = next(records)
        if 'intermediates' not in header:
            return {}
        cols = [header.index(k) for k in fields]
        data = ([row[i] for i in cols] for row in records
                if ('mask' not in header or row[header.index('mask')]=='.')
                and row[cols[2]]!='.')
    else:
        return {}
    dependencies = defaultdict(dict)
    for lid,g,values in data:
        sources = values.split(',')
        if (lid not in matrix or g not in outer or matrix[lid][g]=='?'
                or g in dependencies[lid] or g in sources
                or not set(sources)<=outer.keys() or len(set(sources))!=len(sources)):
            raise ValueError('invalid bridge dependency at '+lid+'/'+g)
        dependencies[lid][g] = set(sources)
    for lid, records in dependencies.items():
        # Accept either immediate edges or an already expanded ancestry.
        # Compute closure before any leave-one-group-out polarization.
        pending = set(records)
        while pending:
            ready = {g for g in pending if not records[g] & pending}
            if not ready:
                raise ValueError('cyclic dependency at '+lid)
            for g in ready:
                for parent in tuple(records[g]):
                    records[g].update(records.get(parent, ()))
            pending.difference_update(ready)
    return dict(dependencies)


def polarize(calls, inner, outer, minimum, mode, omit=None, dependencies=None):
    """Apply a group quorum and a veto for conflict within or between groups."""
    groups = defaultdict(set)
    independent = set()
    dependencies = dependencies or {}
    for genome, group in outer.items():
        if group != omit and calls[genome] != '?':
            if omit is not None and any(outer[g]==omit for g in dependencies.get(genome,())):
                continue
            groups[calls[genome]].add(group)
            if genome not in dependencies:
                independent.add(group)
    zero, one = groups['0'], groups['1']
    if zero and one:
        return 'conflict', None, zero, one
    if len(independent) < minimum:
        return 'insufficient', None, zero, one
    if mode == 'insertion' and one:
        return 'ancestral_presence', None, zero, one
    pattern = ''.join(calls[g] for g in inner)
    if one:
        pattern = pattern.translate(str.maketrans('01','10'))
    if pattern.count('1') < 2 or '0' not in pattern:
        return 'uninformative', None, zero, one
    return 'used', pattern, zero, one


@lru_cache(maxsize=2048)
def common_edges(n, winners):
    """Return the union and intersection of clade masks over all winners."""
    _, owners = _rooted(n)
    union = common = 0
    for clade, trees in enumerate(owners):
        present = trees & winners
        if present:
            union |= 1 << clade
            if present == winners:
                common |= 1 << clade
    return union, common


def fit(n, counts):
    """Maximize compatible loci. Count only IDs uniquely placed on every optimum."""
    trees = _rooted(n)[0]
    votes = [(_insertion_pattern(p)[1], count) for p, count in counts.items()]
    winners, best = _maxima(len(trees), votes)
    union, common = common_edges(n, winners)
    supported = Counter()
    placement = {}
    for p, count in counts.items():
        mask = _insertion_pattern(p)[0] & union
        if mask & common and not mask & (mask-1):
            edge = mask.bit_length()-1
            placement[p] = edge
            supported[edge] += count
    return supported, placement, dict(optima=bin(winners).count('1'), compatible=best,
                                      loci=sum(counts.values()), consensus=common)


def linkage(ids, positions, distance):
    """Transitive linkage in any sampled genome, including observed junctions."""
    parent = {k:k for k in ids}

    def root(k):
        while k != parent[k]:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    tracks = defaultdict(list)
    for k in ids:
        for g, (c,a,b) in positions[k].items():
            tracks[g,c].append((a,b,k))
    for intervals in tracks.values():
        reach, last = -1, None
        for a,b,k in sorted(intervals):
            if last is not None and a <= reach+distance:
                parent[root(k)] = root(last)
            if b > reach:
                reach, last = b,k
    blocks = defaultdict(list)
    for k in sorted(ids):
        blocks[root(k)].append(k)
    return sorted(blocks.values())


def resample(n, patterns, units, reps, seed):
    rng = random.Random(seed)
    groups = [[patterns[lid] for lid in block] for block in units]
    success = Counter()
    for _ in range(reps if groups else 0):
        sample = Counter(p for unit in rng.choices(groups, k=len(groups)) for p in unit)
        unique, _, _ = fit(n, sample)
        success.update(edge for edge, count in unique.items() if count >= MINIMUM)
    return {k:v*100/reps for k,v in success.items()}


def clade(inner, edge):
    return ','.join(g for i,g in enumerate(inner) if edge & (1 << i))


def join(values):
    return ','.join(sorted(values)) or '.'


def analyze(inner, outer, matrix, points, families, drops, args, dependencies=None):
    dependencies = dependencies or {}
    n = len(inner)
    groups = sorted(set(outer.values()))
    edges = [x for x in range(1,(1 << n)-1) if x & (x-1)]
    audit, patterns, represented = {}, {}, set()
    for lid in sorted(matrix):
        result = polarize(matrix[lid], inner, outer, args.min_groups, args.mode,
                          dependencies=dependencies.get(lid))
        reason, pattern, zero, one = result
        audit[lid] = reason, join(zero), join(one), pattern or '.'
        if pattern:
            patterns[lid] = pattern
            represented.update(gr for g,gr in outer.items()
                               if matrix[lid][g]!='?' and g not in dependencies.get(lid,{}))
    observed, placements, stats = fit(n, Counter(patterns.values()))
    consensus = stats.pop('consensus')
    ids = defaultdict(list)
    for lid, pattern in patterns.items():
        if pattern in placements:
            ids[placements[pattern]].append(lid)
    blocks = linkage(patterns, points, args.block_bp)
    units = dict(loci=[[k] for k in patterns], blocks=blocks)
    by_family = defaultdict(list)
    if families:
        for k in patterns:
            by_family[families[k]].append(k)
        units['families'] = sorted(by_family.values())
    boot = {name:resample(n, patterns, u, args.bootstrap, args.seed) for name,u in units.items()}
    checks = {}
    for group in groups:
        # Revisit full data so that dropping a discordant outgroup can also
        # restore a locus. Each remaining group still has at most one vote.
        ps = [polarize(r,inner,outer,args.min_groups,args.mode,group,dependencies.get(k))[1]
              for k,r in matrix.items()]
        checks['outgroup/'+group] = fit(n, Counter(p for p in ps if p))
    for tag, removed in sorted(drops.items()):
        checks['subset/'+tag] = fit(n, Counter(p for k,p in patterns.items() if k not in removed))
    for tag in sorted(by_family):
        checks['family/'+tag] = fit(n, Counter(p for k,p in patterns.items() if families[k] != tag))
    block_of = {k:i for i,u in enumerate(blocks,1) for k in u}
    details = {}
    for edge in sorted(edges, key=lambda e:clade(inner,e)):
        loci = ids[edge]
        block_count = len({block_of[k] for k in loci})
        fams = sorted({families[k] for k in loci}) if families else []
        failures = []
        if not consensus & (1 << edge):
            failures.append('not_in_consensus')
        if observed[edge] < MINIMUM:
            failures.append('few_loci')
        if block_count < MINIMUM:
            failures.append('few_blocks')
        if families and len(fams) < MINIMUM:
            failures.append('few_families')
        pcts = {name:values.get(edge,0.) for name,values in boot.items()}
        failures.extend('low_'+k for k,v in pcts.items() if v < args.min_support)
        failed = [k for k, (counts,_,_) in checks.items() if counts[edge] < MINIMUM]
        if len(represented) <= args.min_groups:
            failures.append('insufficient_groups_for_deletion')
        if failed:
            failures.append('deletion')
        details[clade(inner,edge)] = dict(in_consensus=bool(consensus & (1 << edge)),
            unique_ids=loci, blocks=block_count, families=fams, pct=pcts,
            failed_deletions=failed, failures=failures, retained=not failures)
    deletions = {name:dict(loci=st['loci'], optima=st['optima'], compatible=st['compatible'],
                            unique={clade(inner,k):v for k,v in sorted(counts.items())})
                 for name,(counts,_,st) in checks.items()}
    stats.update(total_trees=len(_rooted(n)[0]), units={k:len(v) for k,v in units.items()},
                 groups_used=sorted(represented), filtering=Counter(v[0] for v in audit.values()))
    return dict(ingroup=list(inner), outgroups=outer, stats=stats, deletions=deletions,
                clades=details), audit, block_of


def contributions(outer, matrix, audit, dependencies):
    """Count distinct observed and informative loci, never extra phylogenetic votes."""
    for group in sorted(set(outer.values())):
        samples = sorted(g for g, tag in outer.items() if tag == group)
        counts = Counter()
        for lid, calls in matrix.items():
            states = {calls[g] for g in samples}-{'?'}
            if states:
                counts['observed'] += 1
                counts[audit[lid][0]] += 1
                if len(states) > 1:
                    counts['within'] += 1
                if audit[lid][0] == 'used':
                    counts['ancestral_'+next(iter(states))] += 1
                    independent = any(calls[g]!='?' and g not in dependencies.get(lid,{}) for g in samples)
                    counts['independent' if independent else 'veto_only'] += 1
        fields = ['observed','within','conflict','insufficient','ancestral_presence',
                  'uninformative','used','ancestral_0','ancestral_1']
        if dependencies:
            fields += ['independent','veto_only']
        yield (group, join(samples), *(counts[key] for key in fields))


def render(result):
    """Only ingroup tips are drawn. External sequences determine polarity."""
    root = frozenset(result['ingroup'])
    support = {frozenset(k.split(',')):v['pct']['blocks'] for k,v in result['clades'].items()
               if v['retained']}
    forest = {frozenset([g]) for g in root}
    children = {}
    for node in sorted([*support,root], key=lambda s:(len(s),sorted(s))):
        group = sorted((s for s in forest if s <= node), key=min)
        if len(group) < 2 or frozenset().union(*group) != node:
            raise ValueError('incompatible rooted clades')
        children[node] = group
        forest.difference_update(group)
        forest.add(node)
    labels = {frozenset([g]):g for g in root}
    for node, group in children.items():
        label = '' if node == root else f'{support[node]:.2f}'.rstrip('0').rstrip('.')
        labels[node] = '('+','.join(labels[s] for s in group)+')'+label
    order, depths = [], {root:0}

    def visit(node):
        if node not in children:
            order.append(node)
        for part in children.get(node, []):
            depths[part] = depths[node]+1
            visit(part)
    visit(root)
    x = {node:42+int(400*level/max(depths.values())) for node,level in depths.items()}
    y = {node:100+48*i for i,node in enumerate(order)}
    height, width = max(y.values())+76, max(700,500+14*max(map(len,root)))
    caption = 'TE insertions' if result['parameters']['mode']=='insertion' else 'Untyped indels'
    ext = len(result['stats']['groups_used'])
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
           f'viewBox="0 0 {width} {height}" font-family="sans-serif" fill="#183844">',
           f'<title>TEvoX · {caption} · rooted ingroup</title>',
           '<rect width="100%" height="100%" fill="#f6faf9"/>',
           f'<text x="25" y="34" font-size="21" font-weight="bold">TEvoX · {caption}</text>',
           f'<text x="25" y="59" font-size="14">{ext} contributing outgroup groups · '
           f'{result["stats"]["loci"]} informative loci · {len(support)} retained clades</text>']
    for node, group in children.items():
        low, high = y[group[0]], y[group[-1]]
        y[node] = (low+high)/2
        svg.append(f'<path d="M{x[node]} {low}V{high}" stroke="#24605c" stroke-width="2"/>')
        for part in group:
            end = x[part] if part in children else 442
            svg.append(f'<path d="M{x[node]} {y[part]}H{end}" stroke="#24605c" stroke-width="2"/>')
            if part in support:
                svg.append(f'<text x="{(x[node]+end)/2}" y="{y[part]-7}" text-anchor="middle" '
                           f'font-size="12" fill="#00735e">{support[part]:.2f}%</text>')
    for node in order:
        svg.append(f'<text x="458" y="{y[node]+5}" font-size="16">{escape(min(node))}</text>')
    note = 'Linkage-block bootstrap · schematic branches' if support else 'No clade passed all gates'
    svg.append(f'<text x="25" y="{height-22}" font-size="14">{note}</text></svg>')
    return labels[root]+';\n', '\n'.join(svg)+'\n'


def run(args):
    if args.output.exists():
        raise ValueError('output must be a new directory')
    inner, outer, matrix, points, families, drops = load(args)
    dependencies = read_dependencies(args, matrix, outer)
    result, audit, units = analyze(inner,outer,matrix,points,families,drops,args,dependencies)
    if dependencies:
        result['stats']['veto_only_observations'] = sum(map(len,dependencies.values()))
    result.update(version=VERSION, parameters={k:getattr(args,k) for k in
                  ['mode','min_groups','block_bp','bootstrap','seed','min_support']})
    tree, svg = render(result)
    ids = {lid:key for key,row in result['clades'].items() for lid in row['unique_ids']}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent) as tmp:
        out = Path(tmp)/'fit'
        out.mkdir()
        (out/'summary.json').write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
        (out/'ingroup.nwk').write_text(tree)
        (out/'ingroup.svg').write_text(svg,encoding='utf-8')
        all_taxa = [*inner,*sorted(outer)]
        write(out/'matrix.tsv',['locus_id',*all_taxa],
              ((k,*(matrix[k][g] for g in all_taxa)) for k in sorted(matrix)))
        if dependencies:
            write(out/'dependencies.tsv',['locus_id','genome_id','intermediates'],
                  ((k,g,join(sources)) for k,d in sorted(dependencies.items())
                   for g,sources in sorted(d.items())))
        write(out/'loci.tsv',['locus_id','status','zero_groups','one_groups','derived_pattern',
                              'block_id','unique_clade'],
              ((lid,*row,units.get(lid,'.'),ids.get(lid,'.')) for lid,row in audit.items()))
        write(out/'groups.tsv',['group_id','genomes','observed','within_conflict','any_conflict',
              'insufficient','ancestral_presence','uninformative','used','used_zero','used_one']+
              (['independent_used','veto_only_used'] if dependencies else []),
              contributions(outer,matrix,audit,dependencies))
        write(out/'clades.tsv',['clade','in_consensus','unique_loci','blocks','families',
                              'locus_pct','block_pct','family_pct','retained','failed_gates','failed_deletions'],
              ((key,int(row['in_consensus']),len(row['unique_ids']),row['blocks'],len(row['families']),
                round(row['pct']['loci'],4),round(row['pct']['blocks'],4),
                round(row['pct']['families'],4) if families else '.',int(row['retained']),
                join(row['failures']),join(row['failed_deletions'])) for key,row in result['clades'].items()))
        out.rename(args.output)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--templates',type=Path,action='append',help='indel template TSV, repeatable')
    p.add_argument('--calls',type=Path,help='tevox-locate, tevox-bridge, tevox-multihop or tevox-reciprocal calls.tsv for --templates')
    p.add_argument('--bridges',type=Path,help='include verified first-leg calls alongside --calls')
    inputs.add_argument('--matrix',type=Path,help='locus_id plus one 0/1/? column per genome')
    p.add_argument('--outgroups',type=Path,required=True,help='genome_id and group_id TSV')
    p.add_argument('--positions',type=Path,help='locus_id, genome_id, contig, start, end TSV')
    p.add_argument('--mode',required=True,choices=['indel','insertion'])
    p.add_argument('--families',type=Path,help='locus_id and curated family TSV for insertions')
    p.add_argument('--dependencies',type=Path,help='matrix-mode bridge provenance: locus_id, genome_id, intermediates')
    p.add_argument('--drops',type=Path,help='extra locus_id and drop_id jackknife sets')
    p.add_argument('--min-groups',type=int,default=2,help='minimum agreeing external groups (2)')
    p.add_argument('--bootstrap',type=int,default=2000)
    p.add_argument('--seed',type=int,default=41)
    p.add_argument('--block-bp',type=int,default=50000)
    p.add_argument('--min-support',type=float,default=70.)
    p.add_argument('--output',required=True,type=Path,help='new directory')
    args = p.parse_args()
    if args.bootstrap < 1 or args.block_bp < 0 or not 0 < args.min_support <= 100:
        p.error('require positive bootstrap count, nonnegative block distance and support in (0,100]')
    try:
        data = run(args)
    except (ValueError, OSError, csv.Error) as e:
        p.error(str(e))
    print(f"TEvoX joint · {data['stats']['loci']} informative loci · "
          f"{sum(v['retained'] for v in data['clades'].values())} retained clades")


if __name__ == '__main__':
    main()
