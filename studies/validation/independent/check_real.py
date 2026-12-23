#!/usr/bin/env python3
"""Audit frozen alpha.7 fly empty-site candidates before and after local realignment."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
from statistics import median
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_junctions as junctions


FLANK = 1000
COMPLEMENT = bytes.maketrans(b'ACGT', b'TGCA')
GENOMES = {
    'dm6': '68d036947b8b2fa1ee737205c98903c20c5320858796bf9bd861ebfec88de5fe',
    'droSim1': '93c8d6f8c1019e8263e859c6025a3a54ddc455219f7520bda75b04d68607ca45',
    'droSec1': '303f66dc5dafd20f7dd8699118106a4f864927dab69a8bc74f4b5476e39779ac',
    'droYak2': 'e0a089956eb5d860b142a3671639fe90a2e71914a9d6737f64064af02da693c8',
    'droEre1': 'd8be59501733e465d73c92549acd53b95eef91f8ab4a36d73173c0a760c0db3f',
    'droAna2': 'b7f5706f34f319dd1789cf89df632f34a85fe4fd82cbc95a6ab04d3daed244e7',
}
AUDITS = {
    'outgroup/audit.tsv': '4f3e521d938dd8a03417152648004ff4d2100b85f8da0df8054752c1ca8143d5',
    'outgroup/neighborhood/audit.tsv': '46446427212ad296299a8c27f00d47906b184fc4d60f0cfffa0f11c05bbebdf6',
    'outgroup/blast/audit.tsv': 'dd543946ab4ea8b24a20764060a2890f5df7cb73c335d36ccf25baab25e3ef2c',
    'final-direct.tsv': 'e2a318e3ed0c55b5025fd40a1ad8566b290162a2c7d81eb698960c8fb62cad35',
}


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter='\t')


def windows(manifest, records):
    """Retain only the windows requested, even on the largest contigs."""
    genomes = {r['genome_id']: manifest.parent/r['fasta'] for r in rows(manifest)}
    if genomes.keys() != GENOMES.keys():
        raise ValueError('expected the original six assemblies')
    requested = defaultdict(list)
    for case in records:
        requested[case['source'], case['source_contig']].append(('source', case))
        requested[case['target'], case['contig']].append(('target', case))
    result = {}
    for g, path in genomes.items():
        def process(c, seq):
            for role, r in requested.pop((g, c), []):
                a, b = ((int(r['source_start']), int(r['source_end'])) if role == 'source'
                        else (int(r['start']), int(r['end'])))
                if not 0 <= a <= b <= len(seq):
                    raise ValueError(f'invalid bounds {g}/{c}')
                if role == 'target':
                    a = b = (a+b)//2
                lo, hi = max(0, a-FLANK), min(len(seq), b+FLANK)
                result[r['id'], role] = (lo, hi, bytes(seq[lo:hi]).upper())
        chrom, bases = None, bytearray()
        h = hashlib.sha256()
        with path.open('rb') as f:
            for line in f:
                h.update(line)
                if line.startswith(b'>'):
                    process(chrom, bases)
                    chrom, bases = line[1:].split()[0].decode(), bytearray()
                elif (g, chrom) in requested:
                    bases.extend(line.strip())
            process(chrom, bases)
        if h.hexdigest() != GENOMES[g]:
            raise ValueError(f'{g} FASTA differs from frozen data')
    if requested:
        raise ValueError('missing contig')
    return result


def refine(r, sequences):
    start, _, src = sequences[r['id'], 'source']
    lo, hi, dst = sequences[r['id'], 'target']
    old = (int(r['start'])+int(r['end']))//2
    rev = r['strand'] == '-'
    if rev:
        dst = dst.translate(COMPLEMENT)[::-1]
    result = junctions.locate(src, int(r['source_start'])-start, int(r['source_end'])-start,
                              dst, hi-old if rev else old-lo)

    def forward(cut):
        if cut < 0:
            return '.'
        return hi-cut if rev else lo+cut

    new = forward(result.cut)
    return dict(old=old, new=new, shift_bp=(new-old if new != '.' else '.'),
                left=forward(result.left), right=forward(result.right), reason=result.reason)


def neighborhood(r, start, end):
    status = []
    for s in ('L_', 'R_'):
        if r[s+'status'] == 'MISSING':
            status.append('MISSING')
            continue
        left = (s == 'L_') == (r['strand'] == '+')
        ok = (r[s+'contig'], r[s+'strand']) == (r['contig'], r['strand'])
        ok &= int(r[s+'end']) <= start if left else int(r[s+'start']) >= end
        ok &= abs(int(r[s+'pos'])-(start if left else end)) <= 2000
        status.append('MATCH' if ok else 'CONFLICT')
    if 'MISSING' in status:
        return 'MISSING_CONFLICT' if 'CONFLICT' in status else 'MISSING'
    return 'CONFLICT' if 'CONFLICT' in status else 'MATCH'


def audit(record, sequences, blast, distal):
    r = record
    call = refine(r, sequences)
    new = call['new']
    loc = {k: r[k] for k in ('id', 'source', 'member', 'source_contig', 'source_start', 'source_end',
                              'target', 'contig', 'start', 'end', 'strand')}
    detail = dict(**loc, **call, informative=r.get('informative', '.'), pattern=r.get('pattern', '.'))
    a, b = int(r['start']), int(r['end'])
    if r['target'] == 'droAna2':
        h, n = blast[r['id']], distal[r['id']]
        if any(t['pattern'] != r['pattern'] or t['informative'] != r['informative'] for t in (h, n)):
            raise ValueError('audit cohort differs')
        old_n = neighborhood(n, a, b)
        if old_n.split('_')[0] != n['result']:
            raise ValueError('neighborhood check failed')
        detail.update(neighborhood=old_n, new_neighborhood=neighborhood(n, new, new) if new != '.' else '.')
        label = h['result']
        paired = label in ('NEAR_JOIN', 'POSITION_ONLY')
        if paired:
            x, y = int(h['L_cut']), int(h['R_cut'])
            if (abs(y-x) <= 12) != (label == 'NEAR_JOIN'):
                raise ValueError('BLAST join differs')
    else:
        label = r['chain_100']
        paired = label == 'MATCH'
        if paired:
            x, y = float(r['chain_left_pos']), float(r['chain_right_pos'])
    detail.update(comparison=label, ref_left='.', ref_right='.', old_center_bp='.', new_center_bp='.',
                  old_max_bp='.', new_max_bp='.')
    if paired:
        u, v = (a, b) if r['strand'] == '+' else (b, a)
        original = max(abs(x-u), abs(y-v))
        if original > 100 or ('chain_max_error' in r and original != float(r['chain_max_error'])):
            raise ValueError('original endpoint check failed')
        detail.update(ref_left=x, ref_right=y)
        for key in ('old', 'new'):
            cut = call[key]
            if cut != '.':
                detail[key+'_center_bp'] = abs(cut-(x+y)/2)
                detail[key+'_max_bp'] = max(abs(cut-x), abs(cut-y))
    return detail


def distribution(values):
    if not values:
        return dict(n=0)
    return dict(n=len(values), median=median(values), mean=sum(values)/len(values),
                p95=sorted(values)[(95*len(values)-1)//100], maximum=max(values),
                within_5=sum(x <= 5 for x in values), within_10=sum(x <= 10 for x in values),
                within_100=sum(x <= 100 for x in values))


def errors(records):
    original = [r for r in records if r['old_center_bp'] != '.']
    kept = [r for r in original if r['new'] != '.']
    stats = {}
    for key in ('center_bp', 'max_bp'):
        old = [r['old_'+key] for r in kept]
        new = [r['new_'+key] for r in kept]
        stats[key] = dict(original_all=distribution([r['old_'+key] for r in original]),
                          paired_old=distribution(old), paired_new=distribution(new),
                          closer=sum(b < a for a, b in zip(old, new)),
                          tied=sum(b == a for a, b in zip(old, new)),
                          farther=sum(b > a for a, b in zip(old, new)))
    return stats


def describe(records):
    kept = [r for r in records if r['new'] != '.']
    result = dict(n=len(records), retained=len(kept),
                  reasons=Counter(r['reason'] for r in records),
                  original=Counter(r['comparison'] for r in records),
                  among_retained=Counter(r['comparison'] for r in kept),
                  abs_shift=distribution([abs(r['shift_bp']) for r in kept]),
                  errors=errors(records))
    if 'neighborhood' in records[0]:
        result.update(neighborhood=Counter(r['neighborhood'] for r in records),
                      retained_neighborhood=Counter(r['new_neighborhood'] for r in kept),
                      near_join_errors=errors([r for r in records if r['comparison'] == 'NEAR_JOIN']))
    return result


def run(args):
    folder = args.bundle
    for name, digest in AUDITS.items():
        if hashlib.sha256((folder/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f'{name} differs from alpha.7')
    panel = [dict(r, target=r['genome_id'], id=r['locus_id']) for r in rows(folder/'outgroup/audit.tsv')
             if r['state'] == 'EMPTY_SITE_CONFIRMED']
    direct = [dict(r, id=f'D{i}') for i, r in enumerate(rows(folder/'final-direct.tsv'), 1)
              if r['kind'] == 'empty']
    if (len(panel), len(direct), len({r['id'] for r in panel})) != (151, 499, 151):
        raise ValueError('unexpected cohort')
    blast = {r['locus_id']: r for r in rows(folder/'outgroup/blast/audit.tsv')}
    distal = {r['locus_id']: r for r in rows(folder/'outgroup/neighborhood/audit.tsv')}
    seqs = windows(args.manifest, panel+direct)
    args.output.mkdir(parents=True)
    summary = dict(audits_sha256=AUDITS, fasta_sha256=GENOMES,
                   locator_sha256=hashlib.sha256(Path(junctions.__file__).read_bytes()).hexdigest())
    for group, items in (('outgroup', panel), ('direct', direct)):
        results = [audit(r, seqs, blast, distal) for r in items]
        with (args.output/(group+'.tsv')).open('x', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(results[0]), delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(results)
        summary[group] = describe(results)
        if group == 'outgroup':
            subset = [r for r in results if r['informative'] == '1']
            if len(subset) != 13:
                raise ValueError('wrong informative subset')
            summary['informative'] = describe(subset)
    (args.output/'summary.json').write_text(json.dumps(summary, indent=2, sort_keys=True)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True, help='manifest of six original FASTAs')
    parser.add_argument('--bundle', type=Path, required=True, help='extracted alpha.7 validation folder')
    parser.add_argument('--output', type=Path, required=True, help='new output directory')
    run(parser.parse_args())
