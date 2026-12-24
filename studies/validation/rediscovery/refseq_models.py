"""Read transcript-level support and assess the 20 suspected coding introns."""
from collections import Counter, defaultdict
from pathlib import Path
import sys

from refseq import ASSEMBLIES, FLY, loc, read, write
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'origin'))
import splice16 as splice

FIELDS = ('locus_id sample tx contig strand start end phase all_introns_samples coverage_pct '
          'canonical spliced_stops retained_stops left_match right_match').split()


def sources(d):
    hits = {(r['locus_id'], r['sample']): r for r in read(d/'transfer.tsv')}
    for r in read(d/'splice.tsv'):
        for s in FLY:
            k = r['locus_id']
            h = hits[k, s]
            if h['call'] != 'RETURN' or h['coding_5bp'] != '1' or h['tx'] != r[s+'_tx']:
                raise ValueError('missing coding model')
            yield (k, s), (h['tx'], h['gcf_contig'], h['gene_strand'], int(h['intron_start']), int(h['intron_end']))


def measure(refs, d):
    sites = dict(sources(d))
    details, matches = {}, {}
    for s in FLY:
        accession = ASSEMBLIES[s[:3]+'GCF']
        gff = next(refs.glob(accession+'*_genomic.gff.gz'))
        genome = next(refs.glob(accession+'*.fna.gz'))
        chosen = {meta[0] for (k, sample), meta in sites.items() if sample == s}
        coding, notes = splice.parse(gff, chosen)
        pending = defaultdict(list)
        for (k, sample), (tx, c, z, a, b) in sites.items():
            if sample != s:
                continue
            phase = splice.cds_phase(coding[c, tx, z], a, b, z)
            details[k, s] = (phase, *notes.get(tx, ('.', '.')))
            if phase != '.':
                pending[c].append((k, z, a, b, phase))
        for c, seq in loc.fasta_records(genome):
            for k, z, a, b, phase in pending.pop(c, []):
                item = splice.measurements(seq, a, b, z, phase)
                if item:
                    matches[k, s] = item
            if not pending:
                break
        if pending:
            raise ValueError('missing transcript scaffold')
    rows = []
    for (k, s), fields in sorted(sites.items()):
        observed, aligned = ['.']*3, ['.']*2
        if (k, s) in matches:
            motif, mature, retained = matches[k, s]
            observed = [int(motif in splice.MOTIFS), mature.count('*'), retained.count('*')]
            if all((k, t) in matches for t in FLY):
                a, b = [matches[k, t][1] for t in FLY]
                aligned = [sum(x == y != '*' for x, y in zip(a[i:i+12], b[i:i+12])) for i in (0, 12)]
        rows.append((k, s, *fields, *details[k, s], *observed, *aligned))
    write(d/'model_features.tsv', FIELDS, rows)


def score(d, out):
    raw = read(d/'model_features.tsv')
    samples = {(r['locus_id'], r['sample']): r for r in raw}
    expected = dict(sources(out))
    if len(samples) != len(raw) or samples.keys() != expected.keys():
        raise ValueError('invalid RefSeq model panel')
    for key, fields in expected.items():
        r = samples[key]
        if tuple(r[x] for x in FIELDS[2:7]) != tuple(map(str, fields)):
            raise ValueError('inconsistent transcript record')
    metrics = ('same_phase both_transcripts both_canonical conserved_peptide disruptive_both '
               'coding_consistent with_transcript_support').split()
    totals, results = Counter(), []
    for site in read(out/'splice.tsv'):
        k = site['locus_id']
        y, e = pair = [samples[k, s] for s in FLY]
        phase = y['phase'] == e['phase'] and y['phase'] in ('0', '1', '2')
        rna = all(r['all_introns_samples'] != '.' and int(r['all_introns_samples']) > 0 for r in pair)
        motif = all(r['canonical'] == '1' for r in pair)
        peptide = all(r['spliced_stops'] == '0' and r['left_match'] != '.' and
                      min(int(r['left_match']), int(r['right_match'])) >= 7 and
                      int(r['left_match']) + int(r['right_match']) >= 17 for r in pair)
        disrupt = all(r['retained_stops'] != '.' and ((int(r['end'])-int(r['start'])) % 3 != 0
                      or int(r['retained_stops']) > 0) for r in pair)
        supported = phase and motif and peptide
        values = list(map(int, [phase, rna, motif, peptide, disrupt, supported, supported and rna]))
        results.append([k, site['reciprocal_both'], y['all_introns_samples'], e['all_introns_samples'], *values])
        for group in ('all', 'previous' if site['reciprocal_both'] != '.' else 'no_previous_match'):
            totals[group, 'n'] += 1
            for field, value in zip(metrics, values):
                totals[group, field] += value
    write(out/'models.tsv', ['locus_id', 'reciprocal_both', 'yakuba_samples', 'erecta_samples', *metrics], results)
    write(out/'model_counts.tsv', ['panel', 'n', *metrics],
          ([g, *(totals[g, key] for key in ('n', *metrics))] for g in sorted({g for g, field in totals})))


if __name__ == '__main__':
    {'measure': measure, 'score': score}[sys.argv[1]](*map(Path, sys.argv[2:]))
