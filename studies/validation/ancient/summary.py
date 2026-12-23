"""Score completed trees against a reference. Never imported during inference."""
from collections import defaultdict
import csv
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'real_tree'))
from score import score

FOCAL = 'droEre1,droYak2'


def summarize(root, out):
    assessments = {}
    supporting = defaultdict(lambda: defaultdict(list))
    with out.open('x') as stream:
        write = csv.writer(stream, delimiter='\t', lineterminator='\n').writerow
        write(['analysis','panel','loci','observed_outgroup','optima','unique','blocks','locus_pct',
               'block_pct','wide_pct','without14','without134','arm_failures','stable',
               'matching_splits','possible_splits','wrong_splits','newick'])
        for path in sorted(root.glob('**/results.tsv')):
            with path.open() as f:
                for row in csv.DictReader(f, delimiter='\t'):
                    if row.get('split') != FOCAL or 'panel' not in row:
                        continue
                    folder = path.parent/row['panel']
                    analysis = str(path.parent.relative_to(root))
                    outside = row['panel'].split('_')[0]
                    ref = '((droYak2,droEre1),(dm6,(droSec1,droSim1)))'
                    if outside != 'ingroup':
                        ref = '('+outside+','+ref+')'
                    tree = (folder/'tree.nwk').read_text().strip()
                    comparison = score(ref+';', tree=tree)
                    assessments[str(folder.relative_to(root))] = comparison
                    if (analysis in ('project-final/short', 'project-final/veto', 'replicated')
                            and not row['panel'].endswith('_all')):
                        tag = analysis.split('/')[-1] if analysis != 'replicated' else row['panel'].split('_')[1]
                        res = json.loads((folder/'summary.json').read_text())
                        for lid in res['splits'][FOCAL]['unique']:
                            supporting[lid][tag].append(outside)
                    write([analysis]+[row[k] for k in ('panel','loci','observed_outgroup','optima',
                           'unique','blocks','locus_pct','block_pct','wide_pct','without14','without134',
                           'arm_failures','stable')]+[comparison[k] for k in
                           ('true_positive','max_splits','false_positive')]+[tree])
    with (out.parent/'supporting.tsv').open('w') as f:
        tags = ['short', 'veto', 'replicated', 'complete', 'strict']
        print('locus_id', *tags, sep='\t', file=f)
        for lid, support in sorted(supporting.items()):
            print(lid, *[','.join(sorted(support[t])) or '.' for t in tags], sep='\t', file=f)
    out.with_suffix('.json').write_text(json.dumps(assessments, sort_keys=True, indent=2)+'\n')


if __name__ == '__main__':
    summarize(*map(Path, sys.argv[1:]))
