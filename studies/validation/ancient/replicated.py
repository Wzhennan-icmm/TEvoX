"""Stress test using agreeing outgroup observations, with one row per locus."""
from pathlib import Path
import sys

from contrast import evaluate, nearby
from crossings import EXTRA, OUT, read
from indels import TAXA
from tevox_tree import write_table


def eligible(calls):
    return len(calls) >= 2 and len({r['state'] for r in calls.values()}) == 1


def run(short, outgroup, output):
    calls = read([outgroup])
    catalog = read([short/'calls.tsv'])
    veto = read([short/'veto.tsv'])
    old = nearby(catalog, 'candidates.tsv')
    output.mkdir()
    taxa = [OUT]+EXTRA
    events = sorted(set(catalog) & set(calls))
    write_table(output/'sharing.tsv', [('locus_id', *taxa, 'agreement', 'veto_pass', 'outside134')]+[
        (k, *(calls[k].get(g,{}).get('state','?') for g in taxa), int(eligible(calls[k])),
         int(k in veto), int(k not in old)) for k in events])
    with (output/'results.tsv').open('w') as f:
        print('panel','loci','observed_outgroup','optima','split','in_consensus','unique',
              'blocks','locus_pct','block_pct','wide_pct','without14','without134',
              'arm_failures','stable',sep='\t',file=f)
        for g in taxa:
            for tag in ['replicated','complete','strict']:
                # Each tree has a physical sixth genome. The remaining outgroups
                # are filters only, never synthetic tips or extra replicates.
                data = {k:dict(catalog[k], **{g:calls[k][g]}) for k in events
                        if g in calls[k] and eligible(calls[k])
                        and (tag != 'complete' or set(catalog[k]) == set(TAXA)-{OUT})
                        and (tag != 'strict' or k in veto and k not in old)}
                label = g+'_'+tag
                res = evaluate(data,output/label,g)
                for s, row in res['splits'].items():
                    print(label, res['full']['informative_loci'], res['outgroup_calls'],
                          res['full']['optimal_trees'], s, int(row['in_consensus']), len(row['unique']),
                          row['blocks'], *row['pct'].values(),
                          *(res['drops'][group]['unique'].get(s,0) for group in ('priority','previous')),
                          sum(name.startswith('arm_') for name in row['jackknife_failures']), int(row['stable']),
                          sep='\t',file=f)
                f.flush()


if __name__ == '__main__':
    run(*map(Path,sys.argv[1:]))
