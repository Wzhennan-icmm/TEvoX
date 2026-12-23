"""Adapt the direct long-indel screen to the terminal audit format, without seeds."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_locate as loc
import tevox_bridge as br
import tevox_multihop as multi


def stage(data, dest):
    run = dest/'stage1'
    (run/'forward').mkdir(parents=True)
    multi.save(run/'coordinates.tsv',loc.CALL_COLUMNS,[])
    calls = []
    for r in br.rows(data/'reciprocal/calls.tsv',loc.CALL_COLUMNS):
        calls.append(dict(r,direct_sources=r['sources'],intermediates='.',bridge_groups='.',
                          method='DIRECT',stage=1,immediate='.',depth=1))
    multi.save(run/'calls.tsv',multi.OUTPUT,calls)
    cols = ('locus_id','genome_id')
    multi.save(run/'audit.tsv',cols+('status',),
               (dict(r,status=r['result']) for r in br.rows(data/'reciprocal/loci.tsv',cols+('result',))))
    multi.save(run/'forward/audit.tsv',cols+('direct_status','decision'),
               (dict(r,direct_status=r['reason'],decision=r['reason'])
                for r in br.rows(data/'forward/audit.tsv',cols+('reason',))))


if __name__ == '__main__':
    stage(*map(Path,sys.argv[1:]))
