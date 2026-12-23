"""Independent alignment, sequence filters, reverse strands and graph safeguards."""
import csv
import gzip
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
from tevox_direct import align, choose, neighborhood
from tevox_junctions import costs, locate
import tevox_orthology as orth
import tevox_refine as refine
from tevox_verify import mask


def sequence(n, seed):
    return bytes(random.Random(seed).choices(b'ACGT', k=n))


LEFT, RIGHT, BODY = sequence(600, 123), sequence(750, 10), sequence(120, 262)
SRC = LEFT+BODY+RIGHT
EMPTY = LEFT+RIGHT


class Junctions(unittest.TestCase):
    def test_semiglobal_vector(self):
        for length in [1, 3, 20, 64, 97, 155]:
            a = sequence(length, 317)
            b = sequence(191, 201)
            row = [0]*(len(b)+1)
            for i,x in enumerate(a):
                prev, row = row, [i+1]
                for j,y in enumerate(b):
                    row.append(min(prev[j]+(x != y), row[-1]+1, prev[j+1]+1))
            self.assertEqual(costs(a,b), row)

    def test_large_drift(self):
        self.assertEqual(locate(SRC, 600, 720, EMPTY, 689).cut, 600)
        self.assertEqual(locate(SRC, 600, 720, EMPTY, 518).cut, 600)

    def test_alternatives_abstain(self):
        for alt in [BODY, BODY[:36], b'N'*5, RIGHT[:120]+LEFT[-120:], sequence(80,31)]:
            self.assertEqual(locate(SRC,600,720,LEFT+alt+RIGHT,600).cut,-1)

    def test_reverse_placement(self):
        te = orth.TE('A','x',600,720,'a','+','F')
        hit, _ = refine.seek(te, SRC, refine.reverse(EMPTY), 743, 751, '-', True)
        self.assertEqual(hit, (750,750))
        hit, _ = refine.seek(te, SRC, refine.reverse(SRC), 749, 873, '.', False)
        self.assertEqual(hit, (750,870))
        self.assertFalse(refine.body_match(BODY, sequence(120, 398)))

    def test_complexity_and_consensus(self):
        self.assertFalse(refine.usable(b'CAG'*37))
        self.assertTrue(refine.usable(BODY))
        self.assertTrue(refine.compatible((0, 100), (45, 145)))
        self.assertFalse(refine.compatible((0, 100), (3950, 4084)))
        self.assertFalse(refine.compatible(None, (0, 100)))


class Direct(unittest.TestCase):
    def test_cuts(self):
        q = sequence(120,1).decode()
        hsp = ['q','c',341,460,11,130,80,1e-10,q,q]
        self.assertEqual(align(hsp), (80,'c','+',70,0))
        hsp[4:6] = [130,11]
        self.assertEqual(align(hsp), (80,'c','-',70,0))
        hsp[-2] = q[:60]+'-'*12+q[60:]
        hsp[-1] = q[:60]+'A'*12+q[60:]
        hsp[4] = 142
        self.assertIsNone(align(hsp))

    def test_disagreement(self):
        r = dict(contig='c',strand='+',start=70,end=70)
        hit = (100,'c','+',70,0)
        self.assertEqual(choose([hit],r)[-1], 'MATCH')
        self.assertEqual(choose([(95,'z','+',70,0),hit],r)[-1], 'AMBIGUOUS')
        self.assertEqual(choose([(99,'c','-',70,0)],r)[-1], 'CONFLICT')
        self.assertEqual(choose([],r)[-1], 'MISSING')

    def test_distal_conflict(self):
        row = dict(contig='c', strand='+', start=5000,end=5000,L_bp=4500)
        paf = 'qL 4500 0 4500 + c 8000 0 4500 4500 4500 50 tp:A:P cg:Z:4500='.split()
        self.assertEqual(neighborhood(row, 'L', [paf])['status'],'MATCH')
        self.assertEqual(neighborhood(row, 'L', [paf,paf])['status'],'MISSING')
        paf[5]='other'
        self.assertEqual(neighborhood(row, 'L', [paf])['status'],'CONFLICT')


class Graph(unittest.TestCase):
    def test_protected_cells(self):
        keys = [('A','te')]
        anchors = {keys[0]: {'B': ('c',10,12,'+')}}
        row = dict(genome_id='B', contig='.', claimability_reason='NO_SPANNING_ALIGNMENT',
                   claimable='false', state=orth.UNKNOWN)
        self.assertEqual(len(list(refine.proposals_for(row, keys, anchors))), 1)
        for state in [orth.EMPTY, orth.PROJECTED, orth.PRESENT]:
            row['state'] = state
            self.assertEqual(list(refine.proposals_for(row, keys, anchors)), [])

    def test_complete_graph(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = {'A': SRC, 'B': refine.reverse(EMPTY), 'C': SRC, 'D': EMPTY}
            manifest = ['genome_id\tfasta\tte_annotation']
            chains = ['genome_id\tpath']
            members = ['genome_id\tmember_id\tmerged_id\tcontig\tstart\tend\tfamily\tstrand\tgroup_size\tconsensus_start\tconsensus_end']
            graph = root/'states.tsv.gz'
            with gzip.open(graph, 'wt') as f:
                write = csv.writer(f, delimiter='\t', lineterminator='\n').writerow
                write(orth.STATE_HEADER)
                for g, seq in data.items():
                    (root/(g+'.fa')).write_bytes(b'>c\n'+seq+b'\n')
                    bed, strand, blocks = '', '-' if g=='B' else '+', '1350'
                    state, reason, coords = orth.UNKNOWN, 'NO_SPANNING_ALIGNMENT', (0,'.','.','.','.')
                    if seq == SRC:
                        blocks = '600 0 120\n750'
                        bed = 'c\t600\t720\tcopy\t0\t+\tFam\tDNA\n'
                        state, reason, coords = orth.PRESENT, 'DIRECT_ANNOTATION_PRESENT', (1,'copy','c',600,720)
                        members.append(g+'\tcopy\tcopy\tc\t600\t720\tFam\t+\t1\t0\t120')
                    (root/(g+'.bed')).write_text(bed)
                    chain = f'chain 30 ref 1350 + 0 1350 c {len(seq)} {strand} 0 {len(seq)} 1\n{blocks}\n\n'
                    (root/(g+'.chain')).write_text(chain)
                    manifest.append(f'{g}\t{g}.fa\t{g}.bed')
                    chains.append(f'{g}\t{g}.chain')
                    write(('L',g,state,*coords,*orth.AXES[state],reason,'1.3.0'))
            for name, rows in [('manifest',manifest),('chains',chains),('members',members)]:
                (root/name).write_text('\n'.join(rows)+'\n')
            cmd = [sys.executable, '-B', str(ROOT/'scripts/tevox_refine.py'), '--states', str(graph),
                   '--members','members','--manifest','manifest','--chains','chains']
            subprocess.run(cmd+['--output','r'],cwd=root,check=True,stdout=subprocess.PIPE)
            with (root/'r/evidence.tsv').open() as f:
                item, = list(csv.DictReader(f, delimiter='\t'))
                self.assertEqual(''.join(item[g] for g in data),'1010')
                self.assertIn('B/c:750-750',item['positions'])
            subprocess.run(cmd+['--exclude-family','FAM','--output','excluded'],
                           cwd=root,check=True,stdout=subprocess.PIPE)
            self.assertEqual(len((root/'excluded/evidence.tsv').read_text().splitlines()),1)
            denied = root/'masked.gz'
            mask(graph, denied, {'L':'PARTIAL'}, 'B')
            with gzip.open(denied,'rt') as f:
                records = list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(records[1]['claimability_reason'], 'DIRECT_PARTIAL')
            self.assertEqual(records[2]['state'], orth.PRESENT)


if __name__ == '__main__':
    unittest.main()
