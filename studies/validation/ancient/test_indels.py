"""Checks for the separate unpolarized control. No fly downloads required."""
from collections import Counter
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
import unittest

from indels import components, resolve, short_body, masks, TAXA
from crossings import consistent, project
from contrast import fit, without
from veto import screen
from matching import matching
from replicated import eligible


class IndelTests(unittest.TestCase):
    def test_strand_and_missing_edge(self):
        carriers = [('a','q',1,91), ('b','q',12,105)]
        cuts = [('c','r',20,20), ('d','r',50,50)]
        group = [(u,v,i != j) for i,u in enumerate(carriers) for j,v in enumerate(cuts)]
        calls, flips = resolve(group)
        self.assertEqual(set(calls), set('abcd'))
        self.assertEqual(flips, dict(a=False,b=True,c=False,d=True))
        self.assertIsNone(resolve(group[:-1]))
        self.assertIsNone(resolve(group+[group[0]]))
        self.assertIsNone(resolve(group[:-1]+[(carriers[1], cuts[1], True)]))
        self.assertEqual(len(list(components(group))),1)

    def test_missing_outgroup_and_complement(self):
        taxa = tuple('abcde')
        sample = Counter({'11000':5, '00111':5})
        self.assertEqual(fit(taxa,sample)[1:], (10,3))
        self.assertEqual(without(taxa, {k:'11000' for k in range(8)}, {0,1})['unique'], {'a,b':6})
        self.assertEqual(fit(tuple('abcdef'), Counter({'11000?':5})), ({},5,21))
        self.assertIn('a,b',fit(tuple('abcdef'), Counter({'110000':5}))[0])
        self.assertNotIn('a,b',fit(tuple('abcdef'), Counter({'110001':5}))[0])

    def test_allele_anchors(self):
        def paf(cigar, end, n=2420):
            return ['a', str(n),'0',str(n),'-','q','10000','100',str(end),'0','0','60',
                    'tp:A:P','cg:Z:'+cigar]
        j = project(paf('1200=20I1200=',2500),20)
        f = project(paf('2420=',2520),20)
        alt = project(paf('1200=20D1200=',2520,2400),20)
        self.assertEqual([j['state'], f['state'], alt['state']], ['J','F','F'])
        self.assertFalse(consistent([f,j],1))
        self.assertFalse(consistent([f],1))
        self.assertTrue(consistent([f,alt],1))
        self.assertFalse(consistent([f,alt],2))
        self.assertFalse(consistent([f,dict(alt,strand='+')],1))
        self.assertFalse(consistent([f,dict(alt,end=alt['end']+9)],1))
        self.assertIsNone(project(paf('1120=80X1220=',2520),20))
        self.assertFalse(short_body(b'ACTTGGCCAATT'*4,12,24))

    def test_two_alleles_and_multiple_outgroups(self):
        h = dict(contig='q', strand='+', start='102', end='123', long='1', state='F')
        self.assertTrue(matching([h, dict(h, start='105')]))
        self.assertFalse(matching([h, dict(h, long='0')]))
        self.assertFalse(matching([h, h, dict(h, state='?')]))
        self.assertFalse(eligible({'a':h}))
        self.assertFalse(eligible({'a':h,'b':dict(h, state='J')}))
        self.assertTrue(eligible({'a':h, 'b':h}))

    def test_nested_masks_and_exact_word(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for taxon in TAXA:
                (folder/(taxon+'.bed')).write_text('chr\t1\t10000\nchr\t2\t8\n')
            hit = masks(folder)
            self.assertTrue(hit('dm6','chr',9999,9999))
            self.assertFalse(hit('dm6','chr',10000,10001))
            (folder/'bodies.tsv').write_text('a\tx\tc\t0\t16\tTART_DV\nb\tx\tc\t0\t16\tDNAREP1_DM\n')
            (folder/'bodies.fa').write_text('>a\nACTCACTCACTCACTC\n>b\nATCCATCCATCCATCC\n')
            (folder/'q.fa').write_text('>l.A\nGAGTGAGTGAGTGAGT\n>l.B\nATCCATCCATCCATCC\n>m.D\nAA\n')
            self.assertEqual(screen(folder, folder/'q.fa'),{'l':{'TART_DV','DNAREP1_DM'},'m':{'too_short'}})

    @unittest.skipUnless(shutil.which('c++'), 'C++17 scanner not installed')
    def test_reverse_and_low_support(self):
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d/'alignments.tsv').write_text('header\na\tb\tpaf\ta.paf\n')
            subprocess.run(['c++','-std=c++17',Path(__file__).with_name('gaps.cpp'),'-o',d/'gaps'],check=True)
            template = 'q\t600\t50\t400\t-\tt\t700\t100\t370\t270\t350\t60\ttp:A:P\tcg:Z:120=80I150=\n'
            (d/'a.paf').write_text(template+template.replace('60\t','255\t')+template.replace('120=', '80=40X'))
            out = subprocess.check_output([d/'gaps', d, '80'],text=True)
            self.assertEqual(out, 'a\tq\t200\t280\tb\tt\t220\t-\t60\n')


if __name__ == '__main__':
    unittest.main()
