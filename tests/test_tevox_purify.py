"""Disentangle host sequence, TE proteins and exclusions."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import tevox_purify as p
import tevox_transcripts as tx


def hit(species='a',**kw):
    vals = ['mix',5,205,'+',species,'gene','tx',94.,196,120,3,2,'protein nanos isoform X1']
    return dict(dict(zip(p.HITS, vals)), **kw)


class Rules(unittest.TestCase):
    def test_concordance(self):
        for delta in [dict(cds=89),dict(aligned=149),dict(junctions=0),dict(strand='-'),
                      dict(product='nanos-like'),dict(identity=84),dict(start=66,end=266)]:
            self.assertFalse(p.decide('mix',[hit(),hit('b',**delta)])[2])
        self.assertFalse(p.decide('mix',[hit(),hit(transcript='tx_2')])[2])
        self.assertFalse(p.decide('mix',[hit(identity=92),hit('b',identity=92)])[2])
        hits = [hit(identity=85),hit('b',start=65,end=265,product='Nanos isoform X2',identity=93)]
        self.assertEqual(p.decide('mix',hits)[2],[[65,205]])
        self.assertEqual(p.decide('mix',hits*2)[3],p.decide('mix',hits)[3])

    def test_unsupported_names(self):
        for label in ['uncharacterized protein LOC42','unknown','hypothetical protein',
                      'reverse transcriptase','LTR protein','gypsy protein','Pol polyprotein',
                      'LOW QUALITY PROTEIN: nanos','transposase','unnamed protein product']:
            self.assertIsNone(p.product_key(label))
        self.assertEqual(p.decide('mix',[hit(junctions=0,exons=1)])[0],'REVIEW')

    def test_overlapping_and_detached_blocks(self):
        rows = [hit(x,start=i,end=i+200) for i in (5,130,500) for x in 'ab']
        spans = p.decide('mix',rows)[2]
        self.assertEqual(spans,[[5,330],[500,700]])
        seq = 'ACGT'*200
        clean,shadow = p.segment(seq,spans)
        self.assertEqual(clean[330:500],seq[330:500])
        self.assertEqual(shadow[330:500],'N'*170)
        self.assertEqual(''.join(a if a!='N' else b for a,b in zip(clean,shadow)),seq)

    def test_reciprocal_partner(self):
        with TemporaryDirectory() as d:
            file = Path(d)/'orthologs.tsv'
            row = ['a','gene','b','gene2']
            p.write(file,p.ORTHOLOGS,[row])
            links = p.gene_links(file)
            hits = [hit(),hit('b',gene='gene2',product='new annotation')]
            self.assertEqual(p.decide('mix',hits,links)[2],[[5,205]])
            self.assertFalse(p.decide('mix',hits)[2])
            for other in [hit('b'),hit('b',gene='gene2',product='retrotransposon'),
                          hit('b',gene='gene2',junctions=0)]:
                self.assertFalse(p.decide('mix',[hit(),other],links)[2])
            for wrong in [row,['a','gene','b','gene3'],['a','gene','a','gene4']]:
                p.write(file,p.ORTHOLOGS,[row,wrong])
                with self.assertRaises(ValueError):
                    p.gene_links(file)

    def test_host_models(self):
        with TemporaryDirectory() as name:
            d = Path(name)
            fa,gff = d/'host.fa',d/'host.gff3'
            fa.write_text('>one\n'+'T'*100+'G'*40+'A'*100+'\n')
            gff.write_text('##gff-version 3\n'
                           'one\t.\tmRNA\t1\t240\t.\t-\t.\tID=x;gene=g\n'+
                           ''.join(f'one\t.\t{kind}\t{start}\t{start+99}\t.\t-\t.\tParent=x;product=nanos\n'
                                   for start in (1,141) for kind in ('exon','CDS')))
            model,seq,_ = tx.build_transcripts('a',fa,gff)
            self.assertEqual(seq,b'>x\n'+b'T'*100+b'A'*100+b'\n')
            self.assertEqual(model['x'][5],'140-240,0-100')
            paf = b'x\t200\t0\t200\t+\tmix\t240\t10\t210\t200\t200\t60\tcg:Z:200=\n'
            with patch('tevox_transcripts.subprocess.check_output',return_value=paf):
                tx.measure(fa,[(s,fa,gff) for s in ('a','b')],d)
            rows = list(p.table(d/'hits.tsv.gz',p.HITS))
            for r in rows:
                p.check_hit(r,240)
            self.assertEqual(p.decide('mix',rows)[2],[[10,210]])
            gff.write_text(gff.read_text().replace('141\t240','141\t242'))
            with self.assertRaises(ValueError):
                tx.build_transcripts('a',fa,gff)

    def test_malformed(self):
        for changes in [dict(cds=220),dict(start=-1),dict(end=501),dict(identity='nan'),
                        dict(transcript='.'),dict(junctions=3),dict(strand='?')]:
            with self.assertRaises(ValueError):
                p.check_hit(hit(**changes),500)

    def test_end_to_end(self):
        with TemporaryDirectory() as d:
            wd = Path(d)
            lib,members,blocked,hits,out = [wd/k for k in ('in.fa','m.tsv','v.txt','h.tsv','out')]
            seq = 'ACGT'*100
            names = ['mix','sibling','TART_DV','alias','untouched','DNAREP1_DM']
            lib.write_text(''.join('>'+k+'\n'+seq+'\n' for k in names))
            p.write(members,p.MEMBERS,
                    [[k,names[i//2*2],'-' if i%2 else '+',2,0,p.digest(seq)] for i,k in enumerate(names)])
            blocked.write_text('')
            p.write(hits,p.HITS,[hit(x,reference=k).values() for x in 'ab' for k in ['mix','alias']])
            def run(*args,ok=True):
                r = subprocess.run([sys.executable,'-B',p.__file__,*args],capture_output=True,text=True)
                self.assertEqual(r.returncode==0,ok,r.stderr)
            base = ['--library',lib,'--families',members,'--exclude-refs',blocked,'--hits',hits]
            run(*base,'--output',out)
            run(*base,'--output',out,ok=False)
            seqs = dict(p.fasta(out/'library.fa'))
            self.assertEqual(seqs['mix'],seq[:5]+'N'*200+seq[205:])
            self.assertEqual(seqs['alias'],seq)
            self.assertEqual(seqs['TEvoX_host_0000000'][5:205],seq[5:205])
            _,rows = p.inventory(out/'library.fa',out/'members.tsv',out/'exclude.txt')
            self.assertEqual({k for k,*_,x in rows if x},set(names[2:])|{'TEvoX_host_0000000'})
            self.assertEqual([a[3] for a in rows if a[0]=='sibling'],['sibling'])
            replay = wd/'replay'
            run('--library',lib,'--replay',out,'--output',replay)
            for f in out.iterdir():
                self.assertEqual(f.read_bytes(),(replay/f.name).read_bytes())
            p.write(wd/'pairs',p.ORTHOLOGS,[['a','gene','b','other']])
            run('--replay',out,'--orthologs',wd/'pairs','--output',wd/'a')
            run('--replay',wd/'a','--output',wd/'b')
            for f in ('a','b'):
                self.assertEqual((wd/f/'masks.tsv').read_text().splitlines(),['\t'.join(p.RANGES)])
            lib.write_text(lib.read_text().replace('ACGT','AAAA',1))
            run('--library',lib,'--replay',out,'--output',wd/'fail',ok=False)
            run(*base,'--output',wd/'fail',ok=False)
            self.assertFalse((wd/'fail').exists())


if __name__=='__main__':
    unittest.main()
