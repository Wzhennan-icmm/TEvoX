"""Projection DAGs, per-route returns and stage replay."""
from argparse import Namespace
import csv
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[1]/'scripts'
sys.path.insert(0,str(SCRIPTS))
import tevox_joint as joint
import tevox_multihop as multi
import tevox_relay as relay


class Provenance(unittest.TestCase):
    def setUp(self):
        self.pool = {}
        self.groups = dict(zip('MNXYZ', 'MNXYZ'))
        for g in 'MN':
            self.pool['s',g] = dict(depth=1,intermediates='.',immediate='.')
        for g,up in zip('XY','MN'):
            self.pool['s',g] = self.event(up, 'A')

    def event(self, parents, direct='.'):
        r = dict(locus_id='s',genome_id='Z',intermediates=parents,direct_sources=direct)
        return multi.annotate(r,self.pool,self.groups,2)

    def test_related_sources_and_parent_child_are_not_independent(self):
        self.assertIsNone(self.event('M,X'))
        self.groups['Y'] = self.groups['X']
        self.assertIsNone(self.event('X,Y'))

    def test_disconnected_returns_do_not_join(self):
        r = self.event('X,Y')
        self.assertEqual(r['depth'],3)
        self.assertEqual(r['intermediates'],'M,N,X,Y')
        self.assertEqual(r['immediate'],'X,Y')
        self.assertFalse(multi.complete(r,self.pool,{'N','X'}))
        self.assertTrue(multi.complete(r,self.pool,{'N','Y'}))

    def test_no_shortcut_at_later_stage(self):
        r = self.event('M,Y')
        self.assertFalse(multi.complete(r,self.pool,{'M','Y'}))
        self.assertFalse(multi.complete(r,self.pool,{'M'}))
        self.assertTrue(multi.complete(r,self.pool,{'Y','N'}))

    def test_relay_rejects_disconnected_and_shared_paths(self):
        r = self.event('X,Y')
        for g in 'MNXY':
            self.pool['s',g]['locus_id'] = 's'
        tracks = {g:dict(three='MATCH') for g in 'MNXY'}
        self.assertEqual(relay.relay(r,self.pool,self.groups,tracks)[0],'REVIEW')
        tracks['A']=dict(three='CONFLICT')
        self.assertEqual(relay.relay(r,self.pool,self.groups,tracks)[0],'CONFLICT')
        tracks['A']['three']='UNRESOLVED'
        tracks['N']['three']='UNRESOLVED'
        self.assertEqual(relay.relay(r,self.pool,self.groups,tracks)[0],'FEW_DISJOINT')
        tracks['N']['three']='MATCH'
        self.groups['N']='M'
        self.assertEqual(relay.relay(r,self.pool,self.groups,tracks)[0],'FEW_DISJOINT')

    def test_four_legs(self):
        self.pool['s','Z'] = self.event('X,Y')
        r = self.event('Z','B')
        self.assertEqual(r['depth'],4)
        self.assertTrue(multi.complete(r,self.pool,{'M','X','Z'}))
        self.assertFalse(multi.complete(r,self.pool,{'M','Y','Z'}))

    def test_joint_expands_edges_and_blocks_cycles(self):
        with tempfile.TemporaryDirectory() as t:
            args = Namespace(dependencies=Path(t)/'d',matrix=True)
            header = 'locus_id\tgenome_id\tintermediates\n'
            args.dependencies.write_text(header+'s\tZ\tX\ns\tX\tM\n')
            row = dict(zip('ABCMNXYZ','11000?01'))
            # Make the intermediate X observed so that only Z conflicts.
            row['X']='0'
            deps = joint.read_dependencies(args,{'s':row},self.groups)['s']
            self.assertEqual(deps['Z'],{'M','X'})
            self.assertEqual(joint.polarize(row,'ABC',self.groups,2,'indel',None,deps)[0],'conflict')
            self.assertEqual(joint.polarize(row,'ABC',self.groups,2,'indel','M',deps)[0],'used')
            args.dependencies.write_text(header+'s\tZ\tX\ns\tX\tZ\n')
            with self.assertRaisesRegex(ValueError,'cyclic'):
                joint.read_dependencies(args,{'s':row},self.groups)


class Commands(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = d = Path(tmp.name)
        (d/'t').write_text('locus_id\tgenome_id\tcontig\tstart\tend\tstrand\n'
                           's\tA\tc\t8000\t8020\t+\ns\tB\tc\t8000\t8000\t+\n'
                           's\tC\tc\t8000\t8020\t+\n')
        (d/'v').write_text('locus_id\tgenome_id\tcontig\tstart\tend\tstrand\tstate\tsources\tstrong\tmask\n'
                          +''.join(f's\t{g}\tc\t8000\t8020\t+\tF\tA,B\t0\t.\n' for g in 'MN'))
        (d/'groups').write_text('genome_id\tgroup_id\n'+''.join(f'{g}\t{g}\n' for g in 'MNXYZ'))
        self.cmd = [sys.executable,'-B',SCRIPTS/'tevox_multihop.py','--templates',d/'t',
                    '--bridges',d/'v','--groups',d/'groups','--stage','X,Y','--stage','Z']
        for g in 'XYZ':
            (d/g).touch()
            self.cmd.extend(['--direct',g+'='+str(d/g)])

    def execute(self,name,args,ok=True):
        out = self.root/name
        proc = subprocess.run(self.cmd+args+['--output',out],capture_output=True,text=True)
        if ok:
            self.assertEqual(proc.returncode,0,proc.stderr)
            with (out/'calls.tsv').open() as f:
                return list(csv.DictReader(f,delimiter='\t'))
        self.assertNotEqual(proc.returncode,0)
        self.assertFalse(out.exists())
        return proc.stderr

    def test_assembly_reuse(self):
        for g in ['M','Z','bad']:
            msg = self.execute(g+'-fail',['--stage',g,'--replay',self.root],False)
            self.assertIn('disjoint',msg)
        msg = self.execute('alias',['--fasta','A=a','--fasta','B=a'],False)
        self.assertIn('distinct FASTAs',msg)

    @unittest.skipUnless(shutil.which('minimap2'),'optional minimap2')
    def test_end_to_end_nested_projection_and_replay(self):
        rng = random.Random(3157)
        dna = bytes(rng.choice(b'ACGT') for _ in range(16200))
        args = []
        for g in 'ABCMNXYZ':
            f = self.root/(g+'.fa')
            f.write_bytes(b'>c\n'+(dna[:8000]+dna[8020:] if g=='B' else dna)+b'\n')
            args.extend(['--fasta',g+'='+str(f)])
        rows = self.execute('live',args)
        self.assertEqual([r['depth'] for r in rows],['2','2','3'])
        self.assertEqual(rows[-1]['intermediates'],'M,N,X,Y')
        replay = ['--replay',self.root/'live']
        self.assertEqual(rows,self.execute('again',replay))
        (self.root/'live/stage2/coordinates.tsv').write_text('changed')
        self.assertIn('changed intermediate',self.execute('stale',replay,False))


if __name__=='__main__':
    unittest.main()
