"""Bridge routing, malformed inputs, synteny, return checks and vote accounting."""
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
import tevox_bridge as bridge
import tevox_joint as joint


def records(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def hit(src, origin='F', state='F', start=1000, strand='+', mask=60):
    body = 20 if origin=='F' else 0
    target = 20 if state=='F' else 0
    mid = ('20=' if body==target and body else '20I' if body else '20D' if target else '')
    return ['site.'+src,str(2400+body),'0',str(2400+body),strand,'chr','20000',str(start),
            str(start+2400+target),'2400',str(2400+max(body,target)),str(mask),
            'tp:A:P','cg:Z:1200='+mid+'1200=']


def paf(path,*rows):
    with path.open('w') as f:
        for row in rows:
            print(*row,sep='\t',file=f)


class Anchors(unittest.TestCase):
    def test_four_ordered_components(self):
        tiles = [t for g in 'AB' for t in bridge.anchors(hit(g,strand='-'),1200,g,1)]
        candidate = dict(contig='chr',strand='-',start=2200,end=2220)
        units = dict(A=1,B=2)
        code,chain = bridge.chain(candidate,tiles,units)
        self.assertEqual(code,'ACCEPT')
        self.assertEqual([x['start'] for x in chain],sorted(x['start'] for x in chain))
        self.assertEqual(bridge.chain(candidate,tiles,dict(A=1,B=1))[0],'SINGLE_CHAIN_SOURCE')
        tiles[2]['strand']='+'
        self.assertEqual(bridge.chain(candidate,tiles,units)[0],'SYNTENY_CONFLICT')
        self.assertEqual(bridge.chain(candidate,tiles[:1],units)[0],'MISSING_CHAIN_L')

    def test_refine_isolated_gap_only(self):
        for x in (1197,1204,1200):
            h=hit('a','J','J')
            h[8]='3404'
            h[-1]=f'cg:Z:{x}=4D{2400-x}='
            h[10]='2404'
            raw=bridge.loc.trace(h,0,20)
            self.assertEqual(raw['state'],'?')
            adjusted=bridge.refine(h,raw,1200,20)
            if x==1200:
                self.assertEqual(adjusted['state'],'?')
            else:
                self.assertEqual(adjusted['state'],'J')
                self.assertEqual(adjusted['start'],2204 if x<1200 else 2200)


class Projection(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root=r=Path(temp.name)
        self.t=r/'templates'
        self.t.write_text('locus_id\tgenome_id\tcontig\tstart\tend\tstrand\tmask\n'
                          'site\ta\tchr\t1200\t1220\t+\t.\nsite\tb\tchr\t1200\t1200\t+\t.\n'
                          'site\tc\tchr\t1200\t1200\t+\t.\n')
        self.v=r/'bridges'
        self.v.write_text('\t'.join(bridge.loc.CALL_COLUMNS)+'\n'+''.join(
            f'site\t{g}\tchr\t1200\t1220\t+\tF\ta,b\t0\t.\n' for g in 'XYZ'))
        self.g=r/'groups'
        self.g.write_text('genome_id\tgroup_id\nX\tG1\nY\tG1\nZ\tG2\n')
        self.a=r/'original'
        self.m=r/'via'
        self.a.touch()
        self.cmd=[sys.executable,'-B',SCRIPTS/'tevox_bridge.py','--templates',self.t,
                  '--bridges',self.v,'--groups',self.g,'--direct',f'out={self.a}']
        self.checked=[sys.executable,'-B',SCRIPTS/'tevox_bridge_check.py','--templates',self.t,
                      '--bridges',self.v]

    def run_tool(self,args,name,error=False):
        dest=self.root/name
        p=subprocess.run(args+['--output',dest],capture_output=True,text=True)
        if error:
            self.assertNotEqual(p.returncode,0)
            self.assertNotIn('Traceback',p.stderr)
            self.assertFalse(dest.exists())
        else:
            self.assertEqual(p.returncode,0,p.stderr)
            return records(dest/'calls.tsv')

    def project(self,name,*args,error=False):
        return self.run_tool(self.cmd+['--via',f'out={self.m}',*args],name,error)

    def test_group_and_ancestry_not_seed_counts(self):
        paf(self.m,hit('X'),hit('Y'))
        self.assertFalse(self.project('same'))
        paf(self.m,hit('X'),hit('Z'))
        row,=self.project('independent')
        self.assertEqual((row['method'],row['sources'],row['intermediates']),('BRIDGE','a,b','X,Z'))
        self.assertEqual((row['start'],row['end']),('2200','2220'))
        self.project('dup','--via',f'another={self.m}',error=True)
        self.project('self','--via',f'X={self.g}',error=True)
        self.v.write_text(self.v.read_text().replace('a,b','a,a'))
        self.project('bad',error=True)

    def test_nested_bridge_rejected(self):
        paf(self.m,hit('X'),hit('Z'))
        data=self.v.read_text().splitlines()
        self.v.write_text('\n'.join([data[0]+'\tintermediates',data[1]+'\tout'])+'\n')
        self.project('nested',error=True)

    def test_mixed_chain_and_conflict(self):
        paf(self.m,hit('X','F','J'))
        paf(self.a,hit('b','J','J'))
        row,=self.project('flip')
        self.assertEqual((row['state'],row['method']),('J','MIXED'))
        bed=self.root/'mask'
        bed.write_text('chr\t2195\t2205\n')
        self.assertFalse(self.project('masked','--mask',f'out={bed}'))
        paf(self.m,hit('X'))
        self.assertFalse(self.project('contrary'))
        paf(self.a,hit('a'),hit('b','J','F'))
        paf(self.m,hit('X',start=1100))
        self.assertFalse(self.project('shift'))
        paf(self.m,hit('X',start=1020),hit('Y'),hit('Z'))
        self.assertFalse(self.project('nonindependent'))

    def test_roundtrip_synthetic_genomes(self):
        if not shutil.which('minimap2'):
            self.skipTest('optional minimap2')
        rng=random.Random(271)
        dna=bytes(rng.choice(b'ACGT') for _ in range(16100))
        args=[]
        for g in ['X','Y','Z','out','a','b','c']:
            path=self.root/(g+'.fa')
            path.write_bytes(b'>chr\n'+(dna[:8000]+dna[8020:] if g in 'bc' else dna)+b'\n')
            args.extend(['--fasta',f'{g}={path}'])
        for path in (self.t,self.v):
            path.write_text(path.read_text().replace('1200','8000').replace('1220','8020'))
        self.assertEqual(len(self.run_tool(self.cmd+args[:8],'mapped')),1)
        calls=self.root/'mapped/calls.tsv'
        cmd=self.checked+['--calls',calls]
        self.assertEqual(len(self.run_tool(cmd+args,'back')),1)
        for level in ['three','four']:
            result=self.run_tool(cmd+['--level',level,'--replay',self.root/'back'],level)
            self.assertEqual(result,records(calls))
        self.t.write_text(self.t.read_text().replace('8000','8001'))
        self.run_tool(cmd+['--replay',self.root/'back'],'bad-replay',True)

    def test_no_phantom_quorum(self):
        paf(self.m,hit('X'),hit('Z'))
        self.project('only')
        outer=self.root/'outer'
        outer.write_text(self.g.read_text()+'out\tZ9\n')
        args=[sys.executable,'-B',SCRIPTS/'tevox_joint.py','--templates',self.t,'--mode','indel',
              '--calls',self.root/'only/calls.tsv','--outgroups',outer,'--min-groups','1',
              '--output',self.root/'tree']
        result=subprocess.run(args,capture_output=True)
        self.assertEqual(result.returncode,0,result.stderr)
        self.assertEqual(records(self.root/'tree/loci.tsv')[0]['status'],'insufficient')
        self.assertEqual(records(self.root/'tree/dependencies.tsv')[0]['intermediates'],'X,Z')

    def test_joint_with_first_leg(self):
        paf(self.m,hit('X'),hit('Z'))
        self.project('only')
        outer=self.root/'outer'
        outer.write_text(self.g.read_text()+'out\tZ9\n')
        args=[sys.executable,'-B',SCRIPTS/'tevox_joint.py','--templates',self.t,'--mode','indel',
              '--calls',self.root/'only/calls.tsv','--outgroups',outer,'--bridges',self.v]
        p=subprocess.run(args+['--output',self.root/'tree'],capture_output=True)
        self.assertEqual(p.returncode,0,p.stderr)
        group=next(r for r in records(self.root/'tree/groups.tsv') if r['group_id']=='Z9')
        self.assertEqual((group['used'],group['independent_used'],group['veto_only_used']),('1','0','1'))
        self.v.write_text('\n'.join(self.v.read_text().splitlines()[:-1])+'\n')
        self.run_tool(args,'missing',True)

    def test_group_deletion_invalidates_child(self):
        groups=dict(x='X',y='Y',z='Z',w='W')
        deps={'w':{'x'}}
        def check(outer,omit=None):
            return joint.polarize(dict(zip('abcxyzw','110'+outer)),
                                  'abc',groups,2,'indel',omit,deps)[0]
        self.assertEqual(check('0??0'),'insufficient')
        self.assertEqual(check('0001'),'conflict')
        self.assertEqual(check('0001','X'),'used')
        self.assertEqual(check('0001','Y'),'conflict')


if __name__=='__main__':
    unittest.main()
