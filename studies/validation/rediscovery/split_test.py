"""Small deterministic genome-wide controls for split_scan.cpp and decisions."""
import gzip
import subprocess
import tempfile
from pathlib import Path
import random
from split import VETO, chain, write, Y, E
from split_score import signal
from split_follow import rc, renew

def scanner(folder):
    exe=folder/'scan'
    subprocess.run(['c++','-std=c++17','-O3',str(Path(__file__).with_name('split_scan.cpp')),'-o',str(exe)],check=True)
    rng=random.Random(65177)
    def dna(n=1800):
        return ''.join(rng.choices('ACGT',k=n))
    controls=['kept','empty','rev_kept','rev_empty','copy','right_gap','different_contig','flipped','left_gap']
    refs=[]
    sources=[]
    sites=[]
    for name in controls:
        left,right,body=dna(),dna(),dna(220)
        sources.append('>'+name+'\n'+left+body+right+'\n')
        sites.append(name+' src:'+name+' 1800 2020\n')
        target=left+('' if name.endswith('empty') else body)+right
        if name.startswith('rev_'):target=rc(target)
        if name=='copy':refs.append('>second\n'+target+'\n')
        if name=='right_gap':target=left+body+'N'*1800
        if name=='left_gap':target='N'*1800+body+right
        if name=='different_contig':
            target=left
            refs.append('>other\n'+right+'\n')
        if name=='flipped':target=left+body+rc(right)
        refs.append('>'+name+'\n'+target+'\n')
    (folder/'t.fa').write_text(''.join(refs))
    (folder/'q.fa').write_text(''.join(sources))
    got=subprocess.run([exe,'t.fa','src:q.fa'],cwd=folder,input=''.join(sites),text=True,
                       stdout=subprocess.PIPE,check=True)
    calls=[r.split()[:6] for r in got.stdout.splitlines()]
    assert calls==[
        ['kept','kept','1800','2020','+','220'],
        ['empty','empty','1800','1800','+','0'],
        ['rev_kept','rev_kept','2020','1800','-','220'],
        ['rev_empty','rev_empty','1800','1800','-','0']
    ],calls
    print('Forward / reverse retained and deleted passed. Five ambiguous cases rejected.')

def judge():
    def make(native='J',start=100,code='JOIN'):
        return code,dict(native=native,start=start,end=start,contig='x',strand='+')
    joined=make()
    assert renew.judge([joined,joined])=='PAIRED'
    assert renew.judge([joined,make(start=130)])=='OFFSET'
    assert renew.judge([joined,joined,make('F',code='RETAINED')])=='DISCORDANT'
    assert renew.judge([joined,('NO_SPAN',None)])=='INSUFFICIENT'
    assert renew.judge([joined,('COMPETITION',None)])=='COMPETITION'
    assert all(VETO.search(f) for f in ['DNAREP1_DM','DNA-REP-1','DINE-1','INE1','TART_DV','TART'])
    assert not VETO.search('MARINA')
    assert list(chain([(0,50),(30,45),(100,200),(360,390)],50))==[[(0,50),(30,45),(100,200)]]
    print('Cut agreement, retained conflict, competition, veto and nested intervals passed.')


def family_checks(folder):
    """Sequence vetoes and strand normalization must apply to both carriers."""
    write(folder/'families.tsv','reference family excluded strand',
          [('ref','A',0,'+'),('reverse','A',0,'-'),('masked','B',1,'+')])
    m={}
    for k in ('good','label','legacy','alias','mismatch'):
        for g in (Y,E):
            m[k,g]=dict(a=100,b=200,known='1',veto=str(int(k=='label' and g==E)))
    def hit(q,target,reverse=False):
        start,stop=(100,1) if reverse else (1,100)
        return f'{q}\t{target}\t100\t1\t100\t{start}\t{stop}\t130\t1e-25\t97\t100\n'
    with gzip.open(folder/'bodies.yes.tsv.gz','wt') as f:
        f.write(hit('good.'+Y,'good.'+E))
    for mask in ('yes','no'):
        with gzip.open(folder/f'library.{mask}.tsv.gz','wt') as f:
            for k,g in m:
                f.write(hit(k+'.'+g,'ref' if g==Y else 'reverse',g==E and k!='mismatch'))
            if mask=='no':
                f.write(hit('alias.'+Y,'masked'))
        with gzip.open(folder/f'excluded.{mask}.tsv.gz','wt') as f:
            if mask=='yes':
                f.write(hit('legacy.'+E,'legacy_ref'))
    blocked,hits,bodies=signal(folder,m)
    assert blocked=={'label':{'LABEL'},'legacy':{'EXCLUDED'},'alias':{'LIBRARY'}}
    assert hits['good',Y]&hits['good',E] and bodies['good']==1.0
    assert not hits['mismatch',Y]&hits['mismatch',E]
    print('Oriented family matches, reverse reference, aliases and historical veto passed.')

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        scanner(Path(tmp))
        family_checks(Path(tmp))
    judge()
