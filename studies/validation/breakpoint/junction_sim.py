"""Fixed-seed stress cases for coupled and separate insertion models."""
from pathlib import Path
import csv
from random import Random
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_breakpoint as bp

SCENARIOS = ['coincident','duplicated_TA','nearby_9','nearby_18','replacement_6','unrelated']
FIELDS = ('case replicate shift target exact_site within_2bp usable separation_loss '
          'replacement_gain compatible diagnosis').split()


def records(case, replicate):
    rng = Random(181095+100*SCENARIOS.index(case)+replicate)
    def dna(n):
        return ''.join(rng.choices('ACGT',k=n))
    def mutate(bases,rate):
        return ''.join(rng.choice('ACGT'.replace(x,'')) if rng.random()<rate else x for x in bases)
    def emit(name,role,s,g,offset,limit):
        return [name,role,g,'chr1',0,'+',offset,limit,s]
    shift = {'nearby_9':9,'nearby_18':18}.get(case,0)
    host = dna(118)+'TA'+dna(120)
    pivot = 120-shift//2
    lost = 6 if case=='replacement_6' else 0
    sibling = mutate(host,.025)
    rows = [emit('H1','short',host,'first',120,120)]
    for i in (2,3):
        rows.append(emit('H'+str(i),'short',mutate(sibling,.02),'pair',120,120))
    body = dna(110)
    for i,pos in enumerate((pivot,pivot+shift)):
        ancestor = dna(240) if case=='unrelated' else host
        y = mutate(ancestor,.075)
        ins = mutate(body,.15)
        if case=='duplicated_TA':
            y = y[:118]+'TA'+y[120:]
            ins += 'TA'
        full = y[:pos]+ins+y[pos+lost:]
        name = 'C'+str(i)
        rows.append(emit(name,'long',full,name,pos+rng.randint(-5,5),pos+len(ins)+rng.randint(-5,5)))
    return rows,pivot,shift


def read(d):
    with d.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def measure(out):
    rows = []
    with TemporaryDirectory() as tmp:
        p = Path(tmp)
        for case in SCENARIOS:
            for rep in range(16):
                records_,pivot,delta = records(case,rep)
                bp.write(p/'input.tsv',bp.INPUT,records_)
                bp.generate(p/'input.tsv',p,90,20)
                bp.score(p)
                r = read(p/'fits.tsv')[0]
                opts = [] if r['best_cut']=='.' else bp.indices(r['best_cut'])
                distance = min([abs(x-pivot) for x in opts] or [10**6])
                alt = max([int(x['gain_after_one_gap']) for x in read(p/'replacement.tsv')
                           if x['model']=='base' and x['omitted']=='.'] or [-999])
                ok = not any(flag in r['status'] for flag in ('NO_TRANSFER','EDGE','WEAK_FLANK','FEW_CUTS'))
                same = ok and r['loss']=='0' and alt<=0
                rows.append((case,rep,delta,pivot,int(distance==0),int(distance<=2),int(ok),
                             r['loss'],alt,int(same),r['status']))
    bp.write(out/'stress.tsv',FIELDS,rows)


def score(src,dest):
    data = read(src/'stress.tsv')
    if [(r['case'],int(r['replicate'])) for r in data]!=[(case,j) for case in SCENARIOS for j in range(16)]:
        raise ValueError('incomplete stress table')
    rows = []
    for case in SCENARIOS:
        arm = [r for r in data if r['case']==case]
        rows.append((case,len(arm),*(sum(int(r[x]) for r in arm) for x in ('usable','exact_site','within_2bp')),
                     sum(r['separation_loss']=='0' for r in arm),sum(int(r['replacement_gain'])>0 for r in arm),
                     sum(int(r['compatible']) for r in arm)))
    bp.write(dest/'simulation.tsv',('case n usable exact_site within_2bp no_loss '
                                    'prefers_replacement compatible').split(),rows)


if __name__=='__main__':
    {'measure':measure,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))
