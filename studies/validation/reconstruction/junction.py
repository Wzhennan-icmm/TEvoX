"""Post hoc splice motif check at the two-group candidate from the arm experiment."""
from pathlib import Path
import sys
from compare import read, joint
from splice import rc
from tevox_locate import fasta_records


def sequence(file,contig):
    for c,dna in fasta_records(file):
        if c==contig:
            return dna
    raise ValueError(contig)


def run(work,fly,outer):
    panel=work/'empty/bundle'
    hits=[r for r in read(panel/'distal.tsv') if r['locus_id']=='U000824']
    measured={r['target']:r for r in read(panel/'proximal.tsv')
              if r['locus_id']=='U000824' and r['source']=='dm6'}
    focus={r['target']:r for r in read(panel/'focus.tsv') if r['locus_id']=='U000824'}
    ref=next(r for r in read(panel/'templates.tsv') if r['locus_id']=='U000824' and r['genome_id']=='dm6')
    if ref['strand']!='-' or ref['start']!=ref['end']:
        raise ValueError('unrecognized dm6 junction')
    x=int(ref['start'])
    ref=rc(sequence(fly/'dm6.fa',ref['contig'])[x-50:x+50])
    scores=[]
    for r in hits:
        g=r['target']
        if g not in focus:
            continue
        file=next(f for f in [work/'genomes'/(g+'.fa.gz'),outer/(g+'.fa.gz'),fly/(g+'.fa')] if f.exists())
        dna=sequence(file,r['contig'])
        a,b=(int(measured[g][k]) for k in ('left','right'))
        window=dna[a-60:b+60] if r['strand']=='+' else rc(dna[-b-60:-a+60])
        if len(window)!=120+b-a:
            raise ValueError('incomplete context')
        # Both RefSeq carriers imply a -3 offset in template coordinates.
        # Report neighboring shifts separately, keeping all unknown states.
        for offset in range(-5,6):
            i=60+offset
            body=rc(window[i:i+b-a])
            motif=(body[:2]+b'-'+body[-2:]).decode() if body else '.'
            spliced=window[i-37:i]+window[i+b-a:i+b-a+37]
            same=sum(l==h and l in b'ACGT' for l,h in zip(spliced,ref[13+offset:87+offset]))
            scores.append((g,focus[g]['group'],focus[g]['state'],b-a,offset,motif,same))
    joint.write(work/'splice/junction.tsv','genome group state gap offset splice matches74'.split(),scores)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
