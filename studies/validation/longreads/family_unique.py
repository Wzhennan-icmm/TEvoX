"""Screen for repeat-rich host backgrounds using each assembly's own anchors."""
from family_context import contexts,TemporaryDirectory,Path,sys,write,genomes,defaultdict,subprocess

HEADER='assembly query qlen qstart qend strand contig clen start end matches span mapq'.split()


def run(b,d):
    hits=[]
    probes=defaultdict(list)
    for r,l,s,h in contexts(b,d):
        for t,x in [('L',l),('R',h)]:
            probes[r['assembly']].append('>'+r['id']+t+'\n'+x+'\n')
    for genome,species,path in genomes(b):
        if not probes[genome]:continue
        cmd=['minimap2','-x','asm5','-t','1','-N','50','-p','0.4','-c',path,'-']
        for line in subprocess.check_output(cmd,input=''.join(probes[genome]),text=True,stderr=subprocess.DEVNULL).splitlines():
            r=line.split('\t')[:12]
            if int(r[10])>=150:hits.append([genome,*r])
        print(genome,len(hits),flush=True)
    write(d/'unique.tsv.gz',HEADER,hits)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
