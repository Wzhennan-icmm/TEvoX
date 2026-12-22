#!/usr/bin/env python3
"""Fitch-parsimony event candidates from a TEvoX locus-state matrix."""
from __future__ import annotations

import gzip
from pathlib import Path
import argparse,csv,dataclasses,pathlib,re,sys
@dataclasses.dataclass(eq=False)
class Node:
    name:str
    children:list['Node']=dataclasses.field(default_factory=list)
    parent:'Node|None'=None
    @property
    def tip(self): return not self.children
class Parser:
    def __init__(self,text): self.t=[x for x in re.findall(r'\s*([(),:;]|[^(),:;\s]+)',text) if x];self.i=0;self.k=0
    def peek(self): return self.t[self.i] if self.i<len(self.t) else None
    def take(self,x=None):
        y=self.peek()
        if y is None or x is not None and y!=x: raise ValueError(f'expected {x!r}, found {y!r}')
        self.i+=1;return y
    def sub(self):
        if self.peek()=='(':
            self.take('(');ch=[self.sub()]
            while self.peek()==',':self.take(',');ch.append(self.sub())
            self.take(')');name=self.take() if self.peek() not in {None,',',')',':',';'} else '';n=Node(name,ch)
            for c in ch:c.parent=n
        else:
            if self.peek() in {None,',',')',':',';'}:raise ValueError('missing tip name')
            n=Node(self.take())
        if self.peek()==':':self.take(':');float(self.take())
        return n
    def parse(self):
        root=self.sub()
        if self.peek()==';':self.take(';')
        if self.i!=len(self.t):raise ValueError('unexpected Newick token')
        # Numeric internal labels in a TEvoX tree are bootstrap support.
        # Repeated support values must not become duplicate event node IDs.
        used = set()
        for node in pre(root):
            if not node.tip and re.fullmatch(r"[0-9]+(?:[.][0-9]+)?", node.name):
                node.name = ""
            if node.name:
                if node.name in used:
                    raise ValueError(f"duplicate tree node {node.name}")
                used.add(node.name)
        for node in post(root):
            if not node.name:
                while True:
                    self.k += 1
                    node.name = f"internal_{self.k}"
                    if node.name not in used:
                        used.add(node.name)
                        break
        return root
def table_path(path):
    path = Path(path)
    compressed = Path(str(path) + ".gz")
    if path.suffix == ".tsv" and compressed.is_file():
        if path.is_file():
            raise ValueError("ambiguous plain/compressed table: " + str(path))
        return compressed
    return path


def open_table(path):
    path = table_path(path)
    return gzip.open(path, "rt", newline="", encoding="utf-8") if path.suffix == ".gz" else path.open(newline="", encoding="utf-8")


def post(n):
    for c in n.children:yield from post(c)
    yield n
def pre(n):
    yield n
    for c in n.children:yield from pre(c)
def load(path):
    loci=[];m={}
    with open_table(path) as h:
        r=csv.DictReader(h,delimiter='\t')
        if not r.fieldnames or not {'locus_id','genome_id','state'}<=set(r.fieldnames):raise ValueError('states TSV requires locus_id, genome_id and state')
        for row in r:
            l,g,s=row['locus_id'],row['genome_id'],row['state']
            if l not in m:m[l]={};loci.append(l)
            if g in m[l]:raise ValueError(f'duplicate {l}/{g}')
            m[l][g]={1} if s in {'PRESENT_ANNOTATED','PRESENT_UNANNOTATED'} else {0} if s=='EMPTY_SITE_CONFIRMED' else {0,1}
    if not loci:raise ValueError('states TSV has no rows')
    return loci,m
def load_matrix(path):
    """Consume exactly the filtered loci and missing calls used by tevox-tree."""
    states = {"1": {1}, "0": {0}, "?": {0, 1}}
    matrix = {}
    with open_table(path) as handle:
        rows = csv.reader(handle, delimiter="\t")
        header = next(rows, [])
        if (len(header) < 3 or header[0] != "locus_id" or len(set(header)) != len(header)
                or not all(header)):
            raise ValueError("expected a tevox-tree matrix with unique genome IDs")
        for row in rows:
            if (len(row) != len(header) or not row[0] or row[0] in matrix
                    or any(v not in states for v in row[1:])):
                raise ValueError(f"invalid or duplicate matrix row at line {rows.line_num}")
            matrix[row[0]] = {g: states[v] for g, v in zip(header[1:], row[1:])}
    if not matrix:
        raise ValueError("matrix has no retained loci")
    return list(matrix), matrix


def fitch(root, tips):
    """Unit-cost binary parsimony on binary trees and polytomies.

    Report the union of states across all globally optimal reconstructions.
    A deterministic representative is used when listing candidate events.
    """
    costs = {}
    for node in post(root):
        if node.tip:
            observed = tips.get(node.name, {0, 1})
            costs[node] = tuple(0 if s in observed else float("inf") for s in (0, 1))
        else:
            costs[node] = tuple(sum(min(costs[c][s], costs[c][1 - s] + 1)
                                    for c in node.children) for s in (0, 1))
    score = min(costs[root])
    possible = {root: {s for s in (0, 1) if costs[root][s] == score}}
    assigned = {root: min(possible[root])}
    for node in pre(root):
        for child in node.children:
            possible[child] = set()
            for parent_state in possible[node]:
                stay, change = costs[child][parent_state], costs[child][1 - parent_state] + 1
                if stay <= change:
                    possible[child].add(parent_state)
                if change <= stay:
                    possible[child].add(1 - parent_state)
                if parent_state == assigned[node]:
                    assigned[child] = parent_state if stay <= change else 1 - parent_state
    return score, possible, assigned


def main():
    ap=argparse.ArgumentParser(description='Infer candidate TE gains/losses with Fitch parsimony')
    source = ap.add_mutually_exclusive_group(required=True)
    source.add_argument("--states", type=Path, help="legacy long-form TEvoX states")
    source.add_argument("--matrix", type=Path, help="filtered .matrix.tsv from tevox-tree")
    ap.add_argument("--tree", type=Path, required=True, help="rooted Newick tree")
    ap.add_argument("-o", "--output", default="tevox_phylo")
    a = ap.parse_args()
    try:
        root = Parser(a.tree.read_text()).parse()
        loci, m = load_matrix(a.matrix) if a.matrix else load(a.states)
        tips = [n.name for n in pre(root) if n.tip]
        if a.matrix and set(m[loci[0]]) != set(tips):
            raise ValueError("matrix genome IDs and tree tips must match")
        if len(tips)!=len(set(tips)):raise ValueError('duplicate tree tips')
        extra={g for x in m.values() for g in x}-set(tips)
        if extra:raise ValueError('genomes absent from tree: '+','.join(sorted(extra)))
        ep=pathlib.Path(a.output+'.events.tsv');sp=pathlib.Path(a.output+'.ancestral_states.tsv');count=0
        with ep.open('w',newline='') as eh,sp.open('w',newline='') as sh:
            ew=csv.writer(eh,delimiter='\t',lineterminator='\n');sw=csv.writer(sh,delimiter='\t',lineterminator='\n');ew.writerow(['locus_id','event','parent','child','parsimony_score','ambiguous']);sw.writerow(['locus_id','node','assigned_state','possible_states'])
            for l in loci:
                score,p,x=fitch(root,m[l])
                for n in pre(root):
                    sw.writerow([l,n.name,'present' if x[n] else 'absent',','.join('present' if z else 'absent' for z in sorted(p[n]))])
                    if n.parent and x[n]!=x[n.parent]:count+=1;ew.writerow([l,'gain' if x[n] else 'loss',n.parent.name,n.name,score,str(len(p[n])>1 or len(p[n.parent])>1).lower()])
        print(f'TEvoX phylo inferred {count} candidate event(s) across {len(loci)} locus/loci.')
        return 0
    except (OSError,ValueError) as e:print(f'tevox_phylo: {e}',file=sys.stderr);return 1
if __name__=='__main__':raise SystemExit(main())
