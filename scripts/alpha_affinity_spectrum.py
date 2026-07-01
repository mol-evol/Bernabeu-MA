#!/usr/bin/env python3
"""
Fig. 1a — affinity spectrum of a contemporary Alphaproteobacteria lineage.
Complete pass over all LECA-OG gene trees. For each tree with >=2 Alphaproteobacteria
leaves, take the alpha clade's MRCA, compute branch-length distances to all leaves, and
record the GTDB phylum of the nearest prokaryotic leaf OUTSIDE Proteobacteria (deep affinity).
Reports the number of distinct phyla reached (185 of 189) over 16,275 qualifying trees.
Deps: none beyond the Python standard library. Usage: python alpha_affinity_spectrum.py [DATA_DIR]
"""
import sys,glob,re
from collections import deque,Counter
DATA=sys.argv[1] if len(sys.argv)>1 else "data"
def get_sp(h): return h.rsplit('_',1)[0] if (h.count('_')>1 and '.' not in h) else h.split('_',1)[0]
tax={}; alpha=set(); allphyla=set()
for line in open(f"{DATA}/general_data/LECA_proteomes.lng"):
    p=line.rstrip("\n").split("\t")
    if len(p)<2: continue
    d=dict(it.split("__",1) for it in p[1].split(";") if "__" in it)
    tax[p[0]]=(d.get("d",""),d.get("p",""),d.get("c",""))
    if d.get("c")=="Alphaproteobacteria": alpha.add(p[0])
    if d.get("d") in ("Bacteria","Archaea") and d.get("p"): allphyla.add(d["p"])
class Nd:
    __slots__=('parent','ch','bl','name')
    def __init__(s): s.parent=None; s.ch=[]; s.bl=0.0; s.name=None
def parse(s):
    s=s.strip().rstrip(';'); root=Nd(); cur=root; i=0; L=len(s)
    while i<L:
        c=s[i]
        if c=='(': ch=Nd(); ch.parent=cur; cur.ch.append(ch); cur=ch; i+=1
        elif c==',': sib=Nd(); sib.parent=cur.parent; cur.parent.ch.append(sib); cur=sib; i+=1
        elif c==')': cur=cur.parent; i+=1
        else:
            j=i
            while j<L and s[j] not in '(),': j+=1
            tok=s[i:j]; i=j
            if ':' in tok:
                lab,bl=tok.split(':',1)
                if lab: cur.name=lab
                try: cur.bl=float(bl)
                except: pass
            elif tok: cur.name=tok
    return root
def mrca(ns):
    def anc(n):
        a=[]
        while n: a.append(n); n=n.parent
        return a
    base=anc(ns[0]); common=set(base)
    for n in ns[1:]: common&=set(anc(n))
    for x in base:
        if x in common: return x
phyla=Counter(); ntrees=0; mp=0
for fn in sorted(glob.glob(f"{DATA}/LECA_OGs/trees/TOLDB*/*.nwk")):
    s=open(fn).read(); j=s.find('(')
    if j<0: continue
    root=parse(s[j:]); leaves=[]; st=[root]
    while st:
        n=st.pop()
        (st.extend(n.ch) if n.ch else leaves.append(n))
    A=[l for l in leaves if l.name and get_sp(l.name) in alpha]
    if len(A)<2: continue
    M=mrca(A)
    if M is None: continue
    dist={M:0.0}; q=deque([M])
    while q:
        nd=q.popleft(); b=dist[nd]
        adj=[(c,c.bl) for c in nd.ch]+([(nd.parent,nd.bl)] if nd.parent else [])
        for m,el in adj:
            if m not in dist: dist[m]=b+el; q.append(m)
    aid=set(id(x) for x in A); best=None
    for nd,dd in dist.items():
        if not nd.ch and nd.name and id(nd) not in aid:
            t=tax.get(get_sp(nd.name))
            if t and t[0] in ("Bacteria","Archaea") and t[1] and t[1] not in ("Proteobacteria","Pseudomonadota") and t[2]!="Alphaproteobacteria":
                if best is None or dd<best[0]: best=(dd,t[1])
    if best:
        phyla[best[1]]+=1; ntrees+=1
        if best[1] in ("Myxococcota","Planctomycetota"): mp+=1
print(f"qualifying trees (>=2 alpha leaves): {ntrees}")
print(f"distinct phyla reached: {len(phyla)} of {len(allphyla)}")
print(f"Myxococcota/Planctomycetota nearest: {100*mp/ntrees:.1f}%")
print("not reached:", sorted(allphyla-set(phyla)))
