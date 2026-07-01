#!/usr/bin/env python3
"""
Companion to alpha_affinity_spectrum.py — affinity spectra of contemporary
Myxococcota and Planctomycetota.

Identical procedure to the alpha analysis, run with Myxococcota and then
Planctomycetota as the focal lineage. For each LECA-OG gene tree containing >=2
leaves of the focal phylum, take that clade's MRCA, compute branch-length
distances to every other leaf, and record the GTDB phylum of the nearest
prokaryotic leaf OUTSIDE the focal phylum (its deepest affinity in that tree).

Shows that the "diverse-donor" signal is not special to Alphaproteobacteria: a
single contemporary Myxococcota or Planctomycetota lineage branches with almost
the entire prokaryotic tree, exactly as alpha does.

Reproduces (complete pass over all 40,950 trees):
    Myxococcota     : 183 of 189 phyla over 17,724 qualifying trees
    Planctomycetota : 184 of 189 phyla over 17,458 qualifying trees

Deps: Python standard library only.
Usage: python myxo_plancto_affinity.py [DATA_DIR]   (DATA_DIR defaults to "data")
"""
import sys, glob
from collections import deque, Counter

DATA = sys.argv[1] if len(sys.argv) > 1 else "data"


def get_sp(h):
    return h.rsplit('_', 1)[0] if (h.count('_') > 1 and '.' not in h) else h.split('_', 1)[0]


# leaf -> (domain, phylum, class) from the authors' taxonomy table
tax = {}
allphyla = set()
for line in open(f"{DATA}/general_data/LECA_proteomes.lng"):
    p = line.rstrip("\n").split("\t")
    if len(p) < 2:
        continue
    d = dict(it.split("__", 1) for it in p[1].split(";") if "__" in it)
    tax[p[0]] = (d.get("d", ""), d.get("p", ""), d.get("c", ""))
    if d.get("d") in ("Bacteria", "Archaea") and d.get("p"):
        allphyla.add(d["p"])


class Nd:
    __slots__ = ('parent', 'ch', 'bl', 'name')

    def __init__(s):
        s.parent = None
        s.ch = []
        s.bl = 0.0
        s.name = None


def parse(s):
    s = s.strip().rstrip(';')
    root = Nd()
    cur = root
    i = 0
    L = len(s)
    while i < L:
        c = s[i]
        if c == '(':
            ch = Nd(); ch.parent = cur; cur.ch.append(ch); cur = ch; i += 1
        elif c == ',':
            sib = Nd(); sib.parent = cur.parent; cur.parent.ch.append(sib); cur = sib; i += 1
        elif c == ')':
            cur = cur.parent; i += 1
        else:
            j = i
            while j < L and s[j] not in '(),':
                j += 1
            tok = s[i:j]; i = j
            if ':' in tok:
                lab, bl = tok.split(':', 1)
                if lab:
                    cur.name = lab
                try:
                    cur.bl = float(bl)
                except ValueError:
                    pass
            elif tok:
                cur.name = tok
    return root


def mrca(ns):
    def anc(n):
        a = []
        while n:
            a.append(n); n = n.parent
        return a
    base = anc(ns[0]); common = set(base)
    for n in ns[1:]:
        common &= set(anc(n))
    for x in base:
        if x in common:
            return x


def spectrum(focal):
    phyla = Counter()
    ntrees = 0
    for fn in sorted(glob.glob(f"{DATA}/LECA_OGs/trees/TOLDB*/*.nwk")):
        s = open(fn).read(); j = s.find('(')
        if j < 0:
            continue
        root = parse(s[j:]); leaves = []; st = [root]
        while st:
            n = st.pop()
            (st.extend(n.ch) if n.ch else leaves.append(n))
        F = [l for l in leaves
             if l.name and (tax.get(get_sp(l.name)) or ("", "", ""))[1] == focal]
        if len(F) < 2:
            continue
        M = mrca(F)
        if M is None:
            continue
        dist = {M: 0.0}; q = deque([M])
        while q:
            nd = q.popleft(); b = dist[nd]
            adj = [(c, c.bl) for c in nd.ch] + ([(nd.parent, nd.bl)] if nd.parent else [])
            for m, el in adj:
                if m not in dist:
                    dist[m] = b + el; q.append(m)
        fid = set(id(x) for x in F); best = None
        for nd, dd in dist.items():
            if not nd.ch and nd.name and id(nd) not in fid:
                t = tax.get(get_sp(nd.name))
                if t and t[0] in ("Bacteria", "Archaea") and t[1] and t[1] != focal:
                    if best is None or dd < best[0]:
                        best = (dd, t[1])
        if best:
            phyla[best[1]] += 1; ntrees += 1
    return ntrees, phyla


for focal in ("Myxococcota", "Planctomycetota"):
    ntrees, phyla = spectrum(focal)
    print(f"{focal}: {len(phyla)} of {len(allphyla)} phyla over {ntrees} qualifying trees; "
          f"not reached: {sorted(allphyla - set(phyla))}")
