#!/usr/bin/env python3
"""
Patristic proximity of the eukaryotic LECA clade to Alphaproteobacteria, for the genes
the authors assign to Myxococcota or Planctomycetota (supports the main-text statement
that these genes "sit far from any alphaproteobacterium").

For each such LECA we take the eukaryotic clade's MRCA, compute the branch-length
(patristic) distance from it to every prokaryotic leaf, rank the prokaryotic leaves by
that distance, and record the rank of the nearest alphaproteobacterial leaf.

Reproduces: median nearest-alpha rank ~49 of ~296 prokaryotic leaves
(Myxococcota 45, Planctomycetota 56); alpha is the single nearest prokaryote in only ~2%
of trees. Donor assignments and eukaryotic LECA membership (LECA_seqs) are the authors'
deposited values (Zenodo 13897946, LECA_OGs/monophyletic_LECAs); GTDB taxonomy from
general_data/LECA_proteomes.lng.

Deps: Python standard library only.
Usage: python alpha_patristic_rank.py [DATA_DIR]   (DATA_DIR defaults to "data")
"""
import sys, csv, os, statistics as st
from collections import deque
csv.field_size_limit(1 << 30)
DATA = sys.argv[1] if len(sys.argv) > 1 else "data"

def get_sp(h):
    return h.rsplit('_', 1)[0] if (h.count('_') > 1 and '.' not in h) else h.split('_', 1)[0]

tax = {}
for line in open(f"{DATA}/general_data/LECA_proteomes.lng"):
    p = line.rstrip("\n").split("\t")
    if len(p) < 2:
        continue
    d = dict(it.split("__", 1) for it in p[1].split(";") if "__" in it)
    tax[p[0]] = (d.get("d", ""), d.get("p", ""), d.get("c", ""))

class Nd:
    __slots__ = ('parent', 'ch', 'bl', 'name')
    def __init__(s): s.parent = None; s.ch = []; s.bl = 0.0; s.name = None
def parse(s):
    s = s.strip().rstrip(';'); root = Nd(); cur = root; i = 0; L = len(s)
    while i < L:
        c = s[i]
        if c == '(': ch = Nd(); ch.parent = cur; cur.ch.append(ch); cur = ch; i += 1
        elif c == ',': sib = Nd(); sib.parent = cur.parent; cur.parent.ch.append(sib); cur = sib; i += 1
        elif c == ')': cur = cur.parent; i += 1
        else:
            j = i
            while j < L and s[j] not in '(),': j += 1
            tok = s[i:j]; i = j
            if ':' in tok:
                lab, bl = tok.split(':', 1)
                if lab: cur.name = lab
                try: cur.bl = float(bl)
                except ValueError: pass
            elif tok: cur.name = tok
    return root
def mrca(ns):
    def anc(n):
        a = []
        while n: a.append(n); n = n.parent
        return a
    base = anc(ns[0]); common = set(base)
    for n in ns[1:]: common &= set(anc(n))
    for x in base:
        if x in common: return x

results = []   # (donor, n_prok, n_alpha, alpha_rank_or_None)
for db in "ABC":
    fn = f"{DATA}/LECA_OGs/monophyletic_LECAs/TOLDB{db}.tsv"
    if not os.path.exists(fn):
        continue
    for r in csv.DictReader(open(fn), delimiter="\t"):
        if r.get("donor") not in ("Myxococcota", "Planctomycetota"):
            continue
        tf = f"{DATA}/LECA_OGs/trees/TOLDB{db}/{r['Orthogroup']}.nwk"
        if not os.path.exists(tf):
            continue
        s = open(tf).read(); j = s.find('(')
        if j < 0:
            continue
        try: root = parse(s[j:])
        except Exception: continue
        leaves = []; stk = [root]
        while stk:
            x = stk.pop(); (stk.extend(x.ch) if x.ch else leaves.append(x))
        euset = set(str(r.get("LECA_seqs", "")).split(";"))
        euk = [l for l in leaves if l.name in euset]
        if len(euk) < 1:
            continue
        M = mrca(euk) if len(euk) > 1 else euk[0]
        if M is None:
            continue
        dist = {M: 0.0}; q = deque([M])
        while q:
            nd = q.popleft(); b = dist[nd]
            for m, el in [(c, c.bl) for c in nd.ch] + ([(nd.parent, nd.bl)] if nd.parent else []):
                if m not in dist: dist[m] = b + el; q.append(m)
        prok = []
        for l in leaves:
            if l.name in euset: continue
            t = tax.get(get_sp(l.name))
            if t and t[0] in ("Bacteria", "Archaea") and l in dist:
                prok.append((dist[l], t[2] == "Alphaproteobacteria"))
        if not prok:
            continue
        adist = [d for d, a in prok if a]
        rank = None
        if adist:
            mind = min(adist); rank = 1 + sum(1 for d, a in prok if (not a) and d < mind)
        results.append((r["donor"], len(prok), len(adist), rank))

def summarise(label, rows):
    rk = [x[3] for x in rows if x[3] is not None]
    npk = [x[1] for x in rows]
    if not rk:
        print(f"{label}: no trees with an alphaproteobacterial leaf"); return
    print(f"{label}: {len(rows)} LECAs ({len(rk)} with an alpha leaf); "
          f"median nearest-alpha rank {int(st.median(rk))} of median {int(st.median(npk))} prokaryotic leaves; "
          f"alpha nearest {100*sum(1 for x in rk if x==1)/len(rk):.0f}%, top-5 {100*sum(1 for x in rk if x<=5)/len(rk):.0f}%")

for dn in ("Myxococcota", "Planctomycetota"):
    summarise(dn, [x for x in results if x[0] == dn])
summarise("Myxococcota + Planctomycetota", results)
