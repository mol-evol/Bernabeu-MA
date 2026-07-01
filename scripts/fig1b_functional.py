#!/usr/bin/env python3
"""
Fig. 1b — functional composition of each source's LECA contribution.
Each donor-assigned LECA family is classified by its primary deposited COG functional
category. Among families that carry a COG category, we report the percentage that are
informational (J, K, L) and the operational:informational ratio, with operational taken
as the energy/transport/metabolism categories (C, E, F, G, H, I, P, Q).
COG categories are the authors' deposited values (Zenodo 13897946, LECA_waves).
Usage: python fig1b_functional.py [DATA_DIR]   (DATA_DIR defaults to "data")
"""
import sys, glob, string, pandas as pd
DATA = sys.argv[1] if len(sys.argv) > 1 else "data"
w = pd.concat([pd.read_csv(f, sep="\t", low_memory=False)
               for f in sorted(glob.glob(DATA + "/LECA_waves/TOLDB*.tsv"))], ignore_index=True)
w["cat"] = w["COG_category"].astype(str).str[0]
INFO = set("JKL")            # information storage & processing (LGT-resistant)
OPER = set("CEFGHIPQ")       # energy, transport & metabolism (operational)
VALID = set(string.ascii_uppercase)
DON = ["Asgardarchaeota", "Alphaproteobacteria", "Myxococcota", "Planctomycetota"]
print(f"{'donor':22s}{'n(COG)':>8}{'%info(JKL)':>12}{'op:info':>10}")
for d in DON:
    c = w[w.donor == d].cat
    cv = c[c.isin(VALID)]                     # families with a real COG category
    info = int(cv.isin(INFO).sum()); op = int(cv.isin(OPER).sum())
    print(f"{d:22s}{len(cv):8d}{100*info/len(cv):11.0f}%{(op/info if info else float('nan')):10.1f}")
