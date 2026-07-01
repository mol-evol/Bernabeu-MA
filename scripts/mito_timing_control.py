#!/usr/bin/env python3
"""
Fig. 2 — mitochondrial positive control for the relative-timing method.
The genes the authors assign to Alphaproteobacteria that encode CORE STRUCTURAL subunits
of respiratory Complexes I-V, or mitochondrial ribosomal proteins, are all products of the
single mitochondrial endosymbiosis (one acquisition event). We report the spread of their
deposited RAW stem length (sl) -- the value the authors actually fit in their timing model.
sl and donor assignments are the authors' deposited values (Zenodo 13897946, LECA_waves);
the functional classification (KO whitelist below) is ours.
Usage: python mito_timing_control.py [DATA_DIR]   (DATA_DIR defaults to "data")
"""
import sys, glob, pandas as pd
DATA = sys.argv[1] if len(sys.argv) > 1 else "data"
CORE = {"K03934","K03935","K03936","K03937","K03939","K03940","K03941","K03942","K03943",  # Complex I core
        "K00234","K00235","K00236","K00237",                    # Complex II
        "K00411","K00412","K00413",                             # Complex III
        "K02256","K02261","K02262",                             # Complex IV
        "K02126","K02132","K02133","K02134","K02136","K02137"}  # Complex V (F-type)
w = pd.concat([pd.read_csv(f, sep="\t", low_memory=False)
               for f in glob.glob(DATA + "/LECA_waves/TOLDB*.tsv")], ignore_index=True)
w["sl"] = pd.to_numeric(w.sl, errors="coerce")
w = w.dropna(subset=["sl", "donor"])
a = w[w.donor == "Alphaproteobacteria"].copy()
core = a[a.mLECAOG_KO.isin(CORE)]
ribo = a[a.KO_description.astype(str).str.contains("ribosomal protein", case=False, na=False)]
s = pd.concat([core, ribo]).drop_duplicates()
q = s.sl
print(f"single-event control: {len(s)} genes ({len(core)} core respiratory + {len(ribo)} mitoribosomal)")
print(f"sl full range {q.min():.3f}-{q.max():.2f} = {q.max()/q.min():.0f}-fold;  "
      f"central 95% {q.quantile(.025):.3f}-{q.quantile(.975):.2f} = {q.quantile(.975)/q.quantile(.025):.0f}-fold")
b = a[a.mLECAOG_KO == 'K00235'].sl.min(); c = a[a.mLECAOG_KO == 'K00236'].sl.max()
print(f"SdhB (K00235) sl {b:.3f}; SdhC (K00236) sl {c:.3f} = {c/b:.0f}-fold")
print("donor wave posterior modes (authors' MCMC): Alpha 0.099, Myxo 0.101, Plancto 0.127, Asgard 0.196")
