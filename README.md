# Bernabeu-MA — analysis code

Code for the Matters Arising by J. O. McInerney & W. F. Martin on Bernabeu, Manzano-Morales,
Marcet-Houben & Gabaldón, "Gene ancestries reveal diverse microbial associations during
eukaryogenesis," *Nature* (2026), doi:10.1038/s41586-026-10639-9.

**Data are not included.** All inputs are from the authors' deposit, Zenodo 13897946
(https://doi.org/10.5281/zenodo.13897946). Download and unpack it, then pass the path to each
script. Requires Python 3.9+ and `pandas` (the two tree scripts use only the standard library).

| Script | Reproduces |
|---|---|
| `scripts/alpha_affinity_spectrum.py` | Fig. 1a — a single alphaproteobacterial lineage branches with 185/189 phyla (16,275 trees; 12.0% Myxo/Plancto) |
| `scripts/myxo_plancto_affinity.py` | Fig. 1a — Myxococcota 183/189, Planctomycetota 184/189 |
| `scripts/fig1b_functional.py` | Fig. 1b — informational vs operational composition per donor |
| `scripts/mito_timing_control.py` | Fig. 2 — 229 single-event genes span ~110-fold in stem length; SdhB/SdhC 13-fold |
| `scripts/alpha_patristic_rank.py` | median nearest-alpha rank 49 of ~296 prokaryotic leaves |

Run each as: `python scripts/<script>.py /path/to/zenodo_13897946`

MIT licensed (see `LICENSE`).
