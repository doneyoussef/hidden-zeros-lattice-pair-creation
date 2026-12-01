# Hidden zeros in the complex plane predict where lattice simulations of pair creation break down

Code and data for the preprint by Youssef Mouhtada (independent researcher), https://doi.org/10.5281/zenodo.24721493

## Contents
- `sims/`, `models/`, `experiments/` — simulation codes and the scripts of every test in the paper.
- `runs/` — the logged outputs (JSON) from which every number of the paper is read.
- `PREREGISTRATIONS.md` — the dated plans, written before each run (French).
- `RESULTS.md` — the verdicts, criterion by criterion, including failures (French).
- `paper/` — LaTeX sources (English `paper.tex`, French `papier_fr.tex`), PDFs and the figure script.

## Running
Python 3.11+ with `pip install -r requirements.txt`. Examples (from this folder):
```
python experiments/j0.py                         # vérité de Sauter, doubleurs, Wilson
python experiments/e1f.py --a 0.3 --seed 0       # opérateur de Dirac appris (protocole final)
python experiments/e1g_scan.py                   # marge ΔΓ et seuil de champ E* (E1g A)
python experiments/e1h_scan.py                   # règle de Stokes sur 13 opérateurs (E1h)
python experiments/f3_prechauffage_3d.py         # préchauffage 3+1D : Wilson contre Wilson²
python paper/p14/figures.py [--fr]
```
The original runs were executed on cloud CPU sessions; the largest take one to a few hours.

## Statement on the use of LLMs
The theory and research direction are the author's. The code was written by LLMs (Claude) under the author's direction; experiments, pre-registrations and analyses were carried out in collaboration.

## License
Code: MIT. Text and data: CC BY 4.0.
