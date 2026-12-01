"""E1g, partie B — corriger l'extrapolation en champ fort (PLAN_STATUS § E1g). Configuration d'E1f (grille ZB,
couverture), a = 0,6, plus :
  --bras marge      : perte + 0,01 · max(0, 8 − ΔΓ)²  (ΔΓ : marge des zéros complexes parasites, theorie/T8)
  --bras couverture : impulsion d'entraînement supplémentaire Sauter (1,3 ; 3)
Puis test d'E1 et balayage en champ fort (Sauter τ = 3, E₀ ∈ [0,5 ; 1,5]).
    python experiments/e1g.py --bras marge --seed 0   → runs/e1g/marge_a0.6_s0.json"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments"))
from models import lattice as L  # noqa: E402
import e1 as E  # noqa: E402
import marge_zeros as MZ  # noqa: E402
from e1g_scan import balayage, onset  # noqa: E402

TRAIN_C = E.TRAIN + [("gauss", {"E0": 0.4, "tau": 4.0}), ("gauss", {"E0": 0.7, "tau": 3.0}),
                     ("assistee", {"E1": 0.25, "tau1": 6.0, "E2": 0.05, "tau2": 2.0, "omega": 1.6})]
DG_CIBLE, LAM = 8.0, 0.01
ap = argparse.ArgumentParser()
ap.add_argument("--bras", choices=("marge", "couverture", "marge_couverture"), required=True)
ap.add_argument("--cible", type=float, default=8.0, help="ΔΓ visé (E1g : 8 ; E1i : 10)")
ap.add_argument("--sortie", default="e1g")
ap.add_argument("--seed", type=int, required=True)
ap.add_argument("--a", type=float, default=0.6)
ap.add_argument("--maxfev", type=int, default=1500)
g = ap.parse_args()
a, t0 = g.a, time.time()
train = TRAIN_C + ([("sauter", {"E0": 1.3, "tau": 3.0})] if "couverture" in g.bras else [])
dtr = E.prepare(train, a, zone_brillouin=True)
dte = E.prepare(E.TEST, a, zone_brillouin=True)


def perte(th):
    st = L.depuis_theta(th, E.R)
    f = E.perte_dyn(st, dtr, a)
    if g.bras.startswith("marge"):
        f += LAM * max(0.0, g.cible - MZ.marge(st, a)["dG"]) ** 2
    return f


x, f, nf = E.ajuste(perte, L.n_theta(E.R), g.seed, g.maxfev)
st = L.depuis_theta(x, E.R, nom=f"structuré, E1g {g.bras}")
tr, te = E.evalue(st, dtr, a), E.evalue(st, dte, a)
Es, sc = balayage({"m": st}, a, 1.5)
m = MZ.marge(st, a)
res = {"a": a, "seed": g.seed, "bras": g.bras, "cible": g.cible, "train_impulsions": train, "params": st.params(), "perte": f, "nfev": nf,
       "marge": {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in m.items()},
       "train": tr, "test": te, "err_D_train_max": max(abs(r["err_D"]) for r in tr),
       "err_D_test_max": max(abs(r["err_D"]) for r in te),
       "err_D_test_mediane": float(np.median([abs(r["err_D"]) for r in te])),
       "violation_C_max": max(r["violation_C"] for r in te),
       "scan": {"E0": Es, "ln": sc["m"], "max_abs": float(np.max(np.abs(sc["m"]))), "E_onset": onset(Es, sc["m"])},
       "s": time.time() - t0}
o = ROOT / "runs" / g.sortie
o.mkdir(parents=True, exist_ok=True)
(o / f"{g.bras}_a{a:g}_s{g.seed}.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
print("FIN", res["err_D_test_max"], res["scan"]["max_abs"], m["dG"], round(res["s"]), "s", flush=True)
