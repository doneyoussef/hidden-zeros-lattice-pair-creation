"""E1f — version finale : grille corrigée + couverture (Sauter, gaussiennes, une assistée hors test) (PLAN_STATUS § E1f).
    python experiments/e1c.py --a 0.6 --seed 0   → runs/e1d/a0.6_s0.json"""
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

TRAIN_C = E.TRAIN + [("gauss", {"E0": 0.4, "tau": 4.0}), ("gauss", {"E0": 0.7, "tau": 3.0}),
                     ("assistee", {"E1": 0.25, "tau1": 6.0, "E2": 0.05, "tau2": 2.0, "omega": 1.6})]
ap = argparse.ArgumentParser()
ap.add_argument("--a", type=float, required=True)
ap.add_argument("--seed", type=int, required=True)
ap.add_argument("--maxfev", type=int, default=1500)
g = ap.parse_args()
a, t0 = g.a, time.time()
out = ROOT / "runs" / "e1f"
out.mkdir(parents=True, exist_ok=True)
dtr = E.prepare(TRAIN_C, a, zone_brillouin=True)
dte = E.prepare(E.TEST, a, zone_brillouin=True)
x, f, nf = E.ajuste(lambda th: E.perte_dyn(L.depuis_theta(th, E.R), dtr, a), L.n_theta(E.R), g.seed, g.maxfev)
st = L.depuis_theta(x, E.R, nom="structuré, version finale")
tr, te = E.evalue(st, dtr, a), E.evalue(st, dte, a)
res = {"a": a, "seed": g.seed, "train_impulsions": TRAIN_C, "params": st.params(), "perte": f, "nfev": nf,
       "train": tr, "test": te, "err_D_train_max": max(abs(r["err_D"]) for r in tr),
       "err_D_test_max": max(abs(r["err_D"]) for r in te),
       "err_D_test_mediane": float(np.median([abs(r["err_D"]) for r in te])),
       "violation_C_max": max(r["violation_C"] for r in te), "s": time.time() - t0}
(out / f"a{a:g}_s{g.seed}.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
print("FIN", res["err_D_test_mediane"], res["err_D_test_max"], round(res["s"]), "s", flush=True)
