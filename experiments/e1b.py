"""E1b — opérateur appris contraint composante par composante (PLAN_STATUS § E1b).
Perte = perte dynamique d'E1 + λ · écart de (h_x, h_z) au continu sur |P| ≤ 4. Même entraînement, même test qu'E1.
    python experiments/e1b.py --a 0.6 --seed 0 [--lam 1.0]   → runs/e1b/a0.6_s0.json"""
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


class Hybride:   # copie de experiments/t6_melange.py (t6 s'exécute à l'import)
    def __init__(self, st, mode):
        self.st, self.mode = st, mode

    def PM(self, q, a, m=1.0):
        Pl, Ml = self.st.PM(q, a, m)
        if self.mode == "reseau":
            return Pl, Ml
        P = q / a
        wc, thc = np.hypot(P, m), np.arctan2(P, m)
        wl, thl = np.hypot(Pl, Ml), np.arctan2(Pl, Ml)
        if self.mode == "A":
            return wl * np.sin(thc), wl * np.cos(thc)
        return wc * np.sin(thl), wc * np.cos(thl)


def perte_comp(st, a, Pmax=4.0):
    Pg = np.linspace(-Pmax, Pmax, 801)
    hx, hz = st.PM(a * Pg, a)
    return float(np.mean((hx - Pg) ** 2 + (hz - 1.0) ** 2))


def decompose(st, a, kind, prm):
    A, T = L.impulsion(kind, **prm)
    amax = float(np.max(np.abs(A(np.linspace(-T, T, 2001)))))
    n = int(np.ceil((amax + 6.0) / E.DK))
    ks_v = np.arange(-n, n + 1) * E.DK
    nb = int(np.ceil(np.pi / a / E.DK))
    ks = np.arange(-nb, nb + 1) * E.DK
    nc = L.densites(ks_v, A, T, None, dt=E.DT_VRAI)[0].sum()
    return {m: float(np.log(L.densites(ks, A, T, Hybride(st, m), a=a, dt=E.DT)[0].sum() / nc)) for m in ("reseau", "A", "B")}


ap = argparse.ArgumentParser()
ap.add_argument("--a", type=float, required=True)
ap.add_argument("--seed", type=int, required=True)
ap.add_argument("--lam", type=float, default=1.0)
ap.add_argument("--maxfev", type=int, default=1500)
g = ap.parse_args()
a, t0 = g.a, time.time()
out = ROOT / "runs" / "e1b"
out.mkdir(parents=True, exist_ok=True)
dtr = E.prepare(E.TRAIN, a)
dte = E.prepare(E.TEST, a, zone_brillouin=True)
x, f, nf = E.ajuste(lambda th: E.perte_dyn(L.depuis_theta(th, E.R), dtr, a) + g.lam * perte_comp(L.depuis_theta(th, E.R), a),
                    L.n_theta(E.R), g.seed, g.maxfev)
st = L.depuis_theta(x, E.R, nom="structuré + composantes")
tr, te = E.evalue(st, dtr, a), E.evalue(st, dte, a)
dec = [{"impulsion": k, "p": p, **decompose(st, a, k, p)} for k, p in E.TEST if k in ("sauter", "gauss")]
res = {"a": a, "seed": g.seed, "lam": g.lam, "params": st.params(), "perte": f, "nfev": nf,
       "perte_comp": perte_comp(st, a), "train": tr, "test": te,
       "err_D_train_max": max(abs(r["err_D"]) for r in tr),
       "err_D_test_max": max(abs(r["err_D"]) for r in te),
       "err_D_test_mediane": float(np.median([abs(r["err_D"]) for r in te])),
       "violation_C_max": max(r["violation_C"] for r in te), "decomposition": dec, "s": time.time() - t0}
(out / f"a{a:g}_s{g.seed}.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
print("FIN", res["err_D_test_mediane"], res["err_D_test_max"], round(res["s"]), "s", flush=True)
