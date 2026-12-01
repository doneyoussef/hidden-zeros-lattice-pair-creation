"""E1g, partie A — balayage en champ fort des opérateurs appris (PLAN_STATUS § E1g).
Sauter τ = 3, E₀ ∈ [0,5 ; E_max] pas 0,05 ; ln(n/n_c) ; seuil d'apparition E_onset = premier E₀ où |ln| > 0,02.
Prédiction (theorie/T8, experiments/marge_zeros.py) : E* = ΔΓ / ln 100.
    python experiments/e1g_scan.py --a 0.6 --emax 1.5 --modeles runs/e1c/a0.6_s0.json ... --sortie scan_a06
    → runs/e1g/<sortie>.json"""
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
import marge_zeros as MZ  # noqa: E402

DK, DT, DT_VRAI, TAU, SEUIL = 0.04, 0.02, 0.005, 3.0, 0.02


def balayage(stencils, a, emax, emin=0.5):
    nb = int(np.ceil(np.pi / a / DK))
    ks = np.arange(-nb, nb + 1) * DK
    Es = np.round(np.arange(emin, emax + 1e-9, 0.05), 4)
    out = {nom: [] for nom in stencils}
    for E0 in Es:
        A, T = L.impulsion("sauter", E0=float(E0), tau=TAU)
        n = int(np.ceil((E0 * TAU + 6) / DK))
        kv = np.arange(-n, n + 1) * DK
        nc = L.densites(kv, A, T, None, dt=DT_VRAI)[0].sum()
        for nom, st in stencils.items():
            out[nom].append(float(np.log(L.densites(ks, A, T, st, a=a, dt=DT)[0].sum() / nc)))
        print(f"E0={E0:.2f}", " ".join(f"{v[-1]:+.4f}" for v in out.values()), flush=True)
    return [float(e) for e in Es], out


def onset(Es, ln):
    for e, v in zip(Es, ln):
        if abs(v) > SEUIL:
            return e
    return None


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", type=float, required=True)
    ap.add_argument("--emax", type=float, required=True)
    ap.add_argument("--modeles", nargs="+", required=True)
    ap.add_argument("--sortie", required=True)
    g = ap.parse_args()
    t0 = time.time()
    sts = {}
    for f in g.modeles:
        p = json.loads((ROOT / f).read_text(encoding="utf-8"))["params"]
        sts[f] = L.Stencil(np.array(p["c"]), np.array(p["d"]))
    Es, out = balayage(sts, g.a, g.emax)
    rows = []
    for f, st in sts.items():
        m = MZ.marge(st, g.a)
        rows.append({"modele": f, "marge": {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in m.items()},
                     "E_onset": onset(Es, out[f]), "ln": out[f], "max_abs": float(np.max(np.abs(out[f])))})
    o = ROOT / "runs" / "e1g"
    o.mkdir(parents=True, exist_ok=True)
    (o / f"{g.sortie}.json").write_text(json.dumps({"a": g.a, "E0": Es, "tau": TAU, "seuil": SEUIL, "modeles": rows,
                                                   "s": time.time() - t0}, indent=1), encoding="utf-8")
    print("FIN", round(time.time() - t0), "s", flush=True)
