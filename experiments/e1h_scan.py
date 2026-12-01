"""E1h — règle de Stokes sur 13 opérateurs non vus (PLAN_STATUS § E1h).
Sauter τ = 3, E₀ ∈ [0,30 ; E_max] ; ajustement ln = α + β/E₀ sur [0,30 ; 0,45] ; E_onset = premier E₀ ≥ 0,5 où le
résidu dépasse 0,02 en valeur absolue. Prédiction : marge_stokes → E* = ΔΓ / ln 100.
    python experiments/e1h_scan.py --a 0.6 --emax 1.5 --modeles runs/e1/a0.6_s0.json ... --sortie h_a0.6"""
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
from e1g_scan import balayage  # noqa: E402

FIT, ED, SEUIL = (0.30, 0.45), 0.50, 0.02


def charge(f):
    r = json.loads((ROOT / f).read_text(encoding="utf-8"))
    p = r["params"] if "params" in r else r["modeles"]["structure"]["params"]
    return L.Stencil(np.array(p["c"]), np.array(p["d"]))


def onset_residu(Es, ln):
    Es, ln = np.array(Es), np.array(ln)
    m = (Es >= FIT[0] - 1e-9) & (Es <= FIT[1] + 1e-9)
    X = np.stack([np.ones(m.sum()), 1 / Es[m]], axis=1)
    al, be = np.linalg.lstsq(X, ln[m], rcond=None)[0]
    res = ln - (al + be / Es)
    for e, r in zip(Es, res):
        if e >= ED - 1e-9 and abs(r) > SEUIL:
            return float(e), res.tolist(), [float(al), float(be)]
    return None, res.tolist(), [float(al), float(be)]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", type=float, required=True)
    ap.add_argument("--emax", type=float, required=True)
    ap.add_argument("--modeles", nargs="+", required=True)
    ap.add_argument("--sortie", required=True)
    g = ap.parse_args()
    t0 = time.time()
    sts = {f: charge(f) for f in g.modeles}
    Es, out = balayage(sts, g.a, g.emax, emin=0.30)
    rows = []
    for f, st in sts.items():
        ms = MZ.marge_stokes(st, g.a)
        on, res, ab = onset_residu(Es, out[f])
        rows.append({"modele": f, "stokes": {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in ms.items()},
                     "E_onset": on, "ln": out[f], "residu": res, "alpha_beta": ab})
    o = ROOT / "runs" / "e1h"
    o.mkdir(parents=True, exist_ok=True)
    (o / f"{g.sortie}.json").write_text(json.dumps({"a": g.a, "E0": Es, "modeles": rows, "s": time.time() - t0}, indent=1),
                                        encoding="utf-8")
    print("FIN", round(time.time() - t0), "s", flush=True)
