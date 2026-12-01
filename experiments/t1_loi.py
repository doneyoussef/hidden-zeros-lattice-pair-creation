"""T1-test — loi de la vitesse effective (theorie/T1, PLAN_STATUS § T1-test). Sortie : runs/t1/t1.json."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "sims"))
from models import lattice as L  # noqa: E402
import sauter as S  # noqa: E402

OUT = ROOT / "runs" / "t1"
OUT.mkdir(parents=True, exist_ok=True)
import argparse  # noqa: E402
_ap = argparse.ArgumentParser()
_ap.add_argument("--jeu", default="t1", choices=["t1", "tunnel", "multiphoton"])
JEU = _ap.parse_args().jeu
PULSES = {"t1": [(0.3, 2.0), (0.8, 3.0), (0.5, 10.0), (0.3, 8.0)],                 # T1-test (15:22)
          "tunnel": [(0.6, 6.0), (1.0, 4.0), (0.45, 12.0), (0.7, 5.0)],             # T1b : γ = 0,28 ; 0,25 ; 0,19 ; 0,29
          "multiphoton": [(0.4, 2.0), (0.6, 1.2), (0.25, 3.0), (0.5, 1.5)]}[JEU]    # T1b : γ = 1,25 ; 1,39 ; 1,33 ; 1,33
RS = [0.5, 1.0, 2.0]
AS = [0.05, 0.1, 0.2]
pg = np.linspace(-80, 80, 320001)


def D_exact(E0, tau, m=1.0):
    return float(np.trapezoid(S.f_exact(pg, E0, tau, m), pg) / (2 * np.pi))


def D_lat(st, E0, tau, a):
    A, _ = L.impulsion("sauter", E0=E0, tau=tau)
    T = 8.0 * tau
    km = E0 * tau + 8.0
    dk = 0.02
    ks = np.arange(-int(km / dk), int(km / dk) + 1) * dk
    wmax = float(np.max(st.energie(np.linspace(-np.pi, np.pi, 2001), a)))
    dt = min(0.02, 0.2 / wmax)
    f, dn = L.densites(ks, A, T, st, a, dt=dt)
    return float(f.sum() * dk / (2 * np.pi)), dn, dt


rows = []
t0 = time.time()
for E0, tau in PULSES:
    D0 = D_exact(E0, tau)
    for r in RS:
        for a in AS:
            c = np.sqrt(1 + r * a)
            pred = D_exact(E0 / c, c * tau, 1 / c) / D0
            row = {"E0": E0, "tau": tau, "r": r, "a": a, "ram": r * a, "D_exact": D0, "rapport_loi": pred}
            for nom, st in (("wilson", L.Stencil(np.array([1.0]), np.array([r]))),
                            ("ordre4_wilson", L.Stencil(np.array([8 / 6, -1 / 6]), np.array([r, 0.0]))),
                            ("wilson_corrige", L.Stencil(np.array([np.sqrt(max(1 - r * a, 0.0))]), np.array([r])))):
                D, dn, dt = D_lat(st, E0, tau, a)
                row[nom] = {"rapport": D / D0, "derive_norme": dn, "dt": dt}
            row["ecart_log_loi_wilson"] = float(np.log(row["wilson"]["rapport"]) - np.log(pred))
            row["ecart_log_loi_ordre4"] = float(np.log(row["ordre4_wilson"]["rapport"]) - np.log(pred))
            rows.append(row)
            print(f"E0={E0} τ={tau} r={r} a={a} : Wilson {row['wilson']['rapport']:.4f} loi {pred:.4f} "
                  f"ordre4 {row['ordre4_wilson']['rapport']:.4f} corrigé {row['wilson_corrige']['rapport']:.4f} "
                  f"({time.time() - t0:.0f} s)", flush=True)
(OUT / ("t1.json" if JEU == "t1" else f"t1b_{JEU}.json")).write_text(json.dumps({"date": time.strftime("%Y-%m-%d %H:%M"), "cas": rows}, indent=1), encoding="utf-8")
print("FIN", flush=True)
