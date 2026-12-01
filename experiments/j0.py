"""J0 — contrôles avant tout modèle (PLAN_STATUS § J0, 2026-11-30 14:37). Sortie : runs/j0/j0.json."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sims"))
import sauter as S  # noqa: E402

OUT = ROOT / "runs" / "j0"
OUT.mkdir(parents=True, exist_ok=True)
R = {"date": time.strftime("%Y-%m-%d %H:%M")}

# ---------------- J0-a : dispersion
N, a = 256, 0.1
k = 2 * np.pi * np.fft.fftfreq(N, d=a)
res = {}
for r in (0.0, 1.0):
    ev = np.sort(S.bandes(N, a, r=r))
    th = np.sqrt((1 + r * (1 - np.cos(k * a)) / a) ** 2 + np.sin(k * a) ** 2 / a ** 2)
    th = np.sort(np.concatenate([th, -th]))
    kpi = np.pi / a
    e_pi = float(np.sqrt((1 + r * (1 - np.cos(kpi * a)) / a) ** 2 + np.sin(kpi * a) ** 2 / a ** 2))
    res[f"r={r:g}"] = {"ecart_max": float(np.max(np.abs(ev - th))), "energie_en_k_pi_sur_a": e_pi}
R["J0a"] = res
R["J0a"]["verdict"] = bool(all(v["ecart_max"] <= 1e-10 for v in res.values())
                          and abs(res["r=0"]["energie_en_k_pi_sur_a"] - 1) < 1e-12
                          and abs(res["r=1"]["energie_en_k_pi_sur_a"] - (1 + 2 / a)) < 1e-9)
print("J0-a", R["J0a"], flush=True)

# ---------------- J0-b : vérité de Sauter
rows = []
t0 = time.time()
for E0 in (0.25, 0.5, 1.0):
    for tau in (1.0, 5.0):
        for p in np.linspace(-3, 3, 61):
            fe = float(S.f_exact(p, E0, tau))
            fn, nrm = S.f_mode(p, E0, tau)
            rows.append({"E0": E0, "tau": tau, "p": float(p), "f_exact": fe, "f_num": fn, "norme": nrm})
ok = [r_ for r_ in rows if r_["f_exact"] >= 1e-10]
rel = [abs(r_["f_num"] - r_["f_exact"]) / r_["f_exact"] for r_ in ok]
R["J0b"] = {"modes": len(rows), "modes_f_sup_1e-10": len(ok), "ecart_relatif_max": max(rel), "ecart_relatif_median": float(np.median(rel)),
            "derive_norme_max": max(abs(r_["norme"] - 1) for r_ in rows), "s": round(time.time() - t0, 1),
            "f_max": max(r_["f_exact"] for r_ in rows)}
R["J0b"]["verdict"] = bool(R["J0b"]["ecart_relatif_max"] <= 1e-6)
# pires cas (pour diagnostic)
R["J0b"]["pires"] = sorted(({**r_, "rel": abs(r_["f_num"] - r_["f_exact"]) / r_["f_exact"]} for r_ in ok), key=lambda x: -x["rel"])[:5]
print("J0-b", {k_: v for k_, v in R["J0b"].items() if k_ != "pires"}, flush=True)
(OUT / "j0b_modes.json").write_text(json.dumps(rows, indent=0), encoding="utf-8")

# ---------------- J0-c : doubleurs et paires sur réseau
E0, tau, a, N = 0.5, 5.0, 0.1, 2048
dk = 2 * np.pi / (N * a)
kk = (np.arange(N) - N // 2) * dk
pp = np.linspace(-40, 40, 8001)
dens_exact = float(np.trapezoid(S.f_exact(pp, E0, tau), pp) / (2 * np.pi))
pv = np.linspace(-3, 3, 61)
fv, fev = S.f_modes_magnus(pv, E0, tau, dt=0.005), S.f_exact(pv, E0, tau)
mv = fev >= 1e-6
R["J0c"] = {"E0": E0, "tau": tau, "a": a, "N": N, "densite_exacte": dens_exact,
            "validation_propagateur_ecart_rel_max": float(np.max(np.abs(fv[mv] - fev[mv]) / fev[mv]))}
for r in (0.0, 1.0):
    t0 = time.time()
    f = S.f_modes_magnus(kk, E0, tau, a=a, r=r, dt=0.005)   # note J0-c 14:54 : propagateur vectorisé validé sur J0-b
    d = float(f.sum() * dk / (2 * np.pi))
    phys = float(f[np.abs(kk) < np.pi / (2 * a)].sum() * dk / (2 * np.pi))
    R["J0c"][f"r={r:g}"] = {"densite": d, "rapport": d / dens_exact, "part_zone_physique": phys / d if d else None,
                            "s": round(time.time() - t0, 1)}
    print("J0-c", r, R["J0c"][f"r={r:g}"], flush=True)
R["J0c"]["verdict_centre"] = bool(1.8 <= R["J0c"]["r=0"]["rapport"] <= 2.2)
R["J0c"]["verdict_wilson"] = bool(0.9 <= R["J0c"]["r=1"]["rapport"] <= 1.1)
(OUT / "j0.json").write_text(json.dumps(R, indent=1, ensure_ascii=False), encoding="utf-8")
print("FIN", flush=True)
