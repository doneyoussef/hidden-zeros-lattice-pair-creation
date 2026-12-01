"""E1 — opérateur de Dirac sur réseau appris pour la création de paires (PLAN_STATUS § E1).

    python experiments/e1.py --a 0.1 --seed 0            → runs/e1/a0.1_s0.json
Ajuste : (i) « structuré » (C-symétrique, unitaire, sans doubleur) sur la dynamique (spectres de paires exacts de 4
impulsions de Sauter) ; (ii) « libre » (même portée, symétrie C non imposée) sur les mêmes données ; (iii) baseline forte
« dispersion » (même famille structurée, ajustée sur E(P) réel, méthode classique des actions améliorées). Évalue avec
Wilson, différences centrées et ordre 4 + Wilson sur 8 impulsions de test non vues (formes différentes comprises).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from models import lattice as L  # noqa: E402

R = 3
DK = 0.04
DT, DT_VRAI = 0.02, 0.005
TRAIN = [("sauter", {"E0": 0.3, "tau": 2.0}), ("sauter", {"E0": 0.6, "tau": 2.0}),
         ("sauter", {"E0": 0.3, "tau": 4.0}), ("sauter", {"E0": 0.6, "tau": 4.0})]
TEST = [("sauter", {"E0": 0.45, "tau": 3.0}), ("sauter", {"E0": 0.9, "tau": 3.0}),
        ("sauter", {"E0": 0.45, "tau": 6.0}), ("sauter", {"E0": 0.9, "tau": 6.0}),
        ("gauss", {"E0": 0.5, "tau": 3.0}), ("gauss", {"E0": 0.8, "tau": 5.0}),
        ("assistee", {"E1": 0.25, "tau1": 6.0, "E2": 0.05, "tau2": 2.0, "omega": 1.2}),
        ("assistee", {"E1": 0.25, "tau1": 6.0, "E2": 0.05, "tau2": 2.0, "omega": 2.0})]


def grille(A, T, a=None, zone_brillouin=False):
    amax = float(np.max(np.abs(A(np.linspace(-T, T, 2001)))))
    km = np.pi / a if (zone_brillouin and a) else amax + 6.0
    n = int(np.ceil(km / DK))
    return np.arange(-n, n + 1) * DK


def prepare(pulses, a, zone_brillouin=False):
    out = []
    for kind, p in pulses:
        A, T = L.impulsion(kind, **p)
        ks_v = grille(A, T)                                  # vérité : continu, fenêtre où les paires existent
        fv, _ = L.densites(ks_v, A, T, None, dt=DT_VRAI)
        ks = grille(A, T, a, zone_brillouin)
        out.append({"kind": kind, "p": p, "A": A, "T": T, "ks": ks, "ks_v": ks_v, "f_vrai": fv,
                    "D_vrai": float(fv.sum() * DK / (2 * np.pi))})
    return out


def dens(st, P, a):
    f, dn = L.densites(P["ks"], P["A"], P["T"], st, a, dt=DT)
    return f, float(f.sum() * DK / (2 * np.pi)), dn


def penalite(st, a):
    q = np.linspace(1.0, np.pi, 400)
    emin = float(np.min(st.energie(q, a)) * a)
    return 10.0 * max(0.0, 0.5 - emin) ** 2


def perte_dyn(st, data, a):
    tot = penalite(st, a)
    for P in data:
        f, D, _ = dens(st, P, a)
        fv = np.interp(P["ks"], P["ks_v"], P["f_vrai"], left=0.0, right=0.0)
        tot += (D / P["D_vrai"] - 1) ** 2 + float(np.mean(((f - fv) / P["f_vrai"].max()) ** 2))
    return tot / len(data)


def perte_disp(st, a, Pmax=4.0):
    Pg = np.linspace(-Pmax, Pmax, 801)
    return float(np.mean((st.energie(a * Pg, a) - np.hypot(Pg, 1.0)) ** 2)) + penalite(st, a)


def ajuste(fun, n, seed, maxfev):
    rng = np.random.default_rng(seed)
    x0 = rng.normal(0, 0.1, n)
    r1 = minimize(fun, x0, method="Nelder-Mead", options={"maxfev": maxfev, "xatol": 1e-6, "fatol": 1e-10})
    r2 = minimize(fun, r1.x, method="Powell", options={"maxfev": maxfev // 2, "xtol": 1e-6, "ftol": 1e-10})
    best = r2 if r2.fun <= r1.fun else r1
    return best.x, float(best.fun), int(r1.nfev + r2.nfev)


def evalue(st, data, a):
    rows = []
    for P in data:
        f, D, dn = dens(st, P, a)
        fv = np.interp(P["ks"], P["ks_v"], P["f_vrai"], left=0.0, right=0.0)
        # symétrie de charge : f_k[A] contre f_{-k}[-A]
        Am = lambda t, A=P["A"]: -A(t)  # noqa: E731
        fC, _ = L.densites(-P["ks"], Am, P["T"], st, a, dt=DT)
        rows.append({"impulsion": P["kind"], "p": P["p"], "D_vrai": P["D_vrai"], "D": D, "err_D": D / P["D_vrai"] - 1,
                     "err_spectre_L1": float(np.abs(f - fv).sum() / max(fv.sum(), 1e-300)),
                     "violation_C": float(np.max(np.abs(f - fC))), "derive_norme": dn})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", type=float, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--maxfev", type=int, default=1500)
    ap.add_argument("--rapide", action="store_true", help="smoke test : 1 impulsion d'entraînement, 2 de test, peu d'itérations")
    a_ = ap.parse_args()
    a, t0 = a_.a, time.time()
    train, test = (TRAIN[:1], TEST[:2]) if a_.rapide else (TRAIN, TEST)
    maxfev = 30 if a_.rapide else a_.maxfev
    out = ROOT / "runs" / "e1"
    out.mkdir(parents=True, exist_ok=True)
    dtr = prepare(train, a)
    dte = prepare(test, a, zone_brillouin=True)
    res = {"a": a, "seed": a_.seed, "R": R, "dt": DT, "dt_vrai": DT_VRAI, "dk": DK, "rapide": a_.rapide, "modeles": {}}
    xs, fs, nf = ajuste(lambda th: perte_dyn(L.depuis_theta(th, R), dtr, a), L.n_theta(R), a_.seed, maxfev)
    st = L.depuis_theta(xs, R, nom="structuré (dynamique)")
    xl, fl, nfl = ajuste(lambda th: perte_dyn(L.depuis_theta(th, R, libre=True), dtr, a), L.n_theta(R, True), a_.seed, maxfev)
    sl = L.depuis_theta(xl, R, libre=True, nom="libre (dynamique)")
    best = None
    for s in range(5):                                   # baseline forte : meilleur de 5 départs, indépendante de la graine
        x, fv_, _ = ajuste(lambda th: perte_disp(L.depuis_theta(th, R), a), L.n_theta(R), 1000 + s, 3000)
        if best is None or fv_ < best[1]:
            best = (x, fv_)
    sd = L.depuis_theta(best[0], R, nom="dispersion (classique)")
    modeles = {"structure": (st, fs, nf), "libre": (sl, fl, nfl), "dispersion": (sd, best[1], None),
               "wilson": (L.wilson(1.0), None, None), "centre": (L.centre(), None, None), "ordre4_wilson": (L.ordre4_wilson(1.0), None, None)}
    for k, (s, perte, nfev) in modeles.items():
        tr = evalue(s, dtr, a)
        te = evalue(s, dte, a)
        res["modeles"][k] = {"params": s.params(), "perte_ajustement": perte, "nfev": nfev,
                             "train": tr, "test": te,
                             "err_D_train_max": max(abs(r["err_D"]) for r in tr),
                             "err_D_test_max": max(abs(r["err_D"]) for r in te),
                             "err_D_test_mediane": float(np.median([abs(r["err_D"]) for r in te])),
                             "violation_C_max": max(r["violation_C"] for r in te),
                             "derive_norme_max": max(r["derive_norme"] for r in te),
                             "point_retournement": L.point_retournement(s, a),
                             "energie_doubleur": float(s.energie(np.pi, a))}
        m = res["modeles"][k]
        print(f"{k:14s} test |err D| max {m['err_D_test_max']:.4f} méd {m['err_D_test_mediane']:.4f} | train max {m['err_D_train_max']:.4f} "
              f"| C {m['violation_C_max']:.1e} | y* {m['point_retournement']:.4f}", flush=True)
    res["s"] = round(time.time() - t0, 1)
    nom = f"a{a:g}_s{a_.seed}" + ("_rapide" if a_.rapide else "")
    (out / f"{nom}.json").write_text(json.dumps(res, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
    print("FIN", res["s"], "s", flush=True)


if __name__ == "__main__":
    main()
