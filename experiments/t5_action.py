"""T5 — loi de l'action complexe (theorie/T4) contre les erreurs mesurées en E1 (impulsions lisses).
Lit runs/e1/a{0.3,0.6}_s{0,1,2}.json ; écrit runs/t5/t5.json."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import erf

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "sims"))
from models import lattice as L  # noqa: E402
import sauter as S  # noqa: E402

OUT = ROOT / "runs" / "t5"
OUT.mkdir(parents=True, exist_ok=True)
DK = 0.04


def t_etoile(kind, p, E0, tau, Pst):
    """Temps complexe où P(t) = p − A(t) = Pst (Im t* > 0)."""
    if kind == "sauter":
        t = tau * np.arctanh((Pst - p) / (E0 * tau))
    else:   # gauss : erf(z) = w, z = t/τ ; Newton amorti depuis une grille de départs (correctif 20:45, PLAN_STATUS § T5)
        w = 2 * (Pst - p) / (E0 * tau * np.sqrt(np.pi))
        z = (np.linspace(-3, 3, 25)[:, None] + 1j * np.array([0.05, 0.2, 0.5, 1.0, 2.0])[None, :]).ravel()
        with np.errstate(all="ignore"):
            for _ in range(200):
                F = erf(z) - w
                dF = 2 / np.sqrt(np.pi) * np.exp(-z ** 2)
                st = F / dF
                st = np.where(np.abs(st) > 0.5, 0.5 * st / np.abs(st), st)
                z = z - st
            ok = np.isfinite(z) & (np.abs(erf(z) - w) < 1e-10) & (np.abs(np.imag(z)) > 1e-9)
        if not ok.any():
            return np.nan
        z = z[ok]
        z = np.where(np.imag(z) < 0, np.conj(z), z) if abs(np.imag(w)) < 1e-15 else z
        z = z[np.imag(z) > 0]
        t = tau * z[np.argmin(np.imag(z))]
    return t


def gamma(kind, p, E0, tau, omega2, Pst, n=400):
    t = t_etoile(kind, p, E0, tau, Pst)
    if np.imag(t) < 0:
        t, Pst = np.conj(t), np.conj(Pst)
    A = (lambda tt: -E0 * tau * np.tanh(tt / tau)) if kind == "sauter" else (lambda tt: -E0 * tau * np.sqrt(np.pi) / 2 * erf(tt / tau))
    s = np.linspace(0, np.imag(t), n)
    P = p - A(np.real(t) + 1j * s)
    w2 = omega2(P)
    w = np.sqrt(w2.astype(complex))
    for i in range(1, n):                                    # branche continue de √ω²
        if abs(w[i] - w[i - 1]) > abs(-w[i] - w[i - 1]):
            w[i] = -w[i]
    if np.real(w[0]) < 0:
        w = -w
    return float(4 * np.real(np.trapezoid(w, s)))            # écart d'énergie 2ω ⇒ Γ = 2 Im ∫ 2ω dt


def stencil_de(params):
    return L.Stencil(np.array(params["c"]), np.array(params["d"]))


rows = []
for a in (0.3, 0.6):
    for seed in (0, 1, 2):
        f = ROOT / "runs" / "e1" / f"a{a:g}_s{seed}.json"
        M = json.loads(f.read_text(encoding="utf-8"))["modeles"]
        noms = ["structure", "dispersion", "wilson", "ordre4_wilson"] if seed == 0 else ["structure"]
        for nom in noms:
            st = stencil_de(M[nom]["params"])
            ys = L.point_retournement(st, a)
            om2 = lambda P, st=st: np.square(st.PM(a * P, a)[0]) + np.square(st.PM(a * P, a)[1])  # noqa: E731
            for r in M[nom]["test"]:
                kind, prm = r["impulsion"], r["p"]
                if kind not in ("sauter", "gauss"):
                    continue
                E0, tau = prm["E0"], prm["tau"]
                A, T = L.impulsion(kind, **prm)
                amax = float(np.max(np.abs(A(np.linspace(-T, T, 2001)))))
                n = int(np.ceil((amax + 6.0) / DK))
                ps = np.arange(-n, n + 1) * DK
                fc = S.f_exact(ps, E0, tau) if kind == "sauter" else L.densites(ps, A, T, None, dt=0.005)[0]
                keep = fc > 1e-10 * fc.max()
                dG = np.array([gamma(kind, p, E0, tau, om2, 1j * ys) - gamma(kind, p, E0, tau, lambda P: P ** 2 + 1.0, 1j)
                               for p in ps[keep]])
                R = float(np.sum(fc[keep] * np.exp(-dG)) / np.sum(fc[keep]))
                rows.append({"a": a, "graine": seed, "modele": nom, "impulsion": kind, "p": prm, "y_etoile": ys,
                             "ln_mesure": float(np.log1p(r["err_D"])), "ln_loi_action": float(np.log(R)),
                             "ecart": float(np.log1p(r["err_D"]) - np.log(R))})
                print(a, seed, nom, kind, prm, "mesure", round(rows[-1]["ln_mesure"], 4), "loi", round(rows[-1]["ln_loi_action"], 4), flush=True)
(OUT / "t5.json").write_text(json.dumps(rows, indent=1), encoding="utf-8")
print("FIN", flush=True)
