"""T1c — prédiction du premier ordre (phase + angle de mélange, theorie/T3) contre les mesures T1-test et T1b.
Lit runs/t1/t1.json, t1b_tunnel.json, t1b_multiphoton.json ; écrit runs/t1/t1c.json."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from models import lattice as L  # noqa: E402

OUT = ROOT / "runs" / "t1"


def integrale_apt(ks, A, T, st=None, a=None, m=1.0, dt=0.004):
    """Σ_k |∫ (θ̇/2) e^{2iΦ} dt|² Δk/2π, θ = atan2(h_x, h_z), Φ = ∫ω (theorie/T3 § 2)."""
    n = int(np.ceil(2 * T / dt))
    h = 2 * T / n
    acc = np.zeros(len(ks), dtype=complex)
    phi = np.zeros(len(ks))

    def hxz(t):
        if st is None:
            return ks - A(t), np.full_like(ks, m)
        return st.PM(a * (ks - A(t)), a, m)
    hx, hz = hxz(-T)
    th_prev = np.arctan2(hx, hz)
    w_prev = np.hypot(hx, hz)
    for i in range(1, n + 1):
        hx, hz = hxz(-T + i * h)
        th = np.arctan2(hx, hz)
        w = np.hypot(hx, hz)
        dth = np.angle(np.exp(1j * (th - th_prev)))            # dérivée sans saut de 2π
        phi_mid = phi + 0.5 * h * 0.5 * (w + w_prev)           # Φ au milieu du pas (trapèzes)
        acc += 0.5 * dth * np.exp(2j * phi_mid)
        phi += h * 0.5 * (w + w_prev)
        th_prev, w_prev = th, w
    return np.abs(acc) ** 2


def densite(E0, tau, st=None, a=None):
    A, _ = L.impulsion("sauter", E0=E0, tau=tau)
    T = 8.0 * tau
    km = E0 * tau + 8.0
    dk = 0.02
    ks = np.arange(-int(km / dk), int(km / dk) + 1) * dk
    return float(integrale_apt(ks, A, T, st, a).sum() * dk / (2 * np.pi))


out = {}
cache = {}
for jeu in ("t1", "t1b_tunnel", "t1b_multiphoton"):
    f = OUT / f"{jeu}.json"
    if not f.exists():
        continue
    rows = []
    for c in json.loads(f.read_text(encoding="utf-8"))["cas"]:
        E0, tau, r, a = c["E0"], c["tau"], c["r"], c["a"]
        if (E0, tau) not in cache:
            cache[(E0, tau)] = densite(E0, tau)
        D0 = cache[(E0, tau)]
        row = {"E0": E0, "tau": tau, "gamma": 1 / (E0 * tau), "r": r, "a": a, "ram": r * a, "loi_T1": c["rapport_loi"]}
        for nom, st in (("wilson", L.Stencil(np.array([1.0]), np.array([r]))),
                        ("ordre4_wilson", L.Stencil(np.array([8 / 6, -1 / 6]), np.array([r, 0.0]))),
                        ("wilson_corrige", L.Stencil(np.array([np.sqrt(max(1 - r * a, 0.0))]), np.array([r])))):
            R = densite(E0, tau, st, a) / D0
            row[nom] = {"mesure": c[nom]["rapport"], "R_APT": R, "ecart_log_APT": float(np.log(c[nom]["rapport"]) - np.log(R))}
        row["ecart_log_T1_wilson"] = float(np.log(c["wilson"]["rapport"]) - np.log(c["rapport_loi"]))
        rows.append(row)
        print(jeu, E0, tau, r, a, {k: round(row[k]["ecart_log_APT"], 4) for k in ("wilson", "ordre4_wilson", "wilson_corrige")},
              "T1", round(row["ecart_log_T1_wilson"], 4), flush=True)
    out[jeu] = rows
(OUT / "t1c.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
print("FIN", flush=True)
