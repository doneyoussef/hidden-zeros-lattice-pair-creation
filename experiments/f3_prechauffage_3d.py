"""F3 — préchauffage fermionique 3+1D (Yukawa homogène) : Wilson contre Wilson² (PLAN_STATUS § F3).
Masse m(t) = m₀ + gΦ cos t ; mode k : h_x = |P(k)|, h_z = m(t) + W(k) (hélicités découplées, 2×2 exact).
Continu : P = k, W = 0. Schémas (q = k a, composante par composante) :
  wilson : P_i = sin q_i / a, W = Σ(1 − cos q_i)/a ; ordre4_wilson : P_i = (8 sin q_i − sin 2q_i)/(6a), même W ;
  wilson2 / ordre4_wilson2 : W = Σ(1 − cos q_i)²/(2a).
n = ∫ d³k/(2π)³ f : rayon k ∈ (0, k_max] (pas dk), directions quasi-aléatoires fixes dans l'octant (symétrie).
    python experiments/f3_prechauffage_3d.py [--ndir 64] [--cas m0,g]   → runs/f3/f3[_suffixe].json"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
OUT = ROOT / "runs" / "f3"
OUT.mkdir(parents=True, exist_ok=True)


def propage(hx, hzf, T, dt):
    """hx : tableau fixe (impulsion figée) ; hzf(t) : tableau. Vide de H(0) → |<+, T|ψ>|²."""
    def vec(hx, hz, sign):
        w = np.hypot(hx, hz)
        v0, v1 = hx, sign * w - hz
        alt = np.abs(v0) + np.abs(v1) < 1e-14
        v0, v1 = np.where(alt, sign * w + hz, v0), np.where(alt, hx, v1)
        n = np.hypot(v0, v1)
        return (v0 / n).astype(complex), (v1 / n).astype(complex)
    n = int(np.ceil(T / dt))
    h = T / n
    u0, u1 = vec(hx, hzf(0.0), -1)
    for i in range(n):
        hz = hzf((i + 0.5) * h)
        w = np.hypot(hx, hz)
        c, s = np.cos(w * h), np.sin(w * h) / w
        u0, u1 = c * u0 - 1j * s * (hz * u0 + hx * u1), c * u1 - 1j * s * (hx * u0 - hz * u1)
    e0, e1 = vec(hx, hzf(T), +1)
    return np.abs(np.conj(e0) * u0 + np.conj(e1) * u1) ** 2


def directions(ndir):
    """Points de Fibonacci sur la sphère, repliés dans l'octant (|n_i|) : répartition quasi uniforme, fixe."""
    i = np.arange(ndir) + 0.5
    z = 1 - 2 * i / ndir
    phi = np.pi * (1 + 5 ** 0.5) * i
    r = np.sqrt(1 - z ** 2)
    return np.abs(np.stack([r * np.cos(phi), r * np.sin(phi), z], axis=1))


SCHEMAS = {
    "wilson": (lambda q: np.sin(q), lambda q: np.sum(1 - np.cos(q), axis=-1)),
    "ordre4_wilson": (lambda q: (8 * np.sin(q) - np.sin(2 * q)) / 6, lambda q: np.sum(1 - np.cos(q), axis=-1)),
    "wilson2": (lambda q: np.sin(q), lambda q: np.sum((1 - np.cos(q)) ** 2, axis=-1) / 2),
    "ordre4_wilson2": (lambda q: (8 * np.sin(q) - np.sin(2 * q)) / 6, lambda q: np.sum((1 - np.cos(q)) ** 2, axis=-1) / 2),
}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ndir", type=int, default=64)
    ap.add_argument("--dk", type=float, default=0.02)
    ap.add_argument("--cas", default="0,4;0,16;0.5,4;0.5,16")
    ap.add_argument("--as_", default="0.0125,0.025,0.05")
    ap.add_argument("--dtfac", type=float, default=1.0)
    ap.add_argument("--suffixe", default="")
    g_ = ap.parse_args()
    T = 3 * 2 * np.pi
    as_ = [float(x) for x in g_.as_.split(",")]
    dirs = directions(g_.ndir)
    t0 = time.time()
    rows = []
    for cas in g_.cas.split(";"):
        m0, g = map(float, cas.split(","))
        kmax = 6 * np.sqrt(g) + 5
        kr = (np.arange(int(kmax / g_.dk)) + 0.5) * g_.dk            # rayons (milieux)
        amin = min(as_)
        DT = 0.2 * g_.dtfac / np.sqrt(3 * (1.4 / amin) ** 2 + (m0 + g + 6 / amin) ** 2)
        # continu : f(|k|) seulement
        fc = propage(kr, lambda t: np.full_like(kr, m0 + g * np.cos(t)), T, DT)
        nc = float(np.sum(fc * kr ** 2) * g_.dk / (2 * np.pi ** 2))   # ∫ 4π k² dk /(2π)³
        row = {"m0": m0, "gPhi": g, "n_continu": nc, "ndir": len(dirs), "dk": g_.dk, "dt": DT, "schemas": {}}
        K = kr[:, None, None] * dirs[None, :, :]                       # (nr, nd, 3)
        for nom, (Pf, Wf) in SCHEMAS.items():
            row["schemas"][nom] = {}
            for a in as_:
                q = K * a
                hx = (np.sqrt(np.sum(Pf(q) ** 2, axis=-1)) / a).ravel()
                W = (Wf(q) / a).ravel()
                f = propage(hx, lambda t: m0 + g * np.cos(t) + W, T, DT).reshape(len(kr), len(dirs)).mean(axis=1)
                nw = float(np.sum(f * kr ** 2) * g_.dk / (2 * np.pi ** 2))
                row["schemas"][nom][str(a)] = float(np.log(nw / nc))
                print(f"m0={m0} gΦ={g} {nom} a={a}: ln={np.log(nw / nc):+.6f} ({time.time() - t0:.0f} s)", flush=True)
        rows.append(row)
        (OUT / f"f3{g_.suffixe}.json").write_text(json.dumps({"date": time.strftime("%Y-%m-%d %H:%M"), "cas": rows}, indent=1), encoding="utf-8")
    print("FIN", flush=True)
