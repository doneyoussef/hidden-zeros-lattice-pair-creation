"""F2 — préchauffage fermionique : schémas de Wilson amélioré (PLAN_STATUS § F2). Base : F1.
Masse m(t) = m₀ + gΦ cos(M t), M = 1, t ∈ [0 ; 3·2π]. Mode k fixe : continu h_x = k, h_z = m(t) ;
Wilson h_x = sin(ka)/a, h_z = m(t) + r(1 − cos ka)/a (décalage de masse constant par mode).
Vide initial : état d'énergie négative de H(0) ; f(k) mesuré sur les états instantanés en t = 3·2π. Sortie runs/f1/f1.json."""
import json
import time
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "runs" / "f2"
OUT.mkdir(parents=True, exist_ok=True)


def propage(hxf, hzf, ks, T, dt):
    def vec(hx, hz, sign):
        w = np.hypot(hx, hz)
        v0, v1 = hx, sign * w - hz
        alt = np.abs(v0) + np.abs(v1) < 1e-14
        v0, v1 = np.where(alt, sign * w + hz, v0), np.where(alt, hx, v1)
        n = np.hypot(v0, v1)
        return (v0 / n).astype(complex), (v1 / n).astype(complex)
    n = int(np.ceil(T / dt))
    h = T / n
    u0, u1 = vec(hxf(ks), hzf(ks, 0.0), -1)
    hx = hxf(ks)
    for i in range(n):
        hz = hzf(ks, (i + 0.5) * h)
        w = np.hypot(hx, hz)
        c, s = np.cos(w * h), np.sin(w * h) / w
        u0, u1 = c * u0 - 1j * s * (hz * u0 + hx * u1), c * u1 - 1j * s * (hx * u0 - hz * u1)
    e0, e1 = vec(hx, hzf(ks, T), +1)
    return np.abs(np.conj(e0) * u0 + np.conj(e1) * u1) ** 2



SCHEMAS = {   # (h_x(q)/a·a, δm(q)·a) avec q = k a ; r = 1
    "wilson": (lambda q: np.sin(q), lambda q: 1 - np.cos(q)),
    "ordre4_wilson": (lambda q: (8 * np.sin(q) - np.sin(2 * q)) / 6, lambda q: 1 - np.cos(q)),
    "wilson2": (lambda q: np.sin(q), lambda q: (1 - np.cos(q)) ** 2 / 2),
    "ordre4_wilson2": (lambda q: (8 * np.sin(q) - np.sin(2 * q)) / 6, lambda q: (1 - np.cos(q)) ** 2 / 2),
}
T = 3 * 2 * np.pi
rows = []
t0 = time.time()
for m0 in (0.0, 0.5):
    for g in (4.0, 16.0):
        kmax = 6 * np.sqrt(g) + 5
        dk = 0.01
        ks = np.arange(-int(kmax / dk), int(kmax / dk) + 1) * dk
        DT = 0.2 / np.sqrt((2 / 0.0125) ** 2 + (m0 + g + 2 / 0.0125) ** 2)
        nc = float(propage(lambda k: k, lambda k, t: m0 + g * np.cos(t), ks, T, dt=DT).sum() * dk / (2 * np.pi))
        row = {"m0": m0, "gPhi": g, "n_continu": nc, "schemas": {}}
        for nom, (hx, dm) in SCHEMAS.items():
            row["schemas"][nom] = {}
            for a in (0.0125, 0.025, 0.05):
                fw = propage(lambda k: hx(k * a) / a, lambda k, t: m0 + g * np.cos(t) + dm(k * a) / a, ks, T, dt=DT)
                nw = float(fw.sum() * dk / (2 * np.pi))
                row["schemas"][nom][str(a)] = float(np.log(nw / nc))
                print(f"m0={m0} gΦ={g} {nom} a={a}: ln={np.log(nw / nc):+.6f} ({time.time() - t0:.0f} s)", flush=True)
        rows.append(row)
(OUT / "f2.json").write_text(json.dumps({"date": time.strftime("%Y-%m-%d %H:%M"), "cas": rows}, indent=1), encoding="utf-8")
print("FIN", flush=True)
