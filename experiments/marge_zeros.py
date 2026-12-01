"""Marge des points tournants complexes d'un opérateur de Dirac sur réseau (theorie/T8).
ω²(q) = P(q)² + M(q)² ; zéros complexes q_j (Im q_j > 0) par racines polynomiales en z = e^{iq} (P ± iM = 0).
Action DDP (champ constant E, m = 1) : Γ_j = 4 |Im ∫_{Re q_j}^{q_j} ω(q) dq| / a, chemin vertical, branche suivie
par continuité ; probabilité ∝ e^{−Γ_j/E}. Zéro physique : le plus bas sur l'axe Re q = 0 (continu : Γ = π).
Zéros parasites retenus : Re q ≠ 0, et aucun autre zéro plus bas à moins de 0,3 en Re q (sinon « ombragé » : autre
feuillet) ; un zéro d'action Γ_j < Γ_physique est aussi écarté (autre feuillet : s'il contribuait, l'erreur serait
≥ e^{(Γ1−Γj)/E} − 1 > 0 à tout champ, ce que contredisent tous les tests à E₀ ≤ 0,9 d'E1c/E1d/E1f). Marge ΔΓ = min Γ_parasite − Γ_physique ; seuil de champ prédit E* = ΔΓ / ln 100.
Règle fixée dans PLAN_STATUS § E1g avant tout run."""
import numpy as np

YMAX, OMBRE, PLAFOND = 3.0, 0.3, 50.0


def zeros(st, a, m=1.0):
    R = max(len(st.c), len(st.d))
    c = np.zeros(R); c[:len(st.c)] = st.c
    d = np.zeros(R); d[:len(st.d)] = st.d
    out = []
    for sg in (+1, -1):                          # a P + sg i a M = 0, multiplié par z^R
        p = np.zeros(2 * R + 1, complex)
        for j in range(1, R + 1):
            p[R + j] += c[j - 1] / 2j; p[R - j] -= c[j - 1] / 2j
            p[R] += sg * 1j * d[j - 1]; p[R + j] -= sg * 1j * d[j - 1] / 2; p[R - j] -= sg * 1j * d[j - 1] / 2
        p[R] += sg * 1j * a * m
        for z in np.roots(p[::-1]):
            if z == 0 or not np.isfinite(z):
                continue
            q = -1j * np.log(z)
            if 1e-9 < q.imag < YMAX:
                out.append(complex(round(q.real, 10), round(q.imag, 10)))
    return sorted(set(out), key=lambda q: q.imag)


def action(st, a, q, m=1.0, n=4000):
    s = np.linspace(0, 1, n + 1)
    qq = q.real + 1j * q.imag * s
    P, M = st.PM(qq, a, m)
    w = np.sqrt((P ** 2 + M ** 2).astype(complex))
    for i in range(1, len(w)):
        if abs(w[i] - w[i - 1]) > abs(w[i] + w[i - 1]):
            w[i] = -w[i]
    return float(4 * abs(np.imag(np.trapezoid(w, qq))) / a)


def marge(st, a, m=1.0):
    zs = zeros(st, a, m)
    axe = [q for q in zs if abs(q.real) < 1e-6]
    G1 = action(st, a, axe[0], m) if axe else float("nan")
    par = []
    for q in zs:
        if abs(q.real) < 1e-6:
            continue
        ombre = any(abs(r.real - q.real) < OMBRE and r.imag < q.imag - 1e-9 for r in zs)
        if not ombre:
            G = action(st, a, q, m)
            if G >= G1:
                par.append((G, q))
    if not par:
        return {"G1": G1, "G2": None, "dG": PLAFOND, "q2": None, "E_etoile": PLAFOND / np.log(100)}
    G2, q2 = min(par, key=lambda x: x[0])
    dG = min(G2 - G1, PLAFOND)
    return {"G1": G1, "G2": G2, "dG": dG, "q2": [q2.real, q2.imag], "E_etoile": dG / np.log(100)}


# ---------------------------------------------------------------- règle de Stokes (après E1g partie A ; PLAN_STATUS § E1h)
def _om2(st, a, q, m=1.0):
    P, M = st.PM(np.atleast_1d(q), a, m)
    return (P ** 2 + M ** 2)[0]


def visible(st, a, qj, zs, m=1.0, h=2e-3, nmax=20000, r=2e-3):
    """Un zéro qj contribue s'il est relié à l'axe réel par une ligne de plus grande descente de S = Im F (F' = ω)
    qui arrive sur le feuillet physique (Re ω > 0). Directions de départ : minima de Im[(2/3) ω (q − qj)] sur un double
    tour de rayon r (ω suivi par continuité) ; pas dq = −i conj(ω)/|ω| · h ; arrêt : Im q ≤ 1e−4 (axe), à moins de 5e−3
    d'un autre zéro (bloqué), |Re q| > 4 (sortie) ou nmax pas."""
    autres = [z for z in zs if abs(z - qj) > 1e-6]
    th = np.linspace(0, 4 * np.pi, 1441)[:-1]
    q = qj + r * np.exp(1j * th)
    w = np.array([np.sqrt(complex(_om2(st, a, x, m))) for x in q])
    for i in range(1, len(w)):
        if abs(w[i] - w[i - 1]) > abs(w[i] + w[i - 1]):
            w[i] = -w[i]
    G = np.imag((2 / 3) * w * (q - qj))
    for i in range(len(G)):
        if G[i] < G[i - 1] and G[i] < G[(i + 1) % len(G)] and G[i] < 0:
            x, ww = q[i], w[i]
            for _ in range(nmax):
                wn = np.sqrt(complex(_om2(st, a, x, m)))
                if abs(wn - ww) > abs(wn + ww):
                    wn = -wn
                ww = wn
                x = x - 1j * np.conj(ww) / abs(ww) * h
                if x.imag <= 1e-4:
                    if ww.real > 0:
                        return True
                    break
                if any(abs(x - z) < 5e-3 for z in autres) or abs(x.real) > 4:
                    break
    return False


def marge_stokes(st, a, m=1.0):
    zs = [z for z in zeros(st, a, m) if z.imag < 2.5]
    vis = [z for z in zs if visible(st, a, z, zs, m)]
    axe = [z for z in vis if abs(z.real) < 1e-6]
    if not axe:
        return {"G1": None, "G2": None, "dG": None, "q2": None, "E_etoile": None, "visibles": [[z.real, z.imag] for z in vis]}
    G1 = action(st, a, axe[0], m)
    par = [(action(st, a, z, m), z) for z in vis if abs(z.real) >= 1e-6]
    if not par:
        return {"G1": G1, "G2": None, "dG": PLAFOND, "q2": None, "E_etoile": PLAFOND / np.log(100),
                "visibles": [[z.real, z.imag] for z in vis]}
    G2, q2 = min(par, key=lambda x: x[0])
    dG = min(G2 - G1, PLAFOND)
    return {"G1": G1, "G2": G2, "dG": dG, "q2": [q2.real, q2.imag], "E_etoile": dG / np.log(100),
            "visibles": [[z.real, z.imag] for z in vis]}
