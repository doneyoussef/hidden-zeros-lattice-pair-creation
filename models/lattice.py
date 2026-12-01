"""Opérateurs de Dirac sur réseau 1+1D pour champs homogènes (papier 14, E1).

Pour un champ homogène, chaque moment de réseau k évolue seul ; avec q = a(k − eA(t)) (couplage par liens de jauge,
covariance exacte) : H(q) = σx P(q)/a + σz M(q).

Famille structurée (« Clifford », portée R) :
    P(q) = Σ_j c_j sin(j q)            impair  ⇒ avec M pair : C σx H(−q) σx = −H(q)  (symétrie de charge exacte)
    M(q) = m + (1/a) Σ_j d_j (1 − cos j q)
    contraintes par construction : Σ j c_j = 1 (bonne limite continue), M(π) ≥ m + 1/a (doubleur relevé).
Famille libre (témoin sans structure) : ajoute à P un terme pair et à M un terme impair (C brisée), même portée.
Propagation : rotation SU(2) exacte par pas (unitaire par construction ; article 5 : unitarité par construction).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

SP = lambda x: np.log1p(np.exp(-abs(x))) + max(x, 0.0)  # noqa: E731  softplus


@dataclass
class Stencil:
    c: np.ndarray                      # coefficients de sin(jq), j = 1..R
    d: np.ndarray                      # coefficients de (1 − cos jq), j = 1..R
    e: np.ndarray = field(default_factory=lambda: np.zeros(0))   # libre : terme pair de P, (1 − cos jq)
    g: np.ndarray = field(default_factory=lambda: np.zeros(0))   # libre : terme impair de M, sin(jq)
    nom: str = ""

    def PM(self, q, a, m=1.0):
        P = sum(cj * np.sin((j + 1) * q) for j, cj in enumerate(self.c))
        M = m + sum(dj * (1 - np.cos((j + 1) * q)) for j, dj in enumerate(self.d)) / a
        P = P + sum(ej * (1 - np.cos((j + 1) * q)) for j, ej in enumerate(self.e))
        M = M + sum(gj * np.sin((j + 1) * q) for j, gj in enumerate(self.g)) / a
        return P / a, M

    def energie(self, q, a, m=1.0):
        P, M = self.PM(q, a, m)
        return np.hypot(P, M)

    def params(self):
        return {"nom": self.nom, "c": list(map(float, self.c)), "d": list(map(float, self.d)),
                "e": list(map(float, self.e)), "g": list(map(float, self.g))}


def continu():
    return None


def wilson(r=1.0):
    return Stencil(np.array([1.0]), np.array([r]), nom=f"Wilson r={r:g}")


def centre():
    return Stencil(np.array([1.0]), np.array([0.0]), nom="différences centrées")


def ordre4_wilson(r=1.0):
    """Dérivée centrée d'ordre 4 (8 sin q − sin 2q)/6 + Wilson : l'amélioration « de manuel »."""
    return Stencil(np.array([8 / 6, -1 / 6]), np.array([r, 0.0]), nom=f"ordre 4 + Wilson r={r:g}")


def depuis_theta(theta, R=3, libre=False, nom=""):
    """θ → stencil structuré : c_2..c_R libres, c_1 = 1 − Σ_{j≥2} j c_j ; d_2..d_R libres,
    d_1 = 0,5 − Σ_{j impairs ≥3} d_j + softplus(u) (garantit M(π) = m + (2/a) Σ_{j impairs} d_j ≥ m + 1/a)."""
    theta = np.asarray(theta, dtype=float)
    c_rest = theta[:R - 1]
    c1 = 1.0 - sum((j + 2) * cj for j, cj in enumerate(c_rest))
    d_rest = theta[R - 1:2 * R - 2]
    u = theta[2 * R - 2]
    d1 = 0.5 - sum(dj for j, dj in enumerate(d_rest) if (j + 2) % 2 == 1) + SP(u)
    s = Stencil(np.concatenate([[c1], c_rest]), np.concatenate([[d1], d_rest]), nom=nom or ("libre" if libre else "structuré"))
    if libre:
        k = 2 * R - 1
        s.e = np.array(theta[k:k + R])
        s.g = np.array(theta[k + R:k + 2 * R])
    return s


def n_theta(R=3, libre=False):
    return 2 * R - 1 + (2 * R if libre else 0)


# ------------------------------------------------------------------ impulsions (potentiel vecteur A(t))
def impulsion(kind, **p):
    """Renvoie (A(t), T) : potentiel vecteur et demi-durée d'intégration. E = −dA/dt."""
    if kind == "sauter":
        E0, tau = p["E0"], p["tau"]
        return (lambda t: -E0 * tau * np.tanh(t / tau)), 10.0 * tau
    if kind == "gauss":
        E0, tau = p["E0"], p["tau"]
        from scipy.special import erf
        return (lambda t: -E0 * tau * math.sqrt(math.pi) / 2 * erf(t / tau)), 6.0 * tau
    if kind == "assistee":                               # E = E1 sech²(t/τ1) + E2 sech²(t/τ2) cos(ω t)
        E1, t1, E2, t2, w = p["E1"], p["tau1"], p["E2"], p["tau2"], p["omega"]
        T = 10.0 * max(t1, t2)
        tg = np.linspace(-T, T, 400001)
        Ef = E2 / np.cosh(tg / t2) ** 2 * np.cos(w * tg)
        from scipy.integrate import cumulative_trapezoid
        A2 = -cumulative_trapezoid(Ef, tg, initial=0.0)
        A2 -= np.interp(0.0, tg, A2)                   # convention : A2(0) = 0 (sans effet physique : jauge)
        return (lambda t: -E1 * t1 * np.tanh(t / t1) + np.interp(t, tg, A2)), T
    raise ValueError(kind)


def densites(ks, A, T, stencil=None, a=None, m=1.0, dt=0.02):
    """f(k) par propagation unitaire (rotation SU(2) exacte par pas). stencil=None : continu (vérité, dt petit)."""
    ks = np.asarray(ks, dtype=float)

    def hxz(t):
        if stencil is None:
            return ks - A(t), np.full_like(ks, m)
        return stencil.PM(a * (ks - A(t)), a, m)

    def vec(t, sign):
        hx, hz = hxz(t)
        w = np.hypot(hx, hz)
        v0, v1 = hx, sign * w - hz
        alt = np.abs(v0) + np.abs(v1) < 1e-14
        v0, v1 = np.where(alt, sign * w + hz, v0), np.where(alt, hx, v1)
        nn = np.hypot(v0, v1)
        return (v0 / nn).astype(complex), (v1 / nn).astype(complex)

    n = int(np.ceil(2 * T / dt))
    h = 2 * T / n
    u0, u1 = vec(-T, -1)
    for i in range(n):
        hx, hz = hxz(-T + (i + 0.5) * h)
        w = np.hypot(hx, hz)
        c = np.cos(w * h)
        s = np.where(w > 0, np.sin(w * h) / np.where(w > 0, w, 1.0), h)
        u0, u1 = c * u0 - 1j * s * (hz * u0 + hx * u1), c * u1 - 1j * s * (hx * u0 - hz * u1)
    e0, e1 = vec(T, +1)
    f = np.abs(np.conj(e0) * u0 + np.conj(e1) * u1) ** 2
    norme = np.abs(u0) ** 2 + np.abs(u1) ** 2
    return f, float(np.max(np.abs(norme - 1)))


def point_retournement(stencil, a, m=1.0):
    """Zéro de E_lat(P)² sur l'axe imaginaire, P = i y (continu : y = m). Hypothèse WKB (PLAN_STATUS E1, P5)."""
    from scipy.optimize import brentq

    def g(y):
        q = 1j * a * y
        P, M = stencil.PM(q, a, m)
        return float(np.real(P * P + M * M))
    try:
        return brentq(g, 1e-6, 3.0 * m)
    except ValueError:
        return float("nan")
