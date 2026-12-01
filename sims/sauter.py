"""Références exactes : équation de Dirac 1+1D dans une impulsion de Sauter (création de paires e⁺e⁻).

Unités ħ = c = m = e = 1. H(t) = σx P(t) + σz M(P), P = p − eA(t), A(t) = −E₀ τ tanh(t/τ) (E = −dA/dt = E₀ sech²(t/τ)).
Continu : M = m. Réseau (pas a, paramètre de Wilson r) : P → sin(aP)/a, M → m + r(1 − cos aP)/a.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp


def f_exact(p, E0, tau, m=1.0):
    """Narozhny–Nikishov, fermions 1+1D : nombre moyen de paires dans le mode p."""
    p = np.asarray(p, dtype=float)
    wp = np.sqrt(m ** 2 + (p + E0 * tau) ** 2)
    wm = np.sqrt(m ** 2 + (p - E0 * tau) ** 2)
    a = np.pi * tau / 2
    def lg(x):                                         # log|sinh x| stable : |x| + log1p(−e^{−2|x|}) − log 2
        x = np.abs(x)
        return x + np.log1p(-np.exp(-2 * x)) - np.log(2.0)
    num1, num2 = a * (2 * E0 * tau + wp - wm), a * (2 * E0 * tau - wp + wm)
    out = np.exp(lg(num1) + lg(num2) - lg(2 * a * wp) - lg(2 * a * wm))
    return out * np.sign(num1) * np.sign(num2)


def _hp(P, m, a, r):
    if a is None:
        return P, m
    return np.sin(a * P) / a, m + r * (1 - np.cos(a * P)) / a


def f_mode(p, E0, tau, m=1.0, a=None, r=0.0, T=25.0, rtol=1e-12, atol=1e-14, method="DOP853"):
    """Nombre de paires dans le mode p par intégration de i dψ/dt = H(t) ψ (état initial d'énergie négative)."""
    A = lambda t: -E0 * tau * np.tanh(t / tau)  # noqa: E731

    def H(t):
        hx, hz = _hp(p - A(t), m, a, r)
        return hx, hz

    def eig(t, sign):
        hx, hz = H(t)
        w = np.hypot(hx, hz)
        # vecteur propre de [[hz, hx], [hx, -hz]] pour la valeur propre sign·w
        v = np.array([hx, sign * w - hz]) if abs(sign * w - hz) > 1e-300 or abs(hx) > 0 else np.array([1.0, 0.0])
        if np.linalg.norm(v) < 1e-14:
            v = np.array([sign * w + hz, hx])
        return v / np.linalg.norm(v)

    t0, t1 = -T * tau, T * tau
    v0 = eig(t0, -1).astype(complex)

    def rhs(t, y):
        psi = y[:2] + 1j * y[2:]
        hx, hz = H(t)
        d = -1j * np.array([hz * psi[0] + hx * psi[1], hx * psi[0] - hz * psi[1]])
        return np.concatenate([d.real, d.imag])

    sol = solve_ivp(rhs, (t0, t1), np.concatenate([v0.real, v0.imag]), method=method, rtol=rtol, atol=atol)
    psi = sol.y[:2, -1] + 1j * sol.y[2:, -1]
    up = eig(t1, +1)
    return float(abs(np.vdot(up, psi)) ** 2), float(np.linalg.norm(psi))


def bandes(N, a, m=1.0, r=0.0):
    """Spectre du hamiltonien de Dirac discret périodique (différences centrées + terme de Wilson), en espace réel."""
    I = np.eye(N)
    S = np.roll(I, 1, axis=1)                      # (Sψ)_n = ψ_{n+1}
    D = (S - S.T) / (2 * a)                        # dérivée centrée
    L = (S + S.T - 2 * I) / a ** 2                 # laplacien
    px = -1j * D
    M = m * I - r * a / 2 * L
    Hm = np.block([[M, px], [px, -M]])
    return np.linalg.eigvalsh(Hm)


def f_modes_magnus(ps, E0, tau, m=1.0, a=None, r=0.0, T=25.0, dt=0.01):
    """Tous les modes à la fois : pas exponentiel au point milieu (rotation SU(2) exacte, unitaire) ; renvoie f(p)."""
    ps = np.asarray(ps, dtype=float)
    A = lambda t: -E0 * tau * np.tanh(t / tau)  # noqa: E731

    def hxz(t):
        return _hp(ps - A(t), m, a, r)

    def vec(t, sign):
        hx, hz = hxz(t)
        w = np.hypot(hx, hz)
        v0, v1 = hx, sign * w - hz
        alt = np.abs(v0) + np.abs(v1) < 1e-14
        v0, v1 = np.where(alt, sign * w + hz, v0), np.where(alt, hx, v1)
        n = np.hypot(v0, v1)
        return (v0 / n).astype(complex), (v1 / n).astype(complex)

    t0, t1 = -T * tau, T * tau
    n = int(np.ceil((t1 - t0) / dt))
    h = (t1 - t0) / n
    u0, u1 = vec(t0, -1)
    for i in range(n):
        hx, hz = hxz(t0 + (i + 0.5) * h)
        w = np.hypot(hx, hz)
        c, s = np.cos(w * h), np.where(w > 0, np.sin(w * h) / np.where(w > 0, w, 1), h)
        # U = c·I − i s·(hz σz + hx σx)
        n0 = c * u0 - 1j * s * (hz * u0 + hx * u1)
        n1 = c * u1 - 1j * s * (hx * u0 - hz * u1)
        u0, u1 = n0, n1
    e0, e1 = vec(t1, +1)
    return np.abs(np.conj(e0) * u0 + np.conj(e1) * u1) ** 2
