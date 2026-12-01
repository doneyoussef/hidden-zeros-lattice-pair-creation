"""Porte E1 : paramètres aléatoires (jamais triviaux), vérité contrôlée."""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "sims"))
from models import lattice as L  # noqa: E402
import sauter as S  # noqa: E402

RNG = np.random.default_rng(12345)
A_S, T_S = L.impulsion("sauter", E0=0.6, tau=2.0)


def _rand(libre=False):
    return L.depuis_theta(RNG.normal(0, 0.3, L.n_theta(3, libre)), 3, libre=libre)


def test_unitarite_stencil_aleatoire():
    ks = np.linspace(-5, 5, 41)
    _, dn = L.densites(ks, A_S, T_S, _rand(), 0.1, dt=0.02)
    assert dn < 1e-12


def test_symetrie_C_structure_exacte_et_libre_brisee():
    ks = np.linspace(-4, 4, 33)
    s = _rand()
    f, _ = L.densites(ks, A_S, T_S, s, 0.1, dt=0.02)
    fC, _ = L.densites(-ks, lambda t: -A_S(t), T_S, s, 0.1, dt=0.02)
    assert np.max(np.abs(f - fC)) < 1e-12
    sl = _rand(libre=True)
    f, _ = L.densites(ks, A_S, T_S, sl, 0.1, dt=0.02)
    fC, _ = L.densites(-ks, lambda t: -A_S(t), T_S, sl, 0.1, dt=0.02)
    assert np.max(np.abs(f - fC)) > 1e-8


def test_doubleur_releve_et_limite_continue():
    a = 0.1
    for _ in range(20):
        s = _rand()
        _, M = s.PM(np.pi, a)
        assert M >= 1.0 + 1.0 / a - 1e-9
        eps = 1e-6
        P, _ = s.PM(eps, a)
        assert abs(P * a / eps - 1.0) < 1e-6          # PM renvoie P(q)/a ; limite continue : P(q) ≈ q


def test_verite_continu_contre_formule_exacte():
    ks = np.linspace(-3, 3, 31)
    f, _ = L.densites(ks, A_S, T_S, None, dt=0.005)
    fe = S.f_exact(ks, 0.6, 2.0)
    m = fe > 1e-6
    assert np.max(np.abs(f[m] - fe[m]) / fe[m]) < 1e-5


def test_assistee_sans_second_champ_egale_sauter():
    A1, T1 = L.impulsion("assistee", E1=0.3, tau1=2.0, E2=0.0, tau2=1.0, omega=1.0)
    As, Ts = L.impulsion("sauter", E0=0.3, tau=2.0)
    t = np.linspace(-15, 15, 101)
    assert np.max(np.abs(A1(t) - As(t))) < 1e-9


def test_pas_de_temps_reseau_converge():
    ks = np.linspace(-4, 4, 41)
    w = L.wilson(1.0)
    f1, _ = L.densites(ks, A_S, T_S, w, 0.1, dt=0.02)
    f2, _ = L.densites(ks, A_S, T_S, w, 0.1, dt=0.005)
    assert abs(f1.sum() / f2.sum() - 1) < 1e-3


def test_point_retournement_continu():
    s = L.wilson(1.0)
    y = L.point_retournement(s, 1e-3)
    assert abs(y - 1.0) < 1e-2
