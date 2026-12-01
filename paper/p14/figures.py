"""Figure du papier 14 (zéros complexes parasites). Lit uniquement runs/e1g et runs/e1h.
    python paper/p14/figures.py"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import sys  # noqa: E402

FR = "--fr" in sys.argv


def T(en, fr):
    return fr if FR else en


ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
C = ["#257de0", "#f47230", "#00b894", "#6a4ce2"]
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#666666", "xtick.color": "#666666", "ytick.color": "#666666",
                     "lines.linewidth": 1.5})


def lit(f):
    return json.loads((ROOT / "runs" / f).read_text(encoding="utf-8"))


fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
# (a) erreur contre E0 pour trois modèles d'E1g A (a = 0,6), E* prédit marqué
g = lit("e1g/scan_a0.6.json")
E0 = np.array(g["E0"])
for j, (nom, c) in enumerate([("e1c/a0.6_s0", C[0]), ("e1c/a0.6_s1", C[1]), ("e1d/a0.6_s2", C[2])]):
    m = next(x for x in g["modeles"] if nom in x["modele"])
    lab = T(f"{nom.split('/')[0].upper()} seed {nom[-1]}: $\\Delta\\Gamma$={m['marge']['dG']:.1f}",
            f"{nom.split('/')[0].upper()} graine {nom[-1]} : $\\Delta\\Gamma$={m['marge']['dG']:.1f}".replace(".", ","))
    ax[0].plot(E0, np.abs(m["ln"]), "-", color=c, label=lab)
    Es = m["marge"]["E_etoile"]
    if Es <= E0.max():
        ax[0].axvline(Es, color=c, lw=0.8, ls=":")
ax[0].axhline(0.02, color="#9c9c9c", lw=0.8, ls="--")
ax[0].set_yscale("log")
ax[0].set_xlabel(T("peak field $E_0$ (Sauter, $\\tau=3$)", "champ maximal $E_0$ (Sauter, $\\tau=3$)"))
ax[0].set_ylabel(T("$|\\ln(n/n_{\\rm exact})|$", "$|\\ln(n/n_{\\rm exact})|$"))
ax[0].legend(frameon=False, fontsize=6.8, loc="lower right")
ax[0].set_title(T("(a) error vs field; dotted: predicted $E^*$", "(a) erreur selon le champ ; pointillés : $E^*$ prédit"),
                fontsize=9, loc="left")

# (b) E* prédit contre seuil observé (E1g A : règle d'ombre ; E1h : règle de Stokes)
pts = []
for f, cle, lab in (("e1g/scan_a0.6.json", "marge", "E1g"), ("e1g/scan_a0.3.json", "marge", "E1g"),
                    ("e1h/h_a0.1.json", "stokes", "E1h"), ("e1h/h_a0.3.json", "stokes", "E1h"),
                    ("e1h/h_a0.6.json", "stokes", "E1h")):
    d = lit(f)
    for m in d["modeles"]:
        pts.append((lab, m[cle]["E_etoile"], m["E_onset"], max(d["E0"])))
for lab, c, mk in (("E1g", C[0], "o"), ("E1h", C[3], "s")):
    on = [(e, o) for l_, e, o, _ in pts if l_ == lab and o is not None]
    off = [(e, M) for l_, e, o, M in pts if l_ == lab and o is None]
    ax[1].scatter([p[0] for p in on], [p[1] for p in on], s=22, color=c, marker=mk,
                  label=T(f"{lab}: threshold seen", f"{lab} : seuil observé"))
    ax[1].scatter([p[0] for p in off], [p[1] for p in off], s=30, color=c, marker="^", alpha=0.55,
                  label=T(f"{lab}: none up to scan end (lower bound)", f"{lab} : aucun jusqu'au bout (borne inf.)"))
x = np.linspace(0.4, 12, 50)
ax[1].plot(x, x, color="#9c9c9c", lw=0.8)
ax[1].fill_between(x, 0.75 * x, 1.25 * x, color="#9c9c9c", alpha=0.15, lw=0)
ax[1].set_xscale("log"); ax[1].set_yscale("log")
ax[1].set_xlabel(T("predicted $E^*=\\Delta\\Gamma/\\ln 100$ (from stencil only)",
                   "$E^*=\\Delta\\Gamma/\\ln 100$ prédit (stencil seul)"))
ax[1].set_ylabel(T("observed threshold $E_{\\rm onset}$", "seuil observé $E_{\\rm onset}$"))
ax[1].legend(frameon=False, fontsize=6.5, loc="upper left")
ax[1].set_title(T("(b) prediction before simulation", "(b) prédiction avant simulation"), fontsize=9, loc="left")
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(OUT / f"fig_marge{'_fr' if FR else ''}.{ext}", dpi=200)
print(len(pts), "points")
