"""T6 — décomposition exacte de l'erreur d'un réseau en action (ω) + mélange (θ) (PLAN_STATUS § T6).
h = ω (sin θ, cos θ). Hybride A : ω_réseau, θ_continu ; hybride B : ω_continu, θ_réseau.
Impulsions lisses du test d'E1, a ∈ {0,3 ; 0,6} ; sortie runs/t6/t6.json."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from models import lattice as L  # noqa: E402

OUT = ROOT / "runs" / "t6"
OUT.mkdir(parents=True, exist_ok=True)
DK, DT, DT_VRAI = 0.04, 0.02, 0.005   # mêmes pas qu'E1 (correctif v2, PLAN_STATUS § T6)


class Hybride:
    def __init__(self, st, mode):
        self.st, self.mode = st, mode

    def PM(self, q, a, m=1.0):
        Pl, Ml = self.st.PM(q, a, m)
        if self.mode == "reseau":
            return Pl, Ml
        P = q / a
        wc, thc = np.hypot(P, m), np.arctan2(P, m)
        wl, thl = np.hypot(Pl, Ml), np.arctan2(Pl, Ml)
        if self.mode == "A":
            return wl * np.sin(thc), wl * np.cos(thc)
        return wc * np.sin(thl), wc * np.cos(thl)


rows = []
for a in (0.3, 0.6):
    for seed in (0, 1, 2):
        M = json.loads((ROOT / "runs" / "e1" / f"a{a:g}_s{seed}.json").read_text(encoding="utf-8"))["modeles"]
        noms = ["structure", "dispersion", "wilson"] if seed == 0 else ["structure"]
        for nom in noms:
            p = M[nom]["params"]
            st = L.Stencil(np.array(p["c"]), np.array(p["d"]))
            for r in M[nom]["test"]:
                kind, prm = r["impulsion"], r["p"]
                if kind not in ("sauter", "gauss"):
                    continue
                A, T = L.impulsion(kind, **prm)
                amax = float(np.max(np.abs(A(np.linspace(-T, T, 2001)))))
                n = int(np.ceil((amax + 6.0) / DK))
                ks_v = np.arange(-n, n + 1) * DK                       # continu : fenêtre des paires (comme E1)
                nb = int(np.ceil(np.pi / a / DK))
                ks = np.arange(-nb, nb + 1) * DK                       # réseau et hybrides : zone de Brillouin (comme E1)
                nc = L.densites(ks_v, A, T, None, dt=DT_VRAI)[0].sum()
                res = {}
                for mode in ("reseau", "A", "B"):
                    res[mode] = float(np.log(L.densites(ks, A, T, Hybride(st, mode), a=a, dt=DT)[0].sum() / nc))
                res["E1"] = float(np.log1p(r["err_D"]))
                rows.append({"a": a, "graine": seed, "modele": nom, "impulsion": kind, "p": prm,
                             "ln_E1": res["E1"], "ln_reseau": res["reseau"], "ln_A_action": res["A"], "ln_B_melange": res["B"],
                             "non_additivite": res["reseau"] - res["A"] - res["B"]})
                print(a, seed, nom, kind, prm, {k: round(v, 4) for k, v in res.items()}, flush=True)
(OUT / "t6.json").write_text(json.dumps(rows, indent=1), encoding="utf-8")
print("FIN", flush=True)
