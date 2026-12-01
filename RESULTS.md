# Verdicts (extract of RESULTS.md, in French) — each criterion as pre-registered

## J0 — contrôles avant tout modèle (PLAN_STATUS § J0 14:37 + note 14:54) — clos 2026-11-30 14:59
Sources : `runs/j0/j0.json`, `runs/j0/j0b_modes.json`, `runs/j0/wilson_convergence.json` (`experiments/j0.py`, local).

| Contrôle | Mesure | Verdict |
| --- | --- | --- |
| J0-a dispersion des schémas | écart aux formules 4,4e−14 (centré), 3,9e−14 (Wilson) ; doubleur en k = π/a : énergie 1,0 (centré), 21,0 (Wilson r = 1) | **tenu** |
| J0-b vérité de Sauter | Narozhny–Nikishov contre intégration DOP853 : écart relatif max 8,0e−10 (médiane 7,3e−12) sur 332 modes (f ≥ 1e−10), dérive de norme ≤ 6,1e−12 | **tenu** : la formule est la vérité |
| Propagateur vectorisé (note 14:54) | écart relatif à la vérité ≤ 5,2e−7 (dt = 0,005) | validé |
| J0-c différences centrées | densité de paires = **2,014 ×** l'exacte ; 50,0 % des paires dans la zone des doubleurs | **tenu** (prédit [1,8 ; 2,2]) |
| J0-c Wilson r = 1 | densité = **1,307 ×** l'exacte, toutes dans la zone physique | **non tenu** (prédit [0,9 ; 1,1]) |

**Cause du négatif (mesurée)** : erreur d'ordre a des fermions de Wilson. Rapport à l'exact : a = 0,1 → 1,307 ;
0,05 → 1,148 ; 0,025 → 1,073 ; 0,0125 → 1,036 (l'excès est divisé par ≈ 2 à chaque division du pas). Pour 1 %
d'erreur sur le nombre de paires, Wilson demande a ≈ 0,003 (extrapolation linéaire, non mesurée), soit ≈ 30 × plus de
points par dimension qu'à a = 0,1.

Lecture : la vérité exacte est établie (J0-b) ; le défaut à corriger est double — doubleurs (×2, schémas naïfs) et
erreur d'ordre a (Wilson, + 31 % à a = 0,1). C'est la cible d'E1.

## T1-test — loi de la vitesse effective (PLAN_STATUS § T1-test, 15:22) — clos 2026-11-30 15:48
Source `runs/t1/t1.json` (kernel a10-t1-loi, kaggle-account-5), 36 cas, dérive de norme ≤ 1,6e−13.
- **L1 non tenu** : sur r a m ≤ 0,2, |ln(Wilson) − ln(loi)| max = 0,100 (seuil 0,02) ; la loi explique ≥ 43 % de
  l'erreur de Wilson dans tous les cas (seuil 80 %). **L2 non tenu** (ordre 4 + Wilson : 0,102). **L3 non tenu**
  (Wilson corrigé : erreur restante jusqu'à 72 % de celle de Wilson ; seuil 20 %).
- *Après coup, non pré-enregistré* — le domaine se lit dans le paramètre de Keldysh γ = m/(E₀τ) :
  γ = 0,20 : la loi explique 101 % de l'erreur (ln W / ln loi), écart max 0,019, Wilson corrigé garde 7 % de l'erreur ;
  γ = 0,42 (deux impulsions) : 100 % et 95 %, écarts 0,027 et 0,029, corrigé 6 % et 14 % ;
  γ = 1,67 : 66 %, écart 0,100, corrigé 72 %.
  Lecture (hypothèse, à tester) : la loi est un énoncé du **régime tunnel** (γ < 1), cohérent avec sa démonstration WKB ;
  en régime multiphotonique (γ > 1), la création résonante dépend d'autres détails de la dispersion du réseau.

## T1b — domaine de la loi de vitesse effective (PLAN_STATUS § T1b, 15:48) — clos 2026-11-30 15:59
Source `runs/t1/t1b_tunnel.json`, `t1b_multiphoton.json` (kernel a10-t1b-loi). Impulsions jamais vues ; r a m ≤ 0,2 :
**32 cas par jeu** (le texte pré-enregistré disait 24 : erreur de décompte, le critère porte sur tous).
- **T1b-1 tenu (régime tunnel, γ ≤ 0,29)** : ln(Wilson)/ln(loi) ∈ [0,931 ; 1,065] ; |ln W − ln loi| ≤ 0,0218 ; Wilson
  corrigé (κ = √(1 − r a m)) : erreur restante ≤ 10,7 % de celle de Wilson.
- **T1b-2 tenu (multiphotonique, γ ≥ 1,25)** : rapport < 0,8 dans 75 % des cas (min 0,216) ; le « corrigé » peut y
  empirer l'erreur (jusqu'à × 4,17).
**Conclusion : la loi de vitesse effective c = √(1 + r a m) est établie en régime tunnel ; elle échoue hors de ce
régime, comme prédit.** Cause de l'échec : hypothèse T3 (angle de mélange), testée par T1c.

## T1c — creuser le négatif T1 : phase et angle de mélange (PLAN_STATUS § T1c, 15:55) — clos 2026-11-30 16:28
Source `runs/t1/t1c.json` (kernel a10-t1c-apt). Prédiction sans paramètre R_APT (premier ordre adiabatique, theorie/T3).
r a m ≤ 0,2, 32 cas par jeu ; écart = |ln(mesure) − ln(R_APT)|.

| Jeu | Wilson : ≤ 0,02 / ≤ 0,03 / médiane / max | ordre 4 + Wilson : médiane | corrigé : ≤ 0,02 / médiane | loi T1 (Wilson) : médiane |
| --- | --- | --- | --- | --- |
| T1b multiphotonique (jamais vu) | 100 % / 100 % / 0,0068 / 0,0148 | 0,0067 | 75 % / 0,0129 | 0,0373 |
| T1b tunnel (jamais vu) | 44 % / 72 % / 0,0218 / 0,0544 | 0,0215 | 38 % / 0,0279 | 0,0048 |
| T1-test (déjà vu, descriptif) | 62 % / 88 % / 0,0124 / 0,0438 | 0,0121 | 62 % / 0,0187 | 0,0094 |

- **T1c-1 tenu** : en régime multiphotonique, R_APT prédit l'erreur de Wilson à ≤ 0,015 (100 % des cas ≤ 0,02) et sa
  médiane est 0,18 × celle de la loi T1 (seuil 1/3). **Le négatif T1 est expliqué : c'est l'angle de mélange.**
- **T1c-2 non tenu** (tunnel : 72 % ≤ 0,03, seuil 90 %) ; **T1c-3 non tenu** (corrigé : 75 % en multiphotonique ;
  tunnel en échec). Cause, conforme à T3 § 2 : le premier ordre adiabatique ignore le point col complexe qui domine le
  régime tunnel ; là, c'est la loi T1 qui est exacte (médiane 0,0048).
**Bilan T1 + T1b + T1c : deux régimes, deux mécanismes, deux lois sans paramètre** — tunnel : vitesse effective au point
de retournement complexe ; multiphotonique : phase et angle de mélange aux fréquences réelles.

## E1 (papier 14) — opérateur de Dirac sur réseau appris (PLAN_STATUS § E1, 15:06) — clos 2026-11-30 20:23
Source `runs/e1/a{0.1,0.3,0.6}_s{0,1,2}.json` (kernels a10-e1-a01/a03/a06). Erreur relative sur la densité de paires.
- **P1 tenu** (contrôle positif) : S ajuste l'entraînement à ≤ 0,4 % (tous a, 3/3 graines).
- **P2 tenu** : test max de S ≤ 0,5 % (a = 0,1) et ≤ 1,4 % (a = 0,3) ; Wilson 35,5 % et 126 %.
- **P3 non tenu** (2/3 graines) : à a = 0,6, médiane S / médiane D = 0,10 ; **0,74** ; 0,17 (seuil 0,5 sur 3/3). La graine 1
  a une erreur de 10,7 % sur une gaussienne (minimum local probable, non diagnostiqué).
- **P4 tenu** : violation de C de S = 0 exactement ; dérive de norme ≤ 4,7e−14 pour tous ; L : 2e−6 à 4,6e−3 (sous 1e−4 à a = 0,1).
- **P5 non tenu** : corrélation de rang (|y* − 1|, erreur) = 0,8–1,0 à a ≤ 0,3 mais 0,5 à a = 0,6 (S plus loin de y* = 1
  que D, mais plus précis).
- **Prédiction de theorie/T3 § 5 (écrite avant ces résultats) réfutée** : l'avantage de S sur D n'est pas sur les
  impulsions assistées mais sur les impulsions lisses (rapport médian D/S : a = 0,3 : 10–60 lisses, 0,4–12 assistées ;
  a = 0,6 : 2–16 lisses, **0,5–0,7 assistées, D meilleur**). *Explication après coup* : S n'est entraîné que sur des
  impulsions de Sauter (régime tunnel) — il apprend la structure aux impulsions imaginaires ; les impulsions assistées
  relèvent du régime multiphotonique (dispersion réelle + angle de mélange, T3), que D ajuste. Cohérent avec les deux
  lois de T1/T3 ; la prédiction de T3 § 5 avait omis la distribution d'entraînement. Suite : entraînement sur les deux
  régimes (à pré-enregistrer).

## T5 — loi de l'action complexe contre les erreurs d'E1 (PLAN_STATUS § T5 20:37 + addendum 20:45) — clos 2026-11-30 20:51
Source `runs/t5/t5.json` (v2 ; v1 conservé `runs/t5/t5_v1.json`, gaussiennes NaN). 72 couples ; 6 hors domaine déclaré
(ordre 4 + Wilson à a = 0,6 : pas de zéro sur l'axe imaginaire).
- **T5-1 non tenu (de peu)** : |ln mesure − ln R_Γ| ≤ 0,03 pour 52/66 = 78,8 % des couples du domaine (seuil 80 %).
  Par modèle : structuré 94 %, dispersion 100 %, Wilson 25 %, ordre 4 + Wilson 50 %. Pour Wilson et ordre 4, la loi
  surestime l'effet de 7 % (rapport médian loi / mesure 1,07) : bonne proportion, écart absolu > 0,03 car l'effet est grand.
- **T5-2 non tenu** : graine 1, a = 0,6, gaussienne (0,8 ; 5) : mesure ln = −0,113, loi **+0,002**. La loi de l'action
  ne voit pas cette erreur ; elle prédit bien les graines 0 et 2 (|ln R_Γ| ≤ 0,017).
- **T5-3 tenu** : à a = 0,6, corrélation de rang (|ln R_Γ|, |ln mesure|) = 0,90 sur les 5 modèles où y* existe (y* seul : 0,5).
- **Lecture** : la loi de l'action remplace y* pour le classement (P5 expliqué), mais **n'explique pas** le négatif P3.
  Deux erreurs sont invisibles pour l'action, qui ne dépend que de ω : celle du modèle dispersion à a = 0,3 (mesure 1 %,
  loi 0,01 %) et celle de la graine 1 (−11 %). *Après coup, non pré-enregistré* : ces deux modèles ont la bonne énergie
  ω(P) mais un **angle de mélange** θ(P) = atan2(h_x, h_z) différent du continu ; or la probabilité de transition dépend
  de ω (exposant) **et** de θ (préfacteur, géométrie du croisement). Décomposition proposée : erreur = action(ω) +
  mélange(θ). À tester : erreur de la graine 1 mode par mode et contre l'écart de θ (à pré-enregistrer).

## F1 — préchauffage fermionique, ordre de l'erreur de Wilson (PLAN_STATUS § F1, 20:43) — clos 2026-11-30 20:51
Source `runs/f1/f1.json` (kernel a10-f1-prech). ln(n_W/n_c) pour a = 0,0125 / 0,025 / 0,05 et ordres locaux p :

| m₀ | gΦ | n_c | ln(n_W/n_c) | p (0,05/0,025) | p (0,025/0,0125) |
| --- | --- | --- | --- | --- | --- |
| 0 | 1 | 0,0833 | −0,0069 / −0,0134 / −0,0253 | 0,91 | 0,96 |
| 0 | 4 | 0,2492 | +0,0070 / +0,0180 / +0,0505 | 1,49 | 1,37 |
| 0 | 16 | 0,4577 | +0,078 / +0,182 / +0,292 | 0,68 | 1,22 |
| 0,5 | 1 | 0,1332 | +0,0052 / +0,0106 / +0,0221 | 1,06 | 1,03 |
| 0,5 | 4 | 0,2461 | +0,0105 / +0,0234 / +0,0538 | 1,20 | 1,16 |
| 0,5 | 16 | 0,2542 | −0,102 / −0,107 / −0,058 | −0,87 | 0,07 |

- **F1-1 non tenu** (m₀ = 0, gΦ ∈ {4 ; 16} : p = 1,37–1,49 et 0,68–1,22, seuil 1,7).
- **F1-2 non tenu** : tenu pour gΦ = 4 (p = 1,16–1,20), pas pour gΦ = 16 (erreur non monotone, ≈ 10 % à a = 0,0125).
- **Lecture fixée** : la prédiction « O(a²) à m₀ = 0 » est réfutée ; le mécanisme concurrent écrit d'avance (phases de
  Stückelberg, O(a)) n'est pas exclu. *Après coup, non pré-enregistré* : (i) ajustement e = c₁a + c₂a² sur les deux
  plus petits a : m₀ = 0, gΦ = 4 : c₁ = 0,39, c₂ = 13 (prévoit 0,052 à a = 0,05 contre 0,0505) ; m₀ = 0,5 : c₁ = 0,75,
  c₂ = 7,7. Le terme O(a) est **deux fois plus petit à m₀ = 0 mais pas nul** : le mécanisme de Landau–Zener est présent,
  les phases de Stückelberg gardent un O(a). (ii) gΦ = 16 n'est pas dans le régime asymptotique : le décalage de Wilson
  δm(k) ≈ a k²/2 aux impulsions produites (k ~ 4–8) vaut 0,1–0,4 à a = 0,0125, comparable à m₀. Le paramètre de
  contrôle du préchauffage est a·k*², avec k*² ~ gΦ·M, et non a·m : un réseau « fin » pour la masse peut être grossier
  pour le préchauffage fort. À vérifier par une loi d'échelle (à pré-enregistrer).

## F2 — Wilson² contre l'erreur de Stückelberg (PLAN_STATUS § F2, 20:53) — clos 2026-11-30 21:00
Source `runs/f2/f2.json` (kernel a10-f2-wilson2). ln(n_schéma/n_c) pour a = 0,0125 / 0,025 / 0,05 :

| m₀ | gΦ | Wilson | ordre 4 + Wilson | Wilson² (sin) | ordre 4 + Wilson² |
| --- | --- | --- | --- | --- | --- |
| 0 | 4 | 7,0e−3 / 1,8e−2 / 5,1e−2 | 6,8e−3 / 1,8e−2 / 4,9e−2 | 1,2e−4 / 4,8e−4 / 1,9e−3 | −9,0e−7 / −7,0e−6 / −5,3e−5 |
| 0 | 16 | 7,8e−2 / 0,182 / 0,292 | 7,8e−2 / 0,180 / 0,286 | 4,0e−4 / 1,6e−3 / 6,8e−3 | 4,6e−6 / 4,0e−5 / 3,8e−4 |
| 0,5 | 4 | 1,1e−2 / 2,3e−2 / 5,4e−2 | 1,0e−2 / 2,3e−2 / 5,2e−2 | 8,0e−5 / 3,2e−4 / 1,3e−3 | 9,8e−7 / 7,9e−6 / 6,5e−5 |
| 0,5 | 16 | −0,102 / −0,107 / −0,059 | −0,103 / −0,111 / −0,075 | 5,9e−4 / 2,3e−3 / 9,1e−3 | −1,3e−5 / −1,0e−4 / −6,9e−4 |

- **F2-1 tenu** : ordre 4 + Wilson / Wilson = 0,97–1,28 (gΦ = 16) : changer la dérivée ne change rien, **le coupable est
  le terme de masse**.
- **F2-2 tenu** : ordre 4 + Wilson² / Wilson ≤ 0,012 (seuil 0,2) ; réduction d'erreur ×80 à ×17 000 au même a.
- **F2-3 non concluant (règle du plancher)** : à a = 0,025, |ln| = 7,0e−6 et 7,9e−6 ≤ 1e−5. *Descriptif* : p = 2,92 et
  3,04 (gΦ = 4), 3,25 et 2,77 (gΦ = 16), cohérent avec δm ≈ a³k⁴/8 ; Wilson² avec la dérivée naïve sin q : p ≈ 2,0
  (erreur de h_x en a²) — les deux sources d'erreur se séparent comme prévu.
- **Lecture fixée : règle tenue** — en préchauffage fermionique (impulsion fixe, champ couplé à la masse), l'erreur de
  Wilson vient du terme de masse via les phases de Stückelberg ; le terme (1 − cos q)²/2 la supprime sans rouvrir les
  doubleurs. **Nouveauté non revendiquée** : (1 − cos q)²/2 = (1 − cos q) − (1 − cos 2q)/4 est une combinaison
  premier + second voisin du type de l'action améliorée de Hamber–Wu (1983, à vérifier en littérature) ; l'apport
  possible est le **diagnostic** (Stückelberg, paramètre a·k*²) et la mesure du gain pour le préchauffage en temps réel.
  Limites : 1+1D libre, Yukawa classique sans rétroaction ; 3D (Σᵢ (1 − cos qᵢ)²/2, doubleurs à 2/a) à tester.

## T6 — décomposition ω / θ (PLAN_STATUS § T6 20:52 + addendum) — clos 2026-11-30 21:12
Source `runs/t6/t6.json` (v2 ; v1 non concluant, grille hors zone de Brillouin). Contrôle : colonne réseau = E1 à 3e−16.
- **T6-1 non tenu** : additivité ln réseau ≈ ln A + ln B à 0,02 près pour 45/60 = 75 % (seuil 80 %). Non-additivité
  forte pour Wilson (−0,03 à −0,22) et pour la graine 1 sur la gaussienne (−0,056).
- **T6-2 non tenu** : graine 1, a = 0,6, gaussienne (0,8 ; 5) : |ln B| = 0,127 (≥ 0,08 ✓) mais |ln A| = 0,071 (> 0,03 ✗).
- **T6-3 tenu** : modèle dispersion à a = 0,3 : l'erreur est **entièrement** dans l'angle de mélange (ln A ≤ 1e−4,
  ln B = ln réseau sur les 6 impulsions).
- *Après coup, non pré-enregistré* (descriptif, à confirmer) :
  (i) **le modèle structuré réussit par compensation** : à a = 0,6, sur les 3 graines et les 6 impulsions, ln A = +0,04
  à +0,14 et ln B = −0,05 à −0,17, de somme ≈ 0. Il n'a appris ni le bon ω ni le bon θ, mais deux erreurs qui
  s'annulent sur les impulsions d'entraînement. L'échec de la graine 1 sur la gaussienne est une **rupture de cette
  compensation** (B l'emporte, non-additivité −0,056).
  (ii) Pour Wilson, l'hybride B (θ) porte 75–100 % de l'erreur, l'hybride A (ω) 10–30 %, alors que la loi de l'action
  (T5) prédisait l'erreur totale à 7 % près : la décomposition à P réel fixé n'est **pas** celle de DDP (l'hybride A
  garde la singularité de θ_c en P = i, distincte du zéro de ω_réseau). La décomposition ω / θ n'est donc pas un bon
  outil d'attribution ; l'action complexe reste le bon prédicteur du classement (T5-3).
- **Conséquence pour E1b (à pré-enregistrer)** : un réseau appris sur la seule densité peut échanger une erreur de ω
  contre une erreur de θ. Contraindre séparément ω(P) (dispersion) **et** θ(P) (ou les deux composantes h_x, h_z) doit
  supprimer la compensation et rendre la généralisation robuste.

## E1b — contrainte composante par composante, λ = 0,1 (PLAN_STATUS § E1b) — clos 2026-11-30 22:53
Source `runs/e1b/a0.6_s{0,1,2}.json` (kernel a10-e1b).
- **Non concluant (règle pré-enregistrée)** : perte d'entraînement 0,0104 / 0,0104 / 0,0152 contre 7e−6 à 1,2e−5 pour S
  (> 10 ×) ; erreur d'entraînement max 6,7–10 % (S : ≤ 0,4 %).
- Valeurs des critères (pour mémoire, non lues comme verdict) : test max 0,128 / 0,128 / 0,156 (E1b-1 : seuil 0,03) ;
  médiane 0,055 / 0,055 / 0,067 (E1b-2 : seuil 0,0135) ; médiane |ln A| 0,083 / 0,083 / 0,042 (E1b-3 : seuil 0,02).
- *Après coup, non pré-enregistré* : les graines 0 et 1 convergent vers **la même** solution (pénalité ⇒ minimum unique),
  mais la contrainte dégrade la précision d'un facteur 10–20 sans ramener ω au continu (|ln A| reste 0,04–0,08). Lecture
  proposée : à a·m = 0,6, une règle de portée 3 ne peut pas approcher (h_x, h_z) du continu sur |P| ≤ 4 (q jusqu'à 2,4) ;
  la compensation ω/θ trouvée par l'apprentissage n'est pas un défaut mais **le seul moyen** pour un opérateur local
  grossier de reproduire la dynamique. La robustesse doit alors venir de la **couverture d'entraînement** (impulsions
  variées), pas d'une contrainte sur les composantes. λ = 0,01 (descriptif) en attente.
- **E1b, λ = 0,01 (descriptif)** (`runs/e1b_l001/`) : erreur d'entraînement max 2,3 / 2,3 / 1,3 % ; test max 8,1 / 8,1 /
  5,3 % ; médiane 2,5 / 2,5 / 1,8 % ; médiane |ln A| 0,099 / 0,099 / 0,042. Même avec une pénalité 10 fois plus faible,
  la précision est inférieure à celle de S d'E1 et ω n'est pas ramené au continu : la lecture « compensation nécessaire »
  tient aussi à λ = 0,01 (sous réserve du défaut de grille d'entraînement, voir E1d).

## E1d — E1 corrigé (entraînement sur la zone de Brillouin) (PLAN_STATUS § E1d) — clos 2026-12-01 00:26
Source `runs/e1d/a0.6_s{0,1,2}.json` (kernel a10-e1d). Erreur d'entraînement max ≤ 0,4 % (optimisation réussie).
- **E1d-2 (reprise de P3) tenu** : médiane test 0,0025 / 0,0099 / 0,0114 ≤ 0,0135 sur 3/3 graines (E1 : 0,0027 / 0,020 /
  0,0045). ⇒ **le négatif P3 d'E1 (graine 1) est attribuable au défaut de grille d'entraînement.**
- **E1d-1 non tenu** : test max 0,026 / 0,032 / 0,086 (seuil 0,03 sur 3/3).
- *Après coup, non pré-enregistré* : les pires erreurs des graines 1 et 2 tombent sur la même impulsion, Sauter
  (0,9 ; 6), dont le balayage d'impulsion A_max = 5,4 **dépasse le bord de la zone de Brillouin** π/a = 5,24 : les modes
  traversent la zone (oscillations de Bloch), régime qu'aucune impulsion d'entraînement ne visite (A_max ≤ 2,4).
  À vérifier : exclure les impulsions avec A_max > π/a, ou en ajouter une à l'entraînement.
- Conséquence pour T6 / E1b : la « compensation » ω/θ a été mesurée sur des modèles entraînés avec le défaut ; à revoir
  sur les modèles E1d avant de la tenir pour un fait.

## E1c — robustesse par couverture d'entraînement (PLAN_STATUS § E1c) — clos 2026-12-01 01:04
Source `runs/e1c/a0.6_s{0,1,2}.json` (kernel a10-e1c). Entraînement : 4 Sauter d'E1 + 2 gaussiennes hors test ; erreur
d'entraînement max ≤ 0,4 % (optimisation réussie).
- **E1c-1 tenu** : erreur test max 0,023 / 0,026 / 0,021 ≤ 0,03 sur 3/3 graines (E1 : 0,029 / **0,107** / 0,034).
- **E1c-2 tenu** : médiane test 0,0040 / 0,0074 / 0,0036 ≤ 0,0135 sur 3/3 graines — 4 à 7 fois mieux que la baseline
  forte « dispersion » (0,027), 30 à 60 fois mieux que Wilson (1,23).
- **Lecture fixée : tenue** — la robustesse de l'opérateur de Dirac appris vient de la **couverture d'entraînement** :
  ajouter deux formes d'impulsion supprime l'échec de la graine 1 (gaussienne (0,8 ; 5) : −10,7 % → +0,7 %) et resserre
  l'écart entre graines. Ensemble avec E1d (le négatif P3 venait aussi du défaut de grille), le négatif P3 d'E1 est
  **entièrement expliqué** : défaut de grille + couverture insuffisante, pas une limite de l'approche.
- Remarques : E1c garde le défaut de grille d'entraînement (pour comparabilité avec E1) ; la pire erreur restante est
  sur l'impulsion assistée ω = 2,0 (régime multiphotonique, jamais vu à l'entraînement) : −2,1 à −2,6 %. Combinaison
  grille corrigée + couverture (Sauter, gaussiennes, une assistée) = candidat pour la version finale du papier 14.

## F3 — préchauffage fermionique 3+1D : Wilson contre Wilson² (PLAN_STATUS § F3) — clos 2026-12-01 01:33
Source `runs/f3/f3_{a,b,c,d}.json` (kernel a10-f3-3d). ln(n_schéma/n_c) pour a = 0,0125 / 0,025 / 0,05 :

| m₀ | gΦ | Wilson | ordre 4 + Wilson | Wilson² (sin) | ordre 4 + Wilson² |
| --- | --- | --- | --- | --- | --- |
| 0 | 4 | −1,3e−2 / −2,3e−2 / −3,6e−2 | −1,4e−2 / −2,4e−2 / −4,1e−2 | 2,9e−4 / 1,2e−3 / 4,7e−3 | −7,0e−7 / −5,3e−6 / −3,6e−5 |
| 0 | 16 | 0,090 / 0,205 / 0,205 | 0,089 / 0,201 / 0,196 | 1,1e−3 / 4,5e−3 / 1,8e−2 | −2,6e−6 / −1,5e−5 / −5,7e−6 |
| 0,5 | 4 | 0,031 / 0,074 / 0,181 | 0,031 / 0,073 / 0,177 | 2,3e−4 / 9,4e−4 / 3,8e−3 | 9,2e−7 / 7,7e−6 / 6,8e−5 |
| 0,5 | 16 | 0,053 / 0,219 / 0,458 | 0,052 / 0,214 / 0,436 | 9,7e−4 / 3,9e−3 / 1,6e−2 | 3,2e−6 / 3,1e−5 / 3,7e−4 |

- **F3-1 tenu** : ordre 4 + Wilson / Wilson = 0,95–0,99 (gΦ = 16) — en 3D aussi, le coupable est le terme de masse.
- **F3-2 tenu** : ordre 4 + Wilson² / Wilson ≤ 0,001 dans tous les cas (seuil 0,2) ; réduction ×1 000 à ×36 000.
- **F3-3 tenu** : gΦ = 16, a = 0,025 : |ln Wilson| = 0,205 (m₀ = 0) et 0,219 (m₀ = 0,5) ≥ 0,05 — en 3D l'erreur de Wilson
  sur le nombre de fermions produits atteint 20–58 % (e^{0,458} − 1 à a = 0,05).
- **Lecture fixée : la règle de F2 vaut en 3+1D.** Dans le préchauffage fermionique (masse de Yukawa homogène), l'erreur
  de Wilson vient du terme de masse via les phases de Stückelberg ; le terme Σᵢ(1 − cos qᵢ)²/2 (famille Hamber–Wu) avec
  une dérivée d'ordre 4 la réduit de 3 à 4 ordres de grandeur au même a, sans rouvrir les doubleurs.
- Limites : inflaton homogène sans rétroaction ni fluctuations ; masse de Yukawa seule (pas de champ de jauge) ;
  1 seule forme d'oscillation. Littérature à lire avant annonce (Berges et al. 1308.2180, Hebenstreit et al. 1302.5537).

## E1f — opérateur de Dirac appris, version finale (PLAN_STATUS § E1f) — clos 2026-12-01 04:06
Source `runs/e1f/a{0.3,0.6}_s{0,1,2}.json` (kernels a10-e1f, a10-e1f-a03). Erreur |ln(n/n_c)| sur les 8 impulsions test :

| a | graine | max | médiane | max assistées | pire impulsion | erreur entr. max |
| --- | --- | --- | --- | --- | --- | --- |
| 0,3 | 0 / 1 / 2 | 0,0004 / 0,0010 / 0,0002 | 0,0001 / 0,0001 / 0,0000 | 0,0002 / 0,0002 / 0,0000 | Sauter (0,9 ; 6) | ≤ 0,0002 |
| 0,6 | 0 / 1 / 2 | 0,0089 / **0,0670** / 0,0234 | 0,0025 / 0,0019 / 0,0017 | 0,0048 / 0,0008 / 0,0004 | Sauter (0,9 ; 6) ; s2 : gauss (0,8 ; 5) | ≤ 0,0045 |

- **E1f-1 non tenu** : à a = 0,6, graine 1 : 0,067 > 0,03 (Sauter (0,9 ; 6)) ; tenu à a = 0,3 (≤ 0,001, 3/3) et pour
  les graines 0 et 2 à a = 0,6.
- **E1f-2 tenu** : médianes 0,0000–0,0001 (a = 0,3 ; seuil 0,0048 ; ≈ ×100 sous la dispersion) et 0,0017–0,0025
  (a = 0,6 ; seuil 0,0135 ; ×11 à ×16 sous la dispersion), 3/3 graines.
- **E1f-3 tenu** : erreur max sur les assistées à a = 0,6 : 0,0048 / 0,0008 / 0,0004 ≤ 0,015 (E1c : 0,021–0,026) —
  une assistée ω = 1,6 à l'entraînement suffit pour ω = 1,2 et 2,0.
- **Lecture fixée** : E1f-1 non tenu ⇒ la phrase « résultat principal » ne s'écrit pas telle quelle à a·m = 0,6. Elle
  s'écrit à a·m = 0,3 (max ≤ 0,001 sur 3/3 graines, médiane ≈ 100 fois sous la baseline forte). Pas d'échec
  d'optimisation (erreur d'entraînement ≤ 0,0045 < 0,02).
- Diagnostic du négatif (après coup, non pré-enregistré ; calcul local de diagnostic, `scratchpad`, à refaire sur
  Kaggle s'il entre au papier) : **extrapolation en intensité de champ, pas en étendue de A**. Sauter τ fixe, E₀
  croissant : graine 1 −0,010 (0,6) → +0,024 (0,75) → −0,069 (0,9) → +0,105 (E₀ = 1,2, τ = 3) ; même étendue
  2E₀τ = 1,03 × 2π/a à champ faible ((0,45 ; 12), (0,3 ; 18)) : ≤ 0,005. Erreur **oscillante en signe** et croissante
  avec E₀ (entraînement : E₀ ≤ 0,7) ⇒ interférence avec un second canal. Hypothèse (theorie/T8) : zéros complexes
  parasites de ω²(q) = P(q)² + M(q)² hors de l'axe imaginaire (graines 1, 2 : q ≈ ±2,0 + 0,66 i), d'action
  Γ₂ ≈ 8 contre Γ₁ = 3,138 pour le zéro physique, invisibles tant que e^{−(Γ₂−Γ₁)/2E} est petit.

## E1g, partie A — la marge des zéros complexes prédit le seuil de champ (PLAN_STATUS § E1g) — close 2026-12-01 04:16
Source `runs/e1g/scan_a0.6.json`, `runs/e1g/scan_a0.3.json` (kernel a10-e1g-scan). Sauter τ = 3 ; E_onset = premier
E₀ où |ln(n/n_c)| > 0,02 ; prédiction E* = ΔΓ / ln 100 écrite avant le run.

| modèle | a | ΔΓ | E* prédit | E_onset observé | max \|ln\| | cohérent |
| --- | --- | --- | --- | --- | --- | --- |
| E1c s0 | 0,6 | 21,48 | 4,66 | aucun (≤ 1,5) | 0,012 | oui |
| E1c s1 | 0,6 | 6,36 | 1,38 | 1,20 | 0,148 | oui |
| E1c s2 | 0,6 | 15,50 | 3,37 | aucun | 0,008 | oui |
| E1d s0 | 0,6 | 2,79 | 0,60 | aucun | 0,015 | **non** |
| E1d s1 | 0,6 | 6,10 | 1,32 | 1,25 | 0,177 | oui |
| E1d s2 | 0,6 | 4,62 | 1,00 | 1,10 | 0,268 | oui |
| E1f s0 | 0,3 | 48,47 | 10,5 | aucun (≤ 2,0) | 0,0005 | oui |
| E1f s1 | 0,3 | 7,25 | 1,57 | 1,90 | 0,102 | oui |
| E1f s2 | 0,3 | 29,71 | 6,45 | aucun | 0,0002 | oui |

- **E1g-1 tenu** : Spearman (E*, E_onset) = 0,74 ≥ 0,7 (p = 0,022, n = 9).
- **E1g-2 tenu** : 8/9 cohérents ≥ 7/9. Seul écart : E1d s0, dont le zéro retenu (q = 0,486 + 1,73 i) ne contribue
  pas — il est à 0,49 en Re q du zéro physique, juste au-delà de la règle d'ombre (0,3) : la règle de feuillet est
  imparfaite (T8 § 3 le déclarait non démontrée).
- **Lecture fixée : tenue** — la marge ΔΓ des zéros complexes parasites, calculée en millisecondes à partir des seuls
  coefficients du stencil, prédit **avant toute simulation** le champ au-delà duquel un opérateur de Dirac appris cesse
  d'être fiable (à ±25 %) ; les modèles à grande marge restent exacts jusqu'au bout du balayage (E1f a = 0,3 s0 :
  |ln| ≤ 5e−4 jusqu'à E₀ = 2).
- Observations (après coup) : les 4 modèles qui décrochent montrent tous une oscillation de signe avant la montée
  (creux −0,011 à −0,030 puis montée), signature de l'interférence entre les canaux physique et parasite ; à a = 0,3,
  la graine 1 d'E1f (ΔΓ = 7,25) décroche à E₀ ≈ 1,9 : même le « bon » modèle d'E1f a un domaine de validité, que ΔΓ
  donne.

## E1h — règle de Stokes sur 13 opérateurs non vus (PLAN_STATUS § E1h) — clos 2026-12-01 04:32
Source `runs/e1h/h_a{0.1,0.3,0.6}.json` (kernel a10-e1h-scan). E_onset = premier E₀ ≥ 0,5 où le résidu à
l'ajustement α + β/E₀ (sur [0,30 ; 0,45]) dépasse 0,02.

| modèle | a | E* prédit | E_onset | max \|résidu\| | cohérent |
| --- | --- | --- | --- | --- | --- |
| E1 s0 / s1 / s2 | 0,1 | > 3 (10,9) ×3 | aucun ×3 | ≤ 0,006 | oui ×3 |
| E1 s0 | 0,3 | > 3 (10,9) | aucun | 0,001 | oui |
| E1 s1 / s2 | 0,3 | 1,62 / 1,62 | 1,85 / 1,55 | 0,172 / 0,285 | oui / oui |
| E1 s0 | 0,6 | > 1,5 (4,74) | 1,45 | 0,023 | **non** |
| E1 s1 | 0,6 | 0,81 | 0,90 | 0,314 | oui |
| E1 s2 | 0,6 | > 1,5 (1,82) | 1,15 | 0,021 | **non** |
| E1b λ 0,1 s0 / s2 | 0,6 | 0,73 / 1,29 | 0,60 / 0,55 | 0,249 / 0,378 | oui / **non** |
| E1b λ 0,01 s0 / s2 | 0,6 | 0,64 / 0,77 | 0,80 / 1,35 | 0,082 / 0,055 | **non** (0,80 = 1,25 E*, limite) / **non** |

- **E1h-1 tenu** : Spearman (E*, E_onset) = 0,905 ≥ 0,7 (p = 2e−5, n = 13).
- **E1h-2 non tenu** : 8/13 < 11/13.
- **Lecture fixée** : E1h-2 non tenu ⇒ T8 § 3 **ne passe pas** à « vérifié sur trois familles ». Ce qui est établi : le
  classement des opérateurs par ΔΓ prédit leur ordre de décrochage en champ (ρ = 0,91 sur 13 modèles non vus, trois
  pas de réseau, deux familles d'entraînement de plus) ; le seuil quantitatif à ±25 % n'est pas établi hors de la
  famille E1c/d/f.
- Cause des 5 écarts (après coup, non pré-enregistré) : **l'observable, pas les zéros**. (i) E1 a = 0,6 s0 et s2 :
  résidu lisse et monotone qui franchit 0,02 de peu (0,023 ; 0,021) — terme d'ordre supérieur en 1/E que
  l'ajustement à deux paramètres ne capte pas, sans la signature d'interférence (oscillation de signe) des vrais
  décrochages ; (ii) les trois E1b ont une erreur de Γ₁ forte (π − Γ₁ = 0,02–0,09 ; leur zéro parasite est en
  q = π + 0,42–0,58 i, le doubleur dont l'écart M(π) a été réduit par la perte par composantes) : la dérive lisse
  domine dès 0,5 et le seuil y est mal défini. Les décrochages réels (E1 a = 0,3 s1, s2 ; a = 0,6 s1 ; E1c/d/f)
  montrent tous l'oscillation de signe prédite, aux E* prédits à 15–25 % près.
- Leçon de mesure pour une reprise : un observable du canal parasite qui ne confond pas la dérive de Γ₁ (amplitude de
  l'oscillation en 1/E, ou séparation par la phase).

## E1g, partie B — corriger l'extrapolation en champ fort (PLAN_STATUS § E1g) — close 2026-12-01 07:27
Source `runs/e1g/{marge,couverture}_a0.6_s{0,1,2}.json` (kernels a10-e1g-marge, a10-e1g-couv). a·m = 0,6.

| bras | graine | test max | test médiane | balayage max \|ln\| (E₀ ≤ 1,5) | ΔΓ (règle E1g) | E* (Stokes) |
| --- | --- | --- | --- | --- | --- | --- |
| marge | 0 / 1 / 2 | 0,0088 / 0,0051 / 0,0158 | 0,0027 / 0,0016 / 0,0028 | 0,0036 / **0,0601** / 0,0161 | 10,28 / 8,14 / 8,00 | 2,29 / 1,77 / 2,11 |
| couverture | 0 / 1 / 2 | 0,0090 / 0,0080 / 0,0055 | 0,0027 / 0,0024 / 0,0019 | 0,0042 / 0,0134 / **0,0317** | 10,62 / 7,13 / 10,03 | 2,36 / 2,70 / 2,18 |

- **E1g-3 tenu pour les deux bras** : test max ≤ 0,016 sur 3/3 graines (E1f : 0,067 pour la graine 1). La reprise
  d'E1f-1 à a·m = 0,6 est tenue : sur les 8 impulsions non vues, l'opérateur appris est à ≤ 1,6 % (médiane
  0,16–0,28 %, ×5 à ×17 sous la baseline forte 0,027).
- **E1g-4 non tenu pour les deux bras** : marge, graine 1 : 0,060 (seuil 0,03) ; couverture, graine 2 : 0,032.
- **E1g-5 tenu** : ΔΓ ≥ 8 atteint sur 3/3 (8,00 – 10,28) : pas d'échec d'optimisation.
- **Lecture fixée** : E1g-4 non tenu ⇒ la garantie « jusqu'à E₀ = 1,5 » n'est pas obtenue ; la phrase « résultat
  principal » s'écrit sur le jeu de test d'E1 (E₀ ≤ 0,9), pas au-delà.
- Cause (après coup) : la cible ΔΓ ≥ 8 était trop basse **selon la théorie elle-même** : E* = 8/ln 100 = 1,74, soit
  un seuil à peine au-dessus de 1,5 alors que les décrochages observés arrivent à 0,8–1,25 E* (E1g A). La graine 1 du
  bras marge (E* Stokes 1,77) décroche à 1,40 = 0,79 E*, dans la marge de ±25 % de la théorie. Pour garantir 3 %
  jusqu'à E_max il faut ΔΓ ≳ 1,25 · E_max · ln 100 ≈ 8,6 (E_max = 1,5), mieux ≈ 10. Le bras couverture atteint
  ΔΓ = 7–10,6 sans contrainte (l'impulsion (1,3 ; 3) éloigne les zéros) ; sa graine 2 décroche à 1,45 (E* 2,18 : 0,67 E*,
  hors de la marge théorique — à noter).

## E1i, bras « marge 10 + couverture » (PLAN_STATUS § E1i) — 2026-12-01 09:32 (bras « marge 10 » en cours)
Source `runs/e1i/marge_couverture_a0.6_s{0,1,2}.json`. Graine 0 : test max 0,0100, balayage 0,0048, ΔΓ = 10,02 (tout
tenu). Graines 1 et 2 : **échec d'optimisation** (erreur d'entraînement max 0,058 et 0,326 > 0,02) ⇒ **non concluant**
pour ces graines (règle fixée). La contrainte ΔΓ ≥ 10 plus l'impulsion forte rend l'optimisation difficile (Nelder–Mead
+ Powell, 2250 évaluations).

## E1i, bras « marge 10 » (PLAN_STATUS § E1i) — 2026-12-01 12:45 — **E1i-1 TENU 3/3 ; E1i-2 TENU 3/3 ; E1i-3 2/3 au sens strict ⇒ bras formellement NON CONCLUANT (graine 2)**
Source `runs/e1i/marge_a0.6_s{0,1,2}.json` (kernel a10-e1i-marge10 ; pytest 12 passés ; 5970 / 6930 / 8190 s).
| graine | test max (≤ 0,03) | balayage Sauter max \|ln\| (≤ 0,03) | ΔΓ (≥ 10) | E* | violation C |
| --- | --- | --- | --- | --- | --- |
| 0 | 0,0108 | 0,0054 | 10,818 | 2,349 | 0 |
| 1 | 0,0099 | 0,0266 (début de dérive à E₀ = 1,35) | 10,00004 | 2,171 | 0 |
| 2 | 0,0167 | 0,0107 | **9,99982** | 2,171 | 0 |
- Au sens strict, la graine 2 manque la cible de 1,8e−4 (2e−5 en relatif) : E1i-3 non atteint ⇒ graine 2 « échec
  d'optimisation, non concluant » (règle fixée, non révisée). La lecture fixée (« opérateur certifié exact à 3 % jusqu'à
  1,5 E_c ») exige 3/3 : **elle n'est pas prononcée**. Ce qui est établi : 2 graines valides (0 et 1) satisfont E1i-1 et
  E1i-2 ; la graine 2 les satisfait aussi, à une marge de 9,99982.
- Remarque (après coup, non pré-enregistrée) : l'optimiseur s'arrête sur le bord de la contrainte (graines 1 et 2 à
  |ΔΓ − 10| < 4e−5) ; la graine 1, sur le bord, a la dérive la plus forte en champ fort (0,027, onset 1,35), cohérent
  avec T8 (E* = ΔΓ/ln 100 ≈ 2,17 ; marge ±25 % ⇒ seuil réel possible dès ≈ 1,6). Une cible future doit viser l'intérieur
  (ΔΓ ≥ 10 avec tolérance d'arrêt sur la marge fixée **avant** le run).
- Bilan E1i (deux bras) : marge 10 seule 2/3 valides tout tenu ; marge 10 + couverture 1/3 valide tout tenu. Le
  mécanisme (marge de zéros ⇒ exactitude en champ fort) est soutenu sur toutes les graines valides, mais aucun bras
  n'atteint le 3/3 exigé.

