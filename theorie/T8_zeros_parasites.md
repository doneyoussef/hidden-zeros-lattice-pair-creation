# T8 — Zéros complexes parasites : le domaine de validité en champ d'un opérateur de Dirac sur réseau (papier 14)

*Rédigé le 2026-12-01 (Claude, avec l'auteur), après E1f (E1f-1 non tenu). Statuts : [STANDARD], [PROUVÉ],
[VÉRIFIÉ NUMÉRIQUEMENT], [CONJECTURE]. Test pré-enregistré : PLAN_STATUS § E1g.*

## 1. Cadre [STANDARD]
Champ homogène, mode de réseau k, q(t) = a(k − A(t)) : H = σx P(q)/a + σz M(q), ω²(q) = P(q)²/a² + M(q)².
Pour un champ lentement variable, la probabilité de transition est donnée par Dykhne–Davis–Pechukas (theorie/T4) :
une somme sur les zéros q_j de ω² dans le demi-plan supérieur,
    p ≈ | Σ_j e^{−Γ_j/(2E) + iφ_j} |²,   Γ_j = 4 |Im ∫_{Re q_j}^{q_j} ω(q) dq| / a   (champ constant E, m = 1).
Continu : ω² = P² + 1, un seul zéro P = i, Γ = π : Schwinger e^{−π/E}.

## 2. Un opérateur de réseau a d'autres zéros [PROUVÉ]
P et M sont des polynômes trigonométriques de degré R ; P ± iM = 0 s'écrit comme un polynôme de degré 2R en
z = e^{iq} : 4R zéros au total, dont un seul correspond au zéro physique (q ≈ i a m). Les autres sont des **points
tournants parasites**. Wilson (R = 1) : aucun à distance finie. Ordre 4 + Wilson : q = π + 1,36 i, Γ = 34,9 (inoffensif).
Un stencil appris de portée 3 a des coefficients libres sur les harmoniques 2 et 3, que l'entraînement contraint
**seulement sur l'axe réel** (dispersion, angle de mélange) et pour des champs E ≤ 0,7 : rien n'empêche un zéro
parasite de s'approcher de l'axe réel.

## 3. Conséquence : un seuil de champ [VÉRIFIÉ NUMÉRIQUEMENT — E1g partie A, pré-enregistrée : Spearman 0,74, 8/9 seuils à ±25 % sur 9 modèles non vus]
Le canal parasite pèse e^{−(Γ₂ − Γ₁)/E} relativement au canal physique : invisible à champ faible, il domine au-delà de
    E* ≈ ΔΓ / ln(1/ε),   ΔΓ = Γ₂ − Γ₁,
pour une tolérance ε. Il interfère avec le canal physique (phase ∝ 1/E) : l'erreur **oscille en signe** en fonction
de E₀. Les choix de feuillet (zéros ombragés, zéros d'action < Γ₁ écartés) sont fixés dans
`experiments/marge_zeros.py` ; ils ne sont pas démontrés (une analyse complète de la géométrie de Stokes serait
nécessaire).

Constats (diagnostic local, après coup ; RESULTS § E1f) :
- E1f, a = 0,6 : graines 1 et 2, zéros parasites à q ≈ ±2,04 + 0,66 i et ±2,13 + 0,68 i, ΔΓ = 4,94 et 4,80, E* = 1,07 et
  1,04 ; seuil observé (|ln| > 0,02, Sauter τ = 3) : 1,10 et 1,15. Graine 0 : ΔΓ = 10,15, E* = 2,2 ; aucun seuil
  jusqu'à 1,5 (|ln| ≤ 0,004).
- Graine 1, mode k = −2,4, E₀ = 1,3 : la population transitoire monte à 1 % au passage de q ≈ −0,58π … −0,64π (zéro à
  Re q = −0,648π), **avant** le passage physique en q = 0. Le canal parasite est bien localisé où la théorie le place.
- À étendue de A égale (2E₀τ = 1,03 × 2π/a) mais champ faible, l'erreur reste ≤ 0,005 : c'est l'intensité qui compte,
  pas l'excursion dans la zone de Brillouin.

## 4. Conséquences pour le papier 14
(i) La qualité d'un opérateur appris sur l'axe réel ne garantit rien en champ fort : il faut contrôler le **plan
complexe**. (ii) La marge ΔΓ se calcule en millisecondes à partir des coefficients du stencil : elle peut servir de
contrainte d'entraînement (E1g, bras « marge ») ou de certificat de domaine de validité (E ≤ E*). (iii) Lien avec T4 :
l'erreur à champ modéré vient du déplacement de Γ₁ (Wilson : Γ₁ = 2,467 contre π) ; l'erreur en champ fort vient
des zéros Γ_{j≥2}. Les deux régimes relèvent du même objet : les zéros de ω² dans le plan complexe.
Littérature à vérifier : zéros complexes des dispersions de réseau dans les transitions de Landau–Zener / Bloch
(oscillations de Bloch–Zener) ; actions améliorées en temps réel (Hebenstreit et al. 1302.5537).

## 5. Opérateurs de manuel (calcul de la règle seulement, non testé dynamiquement ; 2026-12-01)
E* = ΔΓ / ln 100 (10,9 = aucun zéro parasite sous Im q = 3) ; NLO = dérivée (4/3, −1/6), NNLO = (3/2, −3/10, 1/30)
(coefficients de Spitz & Berges 1812.05835), Wilson r = 1 sur la première harmonique :

| opérateur | a·m = 0,05 | 0,1 | 0,3 | 0,6 | 1,0 |
| --- | --- | --- | --- | --- | --- |
| Wilson | 10,9 | 10,9 | 10,9 | 10,9 | 10,9 |
| NLO + Wilson | 10,9 | 10,9 | 10,9 | 7,0 | 3,0 |
| NNLO + Wilson | 10,9 | 10,9 | 5,4 | **1,8** | **0,9** |
| sin + Wilson² (Hamber–Wu) | 10,9 | 10,9 | 10,9 | 3,2 | 1,2 |

Lecture : plus l'amélioration est d'ordre élevé, plus les zéros parasites s'approchent de l'axe réel sur réseau
grossier. Aux pas utilisés par Spitz & Berges (a·m ≈ 0,05) la marge est sans objet ; elle compte dès a·m ≳ 0,3, le
régime visé par les simulateurs quantiques (« petits réseaux »). Pour ces opérateurs, l'erreur de Γ₁ (π − Γ₁ ≈ 0,4–0,9)
domine déjà ; un test du canal parasite demanderait de le séparer de cette erreur (oscillation en 1/E).

## 6. Quels zéros comptent : la géométrie de Stokes (après E1g partie A ; test : PLAN_STATUS § E1h)
Sur le feuillet principal (coupures verticales vers le haut), tous les zéros de ω² sont des points de branchement,
mais tous ne contribuent pas. Critère (dans l'esprit des « chemins dissipatifs » de Joye–Kunz–Pfister, 1991) : q_j
contribue s'il existe une ligne de plus grande descente de S = Im F, F' = ω, partant de q_j et atteignant l'axe réel
sur le feuillet physique (Re ω > 0). Ces lignes sont les courbes Re F = Re F(q_j) ; près de q_j,
F − F(q_j) ≈ (2/3) ω (q − q_j) ∝ (q − q_j)^{3/2} : trois directions de descente sur le double revêtement.
Constats (après coup) : les zéros que la règle d'ombre retenait à tort (E1d s0 : 0,486 + 1,73 i ; E1c s0 : 0,351 + 1,85 i,
d'action < Γ₁) ne sont reliés à l'axe par aucune ligne de descente ; tous les zéros parasites dont l'effet est observé
le sont, avec une action le long de la descente égale à l'action verticale (à 1e−3 près). Avec cette règle, les 12
modèles déjà vus sont cohérents (E1d s0 : E* = 2,43, aucun seuil jusqu'à 1,5 ✓).

## 7. Le zéro de bord de zone est un claquage Zener du doubleur (après coup, 2026-12-01, calcul de la règle seulement)
Près de q = π : P(q)/a ≈ v_π (q − π)/a avec v_π = P'(π) = Σ j c_j (−1)^j, M ≈ M(π). Le zéro P = ± i a M donne
q − π ≈ i a M(π)/|v_π| et, en linéarisant, l'action de Landau–Zener
    Γ_bord ≈ π M(π)² / |v_π|.
Vérifié contre l'action exacte (zéros proches de l'axe, Im q < 0,8) : E1b 6,08 / 6,43 ; 5,95 / 6,05 ; 6,52 / 6,65 ;
E1d s0 12,3 / 14,3 ; E1f s0 12,25 / 13,7 (écart 2–15 %, croissant avec Im q, comme attendu de la linéarisation).
Lecture : à champ fort, l'électron fait des oscillations de Bloch dans la zone et franchit le bord, où la branche du
doubleur est séparée par 2M(π) : c'est le **claquage Zener** de la physique du solide, ici entre le vide de Dirac
et le doubleur. Wilson (M(π) = m + 2/a, v_π = −1) le rend inoffensif ; l'apprentissage avec perte par composantes
(E1b : forcer P ≈ q/a jusqu'à |P| = 4, soit q = 2,4 à a = 0,6) oblige P à revenir à 0 très vite avant π : |v_π| ≈ 3,4–3,8
et Γ_bord ≈ 6, d'où E* ≈ 0,64–0,77 (E1h). Contrainte de conception en forme close : π M(π)²/|v_π| ≥ Γ₁ + ΔΓ_cible.
Les zéros parasites hors bord (q ≈ ±2,0 + 0,66 i, E1c/d/f) sont la généralisation : des quasi-croisements complexes
créés par les harmoniques 2 et 3, sans analogue linéaire simple.
Littérature à vérifier : claquage Zener / oscillations de Bloch–Zener pour les fermions de Wilson en champ fort
(production de doubleurs) — probablement connu sous une autre forme ; ce qui serait propre ici est le critère ΔΓ
unifié (bord et hors bord) et son usage comme certificat d'un opérateur appris.
