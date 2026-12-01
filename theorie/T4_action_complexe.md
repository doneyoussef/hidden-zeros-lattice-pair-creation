# T4 — Loi de l'action complexe : l'erreur d'un réseau pour n'importe quelle impulsion (papier 14)

*Rédigé le 2026-11-30 (Claude, avec l'auteur) pour creuser les négatifs E1-P3 (graine 1) et E1-P5. Statuts :
[STANDARD], [PROUVÉ], [PRÉDICTION].*

## 1. Énoncé (Dykhne–Davis–Pechukas, cadre standard) [STANDARD]
Pour un mode p d'un système à deux niveaux H(t) = h_x σx + h_z σz analytique, en régime adiabatique dominé par un
point de croisement complexe t* (ω(P(t*)) = 0, Im t* > 0, le plus proche de l'axe réel) :
    f(p) ≈ exp(−Γ(p)),   Γ(p) = 2 Im ∫_{t_r}^{t*} 2ω(P(t)) dt = 4 Re ∫_0^{Im t*} ω(P(t_r + i s)) ds,   t_r = Re t*
(écart d'énergie entre les deux niveaux : 2ω ; facteur corrigé à la plomberie, voir PLAN_STATUS § T5).

## 2. Ce que le réseau change [PROUVÉ]
P(t) = p − A(t) ne dépend pas du schéma : seul ω (via h_x(q), h_z(q), q = aP) change. Le point de croisement est
t* tel que P(t*) = P*_lat, où P*_lat est le zéro complexe de ω_lat le plus proche de l'axe réel (pour un opérateur
C-symétrique : P* = i y*, y* le point de retournement d'E1). Donc
    ln(f_lat / f_c)(p) ≈ −(Γ_lat(p) − Γ_c(p)),
qui ne dépend que de **ω_lat le long du segment complexe propre à l'impulsion** (de P(t_r) à i y*). La loi T1 en est
le cas ω_lat = ω_c(cP) (changement d'échelle exact) ; le point y* seul (P5 d'E1) n'en est qu'une borne.
Pour Sauter, t* est explicite : tanh(t*/τ) = (i y* − p)/(E₀τ) ; pour une gaussienne, erf(t*/τ) = 2(i y* − p)/(E₀τ√π)
(résolu par Newton complexe).

## 3. Explication proposée des négatifs [PRÉDICTION]
- **E1-P5** : |y* − 1| ne résume pas Γ_lat − Γ_c ; à a m = 0,6, la forme de ω_lat sur le segment compte.
- **E1-P3, graine 1** : les impulsions de Sauter d'entraînement ne contraignent ω_lat que sur leurs segments ; la
  gaussienne (E₀ = 0,8, τ = 5) emprunte un segment différent, où la graine 1 s'écarte du continu : ΔΓ prédit doit donner
  son erreur de −10,7 % (signe et ordre de grandeur), et l'absence d'erreur des graines 0 et 2 sur la même impulsion.

## 4. Densité prédite
R_Γ = Σ_p f_c(p) e^{−ΔΓ(p)} / Σ_p f_c(p) (poids exacts f_c ; préfacteur de DDP supposé commun aux deux schémas).
Valable en régime tunnel (impulsions lisses) ; pas pour les impulsions assistées (multiphotoniques, T3).
