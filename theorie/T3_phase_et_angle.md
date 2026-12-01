# T3 — Pourquoi la loi de vitesse effective échoue en régime multiphotonique : phase et angle de mélange

*Rédigé le 2026-11-30 (Claude, avec l'auteur), après le négatif de T1-test (RESULTS § T1-test). Statuts :
[PROUVÉ], [PROUVÉ, premier ordre], [PRÉDICTION].*

## 1. Décomposition exacte d'un mode [PROUVÉ]
Pour un mode, H(t) = h_x(t) σx + h_z(t) σz = ω(t) [sin θ(t) σx + cos θ(t) σz], avec ω = √(h_x² + h_z²),
θ = atan2(h_x, h_z). Les états propres instantanés sont réels : |+⟩ = (cos θ/2, sin θ/2), |−⟩ = (−sin θ/2, cos θ/2),
d'où ⟨+|∂_t|−⟩ = −θ̇/2. En écrivant ψ = c₊|+⟩e^{−iΦ} + c₋|−⟩e^{+iΦ}, Φ(t) = ∫^t ω, l'équation de Schrödinger équivaut
**exactement** à
    ċ₊ = (θ̇/2) e^{+2iΦ} c₋,   ċ₋ = −(θ̇/2) e^{−2iΦ} c₊.
Toute l'information d'un schéma (continu ou réseau) sur la création de paires est donc dans **deux fonctions du temps :
la phase dynamique Φ (dispersion) et l'angle de mélange θ (structure spinorielle).**

## 2. Premier ordre [PROUVÉ, premier ordre]
Avec c₋(−∞) = 1, c₊(−∞) = 0 et f ≪ 1 :  **f ≈ |∫ (θ̇/2) e^{2iΦ(t)} dt|²**  (premier terme de la série de Dyson dans
le référentiel adiabatique ; c₋ = 1 + O(f) sous l'intégrale). En régime tunnel (γ ≪ 1), cette intégrale est dominée par un point
col complexe (où ω = 0) : seul l'exposant de Φ compte à l'ordre dominant — c'est le domaine de la loi T1. En régime
multiphotonique (γ ≳ 1), l'intégrale est dominée par les fréquences réelles du champ : **θ̇, donc la forme de θ(P) aux
impulsions réelles, entre au même ordre que Φ.**

## 3. Ce que Wilson change à l'ordre a [PROUVÉ]
Wilson (pas a, paramètre r), P = k − A(t), q = aP :
    ω_W² = m² + (1 + r a m) P² + O(a²)            (phase : la loi T1, c² = 1 + r a m)
    tan θ_W = (sin q / a) / (m + r(1 − cos q)/a) = (P/m) (1 − r a P²/(2m)) + O(a²)
alors que H_c (vitesse c, masse m) a tan θ_c = cP/m = (P/m)(1 + r a m/2) + O(a²).
Donc **Wilson ≠ H_c dès l'ordre a dans l'angle de mélange**, d'un terme qui croît comme P² : la loi T1 (qui remplace
Wilson par H_c) est exacte pour la phase mais pas pour l'angle. Le « Wilson corrigé » κ = √(1 − r a m) répare la phase,
pas l'angle (tan θ = κ(P/m)(1 − r a P²/(2m))) : d'où son échec en régime multiphotonique (T1-test, γ = 1,67 : 72 %).

## 4. Prédiction [PRÉDICTION]
Le rapport réseau/continu de la densité de paires est prédit, **sans paramètre**, par le rapport des intégrales du
premier ordre :
    R_APT = Σ_k |∫ θ̇_lat e^{2iΦ_lat}|² / Σ_k |∫ θ̇_c e^{2iΦ_c}|²,
calculé avec les θ, Φ exacts de chaque schéma (Wilson, ordre 4 + Wilson, Wilson corrigé). Attendu : R_APT suit les
mesures **dans les deux régimes** (la constante de premier ordre se simplifie dans le rapport), mieux que la loi T1 en
régime multiphotonique.

## 5. Conséquence pour E1 (prédiction écrite avant ses résultats)
Un opérateur ajusté sur la seule dispersion (baseline D) répare Φ, pas θ ; un opérateur ajusté sur la dynamique (S) voit
les deux. L'avantage de S sur D, s'il existe, doit se concentrer sur les impulsions à composante rapide (impulsions
« assistées » du test, γ local > 1).
