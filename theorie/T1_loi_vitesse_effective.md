# T1 — Loi de la vitesse effective pour la création de paires sur réseau (papier 14)

*Rédigé le 2026-11-30 (Claude, avec l'auteur). Statuts : [PROUVÉ] démonstration complète ; [PROUVÉ, ordre dominant]
démonstration de l'exposant WKB, préfacteur non démontré ; [VÉRIFIÉ APRÈS COUP] comparaison à des mesures déjà vues ;
[PRÉDICTION] à tester (PLAN_STATUS).*

Notations : ħ = c = e = 1 ; champ homogène, mode p, P(t) = p − A(t), E = −Ȧ. Le nombre de paires dans le mode p est
f(p) = |⟨u₊(+∞)|ψ(+∞)⟩|², ψ(−∞) = u₋(−∞) (états propres d'énergie positive / négative).

## Théorème A — changement d'échelle exact [PROUVÉ]
Soit H_c(t) = c σx P(t) + σz m, c > 0. Alors, pour tout potentiel A,
    f_c(p ; A, m) = f₁(p ; A(·/c), m/c).
Pour une impulsion de Sauter A(t) = −E₀τ tanh(t/τ) : **f_c(p ; E₀, τ, m) = f₁(p ; E₀/c, cτ, m/c).**

*Démonstration.* i ∂_t ψ = c (σx P(t) + σz m/c) ψ. Avec s = c t et φ(s) = ψ(s/c) : i ∂_s φ = (σx P(s/c) + σz m/c) φ,
problème continu de masse m/c dans le potentiel A'(s) = A(s/c). Les états propres asymptotiques de cσxP + σz m et de
σxP + σz m/c sont les mêmes (matrices proportionnelles), donc états initial et final, et f, coïncident. Pour Sauter,
A(s/c) = −E₀τ tanh(s/(cτ)) = −(E₀/c)(cτ) tanh(s/(cτ)). ∎

## Proposition B — Wilson est une vitesse de la lumière déformée [PROUVÉ, ordre dominant]
Dispersion de Wilson (pas a, paramètre r) : ω_W(P)² = sin²(aP)/a² + (m + r(1 − cos aP)/a)². Développement :
    sin²(aP)/a² = P² − a²P⁴/3 + O(a⁴P⁶),
    r(1 − cos aP)/a = r a P²/2 + O(a³P⁴) ⇒ (m + r(1 − cos aP)/a)² = m² + r a m P² + r² a² P⁴/4 + O(a³) ⇒
    **ω_W(P)² = m² + (1 + r a m) P² + (r²/4 − 1/3) a² P⁴ + O(a³).**
Donc, à l'ordre a, ω_W coïncide avec la dispersion de H_c, **c² = 1 + r a m**. L'exposant WKB (Dykhne–Davis–Pechukas)
de la transition, 2 Im ∫^{t*} ω(P(t)) dt jusqu'au point de retournement complexe ω(P(t*)) = 0, ne dépend que de ω le
long d'un chemin où |P| ≤ m/c ⇒ il coïncide avec celui de H_c à O(a²) près. Avec le théorème A :
    **f_W(p ; E₀, τ, m) ≈ f₁(p ; E₀/c, cτ, m/c),  c = √(1 + r a m).**
Le préfacteur (structure spinorielle : l'angle de mélange de Wilson diffère de celui de H_c à O(a)) n'est pas démontré ici.
Champ constant (limite τ → ∞) : f ∝ exp(−π m²/(cE)) ⇒ excès de paires ≈ exp(π r a m³/(2E)) à l'ordre a.

## Vérification après coup [VÉRIFIÉ APRÈS COUP — mesures J0 déjà vues]
E₀ = 0,5, τ = 5, r = 1 (`runs/j0/wilson_convergence.json`) : densité Wilson / exacte mesurée contre loi (formule exacte
de Narozhny–Nikishov avec (E₀/c, cτ, m/c)) : a = 0,1 : 1,3068 / 1,3132 ; 0,05 : 1,1478 / 1,1510 ; 0,025 : 1,0725 /
1,0741 ; 0,0125 : 1,0359 / 1,0367. Écart en log : −0,0049, −0,0028, −0,0015, −0,0008 (≈ proportionnel à a : le
préfacteur). L'excès de Wilson (+31 % à a = 0,1) est expliqué à 0,5 % près, sans paramètre ajusté.

## Corollaire C — Wilson à vitesse corrigée [PRÉDICTION]
P_lat = κ sin(aP)/a avec κ² = 1 − r a m ⇒ ω² = m² + (κ² + r a m)P² + O(a²P⁴) = m² + P² + O(a²) ⇒ c = 1 + O(a²) :
**l'erreur d'ordre a sur le nombre de paires disparaît** (reste O(a²) et le préfacteur). Une ligne de code ; à tester.

## Corollaire D — loi du point de retournement [PRÉDICTION, cadre WKB]
Pour un opérateur de réseau C-symétrique de dispersion ω_lat, en champ constant : ln f ≈ −(4/E) ∫₀^{y*} ω_lat(iy) dy,
y* premier zéro de ω_lat sur l'axe imaginaire (continu : y* = m, intégrale π m²/4). Conséquence : **c'est la
dispersion continuée aux impulsions imaginaires |P| ≤ m, pas la dispersion réelle, qui fixe l'erreur sur les paires.**
Un ajustement sur l'axe réel la corrige à pas fin (développement de Taylor commun) mais pas nécessairement à pas
grossier (a m ≳ 0,3) : c'est l'hypothèse P5 d'E1.

## Résultat du test pré-enregistré (2026-11-30 15:48) et domaine [VÉRIFIÉ APRÈS COUP → en test T1b]
T1-test (36 cas) : L1–L3 **non tenus** sur l'ensemble. Lu après coup : la loi tient en **régime tunnel**
(paramètre de Keldysh γ = m/(E₀τ) ≤ 0,42 : 95–101 % de l'erreur de Wilson expliquée, Wilson corrigé à 6–14 % de
l'erreur) et échoue en régime multiphotonique (γ = 1,67 : 66 %). Cohérent avec la démonstration (exposant WKB du
tunnel). En régime multiphotonique, l'amplitude au premier ordre dépend aussi de l'angle de mélange spinoriel θ(P),
que Wilson modifie à O(a) (tan θ_W ≈ (P/m)(1 − r a P²/(2m)) contre (P/m)(1 + r a m/2) pour H_c) : piste d'une loi
complémentaire (perturbative) pour γ > 1. Test du domaine : T1b (PLAN_STATUS).
