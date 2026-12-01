# Pre-registrations (extract of PLAN_STATUS.md, in French) — written before each run

## J0. Contrôles avant tout modèle — pré-enregistré le 2026-11-30 14:37, avant tout run
Unités naturelles ħ = c = 1, m = 1, e = 1 (champ critique E_c = m²/e = 1). Dirac 1+1D : H = σx (p − eA) + σz m.
Impulsion de Sauter : E(t) = E₀ sech²(t/τ), A(t) = −E₀ τ tanh(t/τ). Local (petits calculs), `sims/sauter.py`,
`experiments/j0.py`, sorties `runs/j0/`.

**J0-a (dispersion, contrôle d'outillage).** Valeurs propres du hamiltonien discret périodique (N = 256, a = 0,1)
contre les formules : différences centrées E = ±√(m² + sin²(ka)/a²) ; Wilson r = 1 :
E = ±√((m + r(1 − cos ka)/a)² + sin²(ka)/a²). Prédiction : écart ≤ 1e−10 ; différences centrées : un doubleur en
k = π/a d'énergie m ; Wilson : doubleur relevé à m + 2r/a.

**J0-b (vérité exacte de l'impulsion de Sauter).** Nombre de paires par mode f(p) : formule de Narozhny–Nikishov
(fermions) f = sinh[πτ(2E₀τ + ω₊ − ω₋)/2] · sinh[πτ(2E₀τ − ω₊ + ω₋)/2] / (sinh(πτω₊) sinh(πτω₋)),
ω± = √(m² + (p ± E₀τ)²), contre intégration haute précision (DOP853, rtol 1e−12, t ∈ [−25τ, 25τ]) de l'équation par
mode depuis l'état d'énergie négative, projection finale sur l'état d'énergie positive. Grille : E₀ ∈ {0,25 ; 0,5 ; 1},
τ ∈ {1 ; 5}, 61 valeurs de p dans [−3 ; 3] (décalées de E₀τ). Prédiction : écart relatif ≤ 1e−6 partout où f ≥ 1e−10.
Si la formule et l'intégration divergent, la cause est cherchée (formule mal transcrite ou intégration) avant toute
suite ; la vérité retenue est celle qui passe un contrôle indépendant (intégration à rtol 1e−13 et pas fixe RK4 fin).

**J0-c (doubleurs et création de paires sur réseau).** Champ homogène sur réseau périodique (a = 0,1) : chaque moment
de réseau k donne un problème 2 × 2 avec H(k, t) = σx sin(a(k − eA))/a + σz [m + r(1 − cos(a(k − eA)))/a]. Densité
totale de paires Σ_k f(k) Δk/2π contre la densité exacte ∫ f(p) dp/2π. Prédictions (E₀ = 0,5 ; τ = 5) :
différences centrées (r = 0) : rapport ∈ [1,8 ; 2,2] (le doubleur crée autant de paires que le mode physique) ;
Wilson r = 1 : rapport ∈ [0,9 ; 1,1].

Lecture fixée : J0 ne teste aucun modèle appris ; il établit la vérité (J0-b) et le défaut que la structure devra
corriger (J0-c). Négatif rapporté tel quel.

### Note J0-c (2026-11-30 14:54) — méthode d'intégration, avant toute lecture de J0-c
Le premier essai (`solve_ivp` mode par mode, 2 × 2048 modes) a dépassé la limite de temps sans produire de résultat
J0-c (J0-a et J0-b terminés). Changement : propagateur vectorisé sur tous les modes, pas exponentiel au point milieu
(rotation SU(2) exacte par pas, unitaire), pas dt choisi par convergence. **Validé d'abord** sur le continu contre la
vérité J0-b : écart relatif ≤ 1e−4 sur les modes f ≥ 1e−6 de (E₀ = 0,5 ; τ = 5), sinon dt est divisé par 2. Critères
J0-c inchangés.

## E1. Opérateur de Dirac sur réseau appris pour la création de paires — pré-enregistré le 2026-11-30 15:06, avant tout run
Code : `models/lattice.py`, `experiments/e1.py`, porte `tests/test_e1.py` (7 tests, paramètres aléatoires, verts en
local ; relancés sur Kaggle avant tout calcul). Calcul : **Kaggle CPU** (consigne de l'auteur), un kernel par pas a.

**Plomberie déclarée (15:03, `--rapide` : 1 impulsion d'entraînement, 30 évaluations, a = 0,1, graine 0)** : erreur
test sur la densité de paires — Wilson 20–24 %, ordre 4 + Wilson 19–23 %, centré 106 %, structuré (sous-ajusté)
1,7–2,5 %, **baseline « dispersion » 0,05 %** (point de retournement y* = 1,0000). Conséquence, écrite avant le run :
à a = 0,1 la méthode classique suffit ; la question porte sur les **pas grossiers**. Pas retenus : a ∈ {0,1 ; 0,3 ; 0,6}.

Famille (portée R = 3) : P(q) = Σ c_j sin jq, M(q) = m + Σ d_j (1 − cos jq)/a ; Σ j c_j = 1 ; M(π) ≥ m + 1/a ⇒
**symétrie de charge C exacte, unitarité exacte (rotation SU(2) par pas), covariance de jauge (q = a(k − eA)), sans
doubleur** par construction. Modèles : (S) structuré ajusté sur la dynamique (spectres exacts de 4 impulsions de Sauter
d'entraînement, E₀ ∈ {0,3 ; 0,6}, τ ∈ {2 ; 4}) ; (L) libre, même portée, C non imposée, mêmes données ; (D) baseline
forte « dispersion » : même famille ajustée sur E(P) réel, |P| ≤ 4 (actions améliorées classiques), meilleur de 5
départs ; Wilson r = 1 ; centré ; ordre 4 + Wilson. Test : 8 impulsions non vues — Sauter (E₀, τ) ∈ {0,45 ; 0,9} ×
{3 ; 6}, gaussiennes (0,5 ; 3), (0,8 ; 5), assistées (E₁ = 0,25, τ₁ = 6, E₂ = 0,05, τ₂ = 2, ω ∈ {1,2 ; 2,0}) ; vérité =
propagation continue à dt = 0,005 (validée contre la formule exacte : test de porte). Graines 0, 1, 2 (départ de
l'ajustement de S et L ; D indépendant de la graine).

Prédictions :
- **P1 (contrôle positif)** : S ajuste l'entraînement à |err D| ≤ 1 % pour chaque a (3/3 graines) ; sinon E1 « non concluant ».
- **P2** : S, erreur test max |err D| ≤ 5 % à a = 0,1 et ≤ 10 % à a = 0,3 (3/3 graines) ; Wilson au-dessus dans les deux cas.
- **P3 (question principale)** : à a = 0,6, erreur test médiane de S ≤ 0,5 × celle de D (3/3 graines). À a = 0,1 et 0,3 : descriptif.
- **P4** : violation de C ≤ 1e−12 pour S ; dérive de norme ≤ 1e−12 pour tous ; L : violation de C rapportée (attendue ≥ 1e−4).
- **P5 (hypothèse WKB)** : à chaque a, parmi les modèles sans doubleur, le classement par |y* − 1| (point de retournement
  imaginaire, continu y* = 1) est le même que par erreur test médiane (corrélation de rang ≥ 0,8).
Lecture fixée : si P3 n'est pas tenu, la méthode classique suffit même à pas grossier — négatif rapporté, et la
contribution se limite à la structure (P4) ; un échec d'ajustement (P1) est « non concluant », pas un négatif.

## T1-test. Loi de la vitesse effective (theorie/T1) — pré-enregistré le 2026-11-30 15:22, avant tout run
La loi a été trouvée **après** les mesures J0 (comparaison après coup : écart en log ≤ 0,005 sur 4 pas, E₀ = 0,5,
τ = 5, r = 1). Test sur des cas **nouveaux** : impulsions de Sauter (E₀, τ) ∈ {(0,3 ; 2), (0,8 ; 3), (0,5 ; 10),
(0,3 ; 8)}, r ∈ {0,5 ; 1 ; 2}, a ∈ {0,05 ; 0,1 ; 0,2} (36 cas). Mesure : densité de paires sur réseau / exacte ;
loi : D_exact(E₀/c, cτ, m/c) / D_exact(E₀, τ, m), c = √(1 + r a m), sans paramètre ajusté. `experiments/t1_loi.py`,
Kaggle CPU.
- **L1** : pour r a m ≤ 0,2 (24 cas), |ln(mesure Wilson) − ln(loi)| ≤ 0,02 dans **tous** les cas, et ≤ 0,2 × |ln(mesure
  Wilson)| (la loi explique au moins 80 % de l'erreur de Wilson).
- **L2** : même critère pour ordre 4 + Wilson (même c à l'ordre a).
- **L3 (corollaire C, falsifiable)** : Wilson à vitesse corrigée κ = √(1 − r a m) : |ln(rapport)| ≤ 0,2 × |ln(rapport
  Wilson)| pour r a m ≤ 0,2 (l'erreur d'ordre a disparaît).
- Descriptif : r a m = 0,4 (a = 0,2, r = 2) — domaine où l'ordre dominant peut ne plus suffire.
Lecture fixée : L1 non tenu ⇒ la loi n'est qu'une coïncidence sur (E₀ = 0,5, τ = 5) ; rapporté tel quel.

## T1b. Domaine de la loi de vitesse effective — pré-enregistré le 2026-11-30 15:48, avant tout run
Après T1-test (lois L1–L3 non tenues ; domaine lu après coup : γ = m/(E₀τ) < 1). Impulsions **nouvelles**, mêmes r, a,
même code (`experiments/t1_loi.py --jeu tunnel|multiphoton`). Tunnel : (E₀, τ) ∈ {(0,6 ; 6), (1,0 ; 4), (0,45 ; 12),
(0,7 ; 5)} (γ ≤ 0,29). Multiphotonique : {(0,4 ; 2), (0,6 ; 1,2), (0,25 ; 3), (0,5 ; 1,5)} (γ ≥ 1,25).
- **T1b-1 (tunnel, r a m ≤ 0,2, 24 cas)** : ln(Wilson)/ln(loi) ∈ [0,9 ; 1,1] et |ln W − ln loi| ≤ 0,03 dans tous les cas ;
  Wilson corrigé : |ln| ≤ 0,2 × |ln W| dans tous les cas.
- **T1b-2 (multiphotonique, r a m ≤ 0,2)** : ln(Wilson)/ln(loi) < 0,8 dans au moins la moitié des cas (la loi échoue
  hors du régime tunnel).
Lecture fixée : T1b-1 et T1b-2 tenus ⇒ « loi de vitesse effective, valable en régime tunnel (γ ≲ 0,4) » ; T1b-1 non
tenu ⇒ la loi n'est qu'approximative même en régime tunnel, rapporté tel quel.

## T1c. Creuser le négatif T1 : phase **et** angle de mélange (theorie/T3) — pré-enregistré le 2026-11-30 15:55, avant les résultats T1b
Cause proposée du négatif T1-test (démonstration `theorie/T3_phase_et_angle.md`) : la création de paires dépend
exactement de deux fonctions, la phase Φ = ∫ω et l'angle de mélange θ ; Wilson déforme θ dès l'ordre a
(tan θ_W = (P/m)(1 − r a P²/(2m))), ce que la loi T1 (vitesse effective) ignore ; en régime multiphotonique θ̇ compte
au même ordre que Φ. Prédiction sans paramètre : R_APT = rapport réseau/continu des intégrales du premier ordre
Σ|∫(θ̇/2)e^{2iΦ}|² (`experiments/t1c_apt.py`, mêmes cas que T1-test et T1b). Plomberie (local, continu seul, juste avant cet enregistrement) :
APT / exact = 1,13 (γ = 1,25), 1,12 (γ = 1,33), 1,26 (γ = 0,2) — facteur de préfacteur attendu se simplifier dans le rapport.
- **T1c-1 (principal, cas jamais vus : T1b multiphotonique, r a m ≤ 0,2)** : |ln(mesure) − ln(R_APT)| ≤ 0,02 dans ≥ 90 %
  des cas pour Wilson, et médiane de cet écart ≤ 1/3 de celle de la loi T1 sur les mêmes cas.
- **T1c-2 (T1b tunnel, r a m ≤ 0,2)** : ≤ 0,03 dans ≥ 90 % des cas.
- **T1c-3 (Wilson corrigé et ordre 4 + Wilson, tous jeux T1b)** : mêmes seuils (R_APT prédit aussi l'échec du « corrigé »).
- Descriptif : cas de T1-test (déjà vus) rapportés à part.
Lecture fixée : T1c-1 tenu ⇒ le négatif T1 est expliqué (angle de mélange) ; non tenu ⇒ cause non établie, rapporté.

## T5. Creuser les négatifs E1-P3 (graine 1) et E1-P5 : loi de l'action complexe — pré-enregistré le 2026-11-30 20:37, avant tout run
Théorie `theorie/T4_action_complexe.md` : ln(f_lat/f_c)(p) ≈ −(Γ_lat − Γ_c), Γ = 4 Re ∫₀^{Im t*} ω(P(t_r + is)) ds jusqu'au
temps complexe t* où P(t*) = i y* (DDP). Prédiction sans paramètre R_Γ, calculée **sans simulation de réseau**, comparée
aux erreurs mesurées d'E1 (`experiments/t5_action.py`, Kaggle). Plomberie (local, avant cet enregistrement) : facteur 2
corrigé (écart d'énergie 2ω) ; après correction, Γ_c = −ln f_exact (Sauter, p = 0 : 6,050 contre 6,0502) et Wilson
a = 0,1 (J0) R_Γ ≈ 1,316 contre 1,3068 mesuré. Cas : a ∈ {0,3 ; 0,6}, impulsions lisses du test d'E1 (4 Sauter, 2
gaussiennes), modèles structuré (3 graines), dispersion, Wilson, ordre 4 + Wilson.
- **T5-1** : |ln(mesure) − ln R_Γ| ≤ 0,03 pour ≥ 80 % des couples (modèle, impulsion).
- **T5-2 (négatif P3)** : graine 1, a = 0,6, gaussienne (0,8 ; 5) : |ln(mesure) − ln R_Γ| ≤ 0,03 (mesure ln(1 − 0,1068))
  et, sur la même impulsion, |ln R_Γ| ≤ 0,03 pour les graines 0 et 2.
- **T5-3 (négatif P5)** : à a = 0,6, corrélation de rang (|ln R_Γ|, |ln mesure|) ≥ 0,8 entre modèles (contre 0,5 pour y*).
Lecture fixée : T5-1 et T5-2 tenus ⇒ les négatifs P3/P5 sont expliqués par l'action complexe le long du chemin propre à
chaque impulsion ; sinon rapporté tel quel.

## F1. Préchauffage fermionique (couplage de Yukawa) : ordre de l'erreur de Wilson — pré-enregistré le 2026-11-30 20:43, avant tout run
Modèle 1+1D, mode k fixe : H = h_x σx + h_z σz ; continu h_x = k, h_z = m(t) = m₀ + gΦ cos t ; Wilson (r = 1)
h_x = sin(ka)/a, h_z = m(t) + r(1 − cos ka)/a ; 3 périodes, vide de H(0), f(k) sur les états instantanés finaux ;
n = Σ f Δk/2π (`experiments/f1_prechauffage.py`, Kaggle). Cas m₀ ∈ {0 ; 0,5}, gΦ ∈ {1 ; 4 ; 16}, a ∈ {0,0125 ; 0,025 ; 0,05}.
Plomberie (local, continu seul, avant cet enregistrement) : diviser le pas de temps par 2 change n de ≤ 1,3e−6 en relatif ;
f au bord de la grille ≤ 1,2e−8. Même pas de temps pour le continu et tous les a d'un cas.
**Raisonnement écrit d'avance** : dans Schwinger le champ déplace l'impulsion et le terme de Wilson devient une masse
variable (erreur O(a), J0). Ici l'impulsion est fixe : Wilson = décalage de masse constant δm(k) ≈ r a k²/2 (O(a)) plus
h_x modifié en O(a²). Pour m₀ = 0, δm déplace les instants de croisement sans changer la pente |ṁ| au premier ordre
(pente ∝ √(g²Φ² − δm²)) ⇒ probabilité de Landau–Zener changée en O(a²). **Mécanisme concurrent, aussi écrit d'avance** :
les phases de Stückelberg entre croisements successifs (∫ 2ω entre t = π/2 et 3π/2) changent en O(δm) = O(a) ; si elles
ne se moyennent pas sur k, l'erreur reste O(a). Ordre local p = log₂(e(2a)/e(a)), e = |ln(n_W/n_c)|.
- **F1-1 (prédiction principale)** : m₀ = 0, gΦ ∈ {4 ; 16} : les deux ordres locaux p ≥ 1,7.
- **F1-2 (contraste)** : m₀ = 0,5, gΦ ∈ {4 ; 16} : les deux ordres locaux p ∈ [0,7 ; 1,3].
- gΦ = 1 (régime résonant faible) : descriptif seulement.
Lecture fixée : F1-1 et F1-2 tenus ⇒ règle « champ couplé à l'impulsion ⇒ erreur de Wilson O(a) ; champ couplé à la masse
et m₀ = 0 ⇒ O(a²) ; m₀ ≠ 0 ⇒ O(a) ». F1-1 non tenu ⇒ les phases de Stückelberg portent l'erreur O(a) (rapporté tel quel,
puis creusé). Non concluant si p non défini (e ≤ 1e−7, sous la précision temporelle).

### T5 — addendum 2026-11-30 20:45 (après le premier run, critères inchangés)
Premier run (a10-t5-action v1) : **toutes les lignes gaussiennes = NaN** (Newton complexe divergent pour |p| au-delà de
l'amplitude de A ; une seule valeur NaN rend R_Γ NaN) ⇒ T5-2 non évaluable, échec de calcul = non concluant. Correctif :
Newton amorti depuis une grille de 125 départs, racine Im t* > 0 la plus proche de l'axe réel. Contrôle sur la vérité
(continu, sans réseau) : Γ_c contre −ln f exact aux p ∈ {−4, −1, 0, 1, 2, 4} : écarts ≤ 0,7 % ; 0 échec sur 600 p.
Relance (v2) de tout le calcul ; les lignes de Sauter de v1 sont déjà connues (évaluées dans RESULTS avec v2). Les modèles
sans point de retournement sur l'axe imaginaire (y* = NaN : ordre 4 + Wilson à a = 0,6) sont hors du domaine de la loi :
T5-3 sera rapporté sur les modèles où y* existe, et ce choix est déclaré ici.

## T6. Creuser T5-2 : décomposition exacte action (ω) + mélange (θ) — pré-enregistré le 2026-11-30 20:52, avant tout run
Tout opérateur 2×2 s'écrit h = ω (sin θ, cos θ). Hybride A = (ω_réseau, θ_continu), hybride B = (ω_continu, θ_réseau) ;
propagation exacte (rotations SU(2), dt = 0,005) ; ln(n_X/n_c) pour réseau, A, B (`experiments/t6_melange.py`, Kaggle).
Cas : a ∈ {0,3 ; 0,6}, impulsions lisses du test d'E1 (4 Sauter + 2 gaussiennes), structuré (3 graines), dispersion,
Wilson (graine 0). Plomberie (local, avant cet enregistrement) : ω_A = ω_réseau et θ_B = θ_réseau exactement ; Wilson à
a = 0,002 sur 3 modes (Sauter 0,9 ; 3) : écarts relatifs réseau 3,2e−3, A 3,5e−4, B 2,9e−3. **Ce coup d'œil montre déjà que
l'erreur de Wilson à très petit a est surtout dans B ; la part Wilson est donc descriptive seulement, sans critère.**
- **T6-1 (additivité)** : |ln réseau − ln A − ln B| ≤ 0,02 pour ≥ 80 % des couples.
- **T6-2 (négatif P3)** : graine 1, a = 0,6, gaussienne (0,8 ; 5) : |ln B| ≥ 0,08 et |ln A| ≤ 0,03.
- **T6-3 (dispersion, a = 0,3)** : sur les 6 impulsions, |ln B| ≥ 0,5 |ln réseau| et |ln A| ≤ 0,003.
Lecture fixée : T6-2 et T6-3 tenus ⇒ les erreurs invisibles pour la loi de l'action (T5) sont des erreurs d'angle de
mélange ; un réseau appris doit contraindre θ(P) et pas seulement ω(P) — règle de conception pour E1b.

## F2. Creuser F1 : le terme de masse de Wilson porte l'erreur ; Wilson « au carré » — pré-enregistré le 2026-11-30 20:53, avant tout run
Analyse écrite après F1 : dans le préchauffage l'impulsion k est fixe ; le terme de Wilson est un décalage de masse
constant δm(k) = r(1 − cos ka)/a ≈ r a k²/2. Il déplace les phases de Stückelberg entre croisements de ≈ π a k*² par
demi-période (k*² ~ gΦ M) : à gΦ = 16, a = 0,0125, ≈ 0,6 rad ⇒ erreurs O(10 %) non monotones (F1). Proposition : terme de
masse r(1 − cos q)²/(2a) — positif, nul seulement en q = 0, masse des doubleurs 2r/a inchangée (vérifié : énergie ≥ 0,5/a
pour |q| > 0,5) — d'où δm ≈ r a³k⁴/8. Schémas (`experiments/f2_wilson_ameliore.py`, Kaggle) : Wilson, ordre 4 + Wilson,
Wilson², ordre 4 + Wilson² ; m₀ ∈ {0 ; 0,5}, gΦ ∈ {4 ; 16}, a ∈ {0,0125 ; 0,025 ; 0,05} ; même dispositif que F1.
- **F2-1 (le coupable est le terme de masse)** : gΦ = 16, tous a : |ln| ordre 4 + Wilson / |ln| Wilson ∈ [0,7 ; 1,3].
- **F2-2 (correctif)** : gΦ = 16, tous a, m₀ ∈ {0 ; 0,5} : |ln| ordre 4 + Wilson² ≤ 0,2 × |ln| Wilson.
- **F2-3 (ordre)** : gΦ = 4 : ordre local de ordre 4 + Wilson² p ≥ 2,5 sur (0,05 ; 0,025) ; non concluant si |ln| ≤ 1e−5
  (plancher de précision temporelle ≈ 1e−6).
Lecture fixée : F2-1 et F2-2 tenus ⇒ règle « en préchauffage fermionique, l'erreur de Wilson vient du terme de masse via
les phases de Stückelberg ; le terme (1 − cos q)²/2 la supprime sans rouvrir les doubleurs ». Nouveauté à vérifier en
littérature avant toute affirmation (termes de Wilson améliorés, fermions de Brillouin, amélioration de Symanzik).

### T6 — addendum 2026-11-30 21:06 (après le run v1, critères inchangés)
v1 (`runs/t6/t6_v1.json`) **non concluant** : la somme du réseau et des hybrides portait sur la fenêtre du continu
(|k| ≤ A_max + 6) au lieu de la zone de Brillouin (|k| ≤ π/a) utilisée par E1 ; à a = 0,6, des modes repliés étaient
comptés en double (ex. graine 0, Sauter (0,9 ; 6) : +0,88 contre −0,0012 dans E1). Correctif : réseau et hybrides sur la
zone de Brillouin, pas de temps d'E1 (0,02 ; vérité 0,005), colonne de contrôle ln_E1. Contrôle local : la colonne réseau
reproduit E1 (graine 0 Sauter (0,9 ; 6) : −0,0012 / −0,0012 ; graine 1 gaussienne (0,8 ; 5) : −0,1129 / −0,1129).
Relance v2 complète. Remarque : T5 n'est pas touché pour ses sommes (poids du continu), mais sa loi a été évaluée sur
la fenêtre du continu ; à revoir si T5 est repris.

## E1b. Supprimer la compensation ω/θ : opérateur appris contraint composante par composante — pré-enregistré le 2026-11-30 21:13, avant tout run
Hypothèse (après coup de T6) : le modèle structuré d'E1 réussit par compensation d'erreurs de ω et de θ ; la graine 1
échoue quand la compensation se rompt. Modèle S₂ : même famille, même entraînement (4 Sauter) et même test qu'E1 ; perte =
perte dynamique d'E1 + λ · moyenne sur |P| ≤ 4 de (h_x − P)² + (h_z − 1)² (`experiments/e1b.py`, Kaggle). a = 0,6,
graines 0, 1, 2. **λ principal = 0,1** ; λ = 0,01 descriptif. Plomberie (local) : perte composantes Wilson 3,68,
S graine 1 d'E1 6,69, D 1,25 (la perte dynamique d'E1 est ~1e−4 : λ = 1 l'écraserait, d'où λ ≤ 0,1).
Comparaisons : S et D d'E1 (mêmes impulsions, mêmes graines).
- **E1b-1 (robustesse)** : λ = 0,1 : erreur test max ≤ 0,03 sur 3/3 graines (S d'E1 : 0,029 ; 0,107 ; 0,034).
- **E1b-2 (reprise de P3)** : λ = 0,1 : médiane test ≤ 0,5 × médiane de D (0,027) sur 3/3 graines.
- **E1b-3 (mécanisme)** : λ = 0,1 : médiane sur les 6 impulsions lisses de |ln A| (hybride ω) ≤ 0,02 sur 3/3 graines
  (S d'E1 : 0,04–0,14).
Lecture fixée : les trois tenus ⇒ « contraindre h_x et h_z supprime la compensation et rend l'opérateur appris robuste » ;
E1b-3 tenu sans E1b-1/2 ⇒ « supprimer la compensation coûte en précision » ; E1b-3 non tenu ⇒ pénalité insuffisante,
mécanisme non testé (non concluant). Échec d'optimisation (perte d'entraînement > 10 × celle de S) = non concluant.

## E1c. Robustesse par couverture d'entraînement — pré-enregistré le 2026-11-30 22:53, avant tout run
Après E1b (non concluant ; lecture après coup : la compensation ω/θ est nécessaire à a = 0,6). Même modèle structuré et
même optimiseur qu'E1 ; entraînement = 4 Sauter d'E1 + 2 gaussiennes **hors test** ((0,4 ; 4) et (0,7 ; 3)) ; même test
qu'E1 (8 impulsions) ; a = 0,6 ; graines 0, 1, 2 (`experiments/e1c.py`, Kaggle). Référence : S et D d'E1.
- **E1c-1 (robustesse)** : erreur test max ≤ 0,03 sur 3/3 graines (S d'E1 : 0,029 ; 0,107 ; 0,034).
- **E1c-2 (reprise de P3)** : médiane test ≤ 0,5 × médiane de D (0,027), soit ≤ 0,0135, sur 3/3 graines.
Lecture fixée : les deux tenus ⇒ « la robustesse de l'opérateur appris vient de la couverture d'entraînement » ; E1c-1
non tenu ⇒ la couverture ne suffit pas (rapporté tel quel). Échec d'optimisation (erreur d'entraînement max > 0,02) =
non concluant pour la graine concernée.

### E1 / E1c — défaut trouvé le 2026-11-30 22:54 (avant tout résultat d'E1c, critères inchangés)
Dans `experiments/e1.py`, `prepare(train, a)` appelle `grille(A, T, a, zone_brillouin=False)` : à l'**entraînement**,
la densité du réseau est sommée sur |k| ≤ A_max + 6 au lieu de la zone de Brillouin |k| ≤ π/a (le **test** utilise la
zone). À a = 0,6 (π/a = 5,24), des modes repliés sont comptés deux fois dans la perte d'entraînement d'E1 (et d'E1b,
E1c). Sans effet à a = 0,1 (π/a = 31,4) ni, pour la plupart des impulsions, à a = 0,3 (10,5). E1c est gardé identique à
E1 pour la comparaison ; une variante corrigée (entraînement sur la zone de Brillouin) sera pré-enregistrée à part.
Conséquence possible : la cible d'entraînement à a = 0,6 n'était pas la densité physique du réseau — à prendre en compte
dans la lecture de P3, T6 (compensation) et E1b.

## E1d. E1 corrigé (entraînement sur la zone de Brillouin) — pré-enregistré le 2026-11-30 22:54, avant tout run
Identique à E1 (4 Sauter, même modèle structuré, même optimiseur, même test) sauf la somme d'entraînement sur |k| ≤ π/a ;
a = 0,6 ; graines 0, 1, 2 (`experiments/e1d.py`, Kaggle). Critères repris d'E1 / E1c :
- **E1d-1** : erreur test max ≤ 0,03 sur 3/3 graines. **E1d-2 (P3)** : médiane test ≤ 0,0135 sur 3/3 graines.
Lecture fixée : E1d tenu et E1 non ⇒ l'échec P3 d'E1 était dû au défaut de grille ; sinon le négatif P3 tient.
Échec d'optimisation (erreur d'entraînement max > 0,02) = non concluant pour la graine.

## F3. Préchauffage fermionique 3+1D : Wilson contre Wilson² — pré-enregistré le 2026-12-01 00:15, avant tout run
Extension de F2 (tenu en 1+1D) au cas que simulent les cosmologistes. Masse homogène m(t) = m₀ + gΦ cos t ; chaque mode 3D
est un problème 2×2 exact (h_x = |P_réseau(k)|, h_z = m(t) + W(k)) ; n = ∫ d³k/(2π)³ f, rayons dk = 0,02, 32 directions
de Fibonacci repliées dans l'octant (`experiments/f3_prechauffage_3d.py`, Kaggle). Schémas : Wilson Σ(1 − cos qᵢ)/a,
ordre 4 + Wilson, Wilson² Σ(1 − cos qᵢ)²/(2a) (nul seulement en q = 0 ; doubleurs ≥ 2/a), ordre 4 + Wilson².
Cas m₀ ∈ {0 ; 0,5}, gΦ ∈ {4 ; 16}, a ∈ {0,0125 ; 0,025 ; 0,05}, 3 périodes.
Plomberie (local, avant cet enregistrement) : pas de temps ÷ 2 ⇒ 1,2e−7 ; identité h_x = |k|, W = 0 ⇒ continu à 2e−16 ;
Wilson a = 0,05, m₀ = 0, gΦ = 4 : ln = −0,03617 (16 directions) contre −0,03615 (64) — **valeur vue avant
l'enregistrement, déclarée ici**.
- **F3-1** : gΦ = 16, tous a : |ln| ordre 4 + Wilson / |ln| Wilson ∈ [0,7 ; 1,3].
- **F3-2** : tous les cas, tous a : |ln| ordre 4 + Wilson² ≤ 0,2 × |ln| Wilson.
- **F3-3** (le problème existe en 3D) : gΦ = 16, a = 0,025 : |ln Wilson| ≥ 0,05 pour m₀ = 0 et m₀ = 0,5.
Lecture fixée : F3-1, F3-2 tenus ⇒ la règle de F2 vaut en 3+1D ; F3-3 non tenu ⇒ en 3D l'erreur de Wilson est déjà
faible à ces a (le correctif reste valable mais moins utile).

## E1f. Opérateur de Dirac appris, version finale — pré-enregistré le 2026-12-01 01:04, avant tout run
Après E1c (tenu) et E1d. Entraînement sur la zone de Brillouin (grille corrigée) ; impulsions d'entraînement : 4 Sauter
d'E1 + gaussiennes (0,4 ; 4) et (0,7 ; 3) + une assistée ω = 1,6 (hors test, **entre** les deux assistées de test
ω = 1,2 et 2,0 : interpolation déclarée) ; même modèle, même optimiseur, même test qu'E1 ; a ∈ {0,3 ; 0,6} ; graines 0, 1,
2 (`experiments/e1f.py`, Kaggle). Baselines : D (dispersion) d'E1, médiane test 0,0096 (a = 0,3) et 0,027 (a = 0,6) ;
Wilson.
- **E1f-1** : erreur test max ≤ 0,03 sur 3/3 graines, aux deux a.
- **E1f-2** : médiane test ≤ 0,5 × médiane de D (0,0048 à a = 0,3 ; 0,0135 à a = 0,6) sur 3/3 graines, aux deux a.
- **E1f-3** : erreur max sur les deux impulsions assistées ≤ 0,015 sur 3/3 graines à a = 0,6 (E1c : 0,021–0,026).
Lecture fixée : E1f-1 et E1f-2 tenus ⇒ résultat principal du papier 14 (« un opérateur de Dirac appris, structuré
C-symétrique et unitaire, bat la baseline forte d'un facteur ≥ 2 à a·m = 0,3 et 0,6 sur 8 impulsions non vues, sur 3
graines ») ; E1f-3 décide si la couverture du régime multiphotonique suffit. Échec d'optimisation (erreur
d'entraînement max > 0,02) = non concluant pour la graine.

## E1g. Champ fort : zéros complexes parasites (prédiction) et correction — pré-enregistré le 2026-12-01 04:12, avant tout run Kaggle
Après E1f (E1f-1 non tenu à a = 0,6, graine 1). Diagnostic local après coup (RESULTS § E1f) : erreur oscillante et
croissante avec E₀ ; population transitoire au passage de Re q ≈ −2,0 (graine 1). Hypothèse (theorie/T8) : les zéros
complexes de ω²(q) = P² + M² hors de l'axe imaginaire donnent un canal de production parasite e^{−Γ₂/E} ; seuil prédit
E* = ΔΓ / ln 100, ΔΓ = Γ₂ − Γ₁, règle de calcul **fixée** dans `experiments/marge_zeros.py` (zéro physique : le plus
bas sur Re q = 0 ; parasites : Re q ≠ 0, non ombragés à 0,3 près en Re q, Γ_j ≥ Γ₁ ; chemin vertical). Calibration
déjà vue (exclue du test) : E1f a = 0,6 graines 0, 1, 2 (E* = 2,20 / 1,07 / 1,04 ; seuil observé > 1,5 / 1,10 / 1,15).

**Partie A — prédiction sur 9 modèles non vus** (`experiments/e1g_scan.py`, Sauter τ = 3, E₀ de 0,5 à E_max par 0,05 ;
E_onset = premier E₀ où |ln(n/n_c)| > 0,02). Prédictions écrites avant le run :

| modèle | a | ΔΓ | E* | E_max |
| --- | --- | --- | --- | --- |
| E1c s0 / s1 / s2 | 0,6 | 21,48 / 6,36 / 15,50 | 4,66 / 1,38 / 3,37 | 1,5 |
| E1d s0 / s1 / s2 | 0,6 | 2,79 / 6,10 / 4,62 | 0,60 / 1,32 / 1,00 | 1,5 |
| E1f s0 / s1 / s2 | 0,3 | 48,47 / 7,25 / 29,71 | 10,53 / 1,57 / 6,45 | 2,0 |

- **E1g-1** : corrélation de Spearman (E*, E_onset) ≥ 0,7 sur les 9 (sans seuil dans la plage : E_onset = E_max + 0,05).
- **E1g-2** : ≥ 7/9 modèles cohérents : E* > E_max et aucun seuil dans la plage, ou E* ≤ E_max et |E_onset − E*| ≤ 0,25 E*.

**Partie B — correction, a = 0,6, graines 0, 1, 2** (`experiments/e1g.py`, configuration d'E1f) : bras « marge »
(perte + 0,01 · max(0, 8 − ΔΓ)²) et bras « couverture » (+ Sauter (1,3 ; 3) à l'entraînement ; ce point du balayage
devient vu pour ce bras).
- **E1g-3** (par bras) : erreur test max ≤ 0,03 sur 3/3 graines (reprise d'E1f-1 à a = 0,6).
- **E1g-4** (par bras) : balayage Sauter τ = 3, E₀ ∈ [0,5 ; 1,5] : max |ln| ≤ 0,03 sur 3/3 graines.
- **E1g-5** (bras marge) : ΔΓ ≥ 8 atteint sur 3/3 graines (sinon : échec d'optimisation, non concluant).
- Rapporté sans critère : médiane test (seuil d'E1f-2 : 0,0135).
Lecture fixée : E1g-1 et E1g-2 tenus ⇒ la marge des zéros complexes prédit le domaine de validité en champ d'un
opérateur appris (résultat théorique du papier 14). E1g-3 et E1g-4 tenus pour le bras marge ⇒ la phrase « résultat
principal » d'E1f s'écrit à a·m = 0,6 avec une garantie construite ; pour le bras couverture seul ⇒ les données
suffisent, la théorie explique sans corriger. Échec d'optimisation (erreur d'entraînement max > 0,02) = non concluant
pour la graine.

## E1h. Règle de Stokes : test sur 13 opérateurs non vus — pré-enregistré le 2026-12-01 04:25, avant tout run
Après E1g partie A (tenue, 8/9). L'écart (E1d s0) a conduit à une règle de visibilité fondée sur la géométrie de
Stokes (`experiments/marge_zeros.py`, `marge_stokes`) : un zéro contribue s'il est relié à l'axe réel par une ligne de
plus grande descente de Im ∫ω arrivant sur le feuillet physique. Après coup, elle rend cohérents les 12 modèles déjà
vus (E1d s0 : E* = 2,43 au lieu de 0,60). **Modèles non vus** : E1 « structuré » a ∈ {0,1 ; 0,3 ; 0,6} × graines 0–2,
E1b (λ = 0,1) graines 0 et 2, E1b (λ = 0,01) graines 0 et 2 (graines 1 = doublons de 0). Sur ces 13, les deux règles
donnent les mêmes E* : E1h teste la **théorie**, pas le choix de règle.

Prédictions (E* = ΔΓ / ln 100 ; « — » : E* au-delà de la plage) :

| modèles | a | E* | E_max |
| --- | --- | --- | --- |
| E1 s0 / s1 / s2 | 0,1 | — / — / — (10,9) | 3,0 |
| E1 s0 / s1 / s2 | 0,3 | — (10,9) / 1,62 / 1,62 | 3,0 |
| E1 s0 / s1 / s2 | 0,6 | — (4,74) / 0,81 / — (1,82) | 1,5 |
| E1b λ 0,1 s0 / s2 | 0,6 | 0,73 / 1,29 | 1,5 |
| E1b λ 0,01 s0 / s2 | 0,6 | 0,64 / 0,77 | 1,5 |

Mesure (`experiments/e1h_scan.py`) : Sauter τ = 3, E₀ de 0,30 à E_max par 0,05. Les modèles E1b ont une erreur de Γ₁
(π − Γ₁ ≈ 0,02–0,09) qui décale déjà ln(n/n_c) à champ faible : on ajuste ln = α + β/E₀ sur E₀ ∈ [0,30 ; 0,45] et
E_onset = premier E₀ ≥ 0,50 où |ln − (α + β/E₀)| > 0,02.
- **E1h-1** : Spearman (E*, E_onset) ≥ 0,7 sur les 13 (sans seuil : E_onset = E_max + 0,05 ; E* plafonné à E_max + 0,05).
- **E1h-2** : ≥ 11/13 cohérents (E* > E_max et aucun seuil ; ou E* ≤ E_max et |E_onset − E*| ≤ 0,25 E*).
Lecture fixée : E1h-1 et E1h-2 tenus ⇒ T8 § 3 passe de « vérifié sur une famille » à « vérifié sur trois familles
d'entraînement indépendantes (E1, E1b, E1c/d/f) et trois pas de réseau ».

## E1i. Marge fixée par la théorie (ΔΓ ≥ 10) — pré-enregistré le 2026-12-01 07:29, avant tout run
Après E1g B (E1g-4 non tenu ; cause : cible ΔΓ = 8 ⇒ E* = 1,74, trop près de E_max = 1,5 vu la marge ±25 % de T8).
Cible tirée de la théorie : ΔΓ ≥ 1,25 · E_max · ln 100 ≈ 8,6 ⇒ **10** retenu. Même code (`experiments/e1g.py --cible 10
--sortie e1i`), a·m = 0,6, graines 0, 1, 2 ; deux bras : « marge10 » (contrainte seule) et « marge10 + couverture ».
- **E1i-1** (par bras) : test max ≤ 0,03 sur 3/3. **E1i-2** (par bras) : balayage Sauter τ = 3, E₀ ≤ 1,5 : max |ln| ≤ 0,03
  sur 3/3. **E1i-3** : ΔΓ ≥ 10 atteint sur 3/3 (sinon échec d'optimisation, non concluant).
Lecture fixée : E1i-1 et E1i-2 tenus pour un bras ⇒ « un opérateur de Dirac appris, structuré, C-symétrique et
unitaire, certifié par sa marge de zéros complexes, exact à 3 % de E = 0 à 1,5 E_c à a·m = 0,6 ».
- Addendum BH-Q2 (2026-12-01 08:22) : à N = 15000, la phase « sur » a planté **après** les 9 masses (imprimées dans
  le journal, γ récupéré du journal) sur l'ajustement de Hawking (fenêtre « 3 temps 1/κ » réduite à 1 rayon). Correction :
  fenêtre d'au moins les 8 derniers rayons arrivés (plomberie N = 4000 : κ·4M = 1,0006 / 1,0006 / 0,9998). Relance de
  Hawking seul (`--hawking_seul`), critères inchangés. Le kernel N = 30000 en cours a l'ancien code : sa phase « sur »
  plantera de même ; masses récupérées du journal, Hawking relancé.

