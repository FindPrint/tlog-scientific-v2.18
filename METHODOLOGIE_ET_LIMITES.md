# Méthodologie et limites scientifiques (v2.23.1 — Erratum correctif & protocole daté)

Ce document applique une **séparation épistémique stricte** entre identités mathématiques, simulations/vérifications numériques, associations observationnelles, prévisions hors-échantillon et efficacité thérapeutique afin d'éviter toute sur-revendication scientifique ou clinique.

---

## 0. Audit des fondements mathématiques et informatiques (`v2.23.0`)

- **Distinction mathématique / numérique / empirique** : le Théorème 1 ($T_{\log}(b, D; R, s) = s(D - R)\ln b$) requiert explicitement l'hypothèse de **régularité/continuité par rapport à la dimension $D$** sur le support ; son additivité sur $D$ est vérifiée numériquement sur 96 configurations (`max_abs_err = 2.66e-15`).
- **Stabilité critique ($D \to R$) via `expm1`** : l'évaluation naïve proche de $D = R$ dégradait vers `2.53e-7` ; le remplacement par `math.expm1` réduit l'erreur absolue sous **`1e-15`** comparée à une référence `Decimal` à 60 chiffres.
- **Bornes de l'estimateur `Higuchi_FD`** : contrairement aux bornes théoriques $D \in [1, 2]$ d'une courbe géométrique plane idéale, l'estimateur discret `higuchi_fd` du Monolithe sur séries finies non linéaires dépasse régulièrement `2` (`2.0406` sur BIDMC, `2.0791` sur CHAOS, `2.0033` sur marche) — fait documenté sans modification du Monolithe canonique (`SHA-256 dab8ea82...`), et le test automatique interne du Monolithe reste à `27/28` (sceau interne non vérifié).
- **Séparation `--survie` vs flot $T_{\log}$** : exécuter `Monolithe --survie` ajuste des modèles classiques de survie (Kaplan-Meier, Cox Efron, Harrell C, Brier IPCW) et **ne teste pas** le flot différentiel $T_{\log}$ ; ce dernier est testé directement hors-échantillon sur trajectoires horodatées dans l'**Étape B2**.
- **Reproductibilité CI depuis `results/` vide** : les chemins absolus locaux dans les ancres JSON ont été normalisés en chemins relatifs portables, le mode mono-thread `OPENBLAS/MKL/OMP=1` est imposé avant l'import de NumPy/SciPy, et la CI vide explicitement `results/` avant d'exécuter `reproduce.py`, `pytest` et `scripts/verify_ci_contract.py` (tout en rapportant honnêtement l'exactitude octet par octet vs les tolérances flottantes cross-OS sur le JSON maître).

---

## 1. Ce qui est démontré numériquement et vérifié en CI (`python reproduce.py`)

### A. Invariance omique et détection d'artefacts d'ordre (Volet B)
- **Invariance de permutation exacte** : tous les descripteurs de `src/tlog_omics_invariant.py` sont strictement invariants par permutation des gènes (`max_abs_diff <= 1e-10`, mesuré `7.11e-15` sur `GSE71989`).
- **Artefact de tri monotone simple (`GSE71989`, PDAC, 54 675 sondes)** : le fichier `gene_diff_ranked_with_symbols.csv` est trié en ordre décroissant strict (`monotonic_step_fraction = 1.0`), ce qui crée un faux signal temporel `lag-1 = 0.999982` ($\tau = 883.24$) qui s'effondre à `0.000295` ($\tau = 1.00$) après mélange.
- **Artefact de tri apparié sur `|post - pre|` (`GSE75741`, sein MDA-MB-231 — découverte de l'audit v2.20.0)** : les deux couples `wdr77_pre/post` et `prmt5_pre/post` (27 710 lignes sans identifiants géniques) sont chacun **triés de façon 100 % monotone décroissante selon `|post - pre|`** (`monotonic_step_fraction = 1.0`). Cela explique simultanément la corrélation quasi nulle entre témoins (`0.0309`) et le fait que les anciens $\Delta \log \tau$ (`-0.293` vs `+1.482`) soient des artefacts purs de l'ordre des lignes. La garde `detect_paired_diff_sort` bloque désormais automatiquement ces tableaux.
- **Effet invariant sur `GSE75741`** : la variation de variance globale est modeste mais reproductible et invariante d'ordre (**WDR77 KD : −4,97 %** ; **PRMT5 KD : +4,58 %**, $p_{\text{perm,var}} = 0.005$), mais provient d'une lignée de cancer du sein (`MDA-MB-231`, `MTAP` peu fréquemment co-délété en BRCA : `3.3 %`), et ne constitue pas une preuve d'efficacité thérapeutique en PDAC.
- **Biologie génique réelle de `GSE71989` (PDAC vs pancréas normal)** : `INHBA` (Activine A) est le gène #1 sur-exprimé (`diff = +6.259`), suivi par un programme desmoplastique/stromal massif (`COL1A1`, `POSTN`, `COL1A2`, `SULF1`, `CTHRC1`, `COL3A1`), en miroir de la perte des gènes acinaires exocrines (`PNLIPRP1`, `CPA1`, `CTRL`, `CELA2B`, `SYCN`).

### B. Séries physiologiques et cliniques réelles (Volets A1–A3)
- **Transparence des descripteurs `tlog_features_6`** : les 6 descripteurs rapides utilisés pour le benchmark LOPO (`C1_confinement`, `C2_roughness = std(diff)/std`, `C4_lag1`, `C5_sq`, `C6_asym`, `C6_vol`) sont des proxies compacts à coût contrôlé, distincts des estimateurs géométriques lourds du monolithe v2.17 (`Higuchi`, `TwoNN`, `Levina-Bickel`, `SampleEn`).
- **PhysioNet BIDMC v1.0.0** (`12` patients ICU, seulement **`6` patients distincts** dans le sous-ensemble apparié `12.5 Hz`, `2` canaux chacun) : le pré-blanchiment `AR(1)` réduit la non-stationnarité sur `1 Hz`, et le contrôle positif iso-spectral vs IAAFT montre un gain sur `12` paires (`0.583 → 0.889`, $p = 0.0020$, $q_{\text{BH}} = 0.0200$) — **toutefois les substituts IAAFT présentent une erreur spectrale résiduelle (~5 % sur BIDMC, ~3,3 % sur `chaos-hr`)** et le test évalue la séparation *de canaux physiologiques*, pas un diagnostic clinique.
- **Confusions cardiologiques découvertes par l'audit (`A5b` & `A5d`)** :
  - Dans `chaos-heart-rate` (`A5b`, `N = 10` CHF vs NSR), la **résolution temporelle des intervalles (`1/128 s`) sépare à elle seule 100 % des sujets (`AUC = 1.000`)**.
  - Dans la réplication `A5d` (`N = 83`), le diagnostic et la base PhysioNet sont confondus (`29/29 CHF` issus de `chf2db`, `54/54 NSR` issus de `nsr2db`, âges moyens `55.3 vs 61.4` ans). Lors du transfert figé depuis `A5b` (`N = 10 → 83`), les variables linéaires obtiennent **`AUC = 0.781`** contre **`0.754`** avec le Monolithe (`-0.027`).
- **PhysioNet `gaitndd` v1.0.0** (`64` sujets humains réels) : l'âge est fortement confondu entre groupes (`Parkinson 66.8 ans`, `ALS 55.6 ans`, `Huntington 46.7 ans`, `Contrôles 39.3 ans`). **Âge et sexe seuls donnent déjà `AUC = 0.913` sur Parkinson** (`âge seul = 0.888`) ; le signal exploratoire `SLA` des proxies bruts `C7/C8` ne porte que sur **`13` cas**.

### C. Survie pancréatique, histologie, génomique et triage de sécurité (Volets C, C2 & Étape B1)
- **Sensibilité critique à l'histologie pancréatique (TCGA + CPTAC + GEO)** :
  - Le titre initial « `304` PDAC confirmés » regroupait `170` dossiers TCGA PAAD hétérogènes et `134` dossiers CPTAC. Or la Table S1 de Nicolle et al. ne retient que **`147` dossiers TCGA curés** (excluant 8 tumeurs neuroendocrines, 7 pancréas normaux/atrophiques, etc., ou `141` strictement canalaires dans GDC), tandis que CPTAC comprend **`129` canalaires + `5` adénosquameux**.
  - Dès que l'histologie est vérifiée, l'effet poolé d'`INHBA` passe de `HR = 1.233 [1.045–1.455], p = 0.0131` (`N=304`) à **`1.176 [0.979–1.412], p = 0.0832`** (`147+129`), **`1.131 [0.944–1.355], p = 0.1812`** (`141+129`) et **`1.149 [0.954–1.383], p = 0.1422`** (`N=263` harmonisé).
  - Sur `4` cohortes de survie GEO (`GSE21501`, `GSE57495`, `GSE62452`, `GSE71729`, `N=353`, `240` décès), **`0/4` modèles** atteignent `q_BH < 0.05`. En transfert figé TCGA→CPTAC (`140→123`), `INHBA` ajoute `ΔC = +0.018 [-0.023, +0.058]` et surestime la survie à 12 mois de **`+7.1` points**.
  - **Cohorte externe vierge `E-MTAB-6134` (Étape B1 — protocole daté `2026-12-31`, `309` PDAC réséqués, `284` complets, matrice EBI canonique complète `258 Mo` à `5/5` sondes `COL1A1`)** : **`INHBA` est fortement colinéaire au proxy stromal `COL1A1/POSTN` (`r = 0.7490` ; `0.7416` en `v2.23.0` tronquée `4/5`)**. Après ajustement clinique et stromal, l'utilité prédictive additionnelle d'`INHBA` reste **non démontrée dans les conditions étudiées** (`OS M1 HR = 0.8923 [0.7027–1.1331], p = 0.3499` ; `DFS` regroupée sans validation externe belge `n = 284, ev = 211 : HR = 0.9929, p = 0.9501` ; transfert `Belgium N = 79, 57 OS dont 19 ≤ 12 m` : `ΔBrier_12 = −0.00255 [−0.01012; +0.00377]`, `ΔC = −0.0129`, pente `1.010` ; `equal_profiles` rétablit `0` égalité brisée et `M0 C_ref = 0.661830` ; rotation exploratoire 4 centres : `4/4` IC95 % incluant `0`).
- **Mésothéliome (`MESO`) & Vessie (`BLCA`) — confusions biologiques majeures** : dans `MESO`, `28/28` délétions `MTAP` coïncident avec `CDKN2A` (seuls 11 cas discordants) ; après ajustement pour `CDKN2A`, le HR apparent de `MTAP` (`2.047`) tombe à **`0.834`**. Dans `BLCA`, après ajustement pour la moyenne stromale `COL1A1/POSTN`, le HR apparent d'`INHBA` (`1.267`) s'atténue à **`1.174 [0.919–1.499]`**.
- **Différence tissulaire `INHBA` & littérature antérieure** : `INHBA` est élevé dans les tumeurs sur 3 matrices GEO (`GSE62452` : `49/60` paires tumeur > adjacent, `+1.407 [1.033–1.786]`), et passe en rang `#1 / #8 / #24` dans `GSE71989` selon l'agrégation des sondes. Cette association stromale est connue dans la littérature primaire (ex. PMC8042028) et **ne prouve ni diagnostic clinique, ni rôle causal**.
- **Registre ClinicalTrials.gov (`snapshot 2026-12-31`)** : sur **`1 260` études interventionnelles actives** examinées lors de la recherche paginée à la date du `2026-12-31`, aucun libellé d'intervention ne combine simultanément activine et PRMT5 ou RAS ; la piste `MTAP`/`PRMT5` seule fait déjà l'objet d'essais chez l'humain (ex. Phase I `PMID 39293516`). L'absence de mention textuelle dans un registre ou une structure PDB ne démontre jamais ni nouveauté thérapeutique absolue, ni synergie, ni sécurité clinique.

### D. Test direct du flot $T_{\log}$ (`PhysioNet ltstdb` + `autonomic-aging`, Étape B2 — protocole daté `2026-12-31`)
- Sur **`74` patients uniques** (`Holters 24h @ 250 Hz`, configurations `s2` 2 dérivations [`n=60`] et `s3` 3 dérivations [`n=14`], échelles `2..16 → {32,64}` et évolution `0–2h → 4–6h`), le flot différentiel de Bernoulli bat la tendance empirique libre (`Δ = -0.0288`), mais en prédiction future `4–6 h` sur `s3` il reste **inférieur** à `(âge, sexe, u(16))` (`0.12281 vs 0.09730`) et à la régression linéaire sur les **mêmes entrées `(D, u(16))`** (`0.12281 vs 0.11035`, `Δ = +0.01245 [+0.00085; +0.02544]`). Le critère d'ischémie sur enregistrement entier (`.cnt` A/B/C) est **`not_estimable_single_class`** sur `s3` (`14/14` positifs, AUC vide, jamais `0.5`).
- Le contrôle matériel `autonomic-aging` (codage PhysioNet `0 = hommes`, `1 = femmes`) montre **en `leave-pair-out`** : `30` **femmes** (`Sex==1`, sélection originale `v2.23.0` réétiquetée) `0.3556–0.5289` ; `30` **hommes** (`Sex==0`, erratum `v2.23.1`) `0.3911–0.6267`. Aucun dépassement du seuil `0.70`, mais la sélection des 15 premiers sujets admissibles par appareil ne constitue pas un appariement 1:1 strict et **n'exclut pas totalement** un biais matériel.

---

## 2. Ce qui reste une hypothèse testable (non prouvée ici)

- **Hypothèse biologique ciblée** : l'expression tumorale élevée d'`INHBA` reflète largement l'axe stromal `COL1A1/POSTN` dans le PDAC (`r = 0.749` sur la matrice complète `5/5` dans `E-MTAB-6134`) et n'est pas un prédicteur clinique indépendant établi de survie individuelle ; toute nouvelle piste d'interaction thérapeutique nécessiterait un protocole comparatif randomisé avec critères cliniques directs de bénéfice et de toxicité.

---

## 3. Ce qui n'est PAS démontré (limites absolues)

- **Aucun nouveau remède, aucun diagnostic médical et aucune recommandation thérapeutique** ne sont démontrés par ce dépôt.
- **Le Volet A4 (`voletA4_synthetique_multimaladies.csv`) est 100 % synthétique** (équations mathématiques contrôlées : AR(1), rampe CSD, GARCH(1,1), logistique, marche aléatoire) et ne représente jamais des dossiers patients réels.
