# Protocole prospectif `v2.24.0` — Étude H1 Pancréas (Version française)

> **Statut : BROUILLON PROSPECTIF — PORTE DE FAISABILITÉ OUVERTE (`PROSPECTIVE_DRAFT_FEASIBILITY_GATE_OPEN`, révision `r2`)**  
> **Aucune nouvelle donnée de survie n'a été ouverte ni analysée ; aucune demande n'a été envoyée à un dépositaire.** Les résultats historiques de la [`v2.23.1`](../LIVRE_BLANC_TLOG_v2.23.1.md) et les sensibilités exploratoires de `TLog_ContreAudit_2231` servent exclusivement de contexte méthodologique et ne peuvent **jamais** servir de validation confirmatoire.  
> **Version anglaise autonome** : [`H1_PROTOCOL_v2.24.0_EN.md`](H1_PROTOCOL_v2.24.0_EN.md) · **Faisabilité, puissance vs précision & PRODIGE-24** : [`H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md`](H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md) · **Brouillon non envoyé PRODIGE-24** : [`PRODIGE24_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md`](PRODIGE24_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md) · **Grille TRIPOD+AI** : [`H1_TRIPOD_AI_CHECKLIST_v2.24.0.md`](H1_TRIPOD_AI_CHECKLIST_v2.24.0.md) · **Théorie H3** : [`H3_SCALE_VS_TIME_THEORY_v2.24.0.md`](H3_SCALE_VS_TIME_THEORY_v2.24.0.md).

---

## 1. Question scientifique principale & portée épistémique

> **Chez les personnes opérées d'un adénocarcinome canalaire du pancréas (PDAC), une mesure d'expression d'`INHBA` définie à l'avance améliore-t-elle la prédiction de la survie globale à 12 mois au-delà des caractéristiques cliniques et d'une mesure histologique indépendante du stroma ?**

- **Sens du terme « indépendante »** : technique de mesure **distincte** de la plateforme transcriptomique (lecture histopathologique sur lames H&E ou segmentation numérique validée en aveugle de la survie et de l'ARN). Ce terme n'implique aucune indépendance statistique.
- **Distinction stricte de deux questions (Section C du contre-audit `v2.23.1`)** :
  1. **Question principale H1 (`C` vs `B`)** : apport individuel d'`INHBA` *après* ajustement clinique et mesure histologique indépendante du stroma.
  2. **Question secondaire distincte (`C` vs `A` et `D_plus` vs `A`)** : apport conjoint du microenvironnement et d'`INHBA` par rapport aux seules covariables cliniques `A` (motivée par l'observation exploratoire de `TLog_ContreAudit_2231` où les 3 gènes contre `M0` présentaient quatre baisses ponctuelles de Brier sur `E-MTAB-6134` : `−0.00113`, `−0.00192`, `−0.00052`, `−0.00150`, toutes avec IC95 % incluant `0` et ensembles d'apprentissage se recouvrant).
- **Limites épistémiques absolues** : ce protocole évalue une **prévision pronostique observationnelle** ; il **ne mesure ni efficacité thérapeutique, ni nouveau remède, ni causalité cellulaire**.

---

## 2. Contrôle mathématique d'invariance (Correction fondamentale de H1)

Soit $X$ la matrice des covariables cliniques et stromales et $I$ l'expression continue d'`INHBA`. Si l'on forme le résidu linéaire appris en développement $R = I - \hat{a} - X\hat{b}$ et que l'on ajuste un modèle de Cox non pénalisé avec les mêmes covariables $(X, R)$, le prédicteur linéaire vérifie :

$$X\theta + \gamma R = X(\theta - \gamma\hat{b}) + \gamma I - \gamma\hat{a}.$$

La constante $-\gamma\hat{a}$ est absorbée par le risque cumulé de base de Breslow $H_0(t)$. La transformation linéaire étant réversible, les deux modèles de Cox non pénalisés ont **exactement le même ensemble de prédictions**.

- **Vérification numérique automatisée** ([`v2_24_h1_design_and_invariance.py`](v2_24_h1_design_and_invariance.py) → [`h1_cox_invariance_verification.json`](design_artifacts/h1_cox_invariance_verification.json), sur données synthétiques sans aucun patient réel) :
  - Écart maximal entre $(X, I)$ et $(X, R)$ sur $\hat{S}(12\text{ m})$ en validation : **`3.33 × 10⁻¹⁶`**.
  - Écart absolu sur $\text{Brier}_{12\text{m}}$ : **`2.78 × 10⁻¹⁷`** (`strict_invariance_verified_1e_11 = true`).
  - **Ruptures contrôlées attendues** : sous pénalisation $L_2$ ($\lambda = 10$), les prédictions divergent (`0.0153`) ; l'introduction d'une mesure histologique orthogonale $S_{\text{hist}} \notin \mathrm{span}(X)$ modifie substantiellement les prédictions (`0.2943`).
- **Règle H1** : la résidualisation linéaire n'est **pas** l'hypothèse scientifique ; elle est conservée comme **test unitaire d'invariance mathématique**. L'information réellement nouvelle de H1 provient de la **mesure histologique indépendante $S_{\text{hist}}$** et de **cohortes indépendantes**.

---

## 3. Règle de mesure d'`INHBA` et audit analytique des sondes

Dans le contre-audit exploratoire `v2.23.1` sur `E-MTAB-6134` (`GPL13667`), les deux sondes d'`INHBA` prises isolément produisaient des estimations ponctuelles différentes (`11731496_at` seule : `HR 0.8155 [0.6474–1.0272], p = 0.0833, ΔBrier = −0.00588` ; `11746931_a_at` seule : `HR 1.0145 [0.8069–1.2754], p = 0.9019, ΔBrier = −0.00015`, toutes deux compatibles avec le nul).

L'audit purement analytique des annotations `NCBI GPL13667` ([`gpl13667_12probes_annotation_qc.json`](design_artifacts/gpl13667_12probes_annotation_qc.json), zéro survie) montre que :
- `11731496_at` est un jeu de sondes unique (`_at`) cartographié sur le transcrit RefSeq canonique `NM_002192.2` (`Ensembl ENSG00000122641`, cluster `Hs.583348.1`, `154` séquences) ;
- `11746931_a_at` est un jeu `_a_at` cartographié sur l'ancien clone `M13436.1` (`Hs.583348.2`, `5` séquences) ;
- `11760635_at` (`COL1A1`, restaurée en `v2.23.1`) ne possède aucun identifiant Ensembl (`---`) dans `GPL13667`.

**Règle prospective verrouillée avant ouverture des données** :
1. **Aucune sonde n'est jamais sélectionnée d'après sa valeur $p$ ou sa performance historique.**
2. **Assay privilégié pour H1** : quantification ARN-seq au niveau gène **`Ensembl ENSG00000122641` (`INHBA`)** en $\log_2(\text{TPM} + 1)$ (ou VST figé sur le développement), évitant l'ambiguïté inter-sondes des puces Affymetrix.
3. Si une plateforme microarray est inévitable, la règle d'agrégation (médiane des sondes uniques `_at` cartographiées sur `NM_002192` / `ENSG00000122641`) est fixée **strictement sur annotation moléculaire** avant tout accès à la survie, avec concordance technique rapportée.

---

## 4. Spécification des modèles, de la population et du plan d'analyse statistique (SAP)

| Modèle | Variables | Rôle |
|---|---|---|
| **A** | Sexe, atteinte ganglionnaire (`pN+`), catégorie tumorale (`pT3/4`), marge chirurgicale (`R1`), grade histologique (`G2`, `G3`) — codage continu avec B1 (+ âge continu si disponible des deux côtés, pré-spécifié avant verrouillage) | Référence clinique de continuité |
| **B** | **A** + **fraction stromale histologique $S_{\text{hist}}$** mesurée indépendamment de l'ARN | **Référence principale** |
| **C** | **B** + expression continue standardisée d'`INHBA` (paramètres $\mu, \sigma$ figés sur le développement) | **Modèle étudié principal** |
| **D** | **A** + indicateur ARN `COL1A1/POSTN` avec (`D+`) et sans (`D0`) `INHBA` | Pont secondaire avec B1 si les 3 gènes existent |

### Règles méthodologiques pré-spécifiées & estimand (temps zéro / traitement)
1. **Population, temps zéro ($t_0$) & rôle du traitement (distinct d'un essai d'efficacité)** :
   - PDAC canalaire réséqué de première intention confirmé par histologie (exclusion des tumeurs neuroendocrines, acinaires, IPMN non invasifs, résections `R2`, et recensement explicite des carcinomes adénosquameux et des traitements néoadjuvants). Un seul épisode index par patient.
   - **Distinction stricte de l'origine temporelle** : dans une cohorte chirurgicale standard, $t_0$ est la date de **résection chirurgicale** ; dans un essai adjuvant randomisé tel que **`PRODIGE-24 / CCTG PA6`**, la **survie depuis la randomisation** et la **survie depuis la chirurgie** ne définissent **pas le même estimand** (sélection postopératoire / temps immortel entre chirurgie et randomisation). Un **unique estimand** (`randomisation`, `chirurgie` ou `landmark` postopératoire fixe) doit donc être choisi et justifié **avant** le verrouillage.
   - **Distinction stricte du bras de traitement** : une prédiction pronostique sous une politique de soins donnée (ajustée ou stratifiée sur le bras adjuvant `gemcitabine` vs `mFOLFIRINOX`, augmentant $p$ à `10`) est **distincte** d'une question d'interaction biomarqueur × traitement (`INHBA × bras`, augmentant $p$ à `11`), qui relève d'une question de bénéfice thérapeutique exigeant un protocole et un dimensionnement dédiés.
2. **Mesure histologique indépendante ($S_{\text{hist}}$)** : unité (% d'aire stromale sur surface tumorale totale, intervalle $[0, 1]$), protocole de lecture (anatomopathologistes ou algorithme WSI figé) **en aveugle de la survie et de l'ARN**, reproductibilité inter-lecteurs (ICC ou Bland–Altman) et règle de traitement des lames non évaluables documentées avant verrouillage.
3. **Séparation stricte** : développement et évaluation externes issus de centres / études **strictement disjoints**, avec contrôle de non-recouvrement contre **toutes** les cohortes historiques (`TCGA-PAAD`, `CPTAC-3`, `E-MTAB-6134`, `GSE85916`, `GSE21501`, `GSE57495`, `GSE62452`, `GSE183795`, `GSE28735`, `GSE71729`, `GSE71989`) via [`h4_data_contract.py`](h4_data_contract.py). Transformations, centrages, coefficients $\hat{\beta}$, risque cumulé de base de Breslow $\hat{H}_0(12\text{ m})$, imputation/exclusion des manquants et algorithme figés sur le développement.
4. **Critère principal unique** : différence appariée du score de Brier pondéré pour la censure (IPCW) à 12 mois sur exactement les mêmes patients :
   $$\Delta\text{Brier}_{12\text{m}} = \text{Brier}_{12\text{m}}(C) - \text{Brier}_{12\text{m}}(B).$$
   Un $\Delta < 0$ correspond à une réduction d'erreur. Décompte obligatoire : décès $\le 12\text{ m}$, survivants $> 12\text{ m}$, censures précoces $\le 12\text{ m}$ ; convention stricte pour les ex æquo ; distribution des poids IPCW et analyse de sensibilité conditionnelle aux facteurs liés à la censure.
5. **Incertitude & critères secondaires** : bootstrap non paramétrique apparié, stratifié par centre (rééchantillonnage avec remise séparément dans chaque centre; $B = 5\,000$ tirages; graine fixe); réestimation de $\hat{G}(t)$ dans chaque tirage, modèles de développement figés, et **IC bilatéral percentile à 95 %** pour $\Delta\text{Brier}_{12\text{m}}$ (quantiles $q_{0.025}$ / $q_{0.975}$ interpolés linéairement). Cette convention est explicitement fixée dans le brouillon r4; r3 ne précisait pas le type d'intervalle. Nombre de tirages valides et échecs rapportés. Critères secondaires (ne pouvant jamais redéfinir le succès) : pente de calibration, calibration globale (`O/E` à 12 m), courbe de calibration, concordance de Harrell (`equal_profiles`), contraste `C` vs `A` et `D+` vs `A`, résultats par centre.
6. **Règle de décision, marge candidate $\delta$ & distinction précision vs puissance** :
   - **Marge candidate justifiée indépendamment de B1** : **$\delta = 0.010$** sur $\Delta\text{Brier}_{12\text{m}}$ (pour un Brier de référence $\approx 0.19$ lorsque $S(12\text{ m}) \approx 0.72$, une baisse de `0.010` correspond à un gain relatif de *Brier Skill Score* $\approx 5.3\,\%$). **Si les cliniciens ne valident pas formellement $\delta = 0.010$ avant verrouillage, ce seuil devra être retiré de la règle de décision** au profit d'une estimation continue avec IC95 %.
   - **Gain soutenu** si et seulement si $\text{IC}_{95\%,\sup}(\Delta\text{Brier}_{12\text{m}}) < -\delta$ **ET** calibration externe conforme (`O/E` $\in [0.85, 1.15]$ et pente de calibration $\in [0.80, 1.25]$).
   - **Gain minimal écarté** si $\text{IC}_{95\%,\inf}(\Delta\text{Brier}_{12\text{m}}) > -\delta$.
   - **Résultat indécis** dans l'intervalle intermédiaire ; toute détérioration ($\Delta > 0$) est rapportée intégralement.
   - **Avertissement puissance (simulations r3/r4)** : r3 employait Wald; l'audit synthétique r4 compare cette méthode à l'IC bootstrap percentile stratifié avec réestimation de $G(t)$. À la frontière `Δ_true = −0.010`, le faux succès Brier bootstrap varie de `1.6–3.5 %` selon N. Pour `Δ_true = −0.015`, la puissance bootstrap est `11.8 %` à `N=309` et `52.6 %` à `N=2 500`; pour `−0.020`, elle atteint `82.7 %` à `N=1 500`. `N_val = 350` et `750` restent des **planchers exploratoires de précision**, non une puissance suffisante. Ces simulations restent synthétiques et conditionnelles (censure indépendante, six centres équilibrés, modèle de développement figé); elles ne constituent pas un dimensionnement clinique confirmatoire.

---

## 5. Conditions bloquantes avant passage au statut « verrouillé » (et politique d'amendement)

Avant tout téléchargement de variable cible ou exécution d'analyse H1 :
1. **Nommer** les cohortes de développement ($N_{\text{dev}} \ge 560$ participants pour $p=8$, jusqu'à $769$ pour $p=11$) et de validation externe répondant explicitement aux cibles de **puissance** (et non aux seuls planchers exploratoires de précision `350`/`750` — cf. [`H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md`](H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md)), avec autorisations d'accès effectives et zéro recouvrement. Note : **`PRODIGE-24 / CCTG PA6`** (`n = 309` RNA+H&E rapportés, déjà publiée) est éligible uniquement comme **validation externe secondaire** si ces vérifications aboutissent.
2. **Valider cliniquement** $\delta$ (ou le retirer), l'**estimand** (temps zéro chirurgie vs randomisation, rôle du bras adjuvant) et les bornes de calibration.
3. **Publier** dans un commit Git distinct horodaté et taggué (`v2.24.0-protocol-locked`) le protocole finalisé, les empreintes SHA-256 des données (ou la procédure de consignation par dépositaire indépendant dès réception) et le code de contrôle H4 **avant** toute ouverture des issues de survie.
4. **Amendements** : toute modification ultérieure après verrouillage sera consignée dans une section datée *Amendements* en fin de document, sans jamais modifier rétroactivement les tags antérieurs (`v2.24.0-protocol-draft`, `v2.24.0-protocol-draft-r2`).

---

## 6. Références méthodologiques & cohortes primaires

- Puleo F. et al., *Gastroenterology* 2018 ; PMID [`30165049`](https://pubmed.ncbi.nlm.nih.gov/30165049/) (cohorte historique B1 `E-MTAB-6134`).
- Riley R. D. et al., *Statistics in Medicine* 2019 ; PMID [`30357870`](https://pubmed.ncbi.nlm.nih.gov/30357870/) (développement de modèles de prédiction survie — formule du nombre total de participants $n$).
- Riley R. D. et al., *Statistics in Medicine* 2022 ; DOI `10.1002/sim.9275`, PMID [`34915593`](https://pubmed.ncbi.nlm.nih.gov/34915593/) (principes de précision pour la validation externe de modèles de survie).
- GemPred / PRODIGE-24, *Journal of Clinical Oncology* 2024 ; PMID [`37963313`](https://pubmed.ncbi.nlm.nih.gov/37963313/) (`350` spécimens FFPE RNA-seq : `167` gemcitabine, `183` mFOLFIRINOX).
- PANCpAInt / PRODIGE-24, *Journal of Clinical Oncology* 2026 ; DOI `10.1200/JCO-26-00327`, PMID [`42507965`](https://pubmed.ncbi.nlm.nih.gov/42507965/) (`313` H&E évaluables, `309` RNA+H&E).
- Collins G. S. et al., **TRIPOD+AI**, *BMJ* 2024 ; DOI [`10.1136/bmj-2023-078378`](https://www.bmj.com/lookup/doi/10.1136/bmj-2023-078378).
- Collins G. S. et al., *Evaluation of clinical prediction models*, *BMJ* 2024 ; DOI [`10.1136/bmj-2023-074820`](https://www.bmj.com/content/384/bmj-2023-074820).
