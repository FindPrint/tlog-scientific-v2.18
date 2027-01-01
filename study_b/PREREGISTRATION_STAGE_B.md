# Protocole Préenregistré — Étape B (`v2.23.0` / Études de spécificité & test direct du flot $T_{\log}$)

**Date de verrouillage du protocole** : `2026-12-31` (verrouillé **avant** le téléchargement des matrices d'expression `ProcessedExpression.tsv` d'`E-MTAB-6134` et des séries battement-à-battement `.atr`/`.dat` de `ltstdb` et `autonomic-aging-cardiovascular`).
**Engagement de non-réutilisation** : Aucune des cohortes retenues ci-dessous (`E-MTAB-6134`, `PhysioNet ltstdb`, `PhysioNet autonomic-aging-cardiovascular`) n'apparaît dans `tlog-scientific-v2.18` (`v2.18–v2.22.0`), `theoreme-tlog-archive`, ni dans les anciens dépôts `tlogNext-*` / `TLog-*`.

---

## B1. Étude pancréatique — Spécificité d'`INHBA` au-delà de l'histologie, du stade et du stroma indépendant (`E-MTAB-6134`, $N = 309$)

### Question de recherche
Parmi des patients adultes atteints d'**adénocarcinome canalaire pancréatique (PDAC) réséqué confirmé**, l'expression tumorale de base d'`INHBA` améliore-t-elle la prédiction de survie à 12 mois ou la stratification pronostique **au-delà des covariables pathologiques de routine et de mesures indépendantes de contenu stromal / cellularité tumorale** ? *(Aucune estimation d'effet thérapeutique n'est revendiquée ni testable dans cette cohorte observationnelle.)*

### Règles gelées avant calcul
1. **Source & vérification cryptographique** : BioStudies / ArrayExpress **`E-MTAB-6134`** (Puleo et al., *Gastroenterology* 2018 ; `309` patients consécutifs multicentriques, puce `A-GEOD-13667` / `GPL13667`) + annotation officielle NCBI `GPL13667.annot.gz` (seuls les appariements exacts de symbole `Gene Symbol` pour `INHBA`, `COL1A1`, `POSTN` sont extraits ; agrégation intra-échantillon par **médiane des sondes**, sans sélection sur la survie).
2. **Population éligible et flux d'exclusion** :
   - Inclusion : `disease == "pancreatic ductal adenocarcinoma"`, `os.delay > 0` mois, `os.event in {0, 1}`, centre clinique renseigné, stade `TNM` (`T`, `N`), marge de résection (`R0`/`R1`), grade histologique (`G1`/`G2`/`G3`) et `sex` disponibles. Toutes les exclusions sont publiées dans un diagramme de flux agrégé.
   - Note de schéma documentée avant inspection : le fichier `E-MTAB-6134.sdrf.txt` ne contient pas l'âge numérique du patient (seulement `adult` et l'âge du bloc FFPE) ; la baseline clinique préspécifiée n'inclut donc pas l'âge numérique.
3. **Référence clinique & mesures indépendantes du tissu (strictement sans `INHBA`)** :
   - **Référence clinique `M0`** : `male + node_pos (N1 vs N0) + stage_T3 (T3 vs T1/T2) + margin_R1 (R1 vs R0) + grade_G2 + grade_G3`.
   - **Référence stromale ARN indépendante `M1`** : `M0 + stroma_col1a1_postn_z` où `stroma_col1a1_postn = 0.5 * (z_COL1A1 + z_POSTN)` (excluant strictement `INHBA`, centré-réduit sur les centres de développement uniquement).
   - **Référence orthogonale ADN/histologie `M2`** : `M1 + average_vaf_z + is_stromal_wholetumclass` (`Desmoplastic` ou `StromaActivated`, sous-groupe avec `average vaf` renseigné).
4. **Séparation multicentrique stricte (zéro fuite)** :
   - **Développement (3 centres français)** : `Saint Antoine` + `Pitie Salpetriere` + `Ambroise Pare`. Centrage/réduction (`mean`, `sd`), coefficients Cox (Efron) et aléa de base de Breslow $H_0(t)$ sont estimés et **figés** uniquement sur ces 3 centres.
   - **Cohorte externe réservée (1 pays/centre entier gelé)** : **`Belgium`**, jamais utilisée lors de l'ajustement ni du scaling.
5. **Critère primaire et critères secondaires** :
   - **Critère primaire (unique test confirmatoire)** : différence appariée du score de **Brier IPCW à 12 mois** (`ΔBrier_12m = Brier(M1 + INHBA) − Brier(M1)`) sur le centre réservé `Belgium` (négatif = amélioration), avec IC 95 % par **bootstrap apparié sur les patients** ($5\,000$ tirages, `seed = 20261231`).
   - **Critères secondaires / diagnostiques** : changement de concordance de Harrell (`ΔC`), calibration à 12 mois (*calibration-in-the-large* vs Kaplan-Meier externe et pente de calibration linéaire), HR multivarié d'`INHBA` par écart-type dans chaque modèle (`M0`, `M1`, `M2`), hétérogénéité inter-centres sur les 4 centres (Cochran $Q$, $I^2$, $p_{\text{het}}$), et critère secondaire `DFS` (`dfs.delay`, `dfs.event`).
6. **Critère d'arrêt** : si l'IC 95 % de `ΔBrier_12m` sur `Belgium` inclut $0$ (ou dégrade la prédiction), ou si l'association ajustée dans `M1`/`M2` est non significative, conclure que l'utilité prédictive clinique incrémentale d'`INHBA` au-delà du stade et du stroma n'est **pas démontrée**, et publier intégralement.

---

## B2. Test direct hors-échantillon du flot différentiel $T_{\log}$ & contrôle matériel (`PhysioNet ltstdb` + `autonomic-aging-cardiovascular`)

### Question de recherche
Sur des enregistrements physiologiques **réellement répétés et horodatés** dans un matériel d'acquisition homogène, l'équation différentielle du flot $T_{\log}$ ($\frac{du}{d\ln b} = s(R - D)u - a u^2$) prédit-elle hors-échantillon l'évolution d'un observable dynamique borné $u(b)$ vers de plus grandes échelles $b_{\text{hold}}$ ou vers un suivi ultérieur horodaté $T_1$, **mieux qu'une tendance empirique libre et qu'une référence clinique/constante**, sans réagir à un simple changement de capteur sur sujets sains appariés ?

### Règles gelées avant calcul
1. **Cohortes vierges & déduplication patient** :
   - **Étude principale (`ltstdb v1.0.0`)** : premier enregistrement (`*1`) de chacun des **`80` patients uniques** (`sXYYY`, résolution uniforme `250 Hz`), annotations `.atr` vérifiées par `SHA256SUMS.txt`. Extraction des intervalles RR normaux propres (`N`, $0.30 \le \text{RR} \le 2.00\text{ s}$) dans deux époques horodatées non chevauchantes : **$T_0$ = heures `0–2`** et **$T_1$ = heures `4–6`** (exclusion documentée si $< 2\,000$ battements propres dans $T_0$ ou $T_1$).
   - **Contrôle négatif matériel pur (`autonomic-aging-cardiovascular v1.0.0`)** : `15` hommes sains `Device == 0` vs `15` hommes sains `Device == 1` appariés strictement sur `Age_group == 2`, `Length == 15 min`, `BMI in [21, 27]` (`1000 Hz`). Même physiologie de repos, **seul le matériel diffère**.
2. **Grille d'échelles, observable $u(b)$ et estimateur $D$ figés a priori** :
   - Grille d'échelles en agrégation temporelle non chevauchante : $b \in \{2, 4, 8, 16, 32, 64\}$ battements consécutifs.
     - **Échelles d'ajustement** : $b_{\text{fit}} = \{2, 4, 8, 16\}$.
     - **Échelles cibles réservées hors-échantillon** : $b_{\text{hold}} = \{32, 64\}$.
   - **Observable positif borné $u(b)$** : dispersion relative des différences successives de la série moyennée par blocs de taille $b$, normalisée par l'écart-type à l'échelle de base ($b=1$) :
     $$u(b) = \frac{\operatorname{SD}(\Delta \overline{\text{RR}}^{(b)})}{\operatorname{SD}(\text{RR}_{b=1}) + 10^{-6}} > 0$$
   - **Dimension $D$ sur $T_0$** : $D_i = \text{Higuchi\_FD}(\text{RR}_{i, T_0})$ du Monolithe 2.17.0, calculée uniquement sur les échelles fines de $T_0$.
3. **Séparation développement / site externe & comparaison sur observations identiques** :
   - **Développement** : sous-cohortes 2 dérivations **`s2*`** ($N \le 65$ patients) pour apprendre les paramètres globaux $(s, R, a)$ du flot de Bernoulli (stabilisé par `expm1`, à partir de $u_0 = u(16)$, $b_0 = 16$).
   - **Test externe réservé** : site / configuration 3 dérivations **`s3*`** ($N \le 15$ patients) évalué **sans réajustement** (+ validation croisée 5-fold par patient sur tout `ltstdb` pour la précision statistique et erreur appariée).
   - **Comparateurs obligatoires sur les mêmes observations $(b_{\text{hold}} \in \{32, 64\})$** :
     1. *Persistance constante* : $\hat{u}_{\text{const}}(b) = u(16)$ ;
     2. *Référence clinique* : modèle linéaire ajusté sur $(age, sex, u(16))$ ;
     3. *Tendance empirique libre* : extrapolation par régression log-linéaire individuelle (avec régularisation vers la pente moyenne de développement sur $b \in \{2, 4, 8, 16\}$) ;
     4. *Flot de Bernoulli $T_{\log}$* prédisant $\hat{u}_{\text{flow}}(b \mid D_i, u_i(16))$ ;
     5. *Test temporel horodaté $T_0 \to T_1$* : prédiction de l'état à 4–6 h depuis 0–2 h et discrimination des enregistrements ischémiques vs non-ischémiques ajustée sur âge et sexe.
4. **Critères d'évaluation et d'échec** :
   - **Critère primaire** : différence appariée de **RMSE hors-échantillon** (`ΔRMSE = RMSE(Flot_Tlog) − RMSE(Tendance_empirique)`) sur les échelles réservées $b \in \{32, 64\}$ (IC 95 % par bootstrap sur les patients, $5\,000$ tirages) + décomposition par site (`s2*` vs `s3*`).
   - **Critère d'échec explicite** : déclarer un échec prédictif si le flot $T_{\log}$ n'améliore pas significativement la RMSE hors-échantillon face aux comparateurs plus simples (IC 95 % contenant $0$), s'il échoue sur le site `s3*`, ou si le contrôle matériel pur (`Device 0 vs Device 1` dans `autonomic-aging-cardiovascular`) présente une AUC $> 0.70$ indiquant un biais instrumental.
