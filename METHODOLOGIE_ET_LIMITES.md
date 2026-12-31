# Méthodologie et limites scientifiques (v2.18.0)

Ce document applique une séparation stricte entre trois niveaux de preuve.

## 1. Ce qui est démontré numériquement (reproductible par `python3 reproduce.py`)
- Les métriques de `src/tlog_omics_invariant.py` sont **invariantes par permutation des lignes** (écart numérique max `<= 1e-14` vérifié par test unitaire sur `GSE71989`).
- Le fichier `GSE71989` (`gene_diff_ranked_with_symbols.csv`) est **strictement trié en ordre décroissant** (`monotonic_step_fraction = 1,0`), ce qui produit un artefact `lag-1 = 0,999982` disparaissant après mélange (`0,000295`).
- Sur `GSE75741` (MDA-MB-231, sein), l'écart de variance entre `pre` et `post` est modeste mais reproductible et invariant d'ordre (**WDR77 KD : −4,97 %** ; **PRMT5 KD : +4,58 %**, $p_{\text{perm,var}} = 0,005$). À l'inverse, l'amplitude spectaculaire de $\Delta \log \tau$ (`−0,293` vs `+1,482`) provient d'un artefact d'ordre des lignes amplifié par l'estimateur $\tau$.
- Sur les vraies séries physiologiques **PhysioNet BIDMC v1.0.0**, la garde de stationnarité détecte correctement la non-stationnarité sur `RESP_1Hz` (66,7 %) et `HR_1Hz` (33,3 %), tandis que la métrique `C8` identifie la structure non linéaire des ondes pulsatiles `PLETH` (66,7 %).

## 2. Ce qui reste une hypothèse testable (non prouvée ici)
- Que le déplacement du Vecteur de Tension `C1–C8` sur de vraies séries temporelles cliniques (ECG, CGM, EEG, suivi longitudinal `ctDNA`) apporte un gain prédictif **supérieur** aux baselines simples (`lag-1`, variance, entropie spectrale, `CUSUM`) dans une cohorte prospective.
- Que l'effet transcriptionnel observé sur `WDR77`/`PRMT5` dans une lignée mammaire (`MDA-MB-231`) se transpose directement à une lignée PDAC `MTAP`-délétée (qui nécessite une validation expérimentale *in vitro* dédiée).

## 3. Ce qui n'est PAS démontré
- Aucune prédiction clinique hors-échantillon ni aucun diagnostic médical n'est démontré par ce dépôt.
- Aucun remède thérapeutique nouveau n'est découvert ou validé par T_log seul.
- Les résultats du **Volet A2** reposent sur des séries **synthétiques calibrées**, jamais sur des dossiers patients réels.
