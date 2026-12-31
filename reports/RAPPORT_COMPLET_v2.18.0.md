# Rapport scientifique complet — T_log v2.18.0

**Date** : 31 décembre 2026 | **Graine aléatoire** : `20261231` | **Tests** : `8/8 OK`

## 1. Volet A1 — Vraies séries physiologiques publiques (PhysioNet BIDMC v1.0.0)
Source vérifiée : `https://physionet.org/content/bidmc/1.0.0/` (DOI `10.13026/C2208R`, licence **ODC-By 1.0**).
21 segments réels ont été évalués avec la métrique invariante C7/C8 ($N_{\text{null}} = 49$, covariance bloc-diagonale rétractée $\lambda = 0{,}20$, LOO) et comparés aux baselines classiques (entropie spectrale normalisée, statistique de rupture `CUSUM` max).

| Canal réel BIDMC | $n$ séries | C7 sig. (%) | C8 sig. (%) | Non-stat. flag (%) | $d_{M,C7}$ moy. | $d_{M,C8}$ moy. | Entropie spectrale | `CUSUM` max |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `PLETH` (12,5 Hz) | 3 | 0,0 % | **66,7 %** | 0,0 % | 2,480 | 3,457 | 0,461 | 0,627 |
| `II` ECG (12,5 Hz) | 3 | 66,7 % | 33,3 % | 0,0 % | 2,907 | 1,948 | 0,791 | 0,674 |
| `RESP` (12,5 Hz) | 3 | 66,7 % | 33,3 % | 0,0 % | 3,241 | 2,903 | 0,375 | 1,171 |
| `HR_1Hz` | 6 | 100,0 % | 33,3 % | 33,3 % | 3,131 | 2,723 | 0,596 | 3,162 |
| `RESP_1Hz` | 6 | 66,7 % | 50,0 % | **66,7 %** | 3,118 | 2,946 | 0,547 | **4,005** |

Les valeurs détaillées par patient (`bidmc_01` à `bidmc_06`) figurent dans `results/voletA_physionet_bidmc_reel.csv`.

## 2. Volet A2 — Benchmark contrôlé multi-maladies (`SYNTHETIQUE_CALIBRE_NON_CLINIQUE`)
Les taux de détection ($n_{\text{rep}} = 30$, $n = 250$, $\alpha = 0,05$) et les AUC des baselines scalaires contre le contrôle sain AR(1) ($\phi = 0,60$) figurent dans `results/voletA_synthetique_multimaladies.csv`.
- Contrôle négatif AR(1) sain : C8 = **0,0 %** (C7 = 36,7 %, `non_stat_flag` = 0,0 %).
- PDAC (CSD) : C7 = **96,7 %**, `AUC lag-1` = **1,000**, `AUC entropie spectrale` = **0,994**, `AUC CUSUM` = **0,940**.
- Cancer du sein (GARCH(1,1)) : C8 = **23,3 %** (sensibilité limitée sur bursts stochastiques).
- Cancer colorectal (logistique chaotique) : C8 = **100,0 %** ; arythmie cardiaque asymétrique : C8 = **90,0 %**.
- Épilepsie pré-ictale : C7 = **96,7 %**, `non_stat_flag` = **100,0 %**.
- Diabète (dérive non stationnaire) : C7 = **83,3 %**, `non_stat_flag` = **73,3 %**, C8 = 6,7 %.

## 3. Volet B — Comparatif ancien (sensible à l'ordre) vs nouveau (invariant par permutation)
- **`GSE71989` (PDAC, `54 675` sondes)** : tri décroissant détecté automatiquement (`is_sorted = true`). Ancien `lag-1 = 0,999982` ($\tau = 883,24$) vs mélangé `0,000295` ($\tau = 1,00$). Nouveau résumé invariant : moyenne `0,0245`, écart-type `0,7204`, médiane `−0,1277`, IQR `0,7630`, asymétrie `+0,7683`, kurtosis `+6,3007`, entropie normalisée `0,6072` (`max_abs_diff = 7,11e-15`).
- **`GSE75741` (sein MDA-MB-231 — NON PDAC, `27 710` gènes)** : corrélation inter-témoins `wdr77_pre` vs `prmt5_pre` = **`0,0309`** (fichiers non alignés).
  - **WDR77 KD** : ancien `Δ lag-1 = −0,01818`, `Δ log τ = −0,2931` → nouveau invariant : variance **`−4,97 %`**, ratio IQR `0,9726`, `Δ entropie = +0,02191`, `EMD = 0,0685`, `6,96 %` gènes `|Δ|>1`, $p_{\text{perm,var}} = 0,005$.
  - **PRMT5 KD** : ancien `Δ lag-1 = +0,00416`, `Δ log τ = +1,4822` → nouveau invariant : variance **`+4,58 %`**, ratio IQR `1,0532`, `Δ entropie = +0,01210`, `EMD = 0,0615`, `3,90 %` gènes `|Δ|>1`, $p_{\text{perm,var}} = 0,005$.
