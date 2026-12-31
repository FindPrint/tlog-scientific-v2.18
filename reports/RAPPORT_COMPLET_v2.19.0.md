# Rapport scientifique complet — T_log v2.19.0

**Date** : 31 décembre 2026 | **Graine aléatoire** : `20261231` | **Tests** : `10/10 OK` | **NaN** : `0`

## 1. Volet A1 — PhysioNet BIDMC élargi (42 séries réelles, DOI `10.13026/C2208R`, ODC-By 1.0)

| Canal réel BIDMC | $n$ séries | C7 sig. (%) | C8 sig. (%) | Non-stat. (%) | $d_{M,C7}$ moy. | $d_{M,C8}$ moy. | Entropie spectrale | `CUSUM` max |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `PLETH` (12,5 Hz) | 6 | 16,7 % | **50,0 %** | 0,0 % | 2,539 | 3,116 | 0,419 | 0,704 |
| `II` ECG (12,5 Hz) | 6 | 50,0 % | 33,3 % | 0,0 % | 2,745 | 2,418 | 0,800 | 0,682 |
| `RESP` (12,5 Hz) | 6 | 66,7 % | 16,7 % | 0,0 % | 2,925 | 2,754 | 0,412 | 1,362 |
| `HR_1Hz` | 12 | 83,3 % | 33,3 % | **58,3 %** | 3,218 | 2,828 | 0,586 | 3,196 |
| `RESP_1Hz` | 12 | 75,0 % | 66,7 % | **66,7 %** | 3,827 | 2,678 | 0,450 | 3,102 |

## 2. Volet A2 — Ablation Leave-One-Patient-Out (LOPO) et pré-blanchiment AR(1)

| Tâche réelle | Signal | Seg. / Pat. | `C7/C8` seul | Baselines seules | Combiné | ΔAUC net [IC95 %] | $p_{\text{boot}}$ | Non-stat. raw → pw | Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `PLETH` vs `ECG II` | Brut | 24 / 6 | 0,5486 | 0,9097 | 0,9236 | +0,0139 [0,0000 ; 0,0417] | 0,784 | 0,0 % → 4,2 % | `GAIN_NUMERIQUE_NON_SIGNIFICATIF` |
| `PLETH` vs `ECG II` | Pré-blanchi AR(1) | 24 / 6 | **0,7222** | 0,9097 | 0,9236 | +0,0139 [0,0000 ; 0,0417] | 0,784 | 0,0 % → 4,2 % | `GAIN_NUMERIQUE_NON_SIGNIFICATIF` |
| `HR` vs `RESP` 1 Hz | Brut | 24 / 12 | 0,2569 | 0,5764 | 0,5625 | −0,0139 [−0,1944 ; 0,1009] | 0,748 | 62,5 % → 29,2 % | `AUCUN_GAIN_AJOUTE_PAR_C7_C8` |
| `HR` vs `RESP` 1 Hz | Pré-blanchi AR(1) | 24 / 12 | **0,6736** | 0,5764 | 0,6458 | +0,0694 [−0,0556 ; 0,2292] | 0,352 | 62,5 % → 29,2 % | `GAIN_NUMERIQUE_NON_SIGNIFICATIF` |

**Conclusion honnête** :
1. **L'apport technique le plus solide de v2.19.0 est le pré-blanchiment AR(1)**, qui corrige la sensibilité aux tendances/autocorrélations lentes et fait bondir l'AUC de `C7/C8` seul de `+0,1736` (`PLETH` vs `ECG II`) et `+0,4167` (`HR` vs `RESP`).
2. **En revanche, le ΔAUC net apporté par `C7/C8` en plus des baselines simples reste statistiquement non significatif** sur ces 6 à 12 patients (`p = 0,784` et `p = 0,352`). Un banc prospectif à plus large cohorte (≥ 50 patients) reste requis avant toute revendication de supériorité prédictive.

## 3. Volet B — Omique invariant par permutation (inchangé, vérifié)
Voir `results/voletB_omique_comparatif_ancien_vs_invariant.csv` :
- `GSE71989` (PDAC, tri décroissant détecté) : `lag-1` `0,999982 → 0,000295` après mélange ; invariance vérifiée (`max_abs_diff = 7,11e-15`).
- `GSE75741` (MDA-MB-231, sein) : WDR77 KD variance `−4,97 %`, PRMT5 KD variance `+4,58 %` ($p_{\text{perm,var}} = 0,005$).
