# T_log Scientific Pipeline — v2.18.0

Dépôt scientifique reproductible audite et restructure pour l'évaluation rigoureuse du cadre **T_log** (classes C1–C8, métrique invariante C7/C8) sur :
- **Volet A1 — Séries temporelles physiologiques réelles publiques** : cohorte *PhysioNet BIDMC PPG and Respiration Dataset v1.0.0* (DOI `10.13026/C2208R`, licence **ODC-By 1.0**, signaux ECG/PPG/RESP et paramètres cliniques 1 Hz).
- **Volet A2 — Benchmark longitudinal multi-maladies** : 7 modèles dynamiques explicitement étiquetés **`SYNTHETIQUE_CALIBRE_NON_CLINIQUE`** comparés à des baselines classiques (`lag-1`, entropie spectrale, `CUSUM`).
- **Volet B — Module omique strictement invariant par permutation** (`src/tlog_omics_invariant.py`) : réévaluation propre de `GSE71989` (PDAC) et `GSE75741` (WDR77/PRMT5 KD, lignée sein **MDA-MB-231** et **non** PDAC), côte à côte avec les anciens calculs sensibles à l'ordre.

> **Avertissement scientifique** : Ce dépôt est un outil de recherche méthodologique et statistique. Il ne constitue ni un diagnostic, ni une recommandation médicale, ni la découverte d'un remède clinique prouvé.

## Reproduire en 1 commande

```bash
python3 -m pip install -r requirements.txt
python3 reproduce.py
```

Le script exécute le pipeline complet (`src/run_all.py`, ~16 s) puis la suite de tests automatisés (`tests/`, **8/8 OK**).

## Résultats clés (v2.18.0)

| Volet | Jeu de données | Observation principale vérifiée |
|---|---|---|
| **A1 (Réel)** | PhysioNet BIDMC (`21` séries ICU) | `PLETH` (PPG 12,5 Hz) : C8 significatif dans **66,7 %** des cas (onde pulsatile non linéaire) ; `RESP_1Hz` : alerte non-stationnarité sur **66,7 %** (`CUSUM` moy. `4,005`), confirmant la nécessité de la garde de stationnarité avant C8. |
| **A2 (Synthétique)** | 7 régimes calibrés (`n_rep = 30`) | Contrôle sain AR(1) : faux positifs C8 = **0,0 %** (C7 = 36,7 %). Déterministes non linéaires : C8 = **100,0 %** (logistique) et **90,0 %** (oscillateur cardiaque). Les baselines simples (`lag-1`, entropie spectrale, `CUSUM`) atteignent déjà une AUC de `0,80–1,00`. |
| **B (`GSE71989`)** | PDAC (`54 675` sondes) | Détection automatique du **tri décroissant** (`lag-1` passe de `0,999982` à `0,000295` après mélange ; $\tau$ de `883,24` à `1,00`). Les métriques invariantes sont stables à `7,1e-15`. |
| **B (`GSE75741`)** | WDR77 / PRMT5 KD (MDA-MB-231, sein) | L'ancien $\Delta \log \tau$ (`−0,293` vs `+1,482`) amplifie un écart de `lag-1` de `+0,0042`. En mode invariant : variation de variance de **−4,97 %** (WDR77) et **+4,58 %** (PRMT5), `p = 0,005` (permutation). |

## Structure

```
src/                  Code (longitudinal + omique invariant)
tests/                Tests unitaires (8/8 OK)
data/                Données brutes et séries
results/              Sorties du pipeline
reports/              Rapport complet
reproduce.py          Point d'entrée unique
```

## Vérification

```bash
sha256sum -c SHA256SUMS.txt
python3 -m pytest tests/ -q
```

## Licence des données

PhysioNet BIDMC : ODC-By 1.0. Voir `data/raw_physionet_bidmc/SOURCE_ET_LICENCE.md`.
