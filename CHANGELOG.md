# Changelog

## v2.18.0 — 2026-12-31

### Ajouts
- Volet A1 : analyse PhysioNet BIDMC (21 séries ICU, PPG/ECG/RESP/HR).
- Volet A2 : benchmark synthétique contrôlé (30 répétitions, n=250) avec baselines.
- Volet B : module omique invariant par permutation (`tlog_omics_invariant.py`).
- Détection automatique de tri décroissant sur GSE71989.
- Réévaluation GSE75741 (WDR77/PRMT5) en mode invariant.
- Tests unitaires (8/8 OK) et script `reproduce.py`.

### Corrections
- Abandon du lag-1 et τ sur profils ordonnés (artefact).
- Métriques invariantes stables à 7e-15 sous permutation.

### Limites documentées
- Pas de gain prédictif démontré vs baselines simples (AUC 0.80–1.00).
- GSE75741 est une lignée sein (MDA-MB-231), non PDAC.
- Cascades non applicables sur profils ordonnés.
