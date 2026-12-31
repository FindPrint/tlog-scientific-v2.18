# Changelog — T_log Scientific Pipeline

## [2.19.0] — 2026-12-31
### Ajouté
- **Workflow CI GitHub Actions** (`.github/workflows/ci.yml`) : exécution automatique de `python reproduce.py` et `sha256sum -c SHA256SUMS.txt` sur `push`/`pull_request`.
- **Manifeste et téléchargement des données** : `data/DATA_MANIFEST.json` (DOI, licences, SHA-256 exacts) et `data/download_data.py`.
- **Élargissement PhysioNet BIDMC** : passage de 6 à **12 patients réels** à 1 Hz (`bidmc_01`–`bidmc_12`) et de 3 à **6 patients** avec formes d'ondes 12,5 Hz (`bidmc_01`–`bidmc_06`), soit **42 séries réelles** analysées.
- **Module d'ablation Leave-One-Patient-Out** (`src/tlog_ablation_lopo.py`) : pré-blanchiment AR(1), filtre de stationnarité, régression logistique L2 pure NumPy/SciPy, bootstrap apparié par patient (`B = 500`) et test du ΔAUC net.
- Suite de tests étendue à **10/10 OK** (ajout des tests de pré-blanchiment AR(1) et LOPO).

### Corrigé
- Correction du cas limite série constante (`bidmc_07` et `bidmc_09`, canal `RESP_1Hz`) dans `src/tlog_longitudinal.py` : `c4` renvoie désormais `0.0` (et non `NaN`) lorsque l'écart-type est nul. **0 `NaN`** dans tous les résultats exportés.

## [2.18.0] — 2026-12-31
- Création du pipeline reproductible initial : Volet A (PhysioNet BIDMC 6 patients + synthétique calibré) et Volet B (`src/tlog_omics_invariant.py`).
