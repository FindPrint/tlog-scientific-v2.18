# Source et licence — PhysioNet BIDMC PPG and Respiration Dataset (v1.0.0)

- **Source officielle** : PhysioNet, *BIDMC PPG and Respiration Dataset*, version `1.0.0` (`https://physionet.org/content/bidmc/1.0.0/`)
- **DOI** : `10.13026/C2208R`
- **Licence** : Open Data Commons Attribution License v1.0 (**ODC-By 1.0**) — libre utilisation et redistribution avec attribution.
- **Contenu inclus dans ce dépôt (élargi depuis v2.19.0)** :
  - `bidmc_01` à `bidmc_12` : fichiers `Numerics.csv` complets (1 Hz : `HR`, `PULSE`, `RESP`, `SpO2`) et métadonnées `Fix.txt` (12 patients ICU réels).
  - `bidmc_01` à `bidmc_06` : sous-échantillonnage déterministe à **12,5 Hz** (1 point sur 10, 4 000 premiers points = 320 s) des signaux bruts `Signals.csv` (125 Hz : `RESP`, `PLETH`, `II`, `V`, `AVR`, et `CVP` pour `bidmc_03`) — 6 patients réels.
- **Référence à citer** : Pimentel M. A. F. et al. (2017), *Toward a Robust Estimation of Respiratory Rate From Pulse Oximeters*, IEEE Trans. Biomed. Eng., 64(8), 1914–1923.
- **Avertissement** : Données publiques dé-identifiées de recherche (issues de MIMIC II). Ne constituent pas un dispositif médical ni un outil de diagnostic.
