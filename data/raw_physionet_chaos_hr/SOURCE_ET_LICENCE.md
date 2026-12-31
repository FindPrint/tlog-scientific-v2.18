# PhysioNet — Is the Normal Heart Rate Chaotic? (`chaos-heart-rate` v1.0.0)

- **URL** : https://physionet.org/content/chaos-heart-rate/1.0.0/
- **Licence** : Open Database License (ODbL v1.0)
- **Cohorte** : 15 sujets humains réels — 5 Rythmes Sinusaux Normaux (`n1`–`n5`, `nsrdb`), 5 Insuffisances Cardiaques Congestives (`c1`–`c5`, `chfdb`), 5 Fibrillations Auriculaires (`a1`–`a5`, `ltafdb`).
- **Extraction déterministe** : Les 15 fichiers bruts (26 Mo au total) ont été vérifiés contre `SHA256SUMS_PHYSIONET_RAW.txt` puis découpés de façon déterministe sur la tranche `[10000:12000]` (2 000 battements consécutifs par patient, empreintes SHA-256 des sources dans `MANIFEST_SLICES.csv`).
