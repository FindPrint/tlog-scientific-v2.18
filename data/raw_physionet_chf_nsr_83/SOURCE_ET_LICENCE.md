# Sources et licences — Cohorte externe de réplication cardiologique (`N = 83` patients réels, PhysioNet)

Ce répertoire contient les tranches déterministes de 2 000 intervalles RR physiologiques (`0.25–2.50 s`, extraites à l'index `[10000:12000]` via `wfdb.rdann`) des **83 patients humains réels** de deux bases ouvertes PhysioNet vérifiées bit-à-bit contre les `SHA256SUMS.txt` officiels :

1. **PhysioNet Congestive Heart Failure RR Interval Database (`chf2db` v1.0.0)** — **`29` patients CHF (NYHA I–III)**
   - DOI : `10.13026/C29G60` | URL : https://physionet.org/content/chf2db/1.0.0/ | Licence : ODC-By 1.0
2. **PhysioNet Normal Sinus Rhythm RR Interval Database (`nsr2db` v1.0.0)** — **`54` sujets sains NSR**
   - DOI : `10.13026/C2S881` | URL : https://physionet.org/content/nsr2db/1.0.0/ | Licence : ODC-By 1.0

Toutes les empreintes SHA-256 des fichiers `.ecg` et `.hea` originaux vérifiés lors du téléchargement sont archivées dans `SHA256SUMS_PHYSIONET_RAW.txt` et la provenance par patient dans `MANIFEST_SLICES.csv`.
