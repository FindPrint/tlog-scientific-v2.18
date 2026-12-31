# T_log Scientific Pipeline — v2.19.0

[![CI Reproducible Pipeline](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml/badge.svg)](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml)

Dépôt scientifique reproductible dédié à l'audit rigoureux du cadre **T_log** (classes C1–C8, métrique invariante C7/C8), à son évaluation sur de vraies séries physiologiques publiques et à la réévaluation omique invariante par permutation.

- **Dépôt principal** : `https://github.com/FindPrint/tlog-scientific-v2.18`
- **Archive théorique intacte associée** : `https://github.com/FindPrint/theoreme-tlog-archive`

> **Avertissement scientifique** : Ce dépôt est un outil de recherche méthodologique et statistique. Il ne constitue ni un diagnostic, ni une recommandation médicale, ni la découverte d'un remède clinique prouvé.

## Reproduire en 1 commande (CI & local)

```bash
python3 -m pip install -r requirements.txt
python3 reproduce.py
sha256sum -c SHA256SUMS.txt
```

Le pipeline complet (`src/run_all.py`, ~24 s) puis la suite de tests automatisés (`tests/`, **10/10 OK**) s'exécutent automatiquement à chaque `push` / `pull_request` via `.github/workflows/ci.yml`.

## Nouveautés et résultats clés (v2.19.0)

### Volet A — PhysioNet BIDMC élargi (12 patients réels, ODC-By 1.0) & ablation LOPO
L'ablation stricte **Leave-One-Patient-Out (LOPO)** montre que le pré-blanchiment AR(1) améliore clairement C7/C8 seul, mais le gain net combiné reste non significatif sur cet effectif.

| Tâche | Signal | C7/C8 seul | Baselines | Combiné | ΔAUC net | p | Verdict |
|---|---|---:|---:|---:|---:|---:|---|
| PLETH vs ECG II (pré-blanchi) | 6 patients | 0,7222 | 0,9097 | 0,9236 | +0,0139 | 0,784 | Gain non significatif |
| HR vs RESP 1 Hz (pré-blanchi) | 12 patients | 0,6736 | 0,5764 | 0,6458 | +0,0694 | 0,352 | Gain non significatif |

**Conclusion honnête** : le pré-blanchiment AR(1) aide C7/C8 et réduit les alertes de non-stationnarité, mais aucun gain prédictif significatif ne dépasse encore les baselines scalaires simples.

### Volet B — Module omique invariant (inchangé)
- GSE71989 : tri décroissant détecté (lag-1 0,999982 → 0,000295 après mélange).
- GSE75741 (sein, non PDAC) : variance −4,97 % (WDR77) vs +4,58 % (PRMT5), p = 0,005.
