#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Suite de tests automatisés v2.23.0 (Révision scientifique auditée + Étape B préenregistrée) :
- Invariance exacte par permutation des lignes omiques (<= 1e-10)
- Garde de tri monotone simple (GSE71989) et apparié |post - pre| (GSE75741)
- Biologie GSE71989 PDAC (INHBA #1 sur-exprimé)
- Garde de stationnarité, pré-blanchiment AR(1), AUC signée sans pliage optimiste, LOPO CV
- Pont direct Monolithe 2.17.0 (--theoreme-tlog, --ancres, équivalence exacte < 1e-12)
- Volet A5 + A5d : Banc non linéaire 4 bras + FDR BH (m=10) + réplication externe cardiologique (N=83)
- Volet C2 : Survie via `Monolithe 2.17.0 --survie` (4 TCGA N=755 + CPTAC-3 PDAC externe N=134, FDR BH + méta-analyse N=304) + audit 3D PDB
- Intégrité et zéro NaN sur tous les résultats exportés (Volets 0, A1–A5d, B, C, C2)
"""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from tlog_omics_invariant import (
    detect_monotonic_sort,
    detect_paired_diff_sort,
    verify_permutation_invariance,
    analyze_unpaired_omics,
    analyze_gse71989_biology,
)
from tlog_longitudinal import (
    evaluate_c7_c8_loo,
    spectral_entropy,
    cusum_max_stat,
    stationarity_guard,
    tlog_features_6,
    auc_mann_whitney_signed,
)
from tlog_ablation_lopo import ar1_prewhiten, lopo_cv_auc, roc_auc_score_exact


class TestOmicsGuardsAndInvariance(unittest.TestCase):
    def test_permutation_invariance_exact(self):
        rng = np.random.default_rng(123)
        x = rng.normal(10.0, 2.5, size=5000)
        res = verify_permutation_invariance(x, seed=99, tol=1e-10)
        self.assertTrue(res["invariant"], f"Invariance rompue: max_diff={res['max_abs_diff']}")

    def test_sort_detection_catches_descending(self):
        x = np.linspace(6.0, -6.0, 1000)
        info = detect_monotonic_sort(x)
        self.assertTrue(info["is_sorted"])
        self.assertEqual(info["direction"], "decroissant")

    def test_sort_detection_catches_gse71989(self):
        p = ROOT / "data" / "omics_package" / "gene_diff_ranked_with_symbols.csv"
        df = pd.read_csv(p)
        res = analyze_unpaired_omics(df["diff"].to_numpy(dtype=float), label="GSE71989")
        self.assertTrue(res["guard_sort_detection"]["is_sorted"])
        self.assertEqual(res["guard_status"], "SORTED_ARTIFACT_DETECTED_TIME_OPS_BLOCKED")
        self.assertGreater(res["ancien_sensible_ordre"]["lag1_original"], 0.999)
        self.assertLess(abs(res["ancien_sensible_ordre"]["lag1_apres_melange"]), 0.02)
        self.assertTrue(res["verification_invariance"]["invariant"])

    def test_paired_diff_sort_guard_catches_gse75741(self):
        omics = ROOT / "data" / "omics_package"
        for prefix in ("wdr77", "prmt5"):
            pre = pd.read_csv(omics / f"{prefix}_pre_control.csv")["value"].to_numpy(dtype=float)
            post = pd.read_csv(omics / f"{prefix}_post_kd.csv")["value"].to_numpy(dtype=float)
            guard = detect_paired_diff_sort(pre, post)
            self.assertTrue(guard["any_sort_artifact_detected"], f"Should catch |post-pre| sort in {prefix}")
            self.assertIn("|post-pre|:decroissant", guard["detected_axes"])
            self.assertGreaterEqual(guard["check_abs_diff"]["monotonic_step_fraction"], 0.999)

    def test_unsorted_random_not_flagged(self):
        rng = np.random.default_rng(7)
        pre = rng.normal(0, 1, 500)
        post = pre + rng.normal(0, 0.5, 500)
        self.assertFalse(detect_monotonic_sort(pre)["is_sorted"])
        self.assertFalse(detect_paired_diff_sort(pre, post)["any_sort_artifact_detected"])

    def test_gse71989_biology_identifies_inhba_top_up(self):
        p = ROOT / "data" / "omics_package" / "gene_diff_ranked_with_symbols.csv"
        df = pd.read_csv(p)
        bio = analyze_gse71989_biology(df, ["INHBA", "WDR77", "PRMT5", "KRAS"])
        self.assertEqual(bio["top_15_up_pdac"][0]["gene"], "INHBA")
        self.assertGreater(bio["top_15_up_pdac"][0]["diff"], 6.0)


class TestLongitudinalAndLOPO(unittest.TestCase):
    def test_constant_series_zero_nan(self):
        x = np.full(200, 18.0)
        feats = tlog_features_6(x)
        self.assertTrue(np.all(np.isfinite(feats)))
        st = stationarity_guard(x)
        self.assertFalse(st["non_stationary_flag"])

    def test_stationarity_guard_flags_random_walk(self):
        rng = np.random.default_rng(2026)
        rw = np.cumsum(rng.normal(0, 1, 400))
        st = stationarity_guard(rw)
        self.assertTrue(st["non_stationary_flag"])

    def test_ar1_prewhiten_reduces_lag1(self):
        rng = np.random.default_rng(11)
        x = np.zeros(500)
        for t in range(1, 500):
            x[t] = 0.85 * x[t - 1] + rng.normal(0, 1)
        resid, phi = ar1_prewhiten(x)
        ac_raw = abs(np.corrcoef(x[:-1], x[1:])[0, 1])
        ac_res = abs(np.corrcoef(resid[:-1], resid[1:])[0, 1])
        self.assertGreater(phi, 0.7)
        self.assertLess(ac_res, 0.2 * ac_raw)

    def test_signed_auc_does_not_fold_below_half(self):
        pos = np.array([1.0, 2.0, 3.0])
        neg = np.array([10.0, 11.0, 12.0])
        self.assertAlmostEqual(auc_mann_whitney_signed(pos, neg), 0.0, places=6)
        y_true = np.array([1, 1, 1, 0, 0, 0])
        y_score = np.array([0.2, 0.5, 0.5, 0.1, 0.5, 0.9])
        expected = auc_mann_whitney_signed(y_score[y_true == 1], y_score[y_true == 0])
        self.assertAlmostEqual(roc_auc_score_exact(y_true, y_score), expected, places=12)

    def test_lopo_cv_separates_clean_groups(self):
        rng = np.random.default_rng(5)
        groups = np.repeat(np.arange(6), 2)
        y = np.tile([0, 1], 6)
        X = np.column_stack([y * 3.0 + rng.normal(0, 0.3, 12), rng.normal(0, 1, 12)])
        auc, _ = lopo_cv_auc(X, y, groups, l2=0.5)
        self.assertGreater(auc, 0.9)

    def test_baselines_bounded_and_finite(self):
        rng = np.random.default_rng(42)
        x = rng.normal(0, 1, 300)
        self.assertTrue(0.0 <= spectral_entropy(x) <= 1.0)
        self.assertGreater(cusum_max_stat(x), 0.0)

    def test_c7_c8_runs_on_white_noise(self):
        rng = np.random.default_rng(99)
        x = rng.normal(0, 1, 200)
        res = evaluate_c7_c8_loo(x, rng, n_null=19, shrink=0.20, n_iaaft_iter=8)
        self.assertTrue(0.0 < res["p_C7"] <= 1.0)
        self.assertTrue(0.0 < res["p_C8"] <= 1.0)

    def test_iaaft_surrogate_discrete_zero_mode_stable(self):
        from tlog_longitudinal import iaaft_surrogate, _rank_normal_z
        # Discrete 3-level series resembling BIDMC integer HR_1Hz plateaus
        x = np.array(([81.0] * 30 + [82.0] * 30 + [83.0] * 20) * 3, dtype=float)
        s1 = iaaft_surrogate(x, np.random.default_rng(42), n_iter=12)
        s2 = iaaft_surrogate(x, np.random.default_rng(42), n_iter=12)
        np.testing.assert_array_equal(s1, s2)
        np.testing.assert_array_equal(np.sort(s1), np.sort(x))

    def test_rank_normal_z_ulp_tie_invariance(self):
        from tlog_longitudinal import _rank_normal_z
        obs = np.array([-0.018471127696608317, 0.9315204184544049])
        nulls_a = np.array([[-0.018471127696608317, 0.9315204184544049], [0.1, 0.5]])
        nulls_b = np.array([[-0.018471127696608310, 0.9315204184544055], [0.1, 0.5]])
        pol = np.array([1.0, 1.0])
        np.testing.assert_array_equal(_rank_normal_z(obs, nulls_a, pol), _rank_normal_z(obs, nulls_b, pol))


class TestCompleteOutputsAndTherapeuticAudit(unittest.TestCase):
    def test_all_results_artifacts_present_and_nonempty(self):
        expected_files = [
            "resultats_complets_v2_23_0.json",
            "volet0_theoreme_tlog_monolithe.json",
            "volet0_correspondance_monolithe_vs_modules.csv",
            "volet0_monolithe_ancres_cli_bidmc01_pleth.json",
            "voletA1_physionet_bidmc_reel.csv",
            "voletA2_ablation_lopo_bidmc.csv",
            "voletA2_ablation_segments_bidmc_12patients.csv",
            "voletA3_physionet_gaitndd_64patients.csv",
            "voletA3_ablation_lopo_neurodegeneratif.csv",
            "voletA4_synthetique_multimaladies.csv",
            "voletA5a_controle_isospectral_segments.csv",
            "voletA5b_physionet_chaos_hr_45segments.csv",
            "voletA5c_gaitndd_64patients_monolithe_ancres.csv",
            "voletA5d_physionet_chf_nsr_83patients_replication.csv",
            "voletA5_banc_nonlineaire_4bras_complet.csv",
            "voletB_omique_comparatif_ancien_vs_invariant.csv",
            "voletB_gse71989_pdac_top_genes_et_cibles.csv",
            "voletC_tcga_9cancers_mtap_kras.csv",
            "voletC_pdac_target_safety_druggability_triage.csv",
            "voletC_chembl_candidates_summary.csv",
            "voletC_clinical_trials_pdac_mtap.csv",
            "voletC2_monolithe_survie_4cancers_tcga.csv",
            "voletC2_monolithe_survie_paad_pdac_mtap_homdel_vs_wt.json",
            "voletC2_monolithe_survie_paad_pdac_inhba_high_vs_low.json",
            "voletC2_monolithe_survie_paad_pdac_mtap_del_and_inhba_high_vs_other.json",
            "voletC2_monolithe_survie_cptac3_pdac_external_inhba.json",
        ]
        for fname in expected_files:
            p = ROOT / "results" / fname
            self.assertTrue(p.exists(), f"Manquant: {p}")
            self.assertGreater(p.stat().st_size, 100, f"Vide: {p}")

    def test_zero_nan_in_numeric_longitudinal_outputs(self):
        for fname in [
            "voletA1_physionet_bidmc_reel.csv",
            "voletA2_ablation_lopo_bidmc.csv",
            "voletA2_ablation_segments_bidmc_12patients.csv",
            "voletA3_physionet_gaitndd_64patients.csv",
            "voletA3_ablation_lopo_neurodegeneratif.csv",
            "voletA4_synthetique_multimaladies.csv",
            "voletA5a_controle_isospectral_segments.csv",
            "voletA5b_physionet_chaos_hr_45segments.csv",
            "voletA5c_gaitndd_64patients_monolithe_ancres.csv",
            "voletA5d_physionet_chf_nsr_83patients_replication.csv",
            "voletA5_banc_nonlineaire_4bras_complet.csv",
        ]:
            df = pd.read_csv(ROOT / "results" / fname)
            num_df = df.select_dtypes(include=[np.number])
            self.assertFalse(num_df.isna().any().any(), f"NaN détecté dans {fname}")

    def test_gaitndd_all_64_patients_processed(self):
        df = pd.read_csv(ROOT / "results" / "voletA3_physionet_gaitndd_64patients.csv")
        self.assertEqual(len(df), 64)
        counts = df["group"].value_counts().to_dict()
        self.assertEqual(counts.get("control"), 16)
        self.assertEqual(counts.get("park"), 15)
        self.assertEqual(counts.get("hunt"), 20)
        self.assertEqual(counts.get("als"), 13)

    def test_tcga_9cancers_and_pdac_convergence_verified(self):
        df = pd.read_csv(ROOT / "results" / "voletC_tcga_9cancers_mtap_kras.csv")
        self.assertEqual(len(df), 9)
        self.assertGreater(df["n_profiled_complete"].sum(), 3900)
        paad = df[df["study_id"] == "paad_tcga_pan_can_atlas_2018"].iloc[0]
        self.assertGreater(paad["mtap_homdel_pct"], 20.0)
        self.assertGreater(paad["mtap_homdel_and_kras_mut_pct"], 15.0)

    def test_master_json_has_no_wallclock_runtime(self):
        d = json.loads((ROOT / "results" / "resultats_complets_v2_23_0.json").read_text(encoding="utf-8"))
        self.assertNotIn("elapsed_seconds", d)
        self.assertEqual(d["version_pipeline"], "2.23.0-audited-revision-stage-b")

    def test_zero_absolute_paths_and_exact_26_files_in_results(self):
        import re
        pat = re.compile(r'(["\'])(?:[A-Za-z]:\\\\|/Users/|/home/|/root/)')
        files = [p for p in sorted((ROOT / "results").iterdir()) if p.is_file()]
        self.assertEqual(len(files), 26, f"Nombre inattendu dans results/: {[f.name for f in files]}")
        for p in files:
            txt = p.read_text(encoding="utf-8", errors="replace")
            self.assertIsNone(pat.search(txt), f"Chemin absolu local détecté dans {p.name}")


class TestMonolitheBridgeNonRegression(unittest.TestCase):
    def test_monolithe_file_present_and_sha256_intact(self):
        from tlog_monolithe_bridge import sha256_file, EXPECTED_MONOLITHE_SHA256
        mono = ROOT / "monolithe" / "Monolithe_2_17_0_Theoreme_Tlog.py"
        self.assertTrue(mono.exists())
        self.assertEqual(sha256_file(mono), EXPECTED_MONOLITHE_SHA256)

    def test_monolithe_theoreme_cli_verified(self):
        d = json.loads((ROOT / "results" / "volet0_theoreme_tlog_monolithe.json").read_text(encoding="utf-8"))
        self.assertEqual(d["statut"], "THEOREME_VERIFIE")
        self.assertEqual(d["volets"]["volet_1_axiomatique"]["statut"], "AXIOMES_VERIFIES")
        self.assertEqual(d["volets"]["volet_2_non_convergence"]["statut"], "SEPARATION_NON_CONVERGENTE_DEMONTREE")
        self.assertEqual(d["volets"]["volet_3_flot_local"]["statut"], "THEOREME_ANALYTIQUE_VERIFIE")
        self.assertFalse(d["reference4_universelle_demontree"])

    def test_monolithe_bridge_exact_equivalence(self):
        master = json.loads((ROOT / "results" / "resultats_complets_v2_23_0.json").read_text(encoding="utf-8"))
        eq = master["volet_0_monolithe_2_17_0_et_theoreme_tlog"]["equivalence_exacte_operateurs_partages"]
        self.assertTrue(eq["tous_operateurs_partages_identiques_1e_12"], f"Écart détecté: {eq}")
        self.assertLess(eq["max_abs_diff_tlog_canonique"], 1e-12)
        self.assertLess(eq["max_abs_diff_tau_intensif"], 1e-12)
        self.assertLess(eq["max_abs_diff_flot_bernoulli"], 1e-12)
        self.assertLess(eq["max_abs_diff_C1_confinement"], 1e-12)
        self.assertLess(eq["max_abs_diff_C4_lag1"], 1e-12)
        self.assertLess(eq["max_abs_diff_C4_variance"], 1e-12)

    def test_monolithe_catches_gse71989_sort_collapse_and_ancres_cli(self):
        df = pd.read_csv(ROOT / "results" / "volet0_correspondance_monolithe_vs_modules.csv")
        self.assertEqual(len(df), 10)
        sorted_row = df[df["serie"] == "GSE71989_PDAC_top500_TRIE"].iloc[0]
        shuf_row = df[df["serie"] == "GSE71989_PDAC_top500_MELANGE"].iloc[0]
        self.assertGreater(sorted_row["mono_C4_lag1"], 0.99)
        self.assertLess(abs(shuf_row["mono_C4_lag1"]), 0.15)
        anc = json.loads((ROOT / "results" / "volet0_monolithe_ancres_cli_bidmc01_pleth.json").read_text(encoding="utf-8"))
        self.assertIn("classes", anc)
        self.assertIn("C1", anc["classes"])
        self.assertIn("C4", anc["classes"])


class TestOption1NonlinearBenchmarkAndOption2Survival3D(unittest.TestCase):
    def test_voletA5_all_11_tasks_fdr_bh_and_isospectral_positive_control(self):
        df = pd.read_csv(ROOT / "results" / "voletA5_banc_nonlineaire_4bras_complet.csv")
        self.assertEqual(len(df), 11)
        disc = df[df["famille_fdr"] == "A5_DECOUVERTE_10_TACHES"]
        self.assertEqual(len(disc), 10)
        # Verify q_BH >= p across all discovery tasks
        self.assertTrue((disc["q_BH_LinMono_vs_Lin"] >= disc["p_LinMono_vs_Lin"] - 1e-9).all())
        bidmc = df[df["tache"] == "A5a_IsoSpectral_BIDMC_12paires_vs_IAAFT"].iloc[0]
        self.assertLess(bidmc["auc_arm1_lineaires"], 0.65)
        self.assertGreater(bidmc["auc_comb_Lin_plus_Monolithe"], 0.85)
        self.assertLess(bidmc["p_LinMono_vs_Lin"], 0.01)
        self.assertLess(bidmc["q_BH_LinMono_vs_Lin"], 0.05)

    def test_voletA5d_external_cardiac_replication_83_patients(self):
        df_seg = pd.read_csv(ROOT / "results" / "voletA5d_physionet_chf_nsr_83patients_replication.csv")
        self.assertEqual(len(df_seg), 83)
        counts = df_seg["group"].value_counts().to_dict()
        self.assertEqual(counts.get("CHF"), 29)
        self.assertEqual(counts.get("NSR"), 54)
        df = pd.read_csv(ROOT / "results" / "voletA5_banc_nonlineaire_4bras_complet.csv")
        ext = df[df["tache"] == "A5d_External_Cardiac_CHF29_vs_NSR54_83patients"].iloc[0]
        self.assertGreater(ext["auc_arm4_Monolithe_canonique"], 0.70)
        self.assertGreater(ext["delta_Mono_minus_NL2"], 0.20)
        self.assertLess(ext["p_Mono_vs_NL2"], 0.01)

    def test_voletA5_direct_monolithe_anchors_match_ancres_classes_base(self):
        from tlog_monolithe_bridge import load_monolithe_module
        mono = load_monolithe_module(ROOT / "monolithe" / "Monolithe_2_17_0_Theoreme_Tlog.py")
        df_s = pd.read_csv(ROOT / "data" / "raw_physionet_bidmc" / "bidmc_01_Signals_12.5Hz.csv")
        df_s.columns = [c.strip() for c in df_s.columns]
        seg = df_s["PLETH"].dropna().to_numpy(float)[200:450]
        anc = mono.ancres_classes_base(seg)["classes"]
        self.assertAlmostEqual(float(mono.c1_confinement(seg)["moins_log_ratio_ecart_type"]), float(anc["C1"]["champs"]["moins_log_ratio_ecart_type"]), places=12)
        self.assertAlmostEqual(float(mono.higuchi_fd(seg)), float(anc["C2"]["champs"]["Higuchi"]), places=12)
        self.assertAlmostEqual(float(mono.permutation_entropy(seg)), float(anc["C2"]["champs"]["PermutationEntropy"]), places=12)
        self.assertAlmostEqual(float(mono.two_nn_series(seg)), float(anc["C3"]["champs"]["TwoNN"]), places=12)
        self.assertAlmostEqual(float(mono.c4_ralentissement(seg)["lag1"]), float(anc["C4"]["champs"]["lag1"]), places=12)
        self.assertAlmostEqual(float(mono.levina_bickel_series(seg)), float(anc["C5"]["champs"]["LevinaBickel"]), places=12)
        self.assertAlmostEqual(float(mono.sample_entropy(seg)), float(anc["C6"]["champs"]["SampleEn"]), places=12)

    def test_voletC2_monolithe_survie_tcga_cptac3_fdr_complete(self):
        df = pd.read_csv(ROOT / "results" / "voletC2_monolithe_survie_4cancers_tcga.csv")
        self.assertEqual(len(df), 13)
        self.assertTrue(df["monolithe_qualifie"].all())
        self.assertTrue((df["cox_statut"] == "CALCULE").all())
        total_n = int(df.drop_duplicates("cohort")["n_patients"].sum())
        self.assertEqual(total_n, 889)

        paad = df[(df["cohort"] == "PAAD_PDAC") & (df["stratification"] == "INHBA_high_vs_low")].iloc[0]
        self.assertLess(paad["cox_p_inhba_z"], 0.05)
        self.assertLess(paad["cox_q_bh_inhba_tcga4"], 0.05)

        meso_mtap = df[(df["cohort"] == "MESO") & (df["stratification"] == "MTAP_homdel_vs_WT")].iloc[0]
        self.assertLess(meso_mtap["logrank_q_bh_tcga12"], 0.01)
        self.assertLess(meso_mtap["cox_q_bh_inhba_tcga4"], 0.01)
        self.assertLess(meso_mtap["cox_q_bh_mtap_tcga4"], 0.05)

        blca = df[(df["cohort"] == "BLCA") & (df["stratification"] == "INHBA_high_vs_low")].iloc[0]
        self.assertLess(blca["cox_q_bh_inhba_tcga4"], 0.02)

        gbm = df[(df["cohort"] == "GBM") & (df["stratification"] == "MTAP_homdel_vs_WT")].iloc[0]
        self.assertGreater(gbm["cox_q_bh_inhba_tcga4"], 0.2)
        self.assertGreater(gbm["cox_q_bh_mtap_tcga4"], 0.2)

    def test_v223_theorem_expm1_additivity_and_chembl_strict_lookup(self):
        import shutil
        import tempfile
        from decimal import Decimal, getcontext
        from tlog_monolithe_bridge import _audit_theoreme_precision_et_additivite, _modular_bernoulli, load_monolithe_module
        from tlog_therapeutic_audit import run_volet_c_therapeutic_audit
        mono = load_monolithe_module(ROOT / "monolithe" / "Monolithe_2_17_0_Theoreme_Tlog.py")
        audit = _audit_theoreme_precision_et_additivite(mono)
        self.assertEqual(audit["theoreme1_additivite_D_grille_cas"], 96)
        self.assertLess(audit["theoreme1_additivite_D_erreur_max"], 1e-13)
        self.assertLess(audit["theoreme3_expm1_erreur_abs"], 1e-12)
        master_audit = json.loads((ROOT / "results" / "resultats_complets_v2_23_0.json").read_text(encoding="utf-8"))["volet_0_monolithe_2_17_0_et_theoreme_tlog"]["audit_mathematique_v2_23"]
        self.assertTrue(all(v > 2.0 for v in master_audit["higuchi_estime_gt_2_support_fini"]))
        # Exact near-critical check (D = 4.0 - 1.5e-12) against 60-digit Decimal on identical IEEE inputs
        d_val = 4.0 - 1.5e-12
        getcontext().prec = 60
        k = Decimal("1.5") * (Decimal("4.0") - Decimal.from_float(d_val))
        ell = Decimal("5.0").ln()
        a, u0 = Decimal("0.2"), Decimal("0.5")
        em = (-k * ell).exp()
        exact = float((k * u0) / (k * em + a * u0 * (Decimal(1) - em)))
        approx = float(_modular_bernoulli(5.0, d_val, 4.0, 1.5, a=0.2, u0=0.5))
        self.assertLess(abs(approx - exact), 1e-14)
        with tempfile.TemporaryDirectory() as tmpd:
            td = Path(tmpd)
            shutil.copytree(ROOT / "data" / "biomed_evidence", td / "biomed")
            (td / "out").mkdir()
            (td / "biomed" / "ch_mrtx1719.json").write_text('{"molecules": [{"molecule_chembl_id": "WRONG_ID_ONLY"}]}', encoding="utf-8")
            with self.assertRaises(KeyError):
                run_volet_c_therapeutic_audit(td / "biomed", td / "out")

    def test_voletC2_cptac3_external_pdac_and_pooled_meta_analysis(self):
        d = json.loads((ROOT / "results" / "resultats_complets_v2_23_0.json").read_text(encoding="utf-8"))
        meta = d["volet_C2_survie_monolithe_et_structure_3d_pdb"]["meta_analyse_pdac_inhba_tcga_plus_cptac3"]
        self.assertEqual(meta["n_patients_pdac_total"], 304)
        self.assertGreater(meta["pooled_hr"], 1.15)
        self.assertLess(meta["pooled_p"], 0.05)
        self.assertGreater(meta["heterogeneity_p"], 0.10)

    def test_stage_b_preregistered_emtab6134_and_ltstdb_artifacts(self):
        b1 = json.loads((ROOT / "study_b" / "results" / "stageB1_emtab6134_summary.json").read_text(encoding="utf-8"))
        self.assertEqual(b1["sources_sha256"]["ProcessedExpression.tsv"]["bytes"], 258465074)
        self.assertEqual(
            b1["sources_sha256"]["ProcessedExpression.tsv"]["sha256"],
            "5f241ced40d474649fd660fcdc080714f88fbd2a62ffd33e97a5a93536cd048e",
        )
        self.assertEqual(b1["probes_present_in_matrix"], {"INHBA": 2, "COL1A1": 5, "POSTN": 5})
        cox = {r["model"]: r for r in b1["cox_models"]}
        self.assertEqual(cox["Pool_4centers_M1_Clin_StromaNoINHBA_INHBA"]["n"], 284)
        self.assertGreater(cox["Pool_4centers_M1_Clin_StromaNoINHBA_INHBA"]["r_inhba_vs_stroma_proxy"], 0.74)
        b1_diag = json.loads((ROOT / "study_b" / "results" / "stageB1_emtab6134_erratum_diagnostics_v2_23_1.json").read_text(encoding="utf-8"))
        self.assertEqual(b1_diag["ebi_matrix_completeness_audit"]["canonical_v2_23_1_bytes"], 258465074)
        self.assertEqual(b1_diag["ebi_matrix_completeness_audit"]["canonical_v2_23_1_col1a1_probes_present"], 5)
        ties = b1_diag["equal_profile_tie_diagnostic_belgium_M0"]
        self.assertEqual(ties["distinct_covariate_profiles"], 21)
        self.assertEqual(ties["unique_lp_grouped_patched"], 21)
        self.assertEqual(ties["broken_ties_grouped_patched"], 0)
        self.assertEqual(b1_diag["belgium_12m_counts"]["died_by_12m"], 19)
        self.assertEqual(b1_diag["belgium_12m_counts"]["censored_by_12m"], 4)
        df_rot = pd.read_csv(ROOT / "study_b" / "results" / "stageB1_emtab6134_4centers_rotation_exploratory.csv")
        self.assertEqual(len(df_rot), 8)
        for _, r in df_rot[df_rot["base"] == "M1"].iterrows():
            self.assertLess(r["Brier_lo"], 0.0)
            self.assertGreater(r["Brier_hi"], 0.0)

        b2 = json.loads((ROOT / "study_b" / "results" / "stageB2_flow_and_device_summary.json").read_text(encoding="utf-8"))
        self.assertEqual(b2["ltstdb_flow"]["eligible_patients_total"], 74)
        dev_rows = b2["device_only_negative_control_autonomic_aging"]["results"]
        self.assertEqual(len(dev_rows), 6)
        self.assertEqual({(r["sex_code"], r["sex_label"]) for r in dev_rows}, {(1, "women"), (0, "men")})
        for row in dev_rows:
            self.assertEqual(row["verdict"], "BELOW_0_70_CUTOFF_NOT_EXCLUDED")
            self.assertFalse(row["above_cutoff_0_70"])

        df_fc = pd.read_csv(ROOT / "study_b" / "results" / "stageB2_tlog_flow_ltstdb_forecasts.csv")
        self.assertEqual(len(df_fc), 32)
        ols_d = df_fc[(df_fc["evaluation"] == "Config_Holdout_s2_to_s3_FutureT1_4_6h_b32_64") & (df_fc["comparator_b"] == "OLS_D_u16")].iloc[0]
        self.assertGreater(ols_d["delta_rmse_a_minus_b"], 0.0)
        self.assertIn("flow_frozen_T0", set(df_fc["comparator_b"]))

        df_is = pd.read_csv(ROOT / "study_b" / "results" / "stageB2_ltstdb_ischemia_holdout_status.csv")
        self.assertEqual(len(df_is), 12)
        self.assertTrue((df_is["status"] == "not_estimable_single_class").all())
        self.assertTrue((df_is["eval_negative"] == 0).all())
        self.assertTrue(df_is["auc"].isna().all())

        df_int = pd.read_csv(ROOT / "study_b" / "results" / "stageB2_ltstdb_ischemia_internal_s2_exploratory.csv")
        self.assertEqual(len(df_int), 30)

    def test_v2231_b1_pred_linear_equal_profiles_and_row_permutation_invariance(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location("b1_mod", ROOT / "study_b" / "run_stage_b1_pancreas_emtab6134.py")
        b1_mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(b1_mod)
        fit = {
            "terms": ["a", "b", "c"],
            "means": np.array([0.31, 0.47, 0.19]),
            "beta": np.array([0.123456789012345, -0.234567890123456, 0.345678901234567]),
        }
        df = pd.DataFrame([
            {"a": 1.0, "b": 0.0, "c": 1.0},
            {"a": 0.0, "b": 1.0, "c": 0.0},
            {"a": 1.0, "b": 0.0, "c": 1.0},
            {"a": 0.0, "b": 1.0, "c": 1.0},
            {"a": 1.0, "b": 0.0, "c": 1.0},
        ])
        lp = b1_mod._pred_linear(fit, df)
        self.assertEqual(lp[0], lp[2])
        self.assertEqual(lp[0], lp[4])
        perm = np.array([4, 1, 0, 3, 2])
        lp_perm = b1_mod._pred_linear(fit, df.iloc[perm].reset_index(drop=True))
        np.testing.assert_array_equal(lp_perm, lp[perm])

    def test_v2231_verify_ci_contract_reports_raw_max_rel_and_strict_int(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location("vc_mod", ROOT / "scripts" / "verify_ci_contract.py")
        vc_mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(vc_mod)
        st = {"max_abs": 0.0, "max_rel_raw": 0.0, "max_rel_above_abs_tol": 0.0}
        vc_mod._compare_values(1e-10, 2e-10, "tiny", 1e-7, 1e-8, st)
        self.assertAlmostEqual(st["max_abs"], 1e-10, places=20)
        self.assertAlmostEqual(st["max_rel_raw"], 0.5, places=12)
        self.assertEqual(st["max_rel_above_abs_tol"], 0.0)
        with self.assertRaises(AssertionError):
            vc_mod._compare_values(10, 11, "count", 0.5, 5.0, st)
        with self.assertRaises(AssertionError):
            vc_mod._compare_values(True, 1, "flag", 1.0, 1.0, st)

    def test_zenodo_metadata_valid_json(self):
        z = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
        self.assertEqual(z["version"], "2.24.1")
        self.assertEqual(z["license"], "MIT")
        cff = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
        self.assertIn('version: "2.24.1"', cff)
        pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
        self.assertIn('version = "2.24.1"', pyproject)
        import src as pkg_src
        self.assertEqual(pkg_src.__version__, "2.24.1")
        english = (ROOT / "ENGLISH.md").read_text(encoding="utf-8")
        self.assertEqual(english.count("study_c/run_h3_synthetic.py --check"), 1)
        apgi = (ROOT / "study_c" / "APGI_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md").read_text(encoding="utf-8")
        self.assertIn("NON ENVOYÉ", apgi)
        self.assertIn("UNSENT DRAFT", apgi)

    def test_pdb_3d_structural_audit_prmt5_wdr77(self):
        d = json.loads((ROOT / "data" / "biomed_evidence" / "pdb_prmt5_wdr77_structural_audit.json").read_text(encoding="utf-8"))
        ids = {s["pdb_id"]: s for s in d["structures"]}
        self.assertIn("9ZL4", ids)
        self.assertIn("8VEY", ids)
        for pid in ("9ZL4", "8VEY"):
            dist = ids[pid]["distances_angstrom"]
            self.assertLess(dist["mta_to_inhibitor_min"], 4.0)
            self.assertGreater(dist["inhibitor_to_wdr77_min"], 40.0)
            self.assertGreater(dist["prmt5_to_wdr77_atom_contacts_le_4A"], 250)


class TestV224ProspectiveH1InvarianceSizingAndH4Contract(unittest.TestCase):
    def test_v224_verify_ci_contract_rejects_tampered_reference_sha256(self):
        import hashlib
        import subprocess
        import tempfile
        cache_root = ROOT / ".pytest_cache"
        cache_root.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=str(cache_root)) as tmpd:
            td = Path(tmpd)
            target_dir = td / "target"
            ref_dir = td / "ref"
            target_dir.mkdir()
            ref_dir.mkdir()
            # Target differs from manifest, AND reference copy in --ref-dir is also tampered
            (target_dir / "sample.json").write_text('{"x": 1.000000001}\n', encoding="utf-8")
            (ref_dir / "sample.json").write_text('{"x": 1.000000001}\n', encoding="utf-8")
            manifest = td / "manifest.txt"
            exp_hash = hashlib.sha256(b'{"x": 1.0}\n').hexdigest()
            rel_path = (target_dir / "sample.json").relative_to(ROOT).as_posix()
            manifest.write_text(f"{exp_hash}  {rel_path}\n", encoding="utf-8")
            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "scripts" / "verify_ci_contract.py"),
                    "--manifest", str(manifest),
                    "--target-dir", str(target_dir),
                    "--ref-dir", str(ref_dir),
                    "--skip-upstream",
                    "--label", "TamperTest",
                ],
                cwd=str(ROOT),
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 1)
            self.assertIn("FAIL reference SHA-256 mismatch", proc.stderr)

    def test_v224_h1_cox_linear_residualization_invariance_and_non_equivalence(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "h1_design", ROOT / "study_c" / "v2_24_h1_design_and_invariance.py"
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        inv = mod.verify_h1_linear_residualization_invariance()
        eq = inv["unpenalized_cox_equivalence"]
        self.assertTrue(eq["strict_invariance_verified_1e_11"])
        self.assertLess(eq["max_abs_diff_surv12_val"], 1e-12)
        self.assertLess(eq["abs_diff_brier12_val"], 1e-12)
        self.assertLess(eq["abs_diff_harrell_c_val"], 1e-12)
        self.assertLess(eq["max_abs_diff_theta_identity"], 1e-11)
        neq = inv["expected_non_equivalence_controls"]
        self.assertGreater(neq["l2_penalized_max_abs_diff_surv12"], 1e-3)
        self.assertTrue(neq["histology_changes_predictions_beyond_reparameterization"])

        saved = json.loads((ROOT / "study_c" / "design_artifacts" / "h1_cox_invariance_verification.json").read_text(encoding="utf-8"))
        self.assertTrue(saved["unpenalized_cox_equivalence"]["strict_invariance_verified_1e_11"])
        self.assertFalse(saved["synthetic_design"]["uses_real_patient_data"])

    def test_v224_h1_riley_sample_size_and_gpl13667_probe_qc_artifacts(self):
        sizing = json.loads((ROOT / "study_c" / "design_artifacts" / "h1_riley_sample_size_summary.json").read_text(encoding="utf-8"))
        self.assertFalse(sizing["uses_b1_observed_effects"])
        self.assertIn("not a direct reproduction", sizing["methodology"])
        self.assertEqual(sizing["development_minimum"]["unit"], "participants")
        self.assertEqual(sizing["development_minimum"]["recommended_n_dev_min"], 560)
        dev_sens = sizing["development_sensitivity_by_p"]
        self.assertEqual([r["p_parameters"] for r in dev_sens], [8, 9, 10, 11])
        self.assertTrue(all(a["recommended_n_dev_min"] < b["recommended_n_dev_min"] for a, b in zip(dev_sens, dev_sens[1:])))

        # Strict separation between exploratory precision floors and primary rule power thresholds
        self.assertIn("exploratory_precision_floors", sizing)
        self.assertIn("primary_rule_power_thresholds_delta_010", sizing)
        self.assertEqual(sizing["exploratory_precision_floors"]["label"], "EXPLORATORY_PRECISION_FLOORS_ONLY_NOT_ADEQUATE_POWER")
        pwr = sizing["primary_rule_power_thresholds_delta_010"]
        self.assertLess(pwr["null_type1_error_at_1000_brier_only"], 0.05)
        self.assertLess(pwr["null_type1_error_at_1000_joint_calib"], 0.05)
        boundary = pwr["composite_null_boundary_delta_true_minus_0_0100"]
        self.assertLess(boundary["max_type1_error_over_grid_brier_only"], 0.05)
        self.assertLess(boundary["max_type1_error_over_grid_joint_calib"], 0.05)
        self.assertIn("NOT_YET_ALIGNED", sizing["validation_inference_method"]["alignment_status"])
        self.assertEqual(pwr["prodige24_n309_snapshot_under_1p5x_delta"]["n_validation"], 309)

        df_grid = pd.read_csv(ROOT / "study_c" / "design_artifacts" / "h1_riley_sample_size_grid.csv")
        self.assertEqual(len(df_grid), 50)
        self.assertEqual(
            set(df_grid["scenario"].unique()),
            {
                "null_0_000",
                "submargin_minus_0_0075",
                "target_1p5x_minus_0_0150",
                "strong_2p0x_minus_0_0200",
                "margin_boundary_minus_0_0100",
            },
        )
        self.assertIn(309, set(df_grid["n_validation"]))
        self.assertIn(2500, set(df_grid["n_validation"]))
        df_null = df_grid[df_grid["scenario"] == "null_0_000"]
        self.assertTrue((df_null["emp_power_primary_brier_only_delta_010"] < 0.05).all())
        df_boundary = df_grid[df_grid["scenario"] == "margin_boundary_minus_0_0100"]
        self.assertEqual(len(df_boundary), 10)
        self.assertTrue((df_boundary["emp_power_primary_brier_only_delta_010"] < 0.05).all())
        self.assertTrue((df_boundary["emp_power_primary_joint_calib_delta_010"] < 0.05).all())
        df_targ = df_grid[df_grid["scenario"] == "target_1p5x_minus_0_0150"].sort_values("n_validation")
        self.assertGreater(
            float(df_targ[df_targ["n_validation"] == 2500]["emp_power_primary_brier_only_delta_010"].iloc[0]),
            float(df_targ[df_targ["n_validation"] == 350]["emp_power_primary_brier_only_delta_010"].iloc[0]),
        )
        self.assertTrue((df_targ["se_calib_slope"].diff().dropna() < 0).all())
        df_strg = df_grid[df_grid["scenario"] == "strong_2p0x_minus_0_0200"]
        self.assertGreaterEqual(
            float(df_strg[df_strg["n_validation"] == 2500]["emp_power_primary_brier_only_delta_010"].iloc[0]),
            0.80,
        )

        # Unsent PRODIGE-24 draft check
        draft_txt = (ROOT / "study_c" / "PRODIGE24_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md").read_text(encoding="utf-8")
        self.assertIn("NON ENVOYÉ", draft_txt)
        self.assertIn("UNSENT DRAFT", draft_txt)

        qc = json.loads((ROOT / "study_c" / "design_artifacts" / "gpl13667_12probes_annotation_qc.json").read_text(encoding="utf-8"))
        self.assertTrue(qc["analytical_qc_only_no_survival_data"])
        self.assertEqual(qc["probes_extracted"], 12)
        by_id = {r["probe_id"]: r for r in qc["probes"]}
        self.assertEqual(by_id["11731496_at"]["representative_public_id"], "NM_002192.2")
        self.assertEqual(by_id["11746931_a_at"]["representative_public_id"], "M13436.1")
        self.assertEqual(by_id["11760635_at"]["ensembl"], "---")

    def test_v224_h1_bootstrap_alignment_artifact_and_exactness(self):
        import importlib.util

        script = ROOT / "study_c" / "v2_24_h1_bootstrap_alignment.py"
        spec = importlib.util.spec_from_file_location("h1_bootstrap_alignment", script)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        exactness_diff = mod._verify_bootstrap_exactness()
        self.assertLess(exactness_diff, 1e-13)

        artifacts = ROOT / "study_c" / "design_artifacts"
        summary = json.loads((artifacts / "h1_bootstrap_vs_wald_alignment_summary.json").read_text(encoding="utf-8"))
        self.assertFalse(summary["uses_real_patient_data"])
        self.assertEqual(summary["inference_method"]["interval"], "two-sided 95% percentile interval; q0.025/q0.975 with NumPy method='linear'")
        self.assertEqual(summary["inference_method"]["introduced_in"], "v2.24.0-protocol-draft-r4")
        self.assertTrue(summary["inference_method"]["r3_interval_type_was_unspecified"])
        self.assertEqual(summary["total_bootstrap_draws"], 23_500_000)
        self.assertEqual(summary["total_floored_g_boot_draws"], 0)
        self.assertAlmostEqual(summary["max_abs_brier_power_rate_difference_n_ge_309"], 0.011, places=12)
        self.assertAlmostEqual(summary["max_abs_brier_power_rate_difference_all_n"], 0.016, places=12)

        grid = pd.read_csv(artifacts / "h1_bootstrap_vs_wald_alignment_grid.csv")
        self.assertEqual(len(grid), 21)
        self.assertEqual(
            set(grid["scenario"]),
            {"margin_boundary_minus_0_0100", "target_1p5x_minus_0_0150", "strong_2p0x_minus_0_0200"},
        )
        self.assertEqual(set(grid["n_validation"]), {150, 309, 750, 1000, 1500, 2000, 2500})
        self.assertTrue((grid["n_boot"] == 1000).all())
        self.assertEqual(int(grid["floored_g_boot_draws"].sum()), 0)
        target = grid[grid["scenario"] == "target_1p5x_minus_0_0150"]
        self.assertLess(float(target["rate_brier_only_sap_boot_pct"].max()), 0.80)
        strong_1500 = grid[(grid["scenario"] == "strong_2p0x_minus_0_0200") & (grid["n_validation"] == 1500)].iloc[0]
        self.assertGreaterEqual(float(strong_1500["rate_brier_only_sap_boot_pct"]), 0.80)
        sensitivity = summary["b5000_sensitivity_check"]
        self.assertEqual({row["n_validation"] for row in sensitivity}, {309, 1000})
        self.assertTrue(all(row["n_boot"] == 5000 and row["m_outer"] == 250 for row in sensitivity))

    def test_v224_h4_data_contract_enforces_integrity_overlap_and_dual_impl(self):
        import importlib.util
        import tempfile
        spec = importlib.util.spec_from_file_location("h4_mod", ROOT / "study_c" / "h4_data_contract.py")
        h4 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(h4)

        with tempfile.TemporaryDirectory() as tmpd:
            td = Path(tmpd)
            mat = td / "expr.tsv"
            mat.write_text("probe\ts1\ts2\np1\t1.0\t2.0\np2\t3.0\t4.0\n", encoding="utf-8")
            sha = h4.sha256_file(mat)
            self.assertEqual(h4.verify_file_integrity(mat, sha, mat.stat().st_size)["status"], "VERIFIED")
            with self.assertRaises(h4.DataContractError):
                h4.verify_file_integrity(mat, "0" * 64, mat.stat().st_size)
            self.assertEqual(
                h4.verify_expression_matrix_contract(mat, 2, 2, ["p1", "p2"])["status"],
                "CONTRACT_OK",
            )
            with self.assertRaises(h4.DataContractError):
                h4.verify_expression_matrix_contract(mat, 2, 2, ["p1", "p2", "p3_missing"])
            # Truncated trailing line without newline
            trunc = td / "trunc.tsv"
            trunc.write_bytes(b"probe\ts1\ts2\np1\t1.0\t2.0\np2\t3.0")
            with self.assertRaises(h4.DataContractError):
                h4.verify_expression_matrix_contract(trunc, 2, 2, ["p1", "p2"])

        df_clin = pd.DataFrame([
            {"pid": "P1", "sid": "S1", "sex": "F", "stroma": 0.45},
            {"pid": "P2", "sid": "S2", "sex": "M", "stroma": 0.62},
        ])
        res = h4.verify_clinical_contract(df_clin, "pid", "sid", {"sex": {"F", "M"}}, ["stroma"], forbidden_overlap_ids={"TCGA-01"})
        self.assertEqual(res["status"], "CLINICAL_CONTRACT_OK")
        with self.assertRaises(h4.DataContractError):
            h4.verify_clinical_contract(df_clin, "pid", "sid", {"sex": {"F", "M"}}, ["stroma"], forbidden_overlap_ids={"P2"})
        with self.assertRaises(h4.DataContractError):
            h4.verify_clinical_contract(df_clin, "pid", "sid", {"sex": {"F"}}, ["stroma"])
        with self.assertRaises(h4.DataContractError):
            h4.verify_disjoint_splits(["P1", "P2"], ["P2", "P3"])
        self.assertEqual(h4.verify_disjoint_splits(["P1"], ["P2"])["status"], "DISJOINT_OK")
        self.assertEqual(
            h4.verify_dual_implementation_agreement({"n": 10, "hr": 0.8923}, {"n": 10, "hr": 0.8923 + 1e-12})["status"],
            "DUAL_IMPL_OK",
        )
        with self.assertRaises(h4.DataContractError):
            h4.verify_dual_implementation_agreement({"n": 10}, {"n": 11})


if __name__ == "__main__":
    unittest.main(verbosity=2)
