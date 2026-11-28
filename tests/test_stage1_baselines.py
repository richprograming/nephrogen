"""Offline unit tests for Stage 1 probe-to-gene loader, metadata cleaning, and unimodal baselines."""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np

from nephrogen.ingestion.geo_loader import (
    load_gene_level_expression_from_series_matrix,
    load_platform_probe_to_gene_map,
    parse_gse98320_metadata,
    parse_gse129166_metadata,
    subset_molecular_matrix,
)
from nephrogen.molecular import (
    FoldSafeGenePreprocessor,
    apply_sample_wise_zscore,
    bootstrap_binary_metric,
    compute_adversarial_shift_auroc,
    run_cv_and_external_baseline,
)


def test_probe_to_gene_collapse_and_metadata_cleaning(tmp_path: Path) -> None:
    plat = tmp_path / "GPL_SYNTH.annot.gz"
    with gzip.open(plat, "wt", encoding="utf-8") as handle:
        handle.write(
            "\n".join(
                [
                    "!platform_table_begin",
                    "ID\tGene symbol",
                    "P1\tCXCL9",
                    "P2\tCXCL9",
                    "P3\tGNLY",
                    "P4\tA /// B",
                    "!platform_table_end",
                ]
            )
        )

    mapping = load_platform_probe_to_gene_map(plat)
    assert mapping == {"P1": "CXCL9", "P2": "CXCL9", "P3": "GNLY"}

    series = tmp_path / "GSE98320_synth_series_matrix.txt.gz"
    with gzip.open(series, "wt", encoding="utf-8") as handle:
        handle.write(
            "\n".join(
                [
                    '!Sample_geo_accession\t"SYNTH_1"\t"SYNTH_2"',
                    '!Sample_title\t"B1"\t"B2"',
                    '!Sample_characteristics_ch1\t"d96: ABMR"\t"d96: BK"',
                    '!Sample_characteristics_ch1\t"archetype cluster: 1"\t"archetype cluster: 2"',
                    '!Sample_characteristics_ch1\t"g: #N/A!"\t"g: 0"',
                    '!Sample_characteristics_ch1\t"mmdx: -"\t"mmdx: TCMR"',
                    "!series_matrix_table_begin",
                    '"ID_REF"\t"SYNTH_1"\t"SYNTH_2"',
                    '"P1"\t4.0\t10.0',
                    '"P2"\t6.0\t14.0',
                    '"P3"\t2.0\t8.0',
                    '"P4"\t99.0\t99.0',
                    "!series_matrix_table_end",
                ]
            )
        )

    meta = parse_gse98320_metadata(series)
    assert len(meta) == 2
    assert meta[0].abmr_histology_label == 1
    assert meta[0].discordance_abmr == "discordant"  # hist ABMR, cluster 1 (NR)
    assert meta[0].banff_scores["g"] is None  # cleaned "#N/A!"
    assert meta[1].is_bk_confounder is True
    assert meta[1].mmdx_subset == "TCMR"

    mat = load_gene_level_expression_from_series_matrix(
        dataset_id="SYNTH_GSE98320",
        series_matrix_gz=series,
        probe_to_gene=mapping,
        is_synthetic=True,
    )
    assert mat.gene_names == ("CXCL9", "GNLY")
    # Mean of P1 & P2 for CXCL9: (4+6)/2=5.0 and (10+14)/2=12.0
    assert np.allclose(mat.values[:, 0], [5.0, 12.0])
    assert np.allclose(mat.values[:, 1], [2.0, 8.0])

    sub = subset_molecular_matrix(mat, [1], new_dataset_id="SYNTH_SUB")
    assert sub.sample_ids == ("SYNTH_2",)
    assert sub.values.shape == (1, 2)


def test_parse_gse129166_separates_tissue_compartments(tmp_path: Path) -> None:
    series = tmp_path / "GSE129166_synth_series_matrix.txt.gz"
    with gzip.open(series, "wt", encoding="utf-8") as handle:
        handle.write(
            "\n".join(
                [
                    '!Sample_geo_accession\t"SYNTH_A"\t"SYNTH_B"',
                    '!Sample_title\t"BIOPSY_1"\t"Blood_2"',
                    '!Sample_characteristics_ch1\t"tissue: kidney allograft biopsy"\t"tissue: BLOOD"',
                    '!Sample_characteristics_ch1\t"abmr (no: 0_yes:1): 1"\t"abmr (no: 0_yes:1): 0"',
                    '!Sample_characteristics_ch1\t"tcmr (no: 0_borderline:1_tcmr:2): 0"\t"tcmr (no: 0_borderline:1_tcmr:2): 1"',
                    '!Sample_characteristics_ch1\t"date of sample: 2013-06-06"\t"date of sample: 2013-06-06"',
                    "!series_matrix_table_begin",
                    "!series_matrix_table_end",
                ]
            )
        )
    meta = parse_gse129166_metadata(series)
    assert meta[0].tissue == "kidney allograft biopsy"
    assert meta[0].abmr_label == 1
    assert meta[0].any_rejection_label == 1
    assert meta[1].tissue == "BLOOD"
    assert meta[1].tcmr_grade == 1
    assert meta[1].any_rejection_label == 1


def test_sample_wise_zscore_and_stage1_baseline_runner_on_synthetic_data() -> None:
    rng = np.random.default_rng(42)
    n_train, n_ext, n_genes = 80, 30, 40
    y_train = np.array([0] * 50 + [1] * 30, dtype=np.int64)
    y_ext = np.array([0] * 20 + [1] * 10, dtype=np.int64)

    x_train = rng.normal(loc=6.0, scale=1.0, size=(n_train, n_genes)).astype(np.float32)
    x_train[y_train == 1, :8] += 1.4
    # Simulate additive + multiplicative platform shift in external cohort
    x_ext = (rng.normal(loc=6.0, scale=1.0, size=(n_ext, n_genes)) * 1.3 + 2.5).astype(np.float32)
    x_ext[y_ext == 1, :8] += 1.8

    sw = apply_sample_wise_zscore(x_ext)
    assert np.allclose(np.mean(sw, axis=1), 0.0, atol=1e-5)
    assert np.allclose(np.std(sw, axis=1), 1.0, atol=1e-5)

    prep = FoldSafeGenePreprocessor(normalization_mode="sample_then_gene_zscore", top_k_variance=20)
    z_tr = prep.fit_transform(x_train)
    assert z_tr.shape == (n_train, 20)

    ci = bootstrap_binary_metric(y_ext, np.linspace(0.1, 0.9, n_ext), metric="auroc", n_bootstrap=100)
    assert ci.ci_low <= ci.estimate <= ci.ci_high

    shift_auroc = compute_adversarial_shift_auroc(
        x_train, x_ext, normalization_mode="train_gene_zscore", random_seed=42
    )
    assert shift_auroc > 0.85

    discordance = ["concordant" if i % 4 != 0 else "discordant" for i in range(n_train)]
    bk_mask = np.array([i < 5 for i in range(n_train)], dtype=bool)
    res = run_cv_and_external_baseline(
        x_train=x_train,
        y_train=y_train,
        family="l2_logistic_all_genes",
        normalization_mode="sample_then_gene_zscore",
        n_splits=4,
        n_bootstrap=100,
        external_cohorts={"SYNTH_EXT": (x_ext, y_ext)},
        discordance_flags_train=discordance,
        bk_mask_train=bk_mask,
    )
    assert res["internal_cv_biopsy_level"]["auroc"]["estimate"] > 0.80
    assert res["external_cohorts"]["SYNTH_EXT"]["auroc"]["estimate"] > 0.80
    assert "concordant" in res["discordance_stratified_oof"]
    assert "discordant" in res["discordance_stratified_oof"]
    assert res["bk_confounder_oof"]["n_bk_samples"] == 5
