"""Unit tests for grouped CV leakage guards, calibration metrics, conformal sets, and explainability."""

from __future__ import annotations

import numpy as np
import pytest

from nephrogen.explainability import (
    summarize_discordance_behavior,
    summarize_linear_modality_contributions,
)
from nephrogen.ingestion import (
    BiologicalCompartment,
    DataModality,
    PhenotypeLabel,
    SampleRecord,
    generate_synthetic_allograft_bundle,
)
from nephrogen.validation import (
    ConformalPredictor,
    DataLeakageError,
    assert_no_group_leakage,
    build_grouped_stratified_splits,
    compute_expected_calibration_error,
    compute_multiclass_brier_score,
)


def test_grouped_splits_guarantee_zero_patient_overlap_with_repeat_biopsies() -> None:
    bundle = generate_synthetic_allograft_bundle(
        n_subjects=32,
        repeat_biopsy_fraction=0.5,
        seed=99,
    )
    # Confirm repeat biopsies were indeed generated
    assert len(bundle.samples) > 32

    manifest = build_grouped_stratified_splits(
        bundle.samples,
        n_splits=4,
        group_column="subject_id",
        random_seed=99,
    )
    assert manifest.leakage_verified is True
    assert len(manifest.folds) == 4
    for fold in manifest.folds:
        assert fold.train_groups.isdisjoint(fold.val_groups)


def test_leakage_guard_raises_on_shared_subject_or_pooled_unknown() -> None:
    with pytest.raises(DataLeakageError, match="Leakage detected"):
        assert_no_group_leakage({"SUBJ_1", "SUBJ_2"}, {"SUBJ_2", "SUBJ_3"})

    pooled_sample = SampleRecord(
        sample_id="SYNTH_POOL_01",
        dataset_id="SYNTH_POOL",
        subject_id="UNKNOWN_POOLED",
        compartment=BiologicalCompartment.SYNTHETIC,
        modality=DataModality.SCRNA_SEQ,
        phenotype_label=PhenotypeLabel.TCMR,
        is_synthetic=True,
    )
    with pytest.raises(DataLeakageError, match="UNKNOWN_POOLED"):
        build_grouped_stratified_splits([pooled_sample], n_splits=2)


def test_calibration_metrics_and_conformal_prediction_sets() -> None:
    y_cal = np.array([0, 1, 2, 0, 1, 2, 0, 1, 2, 0], dtype=np.int64)
    probs_cal = np.array(
        [
            [0.85, 0.10, 0.05],
            [0.10, 0.80, 0.10],
            [0.05, 0.15, 0.80],
            [0.70, 0.20, 0.10],
            [0.15, 0.75, 0.10],
            [0.10, 0.10, 0.80],
            [0.90, 0.05, 0.05],
            [0.20, 0.65, 0.15],
            [0.10, 0.20, 0.70],
            [0.42, 0.38, 0.20],
        ],
        dtype=np.float64,
    )

    brier = compute_multiclass_brier_score(y_cal, probs_cal)
    summary = compute_expected_calibration_error(y_cal, probs_cal, n_bins=5)
    assert 0.0 <= brier < 0.30
    assert np.isclose(brier, summary.brier_score)
    assert 0.0 <= summary.expected_calibration_error <= 1.0

    cp = ConformalPredictor(alpha=0.10).fit(y_cal, probs_cal)
    # With min calibration true-class prob = 0.42, q_hat = 0.58 -> threshold = 0.42.
    # Confident vector yields singleton set (0,); ambiguous split yields multi-class set (0, 1).
    probs_eval = np.array(
        [
            [0.92, 0.04, 0.04],
            [0.46, 0.44, 0.10],
        ],
        dtype=np.float64,
    )
    pred_sets = cp.predict_sets(probs_eval)
    assert pred_sets[0] == (0,)
    assert pred_sets[1] == (0, 1)


def test_explainability_modality_shares_and_discordance_report() -> None:
    coef = np.array([[1.0, -1.0, 2.0, 0.0], [0.5, 0.5, 1.0, 2.0]])
    shares = summarize_linear_modality_contributions(
        coef,
        {"molecular": (0, 2), "cellular_prior": (2, 4)},
    )
    total = sum(item.l1_share for item in shares)
    assert np.isclose(total, 1.0)
    by_name = {item.modality: item.l1_share for item in shares}
    assert by_name["cellular_prior"] > by_name["molecular"]

    bundle = generate_synthetic_allograft_bundle(n_subjects=16, seed=5)
    y = np.zeros(len(bundle.samples), dtype=np.int64)
    probs = np.tile(np.array([[0.7, 0.3]], dtype=np.float64), (len(bundle.samples), 1))
    sets = [(0,) if i % 2 == 0 else (0, 1) for i in range(len(bundle.samples))]
    report = summarize_discordance_behavior(
        samples=bundle.samples,
        y_true=y,
        probs=probs,
        conformal_sets=sets,
    )
    assert report.is_synthetic is True
    assert "concordant" in report.strata
    assert "discordant" in report.strata
