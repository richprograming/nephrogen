"""End-to-end integration test verifying config loading, reproducibility, and synthetic pipeline."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression

from nephrogen.cellular import build_sparse_reference_signature, deconvolve_bulk_nnls
from nephrogen.config import load_experiment_config, set_global_seed
from nephrogen.ingestion import generate_synthetic_allograft_bundle
from nephrogen.logging_utils import JsonLogFormatter, configure_logging
from nephrogen.molecular import MolecularMatrix
from nephrogen.multimodal import integrate_prior_mediated_features
from nephrogen.preprocessing import FoldSafeExpressionPreprocessor
from nephrogen.validation import build_grouped_stratified_splits, compute_expected_calibration_error

REPO_ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = REPO_ROOT / "configs" / "study_v0_1_synthetic_smoke.yaml"


def _run_synthetic_experiment() -> tuple[float, float]:
    cfg = load_experiment_config(CONFIG_PATH)
    assert cfg.allow_synthetic_data is True
    set_global_seed(cfg.random_seed)

    bundle = generate_synthetic_allograft_bundle(seed=cfg.random_seed)
    bulk = MolecularMatrix(
        dataset_id=bundle.bulk_provenance.dataset_id,
        sample_ids=tuple(s.sample_id for s in bundle.samples),
        gene_names=tuple(bundle.gene_names),
        values=bundle.bulk_expression,
        is_synthetic=True,
    )
    ref = build_sparse_reference_signature(
        reference_dataset_id=bundle.reference_provenance.dataset_id,
        counts_sparse=bundle.sc_reference_sparse,
        gene_names=bundle.gene_names,
        cell_state_labels=bundle.sc_cell_states,
        is_synthetic=True,
    )
    cellular = deconvolve_bulk_nnls(
        bulk,
        ref,
        normalize_proportions=cfg.deconvolution.normalize_proportions,
    )
    integrated = integrate_prior_mediated_features(bulk=bulk, cellular_states=cellular)
    splits = build_grouped_stratified_splits(
        bundle.samples,
        n_splits=cfg.validation.n_splits,
        group_column=cfg.validation.group_column,
        random_seed=cfg.random_seed,
    )

    labels = sorted({s.phenotype_label.value for s in bundle.samples})
    label_map = {lbl: idx for idx, lbl in enumerate(labels)}
    y_all = np.array([label_map[s.phenotype_label.value] for s in bundle.samples], dtype=np.int64)
    oof = np.zeros((len(bundle.samples), len(labels)), dtype=np.float64)

    for fold in splits.folds:
        tr = np.array(fold.train_indices, dtype=np.int64)
        va = np.array(fold.val_indices, dtype=np.int64)
        prep = FoldSafeExpressionPreprocessor(
            min_variance=cfg.preprocessing.min_gene_variance,
            standardize=cfg.preprocessing.standardize_within_fold,
        )
        x_tr = prep.fit_transform(integrated.features[tr])
        x_va = prep.transform(integrated.features[va])

        model = LogisticRegression(max_iter=500, random_state=cfg.random_seed)
        model.fit(x_tr, y_all[tr])
        oof[va] = model.predict_proba(x_va)

    cal = compute_expected_calibration_error(y_all, oof, n_bins=cfg.validation.calibration_bins)
    return cal.brier_score, cal.expected_calibration_error


def test_end_to_end_synthetic_pipeline_is_reproducible() -> None:
    brier_1, ece_1 = _run_synthetic_experiment()
    brier_2, ece_2 = _run_synthetic_experiment()
    assert np.isclose(brier_1, brier_2, atol=1e-12)
    assert np.isclose(ece_1, ece_2, atol=1e-12)
    assert 0.0 <= brier_1 <= 2.0
    assert 0.0 <= ece_1 <= 1.0


def test_structured_json_logging_outputs_valid_json() -> None:
    logger = configure_logging(logger_name="nephrogen.test_json")
    record = logger.makeRecord(
        name="nephrogen.test_json",
        level=logging.INFO,
        fn="test",
        lno=1,
        msg="Structured test event",
        args=(),
        exc_info=None,
        extra={"context": {"dataset_id": "SYNTH_BULK_001"}},
    )
    rendered = JsonLogFormatter().format(record)
    parsed = json.loads(rendered)
    assert parsed["message"] == "Structured test event"
    assert parsed["context"]["dataset_id"] == "SYNTH_BULK_001"
    assert "timestamp_utc" in parsed
