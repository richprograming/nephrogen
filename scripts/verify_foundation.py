"""CLI verification script for NEPHROGEN Milestone 01 engineering foundation.

Validates:
1. The audited NCBI GEO dataset provenance registry (`data/metadata/dataset_registry.yaml`).
2. The YAML study configuration (`configs/study_v0_1_synthetic_smoke.yaml`).
3. An end-to-end engineering smoke test on explicitly labeled SYNTHETIC fixtures.

NOTE: Outputs from synthetic fixtures verify software engineering contracts ONLY and carry
zero scientific or clinical meaning.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression

from nephrogen.cellular import build_sparse_reference_signature, deconvolve_bulk_nnls
from nephrogen.config import load_experiment_config, set_global_seed
from nephrogen.explainability import (
    summarize_discordance_behavior,
    summarize_linear_modality_contributions,
)
from nephrogen.ingestion import generate_synthetic_allograft_bundle, load_dataset_registry
from nephrogen.logging_utils import configure_logging
from nephrogen.molecular import MolecularMatrix
from nephrogen.multimodal import integrate_prior_mediated_features
from nephrogen.preprocessing import FoldSafeExpressionPreprocessor
from nephrogen.validation import (
    ConformalPredictor,
    build_grouped_stratified_splits,
    compute_expected_calibration_error,
)


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify NEPHROGEN Milestone 01 foundation.")
    parser.add_argument(
        "--registry",
        type=Path,
        default=Path("data/metadata/dataset_registry.yaml"),
        help="Path to dataset provenance registry YAML.",
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path("configs/study_v0_1_synthetic_smoke.yaml"),
        help="Path to experiment configuration YAML.",
    )
    args = parser.parse_args()

    logger = configure_logging()

    registry = load_dataset_registry(args.registry)
    logger.info(
        "Validated dataset provenance registry",
        extra={
            "context": {
                "registry_version": registry.registry_version,
                "n_datasets": len(registry.datasets),
                "dataset_ids": registry.list_ids(),
            }
        },
    )

    config = load_experiment_config(args.config)
    if not config.allow_synthetic_data:
        raise RuntimeError(
            "verify_foundation.py only runs on synthetic fixtures; set allow_synthetic_data: true."
        )
    set_global_seed(config.random_seed)

    bundle = generate_synthetic_allograft_bundle(seed=config.random_seed)
    bulk_matrix = MolecularMatrix(
        dataset_id=bundle.bulk_provenance.dataset_id,
        sample_ids=tuple(s.sample_id for s in bundle.samples),
        gene_names=tuple(bundle.gene_names),
        values=bundle.bulk_expression,
        is_synthetic=True,
    )
    ref_sig = build_sparse_reference_signature(
        reference_dataset_id=bundle.reference_provenance.dataset_id,
        counts_sparse=bundle.sc_reference_sparse,
        gene_names=bundle.gene_names,
        cell_state_labels=bundle.sc_cell_states,
        is_synthetic=True,
    )
    cellular_states = deconvolve_bulk_nnls(
        bulk_matrix,
        ref_sig,
        normalize_proportions=config.deconvolution.normalize_proportions,
    )
    integrated = integrate_prior_mediated_features(
        bulk=bulk_matrix,
        cellular_states=cellular_states,
    )

    splits = build_grouped_stratified_splits(
        bundle.samples,
        n_splits=config.validation.n_splits,
        group_column=config.validation.group_column,
        random_seed=config.random_seed,
    )

    label_vocab = sorted({s.phenotype_label.value for s in bundle.samples})
    label_to_int = {label: idx for idx, label in enumerate(label_vocab)}
    y_all = np.array([label_to_int[s.phenotype_label.value] for s in bundle.samples], dtype=np.int64)

    oof_probs = np.zeros((len(bundle.samples), len(label_vocab)), dtype=np.float64)
    last_coef: np.ndarray | None = None
    for fold in splits.folds:
        train_idx = np.array(fold.train_indices, dtype=np.int64)
        val_idx = np.array(fold.val_indices, dtype=np.int64)

        prep = FoldSafeExpressionPreprocessor(
            min_variance=config.preprocessing.min_gene_variance,
            standardize=config.preprocessing.standardize_within_fold,
        )
        x_train = prep.fit_transform(integrated.features[train_idx])
        x_val = prep.transform(integrated.features[val_idx])

        clf = LogisticRegression(max_iter=500, random_state=config.random_seed)
        clf.fit(x_train, y_all[train_idx])
        oof_probs[val_idx] = clf.predict_proba(x_val)
        last_coef = clf.coef_

    cal = compute_expected_calibration_error(
        y_all,
        oof_probs,
        n_bins=config.validation.calibration_bins,
    )
    conformal = ConformalPredictor(alpha=config.validation.conformal_alpha).fit(y_all, oof_probs)
    pred_sets = conformal.predict_sets(oof_probs)
    discordance = summarize_discordance_behavior(
        samples=bundle.samples,
        y_true=y_all,
        probs=oof_probs,
        conformal_sets=pred_sets,
    )
    contributions = summarize_linear_modality_contributions(
        last_coef if last_coef is not None else np.zeros((1, integrated.features.shape[1])),
        integrated.modality_blocks,
    )

    logger.info(
        "SYNTHETIC_SMOKE pipeline verification passed (NON-BIOLOGICAL SOFTWARE TEST)",
        extra={
            "context": {
                "is_synthetic": True,
                "n_samples": len(bundle.samples),
                "leakage_verified": splits.leakage_verified,
                "synthetic_brier": round(cal.brier_score, 4),
                "synthetic_ece": round(cal.expected_calibration_error, 4),
                "strata_evaluated": list(discordance.strata.keys()),
                "modality_l1_shares": {c.modality: round(c.l1_share, 4) for c in contributions},
            }
        },
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
