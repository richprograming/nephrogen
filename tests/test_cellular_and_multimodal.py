"""Unit tests for sparse cellular deconvolution and multimodal pairing guardrails."""

from __future__ import annotations

import numpy as np
import pytest

from nephrogen.cellular import build_sparse_reference_signature, deconvolve_bulk_nnls
from nephrogen.ingestion import generate_synthetic_allograft_bundle
from nephrogen.molecular import MolecularMatrix
from nephrogen.multimodal import (
    UnpairedCohortError,
    integrate_prior_mediated_features,
    verify_direct_pairing_allowed,
)


def test_sparse_reference_rejects_dense_matrix() -> None:
    dense = np.ones((10, 5), dtype=np.float32)
    with pytest.raises(TypeError, match="scipy.sparse"):
        build_sparse_reference_signature(
            reference_dataset_id="SYNTH_REF",
            counts_sparse=dense,  # type: ignore[arg-type]
            gene_names=[f"SYNTH_G{i}" for i in range(5)],
            cell_state_labels=["A"] * 5 + ["B"] * 5,
            is_synthetic=True,
        )


def test_nnls_deconvolution_recovers_dominant_synthetic_states() -> None:
    bundle = generate_synthetic_allograft_bundle(n_subjects=20, n_genes=64, seed=7)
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
    deconv = deconvolve_bulk_nnls(bulk, ref, normalize_proportions=True)

    assert deconv.proportions.shape == (len(bundle.samples), len(ref.cell_states))
    assert np.all(deconv.proportions >= 0.0)
    assert np.allclose(np.sum(deconv.proportions, axis=1), 1.0, atol=1e-5)

    # Check positive correlation with ground-truth synthetic mixture weights
    # Align state ordering between sorted ref.cell_states and bundle generator order
    gen_states = [
        "SYNTH_STATE_PARENCHYMAL",
        "SYNTH_STATE_CYTOTOXIC_T",
        "SYNTH_STATE_INNATE_FCGR3A",
        "SYNTH_STATE_INFILTRATING_FIBROBLAST",
    ]
    perm = [gen_states.index(state) for state in ref.cell_states]
    true_aligned = bundle.true_cell_proportions[:, perm]
    corr = float(np.corrcoef(true_aligned.ravel(), deconv.proportions.ravel())[0, 1])
    assert corr > 0.70

    # Ridge-regularized NNLS mitigates collinearity collapse while remaining non-negative and normalized
    deconv_ridge = deconvolve_bulk_nnls(bulk, ref, normalize_proportions=True, l2_penalty=0.05)
    assert deconv_ridge.proportions.shape == deconv.proportions.shape
    assert np.all(deconv_ridge.proportions >= 0.0)
    assert np.allclose(np.sum(deconv_ridge.proportions, axis=1), 1.0, atol=1e-5)


def test_unpaired_cohorts_cannot_be_directly_paired() -> None:
    bundle = generate_synthetic_allograft_bundle(n_subjects=12, seed=11)
    with pytest.raises(UnpairedCohortError, match="Direct sample-level pairing forbidden"):
        verify_direct_pairing_allowed(bundle.bulk_provenance, bundle.reference_provenance)


def test_prior_mediated_integration_tracks_modality_blocks() -> None:
    bundle = generate_synthetic_allograft_bundle(n_subjects=12, n_genes=24, seed=13)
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
    deconv = deconvolve_bulk_nnls(bulk, ref)
    integrated = integrate_prior_mediated_features(bulk=bulk, cellular_states=deconv)

    assert integrated.features.shape == (len(bundle.samples), 24 + len(ref.cell_states))
    assert integrated.modality_blocks["molecular"] == (0, 24)
    assert integrated.modality_blocks["cellular_prior"] == (24, 24 + len(ref.cell_states))
    assert integrated.integration_mode == "prior_mediated_deconvolution"
