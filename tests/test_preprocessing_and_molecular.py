"""Unit tests for fold-safe preprocessing and bulk molecular matrix operations."""

from __future__ import annotations

import numpy as np
import pytest

from nephrogen.molecular import (
    MolecularMatrix,
    align_molecular_matrices,
    compute_gene_signature_scores,
)
from nephrogen.preprocessing import FoldSafeExpressionPreprocessor
from nephrogen.preprocessing.pipeline import DataQualityError


def test_fold_safe_preprocessor_drops_zero_variance_and_avoids_val_leakage() -> None:
    x_train = np.array(
        [
            [1.0, 5.0, 10.0],
            [2.0, 5.0, 20.0],
            [3.0, 5.0, 30.0],
        ],
        dtype=np.float32,
    )
    # Validation has extreme shifted values that must NOT affect fit statistics
    x_val = np.array([[100.0, 999.0, 200.0]], dtype=np.float32)

    prep = FoldSafeExpressionPreprocessor(min_variance=1e-6, standardize=True)
    z_train = prep.fit_transform(x_train)
    z_val = prep.transform(x_val)

    assert prep.qc_report.dropped_low_variance_indices == (1,)
    assert z_train.shape == (3, 2)
    assert z_val.shape == (1, 2)
    assert np.allclose(np.mean(z_train, axis=0), 0.0, atol=1e-5)
    assert np.allclose(np.std(z_train, axis=0), 1.0, atol=1e-5)
    # Column 0 training mean=2.0, std=sqrt(2/3); val=100 -> (100 - 2)/sqrt(2/3) > 100
    assert z_val[0, 0] > 100.0


def test_preprocessor_rejects_non_finite_values() -> None:
    x_bad = np.array([[1.0, np.nan], [2.0, 3.0]], dtype=np.float32)
    with pytest.raises(DataQualityError, match="non-finite"):
        FoldSafeExpressionPreprocessor().fit(x_bad)


def test_molecular_matrix_alignment_signature_scoring_and_hash() -> None:
    src = MolecularMatrix(
        dataset_id="SYNTH_SRC",
        sample_ids=("SYNTH_S1", "SYNTH_S2"),
        gene_names=("SYNTH_G3", "SYNTH_G1", "SYNTH_G2"),
        values=np.array([[3.0, 1.0, 2.0], [6.0, 4.0, 5.0]], dtype=np.float32),
        is_synthetic=True,
    )
    tgt = MolecularMatrix(
        dataset_id="SYNTH_TGT",
        sample_ids=("SYNTH_T1",),
        gene_names=("SYNTH_G2", "SYNTH_G4", "SYNTH_G1"),
        values=np.array([[20.0, 40.0, 10.0]], dtype=np.float32),
        is_synthetic=True,
    )

    a_src, a_tgt = align_molecular_matrices(src, tgt)
    assert a_src.gene_names == ("SYNTH_G1", "SYNTH_G2")
    assert a_tgt.gene_names == ("SYNTH_G1", "SYNTH_G2")
    assert np.allclose(a_src.values[0], [1.0, 2.0])
    assert np.allclose(a_tgt.values[0], [10.0, 20.0])

    scores, names = compute_gene_signature_scores(
        a_src,
        {"SYNTH_PATHWAY_A": ["SYNTH_G1", "SYNTH_G2", "SYNTH_MISSING"]},
        min_overlap=2,
    )
    assert names == ("SYNTH_PATHWAY_A",)
    assert np.allclose(scores[:, 0], [1.5, 4.5])
    assert len(a_src.content_sha256()) == 64
