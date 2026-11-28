"""Sparse single-cell reference signature extraction and NNLS bulk deconvolution.

Designed explicitly for memory-constrained CPU workstations (~14 GB RAM):
accepts `scipy.sparse.spmatrix` inputs without densifying the full single-cell count matrix.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.optimize import nnls

from nephrogen.molecular.expression import MolecularMatrix


@dataclass(frozen=True)
class CellularReferenceSignature:
    """Mean expression reference profiles (genes x cell_states) derived from sparse scRNA-seq."""

    reference_dataset_id: str
    gene_names: tuple[str, ...]
    cell_states: tuple[str, ...]
    signature_matrix: np.ndarray  # shape: (n_genes, n_cell_states), float32
    is_synthetic: bool = False


@dataclass(frozen=True)
class CellularStateMatrix:
    """Inferred cellular-state proportions (samples x cell_states) for bulk biopsies."""

    bulk_dataset_id: str
    reference_dataset_id: str
    sample_ids: tuple[str, ...]
    cell_states: tuple[str, ...]
    proportions: np.ndarray  # shape: (n_samples, n_cell_states), float32
    residuals: np.ndarray  # shape: (n_samples,), float32
    is_synthetic: bool = False


def build_sparse_reference_signature(
    *,
    reference_dataset_id: str,
    counts_sparse: sparse.spmatrix,
    gene_names: list[str] | tuple[str, ...],
    cell_state_labels: list[str] | tuple[str, ...],
    is_synthetic: bool = False,
) -> CellularReferenceSignature:
    """Build a (genes x cell_states) reference signature directly from a sparse scRNA-seq matrix."""
    if not sparse.issparse(counts_sparse):
        raise TypeError(
            "counts_sparse must be a scipy.sparse matrix to prevent dense single-cell OOM."
        )

    csr = counts_sparse.tocsr().astype(np.float32)
    n_cells, n_genes = csr.shape
    if n_cells != len(cell_state_labels):
        raise ValueError(
            f"Row count ({n_cells}) does not match cell_state_labels ({len(cell_state_labels)})."
        )
    if n_genes != len(gene_names):
        raise ValueError(
            f"Column count ({n_genes}) does not match gene_names ({len(gene_names)})."
        )

    unique_states = tuple(sorted(set(cell_state_labels)))
    if len(unique_states) < 2:
        raise ValueError("Reference must contain at least 2 distinct cellular states.")

    labels_arr = np.asarray(cell_state_labels)
    sig = np.zeros((n_genes, len(unique_states)), dtype=np.float32)
    for col_idx, state in enumerate(unique_states):
        row_mask = labels_arr == state
        state_mean = np.asarray(csr[row_mask].mean(axis=0)).ravel()
        sig[:, col_idx] = state_mean.astype(np.float32)

    return CellularReferenceSignature(
        reference_dataset_id=reference_dataset_id,
        gene_names=tuple(gene_names),
        cell_states=unique_states,
        signature_matrix=sig,
        is_synthetic=is_synthetic,
    )


def deconvolve_bulk_nnls(
    bulk: MolecularMatrix,
    reference: CellularReferenceSignature,
    *,
    normalize_proportions: bool = True,
    l2_penalty: float = 0.0,
) -> CellularStateMatrix:
    """Estimate cellular-state proportions in bulk expression samples via (optionally ridge-regularized) NNLS.

    When `l2_penalty > 0`, solves the Tikhonov-regularized non-negative least squares problem
    `min_{x >= 0} ||Ax - b||_2^2 + l2_penalty * ||x||_2^2` via augmented design matrix,
    mitigating collinearity collapse across related immune populations (e.g. NK vs. CD8+ T cells).
    """
    if l2_penalty < 0.0:
        raise ValueError("l2_penalty must be non-negative.")
    if bulk.is_synthetic != reference.is_synthetic:
        raise ValueError(
            "Cannot deconvolve a real bulk cohort with a synthetic reference or vice versa."
        )

    common_genes = sorted(set(bulk.gene_names).intersection(reference.gene_names))
    if len(common_genes) < len(reference.cell_states):
        raise ValueError(
            f"Insufficient overlapping genes ({len(common_genes)}) for "
            f"{len(reference.cell_states)} cellular states."
        )

    bulk_idx = {g: i for i, g in enumerate(bulk.gene_names)}
    ref_idx = {g: i for i, g in enumerate(reference.gene_names)}

    design_matrix = reference.signature_matrix[[ref_idx[g] for g in common_genes], :].astype(
        np.float64
    )
    bulk_subset = bulk.values[:, [bulk_idx[g] for g in common_genes]].astype(np.float64)

    n_samples = bulk_subset.shape[0]
    n_states = len(reference.cell_states)
    props = np.zeros((n_samples, n_states), dtype=np.float32)
    residuals = np.zeros(n_samples, dtype=np.float32)

    if l2_penalty > 0.0:
        # Scale penalty relative to mean column energy so lambda is comparable across gene scales
        col_scale = float(np.sqrt(np.mean(np.sum(design_matrix**2, axis=0))))
        reg_block = np.eye(n_states, dtype=np.float64) * (np.sqrt(l2_penalty) * max(col_scale, 1.0))
        aug_design = np.vstack([design_matrix, reg_block])
        zeros_pad = np.zeros(n_states, dtype=np.float64)
    else:
        aug_design = design_matrix
        zeros_pad = np.empty(0, dtype=np.float64)

    for i in range(n_samples):
        rhs = np.concatenate([bulk_subset[i], zeros_pad]) if l2_penalty > 0.0 else bulk_subset[i]
        coef, residual = nnls(aug_design, rhs)
        total = float(np.sum(coef))
        if normalize_proportions and total > 1e-12:
            coef = coef / total
        props[i] = coef.astype(np.float32)
        residuals[i] = float(residual)

    return CellularStateMatrix(
        bulk_dataset_id=bulk.dataset_id,
        reference_dataset_id=reference.reference_dataset_id,
        sample_ids=bulk.sample_ids,
        cell_states=reference.cell_states,
        proportions=props,
        residuals=residuals,
        is_synthetic=bulk.is_synthetic,
    )
