"""Validated bulk molecular expression container and deterministic pathway scoring."""

from __future__ import annotations

import hashlib
from dataclasses import dataclass

import numpy as np

from nephrogen.preprocessing.pipeline import validate_finite_matrix


@dataclass(frozen=True)
class MolecularMatrix:
    """Validated samples x genes bulk expression matrix with provenance tags."""

    dataset_id: str
    sample_ids: tuple[str, ...]
    gene_names: tuple[str, ...]
    values: np.ndarray
    is_synthetic: bool = False
    normalization_method: str = "raw"

    def __post_init__(self) -> None:
        arr = validate_finite_matrix(self.values, name=f"MolecularMatrix({self.dataset_id})")
        if arr.shape != (len(self.sample_ids), len(self.gene_names)):
            raise ValueError(
                f"Shape mismatch: values={arr.shape}, "
                f"samples={len(self.sample_ids)}, genes={len(self.gene_names)}."
            )
        if len(set(self.sample_ids)) != len(self.sample_ids):
            raise ValueError("sample_ids must be unique within MolecularMatrix.")
        if len(set(self.gene_names)) != len(self.gene_names):
            raise ValueError("gene_names must be unique within MolecularMatrix.")
        object.__setattr__(self, "values", arr)

    @property
    def shape(self) -> tuple[int, int]:
        return (len(self.sample_ids), len(self.gene_names))

    def content_sha256(self) -> str:
        """Compute a deterministic SHA-256 digest of matrix structure and values."""
        hasher = hashlib.sha256()
        hasher.update(self.dataset_id.encode("utf-8"))
        hasher.update(",".join(self.sample_ids).encode("utf-8"))
        hasher.update(",".join(self.gene_names).encode("utf-8"))
        hasher.update(np.ascontiguousarray(self.values, dtype=np.float32).tobytes())
        return hasher.hexdigest()


def align_molecular_matrices(
    source: MolecularMatrix,
    target: MolecularMatrix,
) -> tuple[MolecularMatrix, MolecularMatrix]:
    """Align two MolecularMatrix objects to their sorted common gene intersection."""
    common_genes = tuple(sorted(set(source.gene_names).intersection(target.gene_names)))
    if not common_genes:
        raise ValueError(
            f"No overlapping genes between '{source.dataset_id}' and '{target.dataset_id}'."
        )

    src_index = {g: i for i, g in enumerate(source.gene_names)}
    tgt_index = {g: i for i, g in enumerate(target.gene_names)}
    src_cols = [src_index[g] for g in common_genes]
    tgt_cols = [tgt_index[g] for g in common_genes]

    aligned_src = MolecularMatrix(
        dataset_id=source.dataset_id,
        sample_ids=source.sample_ids,
        gene_names=common_genes,
        values=source.values[:, src_cols],
        is_synthetic=source.is_synthetic,
        normalization_method=source.normalization_method,
    )
    aligned_tgt = MolecularMatrix(
        dataset_id=target.dataset_id,
        sample_ids=target.sample_ids,
        gene_names=common_genes,
        values=target.values[:, tgt_cols],
        is_synthetic=target.is_synthetic,
        normalization_method=target.normalization_method,
    )
    return aligned_src, aligned_tgt


def compute_gene_signature_scores(
    matrix: MolecularMatrix,
    signatures: dict[str, list[str]],
    *,
    min_overlap: int = 2,
) -> tuple[np.ndarray, tuple[str, ...]]:
    """Compute mean expression score per gene signature using strictly available genes."""
    if not signatures:
        raise ValueError("signatures mapping cannot be empty.")

    gene_to_idx = {gene: idx for idx, gene in enumerate(matrix.gene_names)}
    signature_names = tuple(signatures.keys())
    scores = np.zeros((matrix.shape[0], len(signature_names)), dtype=np.float32)

    for col_idx, sig_name in enumerate(signature_names):
        present = [gene_to_idx[g] for g in signatures[sig_name] if g in gene_to_idx]
        if len(present) < min_overlap:
            raise ValueError(
                f"Signature '{sig_name}' has only {len(present)} overlapping genes "
                f"(minimum required: {min_overlap})."
            )
        scores[:, col_idx] = np.mean(matrix.values[:, present], axis=1, dtype=np.float64).astype(
            np.float32
        )

    return scores, signature_names
