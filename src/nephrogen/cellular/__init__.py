"""Sparse single-cell cellular-state references and NNLS bulk deconvolution."""

from nephrogen.cellular.deconvolution import (
    CellularReferenceSignature,
    CellularStateMatrix,
    build_sparse_reference_signature,
    deconvolve_bulk_nnls,
)

__all__ = [
    "CellularReferenceSignature",
    "CellularStateMatrix",
    "build_sparse_reference_signature",
    "deconvolve_bulk_nnls",
]
