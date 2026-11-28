"""Sparse scRNA-seq DGE ingestion, QC, canonical kidney allograft cell-state annotation, and marker extraction.

Engineered specifically for local CPU workstations (~14 GB RAM): streams `.dge.txt.gz` files
directly into `scipy.sparse.csr_matrix` (cells x genes, float32) without dense materialization.
"""

from __future__ import annotations

import gzip
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import sparse

from nephrogen.cellular.deconvolution import CellularReferenceSignature

# Canonical human kidney & allograft cell-state marker panels grounded in
# Suryawanshi et al. (PLOS ONE 2022, GSE151671) and Lamarthée et al. (Nat Commun 2023).
KIDNEY_ALLOGRAFT_CELL_STATE_MARKERS: dict[str, tuple[str, ...]] = {
    "proximal_tubule": ("LRP2", "CUBN", "SLC13A3", "ALDOB", "GPX3", "NAT8", "PDZK1"),
    "loop_distal_collecting": (
        "UMOD",
        "SLC12A1",
        "SLC12A3",
        "CALB1",
        "AQP2",
        "FXYD4",
        "KRT8",
        "KRT18",
        "EPCAM",
    ),
    "endothelial_activated": (
        "PECAM1",
        "CDH5",
        "KDR",
        "PLVAP",
        "EMCN",
        "ACKR1",
        "VWF",
        "PLA1A",
        "ROBO4",
    ),
    "fibroblast_myofibroblast": (
        "COL1A1",
        "COL1A2",
        "COL3A1",
        "DCN",
        "LUM",
        "PDGFRB",
        "ACTA2",
        "TAGLN",
        "POSTN",
        "FN1",
    ),
    "cytotoxic_t_cell": (
        "CD3D",
        "CD3E",
        "CD8A",
        "CD8B",
        "GZMA",
        "GZMB",
        "GZMK",
        "PRF1",
        "CCL5",
        "NKG7",
        "CXCR3",
    ),
    "nk_innate_fcgr3a": (
        "GNLY",
        "KLRD1",
        "KLRB1",
        "KLRF1",
        "FCGR3A",
        "TYROBP",
        "NCAM1",
        "FGFBP2",
        "XCL1",
        "XCL2",
    ),
    "monocyte_macrophage": (
        "CD14",
        "LYZ",
        "C1QA",
        "C1QB",
        "C1QC",
        "CD68",
        "CD163",
        "MS4A7",
        "LST1",
        "FCER1G",
        "HLA-DRA",
    ),
    "b_cell_plasmablast": (
        "MS4A1",
        "CD79A",
        "CD79B",
        "CD19",
        "MZB1",
        "JCHAIN",
        "IGHG1",
        "IGKC",
        "SDC1",
    ),
    "injury_dedifferentiated_epithelium": (
        "HAVCR1",
        "LCN2",
        "VCAM1",
        "SOX9",
        "PROM1",
        "SPP1",
        "MMP7",
        "ITGB6",
        "KRT7",
        "CD24",
    ),
}


@dataclass(frozen=True)
class SparseSingleCellAtlas:
    """Memory-safe sparse scRNA-seq container (cells x genes in CSR float32)."""

    dataset_id: str
    counts_csr: sparse.csr_matrix
    log1p_cp10k_csr: sparse.csr_matrix
    gene_names: tuple[str, ...]
    cell_barcodes: tuple[str, ...]
    sample_origins: tuple[str, ...]
    cell_states: tuple[str, ...]
    qc_summary: dict[str, int]
    is_synthetic: bool = False


def load_dge_gz_to_sparse_cells_by_genes(
    dge_files: list[tuple[str, Path]],
    *,
    allowed_genes: frozenset[str] | None = None,
    min_genes_per_cell: int = 200,
    min_counts_per_cell: int = 500,
    max_mt_fraction: float = 0.25,
) -> tuple[sparse.csr_matrix, tuple[str, ...], tuple[str, ...], tuple[str, ...], dict[str, int]]:
    """Stream multiple Drop-seq/10x `.dge.txt.gz` files (genes x cells) into one CSR (cells x genes)."""
    if not dge_files:
        raise ValueError("dge_files cannot be empty.")

    # Pass 1: discover common or union gene universe across DGE files (filtering to allowed_genes)
    gene_union: set[str] = set()
    for _, path in dge_files:
        with gzip.open(path, mode="rt", encoding="utf-8", errors="replace") as handle:
            _ = handle.readline()  # header
            for line in handle:
                tab_pos = line.find("\t")
                if tab_pos <= 0:
                    continue
                gene = line[:tab_pos].strip().strip('"').upper()
                if allowed_genes is not None and gene not in allowed_genes:
                    continue
                gene_union.add(gene)

    gene_names = tuple(sorted(gene_union))
    if not gene_names:
        raise ValueError("No overlapping genes found across DGE files.")
    gene_to_idx = {g: i for i, g in enumerate(gene_names)}
    n_genes = len(gene_names)

    csr_blocks: list[sparse.csr_matrix] = []
    kept_barcodes: list[str] = []
    kept_origins: list[str] = []
    total_cells_raw = 0
    total_cells_kept = 0

    for sample_tag, path in dge_files:
        with gzip.open(path, mode="rt", encoding="utf-8", errors="replace") as handle:
            header_cells = handle.readline().rstrip("\r\n").split("\t")
            barcodes = [f'{sample_tag}_{b.strip().strip(chr(34))}' for b in header_cells[1:]]
            n_cells = len(barcodes)
            total_cells_raw += n_cells

            total_umi = np.zeros(n_cells, dtype=np.float64)
            mt_umi = np.zeros(n_cells, dtype=np.float64)
            detected_genes = np.zeros(n_cells, dtype=np.int32)

            row_chunks: list[np.ndarray] = []
            col_chunks: list[np.ndarray] = []
            val_chunks: list[np.ndarray] = []

            for raw_line in handle:
                tab_pos = raw_line.find("\t")
                if tab_pos <= 0:
                    continue
                gene = raw_line[:tab_pos].strip().strip('"').upper()
                vals = np.fromstring(raw_line[tab_pos + 1 :], dtype=np.float32, sep="\t")
                if vals.size != n_cells:
                    continue

                nz_cells = np.flatnonzero(vals > 0.0)
                if nz_cells.size == 0:
                    continue
                nz_vals = vals[nz_cells]
                total_umi[nz_cells] += nz_vals
                detected_genes[nz_cells] += 1
                if gene.startswith("MT-"):
                    mt_umi[nz_cells] += nz_vals

                g_idx = gene_to_idx.get(gene)
                if g_idx is not None:
                    row_chunks.append(nz_cells.astype(np.int32))
                    col_chunks.append(np.full(nz_cells.size, g_idx, dtype=np.int32))
                    val_chunks.append(nz_vals.astype(np.float32))

        mt_frac = np.divide(mt_umi, np.maximum(total_umi, 1.0))
        keep_mask = (
            (detected_genes >= min_genes_per_cell)
            & (total_umi >= min_counts_per_cell)
            & (mt_frac <= max_mt_fraction)
        )
        keep_idx = np.flatnonzero(keep_mask)
        if keep_idx.size == 0 or not row_chunks:
            continue

        sample_mat = sparse.coo_matrix(
            (
                np.concatenate(val_chunks),
                (np.concatenate(row_chunks), np.concatenate(col_chunks)),
            ),
            shape=(n_cells, n_genes),
            dtype=np.float32,
        ).tocsr()

        csr_blocks.append(sample_mat[keep_idx])
        kept_barcodes.extend(barcodes[i] for i in keep_idx.tolist())
        kept_origins.extend([sample_tag] * int(keep_idx.size))
        total_cells_kept += int(keep_idx.size)

    if not csr_blocks:
        raise ValueError("Zero cells passed single-cell QC filters.")

    combined_csr = sparse.vstack(csr_blocks, format="csr", dtype=np.float32)
    qc_summary = {
        "n_cells_raw": total_cells_raw,
        "n_cells_after_qc": total_cells_kept,
        "n_genes_retained": n_genes,
        "nnz": int(combined_csr.nnz),
    }
    return combined_csr, gene_names, tuple(kept_barcodes), tuple(kept_origins), qc_summary


def normalize_sparse_log1p_cp10k(counts_csr: sparse.csr_matrix) -> sparse.csr_matrix:
    """Normalize a sparse (cells x genes) count matrix to log1p(CP10k) without densifying."""
    csr = counts_csr.tocsr().astype(np.float32, copy=True)
    row_sums = np.asarray(csr.sum(axis=1)).ravel().astype(np.float64)
    row_sums = np.where(row_sums < 1.0, 1.0, row_sums)
    inv_scale = (10000.0 / row_sums).astype(np.float32)
    # Multiply each CSR row in-place via row repeat counts
    row_nnz = np.diff(csr.indptr)
    csr.data *= np.repeat(inv_scale, row_nnz)
    np.log1p(csr.data, out=csr.data)
    return csr


def annotate_canonical_cell_states(
    log1p_cp10k_csr: sparse.csr_matrix,
    gene_names: tuple[str, ...],
    *,
    marker_panels: dict[str, tuple[str, ...]] | None = None,
    min_score: float = 0.25,
    min_margin: float = 0.10,
) -> tuple[tuple[str, ...], dict[str, int]]:
    """Deterministically annotate single cells into canonical kidney allograft states."""
    panels = marker_panels or KIDNEY_ALLOGRAFT_CELL_STATE_MARKERS
    gene_to_idx = {g: i for i, g in enumerate(gene_names)}
    state_names = tuple(sorted(panels.keys()))
    n_cells = log1p_cp10k_csr.shape[0]
    scores = np.zeros((n_cells, len(state_names)), dtype=np.float32)

    for col_idx, state in enumerate(state_names):
        present = [gene_to_idx[g] for g in panels[state] if g in gene_to_idx]
        if not present:
            continue
        sub = log1p_cp10k_csr[:, present].toarray().astype(np.float32)
        # Standardize each marker across cells so abundant housekeeping markers don't dominate
        col_mean = np.mean(sub, axis=0, keepdims=True)
        col_std = np.std(sub, axis=0, keepdims=True)
        col_std = np.where(col_std < 1e-6, 1.0, col_std)
        z_sub = (sub - col_mean) / col_std
        scores[:, col_idx] = np.mean(z_sub, axis=1)

    labels: list[str] = []
    for i in range(n_cells):
        row = scores[i]
        order = np.argsort(row)[::-1]
        best_val = float(row[order[0]])
        second_val = float(row[order[1]]) if len(order) > 1 else -np.inf
        if best_val >= min_score and (best_val - second_val) >= min_margin:
            labels.append(state_names[int(order[0])])
        else:
            labels.append("unassigned")

    counts = dict(sorted(Counter(labels).items()))
    return tuple(labels), counts


def build_state_marker_signatures_and_reference(
    atlas: SparseSingleCellAtlas,
    *,
    min_cells_per_state: int = 20,
    top_markers_per_state: int = 40,
) -> tuple[CellularReferenceSignature, dict[str, list[str]]]:
    """Extract differentially enriched marker gene programs and a compact NNLS reference signature."""
    labels_arr = np.asarray(atlas.cell_states)
    valid_states = tuple(
        sorted(
            s
            for s in set(atlas.cell_states)
            if s != "unassigned" and int(np.sum(labels_arr == s)) >= min_cells_per_state
        )
    )
    if len(valid_states) < 2:
        raise ValueError(
            f"Need at least 2 annotated states with >= {min_cells_per_state} cells; found {valid_states}."
        )

    n_genes = len(atlas.gene_names)
    n_states = len(valid_states)
    mean_log_profiles = np.zeros((n_genes, n_states), dtype=np.float32)
    mean_linear_profiles = np.zeros((n_genes, n_states), dtype=np.float32)

    # Compute per-state mean in sparse log1p-CP10k and linear CP10k space
    linear_cp10k = atlas.log1p_cp10k_csr.copy()
    np.expm1(linear_cp10k.data, out=linear_cp10k.data)

    for s_idx, state in enumerate(valid_states):
        mask = labels_arr == state
        mean_log_profiles[:, s_idx] = np.asarray(
            atlas.log1p_cp10k_csr[mask].mean(axis=0)
        ).ravel().astype(np.float32)
        mean_linear_profiles[:, s_idx] = np.asarray(
            linear_cp10k[mask].mean(axis=0)
        ).ravel().astype(np.float32)

    # Select state-specific markers via log-fold difference over max other state
    state_markers: dict[str, list[str]] = {}
    selected_gene_indices: set[int] = set()
    for s_idx, state in enumerate(valid_states):
        other_cols = [j for j in range(n_states) if j != s_idx]
        max_other = np.max(mean_log_profiles[:, other_cols], axis=1)
        specificity = mean_log_profiles[:, s_idx] - max_other
        top_idx = np.argsort(specificity)[::-1][:top_markers_per_state]
        top_pos = [int(i) for i in top_idx if specificity[int(i)] > 0.05]
        state_markers[state] = [atlas.gene_names[i] for i in top_pos]
        selected_gene_indices.update(top_pos)

    ordered_idx = sorted(selected_gene_indices)
    marker_genes = tuple(atlas.gene_names[i] for i in ordered_idx)
    ref_matrix = mean_linear_profiles[ordered_idx, :].astype(np.float32)

    reference = CellularReferenceSignature(
        reference_dataset_id=atlas.dataset_id,
        gene_names=marker_genes,
        cell_states=valid_states,
        signature_matrix=ref_matrix,
        is_synthetic=atlas.is_synthetic,
    )
    return reference, state_markers


def score_cell_state_programs_samplewise(
    bulk_expression: np.ndarray,
    gene_names: tuple[str, ...],
    state_markers: dict[str, list[str]],
) -> tuple[np.ndarray, tuple[str, ...]]:
    """Compute platform-robust sample-standardized cellular-state program scores on bulk biopsies."""
    arr = np.asarray(bulk_expression, dtype=np.float32)
    # Sample-wise z-score ensures each biopsy's cellular program scores are invariant to array offsets
    means = np.mean(arr, axis=1, keepdims=True, dtype=np.float64)
    stds = np.std(arr, axis=1, ddof=0, keepdims=True, dtype=np.float64)
    stds = np.where(stds < 1e-8, 1.0, stds)
    z_sample = ((arr - means) / stds).astype(np.float32)

    gene_to_idx = {g: i for i, g in enumerate(gene_names)}
    states = tuple(sorted(state_markers.keys()))
    out = np.zeros((arr.shape[0], len(states)), dtype=np.float32)
    for col_idx, state in enumerate(states):
        idx = [gene_to_idx[g] for g in state_markers[state] if g in gene_to_idx]
        if not idx:
            continue
        out[:, col_idx] = np.mean(z_sample[:, idx], axis=1, dtype=np.float64).astype(np.float32)
    return out, states
