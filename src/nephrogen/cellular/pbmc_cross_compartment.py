"""Sparse PBMC scRNA-seq ingestion (GSE298312 10x MTX & GSE224445 BD Rhapsody) and Hypothesis H3 tests.

Evaluates cross-compartment biological conservation vs. divergence between peripheral blood
(PBMC) immune states and kidney allograft intragraft axes (immune vs. parenchymal/endothelial/fibrotic).
"""

from __future__ import annotations

import csv
import gzip
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse
from scipy.io import mmread
from scipy.stats import spearmanr

from nephrogen.cellular.scrna_reference import (
    SparseSingleCellAtlas,
    annotate_canonical_cell_states,
    normalize_sparse_log1p_cp10k,
)
from nephrogen.multimodal.stage2_study import benjamini_hochberg_fdr

PBMC_CELL_STATE_MARKERS: dict[str, tuple[str, ...]] = {
    "pbmc_t_cd4_naive_memory": ("IL7R", "CCR7", "TCF7", "LEF1", "LTB", "MAL", "CD3D", "CD3E"),
    "pbmc_t_cd8_cytotoxic": ("CD8A", "CD8B", "GZMA", "GZMB", "GZMK", "PRF1", "CCL5", "NKG7", "CST7"),
    "pbmc_nk_fcgr3a": ("GNLY", "KLRD1", "KLRF1", "FCGR3A", "TYROBP", "FGFBP2", "NKG7", "PRF1"),
    "pbmc_monocyte_cd14": ("S100A8", "S100A9", "CD14", "LYZ", "VCAN", "FCN1", "MNDA"),
    "pbmc_monocyte_cd16": ("FCGR3A", "MS4A7", "LST1", "LILRB2", "IFITM3", "CFD", "AIF1"),
    "pbmc_b_cell": ("MS4A1", "CD79A", "CD79B", "HLA-DRA", "BANK1", "CD19", "TCL1A"),
}

# Mapping verified from GSE224445 Series Matrix (`Bead0`/`Bead2` share BPAR & STA without batch confound)
GSE224445_TAG_TO_GROUP: dict[str, str] = {
    "SampleTag01_hs": "TOT",
    "SampleTag02_hs": "TOT",
    "SampleTag04_hs": "TOT",
    "SampleTag05_hs": "BPAR",
    "SampleTag06_hs": "BPAR",
    "SampleTag07_hs": "STA",
    "SampleTag08_hs": "STA",
    "SampleTag09_hs": "TOT",
}


@dataclass(frozen=True)
class PBMCDifferentialSignatures:
    """Directional up/down PBMC dysfunction or rejection gene programs."""

    dataset_id: str
    contrast_name: str
    up_genes: list[str]
    down_genes: list[str]
    group_cell_counts: dict[str, int]
    caveat: str


def load_10x_mtx_libraries_to_sparse(
    libraries: list[tuple[str, Path, Path, Path]],
    *,
    allowed_genes: frozenset[str] | None = None,
    min_genes_per_cell: int = 200,
    min_counts_per_cell: int = 500,
    max_mt_fraction: float = 0.15,
) -> tuple[sparse.csr_matrix, tuple[str, ...], tuple[str, ...], tuple[str, ...], dict[str, int]]:
    """Load multiple 10x CellRanger `.mtx.gz` libraries directly into one CSR (cells x genes) matrix."""
    if not libraries:
        raise ValueError("libraries cannot be empty.")

    # Use first library feature list to establish target gene columns
    first_features_path = libraries[0][2]
    raw_feature_symbols: list[str] = []
    with gzip.open(first_features_path, mode="rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            sym = (parts[1] if len(parts) > 1 else parts[0]).strip().upper()
            raw_feature_symbols.append(sym)

    # Keep first occurrence per unique uppercase symbol present in allowed_genes
    seen_sym: set[str] = set()
    kept_gene_indices: list[int] = []
    kept_gene_names: list[str] = []
    mt_feature_indices: list[int] = []
    for idx, sym in enumerate(raw_feature_symbols):
        if sym.startswith("MT-"):
            mt_feature_indices.append(idx)
        if sym in seen_sym:
            continue
        if allowed_genes is not None and sym not in allowed_genes:
            continue
        seen_sym.add(sym)
        kept_gene_indices.append(idx)
        kept_gene_names.append(sym)

    if not kept_gene_indices:
        raise ValueError("No overlapping genes found in 10x features file.")

    # Sort gene names lexicographically for deterministic alignment
    sort_order = np.argsort(kept_gene_names)
    col_indices_arr = np.asarray(kept_gene_indices, dtype=np.int64)[sort_order]
    gene_names = tuple(kept_gene_names[int(i)] for i in sort_order)
    mt_idx_arr = np.asarray(mt_feature_indices, dtype=np.int64)

    csr_blocks: list[sparse.csr_matrix] = []
    kept_barcodes: list[str] = []
    kept_origins: list[str] = []
    n_raw_total = 0
    n_kept_total = 0

    for group_tag, mtx_path, _feat_path, barcodes_path in libraries:
        with gzip.open(barcodes_path, mode="rt", encoding="utf-8", errors="replace") as bfh:
            barcodes = [f"{group_tag}_{line.strip()}" for line in bfh if line.strip()]

        # mmread yields (n_features x n_cells) COO; transpose to (n_cells x n_features) CSR
        mat_raw = mmread(str(mtx_path)).tocsc().T.tocsr().astype(np.float32)
        n_cells = int(mat_raw.shape[0])
        n_raw_total += n_cells

        total_umi = np.asarray(mat_raw.sum(axis=1)).ravel().astype(np.float64)
        detected_genes = np.diff(mat_raw.indptr)
        if mt_idx_arr.size > 0:
            mt_umi = np.asarray(mat_raw[:, mt_idx_arr].sum(axis=1)).ravel().astype(np.float64)
        else:
            mt_umi = np.zeros(n_cells, dtype=np.float64)
        mt_frac = np.divide(mt_umi, np.maximum(total_umi, 1.0))

        keep_mask = (
            (detected_genes >= min_genes_per_cell)
            & (total_umi >= min_counts_per_cell)
            & (mt_frac <= max_mt_fraction)
        )
        keep_idx = np.flatnonzero(keep_mask)
        if keep_idx.size == 0:
            continue

        sub = mat_raw[keep_idx][:, col_indices_arr].tocsr().astype(np.float32)
        csr_blocks.append(sub)
        kept_barcodes.extend(barcodes[i] for i in keep_idx.tolist())
        kept_origins.extend([group_tag] * int(keep_idx.size))
        n_kept_total += int(keep_idx.size)

    if not csr_blocks:
        raise ValueError("Zero cells passed PBMC 10x QC filters.")

    combined = sparse.vstack(csr_blocks, format="csr", dtype=np.float32)
    qc = {
        "n_cells_raw": n_raw_total,
        "n_cells_after_qc": n_kept_total,
        "n_genes_retained": len(gene_names),
        "nnz": int(combined.nnz),
    }
    return combined, gene_names, tuple(kept_barcodes), tuple(kept_origins), qc


def load_bd_rhapsody_gse224445_to_sparse(
    bead_pairs: list[tuple[str, Path, Path]],
    *,
    allowed_genes: frozenset[str] | None = None,
    min_mrna_counts: int = 20,
) -> tuple[sparse.csr_matrix, tuple[str, ...], tuple[str, ...], tuple[str, ...], dict[str, int]]:
    """Load BD Rhapsody targeted mRNA CSVs + Sample_Tag_Calls into a sparse (cells x genes) matrix.

    Excludes AbSeq (`|pAbO`) protein columns, multiplet/undetermined tag calls, and retains
    mRNA HGNC symbols overlapping `allowed_genes`.
    """
    if not bead_pairs:
        raise ValueError("bead_pairs cannot be empty.")

    # Inspect mRNA columns from first file
    mrna_cols: list[tuple[int, str]] = []
    with gzip.open(bead_pairs[0][1], mode="rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            header = next(csv.reader([line]))
            seen_sym: set[str] = set()
            for idx, col in enumerate(header[1:], start=1):
                col_s = col.strip()
                if col_s.endswith("|pAbO"):
                    continue
                sym = col_s.split("|", 1)[0].strip().upper()
                if not sym or sym in seen_sym:
                    continue
                if allowed_genes is not None and sym not in allowed_genes:
                    continue
                seen_sym.add(sym)
                mrna_cols.append((idx, sym))
            break

    if not mrna_cols:
        raise ValueError("No overlapping targeted mRNA genes found in BD Rhapsody table.")

    mrna_cols.sort(key=lambda pair: pair[1])
    gene_names = tuple(sym for _, sym in mrna_cols)
    col_positions = [idx for idx, _ in mrna_cols]

    rows_list: list[sparse.csr_matrix] = []
    kept_groups: list[str] = []
    kept_beads: list[str] = []
    n_raw = 0
    n_kept = 0

    for bead_name, mols_path, tags_path in bead_pairs:
        tag_map: dict[str, str] = {}
        with gzip.open(tags_path, mode="rt", encoding="utf-8", errors="replace") as tfh:
            header_seen = False
            for line in tfh:
                if line.startswith("#"):
                    continue
                if not header_seen:
                    header_seen = True
                    continue
                parts = line.rstrip("\r\n").split(",")
                if len(parts) >= 2:
                    tag_map[parts[0].strip()] = parts[1].strip()

        bead_rows: list[np.ndarray] = []
        with gzip.open(mols_path, mode="rt", encoding="utf-8", errors="replace") as mfh:
            header_seen = False
            for line in mfh:
                if line.startswith("#"):
                    continue
                if not header_seen:
                    header_seen = True
                    continue
                n_raw += 1
                parts = line.rstrip("\r\n").split(",")
                cell_id = parts[0].strip()
                raw_tag = tag_map.get(cell_id, "")
                group = GSE224445_TAG_TO_GROUP.get(raw_tag)
                if group is None:
                    continue
                vals = np.fromiter(
                    (float(parts[pos]) if pos < len(parts) and parts[pos] else 0.0 for pos in col_positions),
                    dtype=np.float32,
                    count=len(col_positions),
                )
                if float(np.sum(vals)) < min_mrna_counts:
                    continue
                bead_rows.append(vals)
                kept_groups.append(group)
                kept_beads.append(bead_name)
                n_kept += 1

        if bead_rows:
            rows_list.append(sparse.csr_matrix(np.vstack(bead_rows), dtype=np.float32))

    if not rows_list:
        raise ValueError("Zero BD Rhapsody cells passed tag demultiplexing and mRNA QC.")

    combined = sparse.vstack(rows_list, format="csr", dtype=np.float32)
    qc = {
        "n_cells_raw": n_raw,
        "n_cells_demux_qc": n_kept,
        "n_targeted_mrna_genes_retained": len(gene_names),
        "nnz": int(combined.nnz),
    }
    return combined, gene_names, tuple(kept_groups), tuple(kept_beads), qc


def extract_directional_pbmc_signature(
    *,
    dataset_id: str,
    contrast_name: str,
    log1p_csr: sparse.csr_matrix,
    gene_names: tuple[str, ...],
    group_labels: tuple[str, ...],
    case_group: str,
    control_group: str,
    top_k: int = 50,
    min_mean_expression: float = 0.05,
    caveat: str = "",
) -> PBMCDifferentialSignatures:
    """Extract top-K upregulated and downregulated gene programs between two PBMC groups."""
    labels_arr = np.asarray(group_labels)
    case_mask = labels_arr == case_group
    ctrl_mask = labels_arr == control_group
    n_case = int(np.sum(case_mask))
    n_ctrl = int(np.sum(ctrl_mask))
    if n_case < 10 or n_ctrl < 10:
        raise ValueError(
            f"Insufficient cells for {contrast_name}: {case_group}={n_case}, {control_group}={n_ctrl}."
        )

    mean_case = np.asarray(log1p_csr[case_mask].mean(axis=0)).ravel().astype(np.float64)
    mean_ctrl = np.asarray(log1p_csr[ctrl_mask].mean(axis=0)).ravel().astype(np.float64)
    diff = mean_case - mean_ctrl
    expressed_mask = np.maximum(mean_case, mean_ctrl) >= min_mean_expression
    valid_idx = np.flatnonzero(expressed_mask)
    if valid_idx.size < 4:
        raise ValueError(f"Too few expressed genes ({valid_idx.size}) for {contrast_name}.")

    k_eff = min(top_k, valid_idx.size // 2)
    up_order = valid_idx[np.argsort(diff[valid_idx])[::-1][:k_eff]]
    down_order = valid_idx[np.argsort(diff[valid_idx])[:k_eff]]

    up_genes = [gene_names[int(i)] for i in up_order if diff[int(i)] > 0.0]
    down_genes = [gene_names[int(i)] for i in down_order if diff[int(i)] < 0.0]

    return PBMCDifferentialSignatures(
        dataset_id=dataset_id,
        contrast_name=contrast_name,
        up_genes=up_genes,
        down_genes=down_genes,
        group_cell_counts={case_group: n_case, control_group: n_ctrl},
        caveat=caveat,
    )


def score_directional_signature_samplewise(
    bulk_expression: np.ndarray,
    gene_names: tuple[str, ...],
    up_genes: list[str],
    down_genes: list[str],
) -> np.ndarray:
    """Compute sample-standardized directional score = mean(z_up) - mean(z_down) for zero-shot transfer."""
    arr = np.asarray(bulk_expression, dtype=np.float32)
    means = np.mean(arr, axis=1, keepdims=True, dtype=np.float64)
    stds = np.std(arr, axis=1, ddof=0, keepdims=True, dtype=np.float64)
    stds = np.where(stds < 1e-8, 1.0, stds)
    z = ((arr - means) / stds).astype(np.float32)

    g_idx = {g: i for i, g in enumerate(gene_names)}
    up_cols = [g_idx[g] for g in up_genes if g in g_idx]
    down_cols = [g_idx[g] for g in down_genes if g in g_idx]
    if not up_cols or not down_cols:
        raise ValueError("Both up_genes and down_genes must overlap target expression matrix.")

    up_score = np.mean(z[:, up_cols], axis=1, dtype=np.float64)
    down_score = np.mean(z[:, down_cols], axis=1, dtype=np.float64)
    return np.asarray(up_score - down_score, dtype=np.float32)


def compute_cross_compartment_concordance_matrix(
    *,
    pbmc_scores: np.ndarray,
    pbmc_names: tuple[str, ...],
    graft_scores: np.ndarray,
    graft_names: tuple[str, ...],
    n_permutations: int = 500,
    seed: int = 42,
) -> list[dict[str, Any]]:
    """Compute Spearman ρ between PBMC-derived programs and kidney-derived intragraft axes with permutation p-values + BH-FDR."""
    rng = np.random.default_rng(seed)
    n = pbmc_scores.shape[0]
    if n != graft_scores.shape[0]:
        raise ValueError("pbmc_scores and graft_scores must have identical sample count.")

    rows: list[dict[str, Any]] = []
    p_vals: list[float] = []
    for p_idx, p_name in enumerate(pbmc_names):
        px = pbmc_scores[:, p_idx]
        for g_idx, g_name in enumerate(graft_names):
            gy = graft_scores[:, g_idx]
            rho_obs, _ = spearmanr(px, gy)
            rho_val = float(rho_obs) if np.isfinite(rho_obs) else 0.0

            # Vectorized rank permutation test for Spearman correlation
            rx = np.argsort(np.argsort(px)).astype(np.float64)
            ry = np.argsort(np.argsort(gy)).astype(np.float64)
            rx = (rx - np.mean(rx)) / max(float(np.std(rx)), 1e-12)
            ry = (ry - np.mean(ry)) / max(float(np.std(ry)), 1e-12)
            exceed = 0
            for _ in range(n_permutations):
                perm_ry = rng.permutation(ry)
                r_perm = float(np.dot(rx, perm_ry) / n)
                if abs(r_perm) >= abs(rho_val):
                    exceed += 1
            p_perm = (exceed + 1.0) / (n_permutations + 1.0)
            p_vals.append(p_perm)
            rows.append(
                {
                    "pbmc_program": p_name,
                    "intragraft_axis": g_name,
                    "spearman_rho": round(rho_val, 4),
                    "perm_p_value": round(p_perm, 4),
                }
            )

    q_vals = benjamini_hochberg_fdr(p_vals)
    for row, q in zip(rows, q_vals, strict=True):
        row["fdr_q_value"] = q
        row["significant_fdr_0_05"] = bool(q < 0.05)

    rows.sort(key=lambda r: abs(float(r["spearman_rho"])), reverse=True)
    return rows


def build_pbmc_atlas_and_markers(
    *,
    dataset_id: str,
    counts_csr: sparse.csr_matrix,
    gene_names: tuple[str, ...],
    barcodes: tuple[str, ...],
    origins: tuple[str, ...],
    qc_summary: dict[str, int],
    min_cells_per_state: int = 30,
    top_markers_per_state: int = 40,
    is_synthetic: bool = False,
) -> tuple[SparseSingleCellAtlas, dict[str, list[str]], dict[str, int]]:
    """Annotate PBMC states on sparse log1p-CP10k counts and extract state-specific marker programs."""
    log1p_csr = normalize_sparse_log1p_cp10k(counts_csr)
    labels, state_counts = annotate_canonical_cell_states(
        log1p_csr,
        gene_names,
        marker_panels=PBMC_CELL_STATE_MARKERS,
        min_score=0.25,
        min_margin=0.10,
    )
    atlas = SparseSingleCellAtlas(
        dataset_id=dataset_id,
        counts_csr=counts_csr,
        log1p_cp10k_csr=log1p_csr,
        gene_names=gene_names,
        cell_barcodes=barcodes,
        sample_origins=origins,
        cell_states=labels,
        qc_summary=qc_summary,
        is_synthetic=is_synthetic,
    )

    labels_arr = np.asarray(labels)
    valid_states = sorted(
        s for s, c in Counter(labels).items() if s != "unassigned" and c >= min_cells_per_state
    )
    if len(valid_states) < 2:
        raise ValueError(f"Too few annotated PBMC states in {dataset_id}: {state_counts}")

    n_genes = len(gene_names)
    means = np.zeros((n_genes, len(valid_states)), dtype=np.float32)
    for col_idx, state in enumerate(valid_states):
        means[:, col_idx] = (
            np.asarray(log1p_csr[labels_arr == state].mean(axis=0)).ravel().astype(np.float32)
        )

    state_markers: dict[str, list[str]] = {}
    for col_idx, state in enumerate(valid_states):
        other = [j for j in range(len(valid_states)) if j != col_idx]
        spec = means[:, col_idx] - np.max(means[:, other], axis=1)
        top_idx = np.argsort(spec)[::-1][:top_markers_per_state]
        state_markers[state] = [gene_names[int(i)] for i in top_idx if spec[int(i)] > 0.05]

    return atlas, state_markers, state_counts
