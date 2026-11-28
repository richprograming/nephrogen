"""Offline unit tests for Stage 2 sparse scRNA-seq loader, annotation, FDR contrasts, and ablations."""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
from scipy import sparse

from nephrogen.cellular.scrna_reference import (
    SparseSingleCellAtlas,
    annotate_canonical_cell_states,
    build_state_marker_signatures_and_reference,
    load_dge_gz_to_sparse_cells_by_genes,
    normalize_sparse_log1p_cp10k,
    score_cell_state_programs_samplewise,
)
from nephrogen.multimodal.stage2_study import (
    benjamini_hochberg_fdr,
    build_matched_random_markers,
    compare_cell_features_between_groups,
    paired_bootstrap_delta_test,
)


def test_sparse_dge_loader_qc_normalization_and_state_annotation(tmp_path: Path) -> None:
    dge_path = tmp_path / "SYNTH_HK.dge.txt.gz"
    # 6 cells: 3 endothelial-like (PECAM1/CDH5/VWF high), 3 NK-like (GNLY/FCGR3A/KLRD1 high)
    genes = [
        "PECAM1",
        "CDH5",
        "VWF",
        "GNLY",
        "FCGR3A",
        "KLRD1",
        "MT-CO1",
    ] + [f"SYNTH_BG_{i}" for i in range(15)]

    lines = ["GENE\t" + "\t".join(f"C{i}" for i in range(6))]
    for g in genes:
        if g in {"PECAM1", "CDH5", "VWF"}:
            vals = [40, 45, 50, 0, 0, 0]
        elif g in {"GNLY", "FCGR3A", "KLRD1"}:
            vals = [0, 0, 0, 40, 45, 50]
        elif g == "MT-CO1":
            vals = [10, 10, 10, 10, 10, 10]
        else:
            vals = [25, 25, 25, 25, 25, 25]
        lines.append(g + "\t" + "\t".join(str(v) for v in vals))

    with gzip.open(dge_path, "wt", encoding="utf-8") as handle:
        handle.write("\n".join(lines))

    csr, gene_names, barcodes, origins, qc = load_dge_gz_to_sparse_cells_by_genes(
        [("SYNTH_S1", dge_path)],
        min_genes_per_cell=10,
        min_counts_per_cell=100,
        max_mt_fraction=0.25,
    )
    assert sparse.issparse(csr)
    assert qc["n_cells_after_qc"] == 6
    assert len(barcodes) == 6
    assert set(origins) == {"SYNTH_S1"}

    norm_csr = normalize_sparse_log1p_cp10k(csr)
    assert sparse.issparse(norm_csr)
    assert norm_csr.shape == csr.shape

    labels, counts = annotate_canonical_cell_states(
        norm_csr,
        gene_names,
        marker_panels={
            "endothelial_activated": ("PECAM1", "CDH5", "VWF"),
            "nk_innate_fcgr3a": ("GNLY", "FCGR3A", "KLRD1"),
        },
        min_score=0.2,
        min_margin=0.1,
    )
    assert counts["endothelial_activated"] == 3
    assert counts["nk_innate_fcgr3a"] == 3

    atlas = SparseSingleCellAtlas(
        dataset_id="SYNTH_ATLAS",
        counts_csr=csr,
        log1p_cp10k_csr=norm_csr,
        gene_names=gene_names,
        cell_barcodes=barcodes,
        sample_origins=origins,
        cell_states=labels,
        qc_summary=qc,
        is_synthetic=True,
    )
    ref, markers = build_state_marker_signatures_and_reference(
        atlas,
        min_cells_per_state=2,
        top_markers_per_state=3,
    )
    assert ref.cell_states == ("endothelial_activated", "nk_innate_fcgr3a")
    assert "PECAM1" in markers["endothelial_activated"]
    assert "GNLY" in markers["nk_innate_fcgr3a"]

    bulk = np.array([[8.0] * len(gene_names), [4.0] * len(gene_names)], dtype=np.float32)
    bulk[0, gene_names.index("PECAM1")] = 14.0
    bulk[1, gene_names.index("GNLY")] = 14.0
    scores, state_names = score_cell_state_programs_samplewise(bulk, gene_names, markers)
    assert state_names == ("endothelial_activated", "nk_innate_fcgr3a")
    assert scores[0, 0] > scores[0, 1]
    assert scores[1, 1] > scores[1, 0]


def test_fdr_group_contrasts_random_control_and_paired_bootstrap() -> None:
    q = benjamini_hochberg_fdr([0.001, 0.04, 0.20, 0.80])
    assert q[0] < 0.01
    assert all(0.0 <= v <= 1.0 for v in q)

    rng = np.random.default_rng(7)
    feats = rng.normal(0.0, 1.0, size=(40, 2)).astype(np.float32)
    mask_a = np.array([i < 20 for i in range(40)])
    mask_b = ~mask_a
    feats[mask_a, 0] += 2.0

    contrasts = compare_cell_features_between_groups(
        feats,
        ("SYNTH_SIG", "SYNTH_NOISE"),
        mask_a,
        mask_b,
        group_a_name="a",
        group_b_name="b",
    )
    assert contrasts[0]["feature"] == "SYNTH_SIG"
    assert contrasts[0]["significant_fdr_0_05"] is True
    assert contrasts[0]["rank_biserial_r"] > 0.5

    rm = build_matched_random_markers(
        tuple(f"G{i}" for i in range(50)),
        {"state_a": ["G0", "G1", "G2"], "state_b": ["G3", "G4"]},
        seed=12,
    )
    assert len(rm["state_a"]) == 3
    assert len(rm["state_b"]) == 2

    y = np.array([0] * 25 + [1] * 25, dtype=np.int64)
    p_good = np.where(y == 1, 0.85, 0.15)
    p_weak = np.where(y == 1, 0.55, 0.45)
    delta = paired_bootstrap_delta_test(y, p_good, p_weak, n_bootstrap=200, seed=42)
    assert delta["delta_brier"] < -0.10
    assert delta["delta_brier_p_value"] < 0.05
