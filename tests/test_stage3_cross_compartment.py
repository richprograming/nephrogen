"""Offline unit tests for Stage 3 PBMC sparse loaders, directional scores, and H3 concordance."""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.io import mmwrite

from nephrogen.cellular.pbmc_cross_compartment import (
    compute_cross_compartment_concordance_matrix,
    extract_directional_pbmc_signature,
    load_10x_mtx_libraries_to_sparse,
    load_bd_rhapsody_gse224445_to_sparse,
    score_directional_signature_samplewise,
)
from nephrogen.cellular.scrna_reference import normalize_sparse_log1p_cp10k


def test_10x_mtx_loader_and_directional_signature(tmp_path: Path) -> None:
    # Build two tiny synthetic 10x libraries (12 cells each x 10 genes)
    genes = ["GNLY", "FCGR3A", "KLRD1", "CCR7", "TCF7", "IL7R", "CD14", "LYZ", "MT-CO1", "GAPDH"]
    libs = []
    for tag, is_case in [("PTRI", True), ("Ctrl", False)]:
        n_cells = 12
        mat = np.full((len(genes), n_cells), 20.0, dtype=np.float32)
        if is_case:
            mat[0:3, :] = 80.0  # GNLY/FCGR3A/KLRD1 up
            mat[3:6, :] = 5.0  # CCR7/TCF7/IL7R down (reduced T-cell stemness)
        else:
            mat[0:3, :] = 5.0
            mat[3:6, :] = 80.0
        mat[8, :] = 5.0  # low MT

        mtx_p = tmp_path / f"{tag}_matrix.mtx.gz"
        raw_mtx = tmp_path / f"{tag}_tmp.mtx"
        mmwrite(str(raw_mtx), sparse.coo_matrix(mat, dtype=np.int32))
        with raw_mtx.open("rb") as src, gzip.open(mtx_p, "wb") as dst:
            dst.write(src.read())

        feat_p = tmp_path / f"{tag}_features.tsv.gz"
        with gzip.open(feat_p, "wt", encoding="utf-8") as fh:
            for i, g in enumerate(genes):
                fh.write(f"ENSG{i:06d}\t{g}\tGene Expression\n")

        bar_p = tmp_path / f"{tag}_barcodes.tsv.gz"
        with gzip.open(bar_p, "wt", encoding="utf-8") as fh:
            for c in range(n_cells):
                fh.write(f"SYNTH_CELL_{c:02d}-1\n")

        libs.append((tag, mtx_p, feat_p, bar_p))

    csr, g_names, barcodes, origins, qc = load_10x_mtx_libraries_to_sparse(
        libs,
        min_genes_per_cell=5,
        min_counts_per_cell=50,
        max_mt_fraction=0.20,
    )
    assert sparse.issparse(csr)
    assert qc["n_cells_after_qc"] == 24
    assert len(barcodes) == 24

    log_csr = normalize_sparse_log1p_cp10k(csr)
    sig = extract_directional_pbmc_signature(
        dataset_id="SYNTH_PBMC",
        contrast_name="PTRI_vs_Ctrl",
        log1p_csr=log_csr,
        gene_names=g_names,
        group_labels=origins,
        case_group="PTRI",
        control_group="Ctrl",
        top_k=3,
    )
    assert set(sig.up_genes) == {"GNLY", "FCGR3A", "KLRD1"}
    assert set(sig.down_genes) == {"CCR7", "TCF7", "IL7R"}

    # Zero-shot directional score should be positive on sample with GNLY high, negative on CCR7 high
    bulk = np.full((2, len(g_names)), 6.0, dtype=np.float32)
    bulk[0, g_names.index("GNLY")] = 12.0
    bulk[1, g_names.index("CCR7")] = 12.0
    scores = score_directional_signature_samplewise(bulk, g_names, sig.up_genes, sig.down_genes)
    assert scores[0] > 0.0
    assert scores[1] < 0.0


def test_bd_rhapsody_loader_and_concordance_permutation(tmp_path: Path) -> None:
    mols_p = tmp_path / "Bead0_mols.csv.gz"
    tags_p = tmp_path / "Bead0_tags.csv.gz"
    with gzip.open(mols_p, "wt", encoding="utf-8") as fh:
        fh.write("## BD Rhapsody comment\n")
        fh.write("Cell_Index,CD16|FCGR3A|AHS|pAbO,CXCL9|NM_002416.2|Reference_end,IFNG|NM_000619.2|PolyA_2,CCR7\n")
        fh.write("101,50,15,12,2\n")
        fh.write("102,10,1,2,25\n")
        fh.write("103,10,5,5,5\n")  # Multiplet -> excluded
    with gzip.open(tags_p, "wt", encoding="utf-8") as fh:
        fh.write("## BD Tag comment\n")
        fh.write("Cell_Index,Sample_Tag,Sample_Name\n")
        fh.write("101,SampleTag05_hs,SampleTag05_hs\n")
        fh.write("102,SampleTag07_hs,SampleTag07_hs\n")
        fh.write("103,Multiplet,Multiplet\n")

    csr, g_names, groups, beads, qc = load_bd_rhapsody_gse224445_to_sparse(
        [("Bead0", mols_p, tags_p)],
        min_mrna_counts=10,
    )
    assert g_names == ("CCR7", "CXCL9", "IFNG")  # AbSeq pAbO column excluded
    assert groups == ("BPAR", "STA")
    assert beads == ("Bead0", "Bead0")
    assert qc["n_cells_demux_qc"] == 2
    assert csr.shape == (2, 3)

    # Concordance permutation check
    rng = np.random.default_rng(42)
    x = rng.normal(0.0, 1.0, size=(60, 1)).astype(np.float32)
    y = np.column_stack([x[:, 0] + rng.normal(0.0, 0.2, size=60), rng.normal(0.0, 1.0, size=60)]).astype(
        np.float32
    )
    rows = compute_cross_compartment_concordance_matrix(
        pbmc_scores=x,
        pbmc_names=("pbmc_sig",),
        graft_scores=y,
        graft_names=("graft_immune", "graft_noise"),
        n_permutations=200,
        seed=42,
    )
    assert rows[0]["intragraft_axis"] == "graft_immune"
    assert rows[0]["spearman_rho"] > 0.80
    assert rows[0]["significant_fdr_0_05"] is True
