"""Export anonymized, reproducible biopsy cellular-program atlas for the NEPHROGEN Explorer.

Reads ONLY audited public GEO artifacts (GSE98320 + GSE151671) and exports a compact JSON
payload (`experiments/atlas_summary_v0_4/biopsy_atlas.json`) containing deterministic 2D PCA
coordinates over the 9 kidney cellular-state program scores, histological `d96` labels,
molecular archetype clusters, discordance strata, and per-biopsy cellular program z-scores.
"""

from __future__ import annotations

import argparse
import json
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
from sklearn.decomposition import PCA

from nephrogen.cellular.scrna_reference import (
    SparseSingleCellAtlas,
    annotate_canonical_cell_states,
    build_state_marker_signatures_and_reference,
    load_dge_gz_to_sparse_cells_by_genes,
    normalize_sparse_log1p_cp10k,
    score_cell_state_programs_samplewise,
)
from nephrogen.ingestion import load_dataset_registry
from nephrogen.ingestion.geo_loader import parse_gse98320_metadata
from nephrogen.logging_utils import configure_logging


def main() -> int:
    parser = argparse.ArgumentParser(description="Export GSE98320 cellular-program atlas JSON.")
    parser.add_argument("--registry", type=Path, default=Path("data/metadata/dataset_registry.yaml"))
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw/geo"))
    parser.add_argument(
        "--processed-cache",
        type=Path,
        default=Path("data/processed/stage1_common_17115_genes.npz"),
    )
    parser.add_argument(
        "--output-json",
        type=Path,
        default=Path("experiments/atlas_summary_v0_4/biopsy_atlas.json"),
    )
    args = parser.parse_args()

    logger = configure_logging()
    registry = load_dataset_registry(args.registry)
    registry.require_ingestable("GSE98320", allow_synthetic=False)
    registry.require_ingestable("GSE151671", allow_synthetic=False)

    cached = np.load(args.processed_cache, allow_pickle=False)
    x_98320 = cached["x_98320"].astype(np.float32)
    common_genes = tuple(str(g) for g in cached["gene_names"].tolist())
    meta_98320 = parse_gse98320_metadata(
        args.raw_dir / "GSE98320" / "GSE98320_series_matrix.txt.gz"
    )

    sc_dir = args.raw_dir / "GSE151671" / "extracted"
    k_csr, k_genes, k_bar, k_orig, k_qc = load_dge_gz_to_sparse_cells_by_genes(
        [
            ("HK_native", sc_dir / "GSM4587971_HK.dge.txt.gz"),
            ("AK1_TG_MVI", sc_dir / "GSM4587972_AK1.dge.txt.gz"),
            ("AK2_ABMR", sc_dir / "GSM4587973_AK2.dge.txt.gz"),
        ],
        allowed_genes=frozenset(common_genes),
    )
    k_log = normalize_sparse_log1p_cp10k(k_csr)
    k_labels, _ = annotate_canonical_cell_states(k_log, k_genes)
    atlas = SparseSingleCellAtlas(
        dataset_id="GSE151671",
        counts_csr=k_csr,
        log1p_cp10k_csr=k_log,
        gene_names=k_genes,
        cell_barcodes=k_bar,
        sample_origins=k_orig,
        cell_states=k_labels,
        qc_summary=k_qc,
        is_synthetic=False,
    )
    _, kidney_markers = build_state_marker_signatures_and_reference(
        atlas, min_cells_per_state=20, top_markers_per_state=40
    )
    prog_scores, state_names = score_cell_state_programs_samplewise(
        x_98320, common_genes, kidney_markers
    )

    # Standardize program columns across GSE98320 for clean 2D PCA visualization
    col_mean = np.mean(prog_scores, axis=0, keepdims=True)
    col_std = np.std(prog_scores, axis=0, keepdims=True)
    col_std = np.where(col_std < 1e-6, 1.0, col_std)
    prog_z = (prog_scores - col_mean) / col_std

    pca = PCA(n_components=2, random_state=42)
    coords = pca.fit_transform(prog_z)

    archetype_labels = {
        1: "C1: No Rejection",
        2: "C2: TCMR",
        3: "C3: Mixed",
        4: "C4: Early ABMR",
        5: "C5: Fully-Dev ABMR",
        6: "C6: Late ABMR",
    }

    # Compute reference group medians/means for polar radar comparison in Explorer
    nomoa_nr_mask = np.array(
        [r.d96_histology == "NOMOA" and r.archetype_cluster == 1 for r in meta_98320], dtype=bool
    )
    conc_abmr_mask = np.array(
        [r.d96_histology == "ABMR" and r.archetype_cluster in {4, 5, 6} for r in meta_98320],
        dtype=bool,
    )
    reference_profiles = {
        "NOMOA_NR_mean": {
            state: round(float(np.mean(prog_z[nomoa_nr_mask, s_idx])), 3)
            for s_idx, state in enumerate(state_names)
        },
        "Concordant_ABMR_mean": {
            state: round(float(np.mean(prog_z[conc_abmr_mask, s_idx])), 3)
            for s_idx, state in enumerate(state_names)
        },
    }

    biopsies = []
    for i, rec in enumerate(meta_98320):
        biopsies.append(
            {
                "sample_id": rec.sample_id,
                "pc1": round(float(coords[i, 0]), 4),
                "pc2": round(float(coords[i, 1]), 4),
                "d96": rec.d96_histology,
                "archetype_cluster": rec.archetype_cluster,
                "archetype_label": archetype_labels.get(rec.archetype_cluster, f"C{rec.archetype_cluster}"),
                "mmdx_subset": rec.mmdx_subset,
                "c4d_status": rec.c4d_status,
                "banff_scores": rec.banff_scores,
                "discordance_abmr": rec.discordance_abmr,
                "discordance_any_rejection": rec.discordance_any_rejection,
                "is_bk": rec.is_bk_confounder,
                "programs": {
                    state: round(float(prog_z[i, s_idx]), 3)
                    for s_idx, state in enumerate(state_names)
                },
            }
        )

    payload = {
        "atlas_version": "0.5.0",
        "generated_utc": datetime.now(UTC).isoformat(),
        "source_cohorts": ["GSE98320", "GSE151671"],
        "is_synthetic": False,
        "non_clinical_notice": (
            "Retrospective computational research visualization only. Not for clinical diagnosis."
        ),
        "n_biopsies": len(biopsies),
        "cellular_program_names": list(state_names),
        "reference_profiles": reference_profiles,
        "pca_explained_variance_ratio": [round(float(v), 4) for v in pca.explained_variance_ratio_],
        "biopsies": biopsies,
    }
    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(payload), encoding="utf-8")
    logger.info(
        "Exported GSE98320 biopsy cellular-program atlas",
        extra={
            "context": {
                "output_json": str(args.output_json),
                "n_biopsies": len(biopsies),
                "explained_var": payload["pca_explained_variance_ratio"],
            }
        },
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
