"""Stage 2 CLI: GSE151671 sparse scRNA-seq reference, deconvolution, discordance & H1/H2 ablations."""

from __future__ import annotations

import argparse
import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np

from nephrogen.cellular.scrna_reference import (
    SparseSingleCellAtlas,
    annotate_canonical_cell_states,
    build_state_marker_signatures_and_reference,
    load_dge_gz_to_sparse_cells_by_genes,
    normalize_sparse_log1p_cp10k,
    score_cell_state_programs_samplewise,
)
from nephrogen.config import load_experiment_config, set_global_seed
from nephrogen.ingestion import load_dataset_registry
from nephrogen.ingestion.geo_loader import parse_gse98320_metadata, parse_gse129166_metadata
from nephrogen.logging_utils import configure_logging
from nephrogen.molecular import MolecularMatrix
from nephrogen.multimodal.stage2_study import (
    Stage2ModelKind,
    build_matched_random_markers,
    compare_cell_features_between_groups,
    evaluate_stage2_arm,
    extract_cellular_prior_features,
    paired_bootstrap_delta_test,
)


def main() -> int:
    parser = argparse.ArgumentParser(description="Run NEPHROGEN Stage 2 deconvolution & ablations.")
    parser.add_argument(
        "--config",
        type=Path,
        default=Path("configs/study_v0_3_stage2_deconvolution.yaml"),
    )
    parser.add_argument(
        "--registry",
        type=Path,
        default=Path("data/metadata/dataset_registry.yaml"),
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/geo"),
    )
    parser.add_argument(
        "--processed-cache",
        type=Path,
        default=Path("data/processed/stage1_common_17115_genes.npz"),
    )
    parser.add_argument(
        "--output-json",
        type=Path,
        default=Path("experiments/stage2_deconvolution_v0_3/results.json"),
    )
    parser.add_argument(
        "--bootstrap",
        type=int,
        default=1000,
    )
    args = parser.parse_args()

    logger = configure_logging()
    cfg = load_experiment_config(args.config)
    set_global_seed(cfg.random_seed)

    registry = load_dataset_registry(args.registry)
    for ds in ("GSE151671", "GSE98320", "GSE129166"):
        registry.require_ingestable(ds, allow_synthetic=False)

    # 1. Load Stage 1 gene-aligned bulk cohorts
    cached = np.load(args.processed_cache, allow_pickle=False)
    x_98320 = cached["x_98320"].astype(np.float32)
    x_129166_biopsy = cached["x_129166_biopsy"].astype(np.float32)
    x_129166_blood = cached["x_129166_blood"].astype(np.float32)
    common_genes = tuple(str(g) for g in cached["gene_names"].tolist())

    meta_98320 = parse_gse98320_metadata(
        args.raw_dir / "GSE98320" / "GSE98320_series_matrix.txt.gz"
    )
    meta_129166 = parse_gse129166_metadata(
        args.raw_dir / "GSE129166" / "GSE129166_series_matrix.txt.gz"
    )
    biopsy_idx = [i for i, r in enumerate(meta_129166) if r.tissue.lower() == "kidney allograft biopsy"]
    blood_idx = [i for i, r in enumerate(meta_129166) if r.tissue.upper() == "BLOOD"]

    bulk_98320 = MolecularMatrix(
        dataset_id="GSE98320",
        sample_ids=tuple(r.sample_id for r in meta_98320),
        gene_names=common_genes,
        values=x_98320,
        is_synthetic=False,
    )
    bulk_129166_biopsy = MolecularMatrix(
        dataset_id="GSE129166_BIOPSY",
        sample_ids=tuple(meta_129166[i].sample_id for i in biopsy_idx),
        gene_names=common_genes,
        values=x_129166_biopsy,
        is_synthetic=False,
    )
    bulk_129166_blood = MolecularMatrix(
        dataset_id="GSE129166_BLOOD",
        sample_ids=tuple(meta_129166[i].sample_id for i in blood_idx),
        gene_names=common_genes,
        values=x_129166_blood,
        is_synthetic=False,
    )

    # 2. Stream GSE151671 DGE matrices directly into sparse CSR, QC, and annotate cell states
    sc_dir = args.raw_dir / "GSE151671" / "extracted"
    dge_files = [
        ("HK_native", sc_dir / "GSM4587971_HK.dge.txt.gz"),
        ("AK1_TG_MVI", sc_dir / "GSM4587972_AK1.dge.txt.gz"),
        ("AK2_ABMR", sc_dir / "GSM4587973_AK2.dge.txt.gz"),
    ]
    logger.info("Streaming GSE151671 scRNA-seq DGE files into sparse CSR")
    counts_csr, sc_genes, barcodes, origins, qc_summary = load_dge_gz_to_sparse_cells_by_genes(
        dge_files,
        allowed_genes=frozenset(common_genes),
        min_genes_per_cell=200,
        min_counts_per_cell=500,
        max_mt_fraction=0.25,
    )
    log1p_csr = normalize_sparse_log1p_cp10k(counts_csr)
    cell_states, state_counts = annotate_canonical_cell_states(log1p_csr, sc_genes)

    atlas = SparseSingleCellAtlas(
        dataset_id="GSE151671",
        counts_csr=counts_csr,
        log1p_cp10k_csr=log1p_csr,
        gene_names=sc_genes,
        cell_barcodes=barcodes,
        sample_origins=origins,
        cell_states=cell_states,
        qc_summary=qc_summary,
        is_synthetic=False,
    )
    reference, state_markers = build_state_marker_signatures_and_reference(
        atlas,
        min_cells_per_state=20,
        top_markers_per_state=40,
    )
    logger.info(
        "Built GSE151671 sparse cellular reference",
        extra={
            "context": {
                "qc_summary": qc_summary,
                "state_counts": state_counts,
                "reference_states": list(reference.cell_states),
                "n_reference_marker_genes": len(reference.gene_names),
            }
        },
    )

    # 3. Deconvolve bulk cohorts into cellular-state proportions & program scores
    cell_98320, cell_feat_names = extract_cellular_prior_features(
        bulk_98320, reference, state_markers
    )
    cell_129166_biopsy, _ = extract_cellular_prior_features(
        bulk_129166_biopsy, reference, state_markers
    )
    cell_129166_blood, _ = extract_cellular_prior_features(
        bulk_129166_blood, reference, state_markers
    )

    # 4. Mechanistic biological decomposition of discordant strata & BK vs TCMR in GSE98320
    d96_arr = np.array([r.d96_histology for r in meta_98320])
    cluster_arr = np.array([r.archetype_cluster for r in meta_98320], dtype=np.int64)

    mechanistic_contrasts = {
        "subclinical_nomoa_mol_pos_vs_nomoa_nr": compare_cell_features_between_groups(
            cell_98320,
            cell_feat_names,
            (d96_arr == "NOMOA") & (cluster_arr != 1),
            (d96_arr == "NOMOA") & (cluster_arr == 1),
            group_a_name="nomoa_mol_pos",
            group_b_name="nomoa_mol_nr",
        ),
        "discordant_hist_abmr_mol_nr_vs_concordant_abmr": compare_cell_features_between_groups(
            cell_98320,
            cell_feat_names,
            (d96_arr == "ABMR") & (cluster_arr == 1),
            (d96_arr == "ABMR") & (np.isin(cluster_arr, [4, 5, 6])),
            group_a_name="hist_abmr_mol_nr",
            group_b_name="concordant_abmr",
        ),
        "discordant_borderline_mol_pos_vs_borderline_nr": compare_cell_features_between_groups(
            cell_98320,
            cell_feat_names,
            (d96_arr == "Bord.") & (cluster_arr != 1),
            (d96_arr == "Bord.") & (cluster_arr == 1),
            group_a_name="bord_mol_pos",
            group_b_name="bord_mol_nr",
        ),
        "bk_nephropathy_vs_hist_tcmr": compare_cell_features_between_groups(
            cell_98320,
            cell_feat_names,
            d96_arr == "BK",
            d96_arr == "TCMR",
            group_a_name="bk",
            group_b_name="tcmr",
        ),
    }

    # 5. Four-arm H0/H1/H2 ablation benchmarks + matched random-signature negative controls
    bk_mask = np.array([r.is_bk_confounder for r in meta_98320], dtype=bool)
    endpoints: dict[str, dict[str, Any]] = {
        "abmr_vs_rest": {
            "y_train": np.array([r.abmr_histology_label for r in meta_98320], dtype=np.int64),
            "discordance": [r.discordance_abmr for r in meta_98320],
            "y_ext_biopsy": np.array([meta_129166[i].abmr_label for i in biopsy_idx], dtype=np.int64),
            "y_ext_blood": np.array([meta_129166[i].abmr_label for i in blood_idx], dtype=np.int64),
        },
        "any_rejection_vs_no_rejection": {
            "y_train": np.array(
                [r.any_rejection_histology_label for r in meta_98320], dtype=np.int64
            ),
            "discordance": [r.discordance_any_rejection for r in meta_98320],
            "y_ext_biopsy": np.array(
                [meta_129166[i].any_rejection_label for i in biopsy_idx], dtype=np.int64
            ),
            "y_ext_blood": np.array(
                [meta_129166[i].any_rejection_label for i in blood_idx], dtype=np.int64
            ),
        },
    }

    ablation_results: dict[str, Any] = {}
    for ep_name, ep in endpoints.items():
        ablation_results[ep_name] = {}
        y_tr = ep["y_train"]
        y_eb = ep["y_ext_biopsy"]
        y_ebl = ep["y_ext_blood"]

        for model_kind_str in ("l2_logistic", "hgb"):
            mk: Stage2ModelKind = model_kind_str  # type: ignore[assignment]
            logger.info(
                "Running 4-arm ablation",
                extra={"context": {"endpoint": ep_name, "model_kind": mk}},
            )

            # Arm A: Bulk-only
            arm_bulk, oof_bulk, ext_bulk = evaluate_stage2_arm(
                arm_name="A_bulk_only",
                model_kind=mk,
                x_bulk_train=x_98320,
                x_cell_train=None,
                y_train=y_tr,
                external_cohorts={
                    "GSE129166_BIOPSY": (x_129166_biopsy, None, y_eb),
                    "GSE129166_BLOOD": (x_129166_blood, None, y_ebl),
                },
                discordance_flags=ep["discordance"],
                bk_mask=bk_mask,
                n_splits=cfg.validation.n_splits,
                conformal_alpha=cfg.validation.conformal_alpha,
                n_bootstrap=args.bootstrap,
                random_seed=cfg.random_seed,
            )

            # Arm B: Cellular-prior-only (GSE151671)
            arm_cell, oof_cell, ext_cell = evaluate_stage2_arm(
                arm_name="B_cellular_prior_only_GSE151671",
                model_kind=mk,
                x_bulk_train=None,
                x_cell_train=cell_98320,
                y_train=y_tr,
                external_cohorts={
                    "GSE129166_BIOPSY": (None, cell_129166_biopsy, y_eb),
                    "GSE129166_BLOOD": (None, cell_129166_blood, y_ebl),
                },
                discordance_flags=ep["discordance"],
                bk_mask=bk_mask,
                n_splits=cfg.validation.n_splits,
                conformal_alpha=cfg.validation.conformal_alpha,
                n_bootstrap=args.bootstrap,
                random_seed=cfg.random_seed,
            )

            # Arm C: Integrated (Bulk + Cellular Priors)
            arm_int, oof_int, ext_int = evaluate_stage2_arm(
                arm_name="C_integrated_bulk_plus_cellular",
                model_kind=mk,
                x_bulk_train=x_98320,
                x_cell_train=cell_98320,
                y_train=y_tr,
                external_cohorts={
                    "GSE129166_BIOPSY": (x_129166_biopsy, cell_129166_biopsy, y_eb),
                    "GSE129166_BLOOD": (x_129166_blood, cell_129166_blood, y_ebl),
                },
                discordance_flags=ep["discordance"],
                bk_mask=bk_mask,
                n_splits=cfg.validation.n_splits,
                conformal_alpha=cfg.validation.conformal_alpha,
                n_bootstrap=args.bootstrap,
                random_seed=cfg.random_seed,
            )

            # Arm D: Matched-size random gene-program negative control (5 seeds)
            rand_oof_aucs: list[float] = []
            rand_ext_aucs: list[float] = []
            rand_oof_briers: list[float] = []
            rand_ext_briers: list[float] = []
            first_rand_oof: np.ndarray | None = None
            first_rand_ext: np.ndarray | None = None
            for r_seed in range(5):
                rm = build_matched_random_markers(
                    common_genes, state_markers, seed=cfg.random_seed + 500 + r_seed
                )
                r_tr, _ = score_cell_state_programs_samplewise(x_98320, common_genes, rm)
                r_eb, _ = score_cell_state_programs_samplewise(x_129166_biopsy, common_genes, rm)
                r_ebl, _ = score_cell_state_programs_samplewise(x_129166_blood, common_genes, rm)
                arm_r, oof_r, ext_r = evaluate_stage2_arm(
                    arm_name=f"D_random_control_seed{r_seed}",
                    model_kind=mk,
                    x_bulk_train=None,
                    x_cell_train=r_tr,
                    y_train=y_tr,
                    external_cohorts={
                        "GSE129166_BIOPSY": (None, r_eb, y_eb),
                        "GSE129166_BLOOD": (None, r_ebl, y_ebl),
                    },
                    discordance_flags=ep["discordance"],
                    bk_mask=bk_mask,
                    n_splits=cfg.validation.n_splits,
                    conformal_alpha=cfg.validation.conformal_alpha,
                    n_bootstrap=200,
                    random_seed=cfg.random_seed,
                )
                rand_oof_aucs.append(float(arm_r["internal_cv_biopsy_level"]["auroc"]["estimate"]))
                rand_oof_briers.append(float(arm_r["internal_cv_biopsy_level"]["brier_score"]))
                rand_ext_aucs.append(
                    float(arm_r["external_cohorts"]["GSE129166_BIOPSY"]["auroc"]["estimate"])
                )
                rand_ext_briers.append(
                    float(arm_r["external_cohorts"]["GSE129166_BIOPSY"]["brier_score"])
                )
                if first_rand_oof is None:
                    first_rand_oof = oof_r
                    first_rand_ext = ext_r["GSE129166_BIOPSY"]

            paired_tests = {
                "integrated_vs_bulk_oof": paired_bootstrap_delta_test(
                    y_tr, oof_int, oof_bulk, n_bootstrap=args.bootstrap, seed=cfg.random_seed
                ),
                "integrated_vs_bulk_ext_biopsy": paired_bootstrap_delta_test(
                    y_eb,
                    ext_int["GSE129166_BIOPSY"],
                    ext_bulk["GSE129166_BIOPSY"],
                    n_bootstrap=args.bootstrap,
                    seed=cfg.random_seed,
                ),
                "cellular_only_vs_bulk_ext_biopsy": paired_bootstrap_delta_test(
                    y_eb,
                    ext_cell["GSE129166_BIOPSY"],
                    ext_bulk["GSE129166_BIOPSY"],
                    n_bootstrap=args.bootstrap,
                    seed=cfg.random_seed,
                ),
                "cellular_only_vs_random_control_oof": paired_bootstrap_delta_test(
                    y_tr,
                    oof_cell,
                    first_rand_oof if first_rand_oof is not None else oof_bulk,
                    n_bootstrap=args.bootstrap,
                    seed=cfg.random_seed,
                ),
                "cellular_only_vs_random_control_ext_biopsy": paired_bootstrap_delta_test(
                    y_eb,
                    ext_cell["GSE129166_BIOPSY"],
                    first_rand_ext if first_rand_ext is not None else ext_bulk["GSE129166_BIOPSY"],
                    n_bootstrap=args.bootstrap,
                    seed=cfg.random_seed,
                ),
            }

            ablation_results[ep_name][mk] = {
                "A_bulk_only": arm_bulk,
                "B_cellular_prior_only_GSE151671": arm_cell,
                "C_integrated_bulk_plus_cellular": arm_int,
                "D_random_control_5seeds_summary": {
                    "oof_auroc_mean": round(float(np.mean(rand_oof_aucs)), 4),
                    "oof_auroc_std": round(float(np.std(rand_oof_aucs)), 4),
                    "oof_brier_mean": round(float(np.mean(rand_oof_briers)), 4),
                    "ext_biopsy_auroc_mean": round(float(np.mean(rand_ext_aucs)), 4),
                    "ext_biopsy_auroc_std": round(float(np.std(rand_ext_aucs)), 4),
                    "ext_biopsy_brier_mean": round(float(np.mean(rand_ext_briers)), 4),
                },
                "paired_bootstrap_tests": paired_tests,
            }

    payload = {
        "experiment_name": cfg.experiment_name,
        "generated_utc": datetime.now(UTC).isoformat(),
        "random_seed": cfg.random_seed,
        "is_synthetic": False,
        "scrna_reference_audit": {
            "dataset_id": "GSE151671",
            "qc_summary": qc_summary,
            "annotated_cell_state_counts": state_counts,
            "retained_reference_states": list(reference.cell_states),
            "n_reference_marker_genes": len(reference.gene_names),
            "n_cellular_prior_features": len(cell_feat_names),
            "cellular_feature_names": list(cell_feat_names),
        },
        "mechanistic_contrasts_gse98320": mechanistic_contrasts,
        "ablation_benchmarks": ablation_results,
    }

    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    logger.info("Saved Stage 2 results", extra={"context": {"output_json": str(args.output_json)}})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
