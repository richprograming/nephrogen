"""Stage 3 CLI: Formal empirical evaluation of Hypothesis H3 (PBMC vs. Kidney Allograft Tissue)."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold

from nephrogen.cellular.pbmc_cross_compartment import (
    build_pbmc_atlas_and_markers,
    compute_cross_compartment_concordance_matrix,
    extract_directional_pbmc_signature,
    load_10x_mtx_libraries_to_sparse,
    load_bd_rhapsody_gse224445_to_sparse,
    score_directional_signature_samplewise,
)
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
from nephrogen.molecular import bootstrap_binary_metric, evaluate_binary_predictions
from nephrogen.multimodal.stage2_study import (
    build_matched_random_markers,
    evaluate_stage2_arm,
    paired_bootstrap_delta_test,
)

INTRAGRAFT_IMMUNE_AXES = frozenset(
    {"nk_innate_fcgr3a", "cytotoxic_t_cell", "monocyte_macrophage", "b_cell_plasmablast"}
)
INTRAGRAFT_PARENCHYMAL_STROMAL_AXES = frozenset(
    {
        "proximal_tubule",
        "loop_distal_collecting",
        "endothelial_activated",
        "fibroblast_myofibroblast",
        "injury_dedifferentiated_epithelium",
    }
)


def _cv_linear_on_features(
    x: np.ndarray,
    y: np.ndarray,
    *,
    n_splits: int = 5,
    random_seed: int = 42,
    n_bootstrap: int = 1000,
) -> tuple[dict[str, Any], np.ndarray]:
    """Run fold-safe 5-fold CV L2 logistic regression on compact feature matrices (e.g. in BLOOD)."""
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=random_seed)
    oof = np.zeros(len(y), dtype=np.float64)
    for fold_idx, (tr, va) in enumerate(skf.split(x, y)):
        mean = np.mean(x[tr], axis=0, dtype=np.float64).astype(np.float32)
        std = np.std(x[tr], axis=0, ddof=0, dtype=np.float64).astype(np.float32)
        std = np.where(std < 1e-6, np.float32(1.0), std)
        x_tr = (x[tr] - mean) / std
        x_va = (x[va] - mean) / std
        clf = LogisticRegression(
            C=0.5,
            l1_ratio=0.0,
            solver="lbfgs",
            class_weight="balanced",
            max_iter=1000,
            random_state=random_seed + fold_idx,
        )
        clf.fit(x_tr, y[tr])
        oof[va] = clf.predict_proba(x_va)[:, 1]
    summary = evaluate_binary_predictions(y, oof, n_bootstrap=n_bootstrap, seed=random_seed).to_dict()
    return summary, oof


def main() -> int:
    parser = argparse.ArgumentParser(description="Run NEPHROGEN Stage 3 Hypothesis H3 validation.")
    parser.add_argument(
        "--config",
        type=Path,
        default=Path("configs/study_v0_4_stage3_cross_compartment.yaml"),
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
        default=Path("experiments/stage3_cross_compartment_h3_v0_4/results.json"),
    )
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--permutations", type=int, default=500)
    args = parser.parse_args()

    logger = configure_logging()
    cfg = load_experiment_config(args.config)
    set_global_seed(cfg.random_seed)

    registry = load_dataset_registry(args.registry)
    for ds in ("GSE151671", "GSE298312", "GSE224445", "GSE98320", "GSE129166"):
        registry.require_ingestable(ds, allow_synthetic=False)

    # 1. Load common 17,115-gene bulk matrices & metadata
    cached = np.load(args.processed_cache, allow_pickle=False)
    x_98320 = cached["x_98320"].astype(np.float32)
    x_129166_biopsy = cached["x_129166_biopsy"].astype(np.float32)
    x_129166_blood = cached["x_129166_blood"].astype(np.float32)
    common_genes = tuple(str(g) for g in cached["gene_names"].tolist())
    common_gene_set = frozenset(common_genes)

    meta_98320 = parse_gse98320_metadata(
        args.raw_dir / "GSE98320" / "GSE98320_series_matrix.txt.gz"
    )
    meta_129166 = parse_gse129166_metadata(
        args.raw_dir / "GSE129166" / "GSE129166_series_matrix.txt.gz"
    )
    biopsy_idx = [i for i, r in enumerate(meta_129166) if r.tissue.lower() == "kidney allograft biopsy"]
    blood_idx = [i for i, r in enumerate(meta_129166) if r.tissue.upper() == "BLOOD"]

    # 2. Rebuild kidney reference programs (GSE151671) as intragraft ground-truth axes
    logger.info("Loading GSE151671 kidney single-cell reference programs")
    sc_kidney_dir = args.raw_dir / "GSE151671" / "extracted"
    k_csr, k_genes, k_bar, k_orig, k_qc = load_dge_gz_to_sparse_cells_by_genes(
        [
            ("HK_native", sc_kidney_dir / "GSM4587971_HK.dge.txt.gz"),
            ("AK1_TG_MVI", sc_kidney_dir / "GSM4587972_AK1.dge.txt.gz"),
            ("AK2_ABMR", sc_kidney_dir / "GSM4587973_AK2.dge.txt.gz"),
        ],
        allowed_genes=common_gene_set,
    )
    k_log = normalize_sparse_log1p_cp10k(k_csr)
    k_labels, _ = annotate_canonical_cell_states(k_log, k_genes)
    k_atlas = SparseSingleCellAtlas(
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
        k_atlas, min_cells_per_state=20, top_markers_per_state=40
    )
    graft_prog_98320, graft_axis_names = score_cell_state_programs_samplewise(
        x_98320, common_genes, kidney_markers
    )
    graft_prog_ext_biopsy, _ = score_cell_state_programs_samplewise(
        x_129166_biopsy, common_genes, kidney_markers
    )
    graft_prog_ext_blood, _ = score_cell_state_programs_samplewise(
        x_129166_blood, common_genes, kidney_markers
    )

    # 3. Load GSE298312 (PBMC 10x whole-transcriptome, PTRI vs Ctrl)
    logger.info("Loading GSE298312 PBMC 10x sparse MTX libraries")
    pbmc_dir = args.raw_dir / "GSE298312" / "extracted"
    p_csr, p_genes, p_bar, p_orig, p_qc = load_10x_mtx_libraries_to_sparse(
        [
            (
                "PTRI",
                pbmc_dir / "GSM9011917_B17_matrix.mtx.gz",
                pbmc_dir / "GSM9011917_B17_features.tsv.gz",
                pbmc_dir / "GSM9011917_B17_barcodes.tsv.gz",
            ),
            (
                "Ctrl",
                pbmc_dir / "GSM9011918_B25_matrix.mtx.gz",
                pbmc_dir / "GSM9011918_B25_features.tsv.gz",
                pbmc_dir / "GSM9011918_B25_barcodes.tsv.gz",
            ),
        ],
        allowed_genes=common_gene_set,
    )
    p_atlas, pbmc_state_markers, pbmc_state_counts = build_pbmc_atlas_and_markers(
        dataset_id="GSE298312",
        counts_csr=p_csr,
        gene_names=p_genes,
        barcodes=p_bar,
        origins=p_orig,
        qc_summary=p_qc,
    )
    ptri_sig = extract_directional_pbmc_signature(
        dataset_id="GSE298312",
        contrast_name="PTRI_vs_Ctrl_all_PBMCs",
        log1p_csr=p_atlas.log1p_cp10k_csr,
        gene_names=p_atlas.gene_names,
        group_labels=p_atlas.sample_origins,
        case_group="PTRI",
        control_group="Ctrl",
        top_k=50,
        caveat="Pooled libraries (10 PTRI vs 10 Ctrl); used strictly as directional gene program prior.",
    )
    logger.info(
        "Built GSE298312 PBMC state markers and PTRI signature",
        extra={
            "context": {
                "qc": p_qc,
                "state_counts": pbmc_state_counts,
                "ptri_up_count": len(ptri_sig.up_genes),
                "ptri_down_count": len(ptri_sig.down_genes),
            }
        },
    )

    # 4. Load GSE224445 (BD Rhapsody targeted 399-gene PBMC, within-cartridge BPAR vs STA)
    logger.info("Loading GSE224445 BD Rhapsody targeted PBMC matrices + Sample_Tag_Calls")
    bd_dir = args.raw_dir / "GSE224445" / "extracted"
    bd_csr, bd_genes, bd_groups, bd_beads, bd_qc = load_bd_rhapsody_gse224445_to_sparse(
        [
            (
                "Bead0",
                bd_dir / "GSM7022466_Bead0_Combined_SCMC_DBEC_MolsPerCell.csv.gz",
                bd_dir / "GSM7022466_Bead0_SCMC_Sample_Tag_Calls.csv.gz",
            ),
            (
                "Bead1",
                bd_dir / "GSM7022467_Bead1_Combined_SCMC_DBEC_MolsPerCell.csv.gz",
                bd_dir / "GSM7022467_Bead1_SCMC_Sample_Tag_Calls.csv.gz",
            ),
            (
                "Bead2",
                bd_dir / "GSM7022468_Bead2_Combined_SCMC_DBEC_MolsPerCell.csv.gz",
                bd_dir / "GSM7022468_Bead2_SCMC_Sample_Tag_Calls.csv.gz",
            ),
            (
                "Bead3",
                bd_dir / "GSM7022469_Bead3_Combined_SCMC_DBEC_MolsPerCell.csv.gz",
                bd_dir / "GSM7022469_Bead3_SCMC_Sample_Tag_Calls.csv.gz",
            ),
        ],
        allowed_genes=common_gene_set,
    )
    bd_log = normalize_sparse_log1p_cp10k(bd_csr)
    # Restrict BPAR vs STA contrast strictly to Bead0 + Bead2 to eliminate cartridge batch confounding
    bead02_mask = np.isin(np.asarray(bd_beads), ["Bead0", "Bead2"])
    bpar_sig = extract_directional_pbmc_signature(
        dataset_id="GSE224445",
        contrast_name="BPAR_vs_STA_within_Bead0_Bead2",
        log1p_csr=bd_log[bead02_mask],
        gene_names=bd_genes,
        group_labels=tuple(g for g, keep in zip(bd_groups, bead02_mask, strict=True) if keep),
        case_group="BPAR",
        control_group="STA",
        top_k=30,
        min_mean_expression=0.05,
        caveat=(
            "Restricted strictly to Bead0+Bead2 (where BPAR and STA share cartridges); TOT resides "
            "exclusively in Bead1/Bead3 and is excluded from differential extraction to avoid cartridge confound."
        ),
    )
    logger.info(
        "Built GSE224445 within-cartridge BPAR vs STA signature",
        extra={
            "context": {
                "qc": bd_qc,
                "group_counts_all_beads": dict(Counter(bd_groups)),
                "bpar_vs_sta_counts": bpar_sig.group_cell_counts,
                "bpar_up_count": len(bpar_sig.up_genes),
                "bpar_down_count": len(bpar_sig.down_genes),
            }
        },
    )

    # 5. Score PBMC programs on GSE98320, GSE129166_BIOPSY, and GSE129166_BLOOD
    pbmc_prog_98320, pbmc_state_names = score_cell_state_programs_samplewise(
        x_98320, common_genes, pbmc_state_markers
    )
    pbmc_prog_ext_biopsy, _ = score_cell_state_programs_samplewise(
        x_129166_biopsy, common_genes, pbmc_state_markers
    )
    pbmc_prog_ext_blood, _ = score_cell_state_programs_samplewise(
        x_129166_blood, common_genes, pbmc_state_markers
    )

    ptri_98320 = score_directional_signature_samplewise(
        x_98320, common_genes, ptri_sig.up_genes, ptri_sig.down_genes
    )
    ptri_ext_biopsy = score_directional_signature_samplewise(
        x_129166_biopsy, common_genes, ptri_sig.up_genes, ptri_sig.down_genes
    )
    ptri_ext_blood = score_directional_signature_samplewise(
        x_129166_blood, common_genes, ptri_sig.up_genes, ptri_sig.down_genes
    )

    bpar_98320 = score_directional_signature_samplewise(
        x_98320, common_genes, bpar_sig.up_genes, bpar_sig.down_genes
    )
    bpar_ext_biopsy = score_directional_signature_samplewise(
        x_129166_biopsy, common_genes, bpar_sig.up_genes, bpar_sig.down_genes
    )
    bpar_ext_blood = score_directional_signature_samplewise(
        x_129166_blood, common_genes, bpar_sig.up_genes, bpar_sig.down_genes
    )

    pbmc_all_98320 = np.column_stack([pbmc_prog_98320, ptri_98320, bpar_98320]).astype(np.float32)
    pbmc_all_ext_biopsy = np.column_stack(
        [pbmc_prog_ext_biopsy, ptri_ext_biopsy, bpar_ext_biopsy]
    ).astype(np.float32)
    pbmc_all_ext_blood = np.column_stack(
        [pbmc_prog_ext_blood, ptri_ext_blood, bpar_ext_blood]
    ).astype(np.float32)
    pbmc_all_names = pbmc_state_names + (
        "gse298312_ptri_vs_ctrl_score",
        "gse224445_bpar_vs_sta_score",
    )

    # 6. TEST H3.1 — Permutation-validated concordance: PBMC programs vs Kidney intragraft axes (GSE98320)
    logger.info("Running H3.1 permutation-validated cross-compartment concordance audit on GSE98320")
    concordance_rows = compute_cross_compartment_concordance_matrix(
        pbmc_scores=pbmc_all_98320,
        pbmc_names=pbmc_all_names,
        graft_scores=graft_prog_98320,
        graft_names=graft_axis_names,
        n_permutations=args.permutations,
        seed=cfg.random_seed,
    )
    immune_abs_rhos = [
        abs(float(r["spearman_rho"]))
        for r in concordance_rows
        if r["intragraft_axis"] in INTRAGRAFT_IMMUNE_AXES
    ]
    stromal_abs_rhos = [
        abs(float(r["spearman_rho"]))
        for r in concordance_rows
        if r["intragraft_axis"] in INTRAGRAFT_PARENCHYMAL_STROMAL_AXES
    ]
    h3_1_summary = {
        "mean_abs_rho_with_intragraft_immune_axes": round(float(np.mean(immune_abs_rhos)), 4),
        "max_abs_rho_with_intragraft_immune_axes": round(float(np.max(immune_abs_rhos)), 4),
        "mean_abs_rho_with_parenchymal_stromal_axes": round(float(np.mean(stromal_abs_rhos)), 4),
        "max_abs_rho_with_parenchymal_stromal_axes": round(float(np.max(stromal_abs_rhos)), 4),
        "n_significant_pairs_fdr_0_05": sum(1 for r in concordance_rows if r["significant_fdr_0_05"]),
        "total_pairs_tested": len(concordance_rows),
        "top_15_pairs": concordance_rows[:15],
        "directional_scores_summary": [
            r
            for r in concordance_rows
            if r["pbmc_program"] in {"gse298312_ptri_vs_ctrl_score", "gse224445_bpar_vs_sta_score"}
        ],
    }

    # 7. TEST H3.2 — Zero-shot transfer of PBMC directional scores to GSE98320, GSE129166_BIOPSY, and GSE129166_BLOOD
    y98_abmr = np.array([r.abmr_histology_label for r in meta_98320], dtype=np.int64)
    y98_any = np.array([r.any_rejection_histology_label for r in meta_98320], dtype=np.int64)
    y129_b_abmr = np.array([meta_129166[i].abmr_label for i in biopsy_idx], dtype=np.int64)
    y129_b_any = np.array([meta_129166[i].any_rejection_label for i in biopsy_idx], dtype=np.int64)
    y129_bl_abmr = np.array([meta_129166[i].abmr_label for i in blood_idx], dtype=np.int64)
    y129_bl_any = np.array([meta_129166[i].any_rejection_label for i in blood_idx], dtype=np.int64)

    zero_shot_eval: dict[str, Any] = {}
    for sig_name, s98, sb, sbl in (
        ("GSE298312_PTRI_vs_Ctrl", ptri_98320, ptri_ext_biopsy, ptri_ext_blood),
        ("GSE224445_BPAR_vs_STA", bpar_98320, bpar_ext_biopsy, bpar_ext_blood),
    ):
        zero_shot_eval[sig_name] = {
            "GSE98320_biopsy_abmr_auroc": bootstrap_binary_metric(
                y98_abmr, s98, metric="auroc", n_bootstrap=args.bootstrap, seed=cfg.random_seed
            ).__dict__,
            "GSE98320_biopsy_any_rejection_auroc": bootstrap_binary_metric(
                y98_any, s98, metric="auroc", n_bootstrap=args.bootstrap, seed=cfg.random_seed
            ).__dict__,
            "GSE129166_BIOPSY_abmr_auroc": bootstrap_binary_metric(
                y129_b_abmr, sb, metric="auroc", n_bootstrap=args.bootstrap, seed=cfg.random_seed
            ).__dict__,
            "GSE129166_BIOPSY_any_rejection_auroc": bootstrap_binary_metric(
                y129_b_any, sb, metric="auroc", n_bootstrap=args.bootstrap, seed=cfg.random_seed
            ).__dict__,
            "GSE129166_BLOOD_abmr_auroc": bootstrap_binary_metric(
                y129_bl_abmr, sbl, metric="auroc", n_bootstrap=args.bootstrap, seed=cfg.random_seed
            ).__dict__,
            "GSE129166_BLOOD_any_rejection_auroc": bootstrap_binary_metric(
                y129_bl_any, sbl, metric="auroc", n_bootstrap=args.bootstrap, seed=cfg.random_seed
            ).__dict__,
        }

    # 8. TEST H3.3 — Cross-Compartment Negative Control Ablation (Kidney Priors vs PBMC Priors vs Random)
    logger.info("Running H3.3 cross-compartment predictive ablation (Kidney vs PBMC priors)")
    bk_mask = np.array([r.is_bk_confounder for r in meta_98320], dtype=bool)
    ablation_h3: dict[str, Any] = {}
    for ep_name, y_tr, disc, y_eb, y_ebl in (
        (
            "abmr_vs_rest",
            y98_abmr,
            [r.discordance_abmr for r in meta_98320],
            y129_b_abmr,
            y129_bl_abmr,
        ),
        (
            "any_rejection_vs_no_rejection",
            y98_any,
            [r.discordance_any_rejection for r in meta_98320],
            y129_b_any,
            y129_bl_any,
        ),
    ):
        arm_k, oof_k, ext_k = evaluate_stage2_arm(
            arm_name="kidney_priors_GSE151671_9prog",
            model_kind="l2_logistic",
            x_bulk_train=None,
            x_cell_train=graft_prog_98320,
            y_train=y_tr,
            external_cohorts={
                "GSE129166_BIOPSY": (None, graft_prog_ext_biopsy, y_eb),
                "GSE129166_BLOOD": (None, graft_prog_ext_blood, y_ebl),
            },
            discordance_flags=disc,
            bk_mask=bk_mask,
            n_splits=cfg.validation.n_splits,
            n_bootstrap=args.bootstrap,
            random_seed=cfg.random_seed,
        )
        arm_p, oof_p, ext_p = evaluate_stage2_arm(
            arm_name="pbmc_priors_GSE298312_GSE224445_8prog",
            model_kind="l2_logistic",
            x_bulk_train=None,
            x_cell_train=pbmc_all_98320,
            y_train=y_tr,
            external_cohorts={
                "GSE129166_BIOPSY": (None, pbmc_all_ext_biopsy, y_eb),
                "GSE129166_BLOOD": (None, pbmc_all_ext_blood, y_ebl),
            },
            discordance_flags=disc,
            bk_mask=bk_mask,
            n_splits=cfg.validation.n_splits,
            n_bootstrap=args.bootstrap,
            random_seed=cfg.random_seed,
        )

        # In-compartment BLOOD CV (trained & evaluated via 5-fold CV strictly inside GSE129166_BLOOD n=117)
        blood_cv_pbmc, blood_oof_p = _cv_linear_on_features(
            pbmc_all_ext_blood, y_ebl, n_splits=5, random_seed=cfg.random_seed, n_bootstrap=args.bootstrap
        )
        blood_cv_kidney, blood_oof_k = _cv_linear_on_features(
            graft_prog_ext_blood, y_ebl, n_splits=5, random_seed=cfg.random_seed, n_bootstrap=args.bootstrap
        )
        # Matched random control inside blood
        rm = build_matched_random_markers(common_genes, pbmc_state_markers, seed=cfg.random_seed + 99)
        rand_blood_feat, _ = score_cell_state_programs_samplewise(x_129166_blood, common_genes, rm)
        blood_cv_rand, _ = _cv_linear_on_features(
            rand_blood_feat, y_ebl, n_splits=5, random_seed=cfg.random_seed, n_bootstrap=args.bootstrap
        )

        ablation_h3[ep_name] = {
            "kidney_priors_trained_on_tissue": arm_k,
            "pbmc_priors_trained_on_tissue": arm_p,
            "paired_kidney_vs_pbmc_on_tissue_oof": paired_bootstrap_delta_test(
                y_tr, oof_k, oof_p, n_bootstrap=args.bootstrap, seed=cfg.random_seed
            ),
            "paired_kidney_vs_pbmc_on_ext_biopsy": paired_bootstrap_delta_test(
                y_eb,
                ext_k["GSE129166_BIOPSY"],
                ext_p["GSE129166_BIOPSY"],
                n_bootstrap=args.bootstrap,
                seed=cfg.random_seed,
            ),
            "in_compartment_blood_cv_gse129166": {
                "pbmc_priors_cv": blood_cv_pbmc,
                "kidney_priors_cv": blood_cv_kidney,
                "random_control_cv": blood_cv_rand,
                "paired_pbmc_vs_kidney_in_blood": paired_bootstrap_delta_test(
                    y_ebl, blood_oof_p, blood_oof_k, n_bootstrap=args.bootstrap, seed=cfg.random_seed
                ),
            },
        }

    payload = {
        "experiment_name": cfg.experiment_name,
        "generated_utc": datetime.now(UTC).isoformat(),
        "random_seed": cfg.random_seed,
        "is_synthetic": False,
        "pbmc_cohorts_audit": {
            "GSE298312": {
                "qc_summary": p_qc,
                "annotated_state_counts": pbmc_state_counts,
                "ptri_vs_ctrl_signature": {
                    "n_up_genes": len(ptri_sig.up_genes),
                    "n_down_genes": len(ptri_sig.down_genes),
                    "top10_up": ptri_sig.up_genes[:10],
                    "top10_down": ptri_sig.down_genes[:10],
                    "group_cell_counts": ptri_sig.group_cell_counts,
                    "caveat": ptri_sig.caveat,
                },
            },
            "GSE224445": {
                "qc_summary": bd_qc,
                "demux_group_counts_all_beads": dict(Counter(bd_groups)),
                "bpar_vs_sta_within_cartridge_signature": {
                    "n_up_genes": len(bpar_sig.up_genes),
                    "n_down_genes": len(bpar_sig.down_genes),
                    "top10_up": bpar_sig.up_genes[:10],
                    "top10_down": bpar_sig.down_genes[:10],
                    "group_cell_counts": bpar_sig.group_cell_counts,
                    "caveat": bpar_sig.caveat,
                },
            },
        },
        "h3_1_cross_compartment_concordance_gse98320": h3_1_summary,
        "h3_2_zero_shot_pbmc_signature_transfer": zero_shot_eval,
        "h3_3_cross_compartment_predictive_ablation": ablation_h3,
    }

    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    logger.info("Saved Stage 3 results", extra={"context": {"output_json": str(args.output_json)}})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
