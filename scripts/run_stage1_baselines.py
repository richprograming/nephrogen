"""Stage 1 CLI: Real unimodal baselines on GSE98320 + external validation on GSE129166.

Executes strictly after Stage 0 provenance verification. Saves a deterministic processed
gene-level cache under `data/processed/stage1_common_genes.npz` and full experiment outputs
under `experiments/stage1_baselines_v0_2/results.json`.
"""

from __future__ import annotations

import argparse
import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np

from nephrogen.config import load_experiment_config, set_global_seed
from nephrogen.ingestion import load_dataset_registry
from nephrogen.ingestion.geo_loader import (
    load_gene_level_expression_from_series_matrix,
    load_platform_probe_to_gene_map,
    parse_gse98320_metadata,
    parse_gse129166_metadata,
    subset_molecular_matrix,
)
from nephrogen.logging_utils import configure_logging
from nephrogen.molecular import (
    align_molecular_matrices,
    compute_adversarial_shift_auroc,
    run_cv_and_external_baseline,
)
from nephrogen.molecular.baselines import ModelFamily, NormalizationMode


def main() -> int:
    parser = argparse.ArgumentParser(description="Run NEPHROGEN Stage 1 unimodal baselines.")
    parser.add_argument(
        "--config",
        type=Path,
        default=Path("configs/study_v0_2_stage1_baselines.yaml"),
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
        default=Path("experiments/stage1_baselines_v0_2/results.json"),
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
    registry.require_ingestable("GSE98320", allow_synthetic=False)
    registry.require_ingestable("GSE129166", allow_synthetic=False)

    gse98320_path = args.raw_dir / "GSE98320" / "GSE98320_series_matrix.txt.gz"
    gse129166_path = args.raw_dir / "GSE129166" / "GSE129166_series_matrix.txt.gz"
    gpl15207_path = args.raw_dir / "platforms" / "GPL15207_self.soft"
    gpl570_path = args.raw_dir / "platforms" / "GPL570.annot.gz"

    logger.info("Parsing audited GSE98320 and GSE129166 clinical/histological metadata")
    meta_98320 = parse_gse98320_metadata(gse98320_path)
    meta_129166 = parse_gse129166_metadata(gse129166_path)

    biopsy_idx_129166 = [
        i for i, rec in enumerate(meta_129166) if rec.tissue.lower() == "kidney allograft biopsy"
    ]
    blood_idx_129166 = [i for i, rec in enumerate(meta_129166) if rec.tissue.upper() == "BLOOD"]

    if args.processed_cache.exists():
        logger.info(
            "Loading cached gene-level expression matrices",
            extra={"context": {"cache": str(args.processed_cache)}},
        )
        cached = np.load(args.processed_cache, allow_pickle=False)
        x_98320 = cached["x_98320"].astype(np.float32)
        x_129166_biopsy = cached["x_129166_biopsy"].astype(np.float32)
        x_129166_blood = cached["x_129166_blood"].astype(np.float32)
        gene_names = tuple(str(g) for g in cached["gene_names"].tolist())
    else:
        logger.info("Streaming probe-to-HGNC collapse for GSE98320 and GSE129166")
        map_15207 = load_platform_probe_to_gene_map(gpl15207_path)
        map_570 = load_platform_probe_to_gene_map(gpl570_path)
        common_genes = frozenset(set(map_15207.values()).intersection(map_570.values()))

        mat_98320 = load_gene_level_expression_from_series_matrix(
            dataset_id="GSE98320",
            series_matrix_gz=gse98320_path,
            probe_to_gene=map_15207,
            allowed_genes=common_genes,
        )
        mat_129166 = load_gene_level_expression_from_series_matrix(
            dataset_id="GSE129166",
            series_matrix_gz=gse129166_path,
            probe_to_gene=map_570,
            allowed_genes=common_genes,
        )
        mat_98320_a, mat_129166_a = align_molecular_matrices(mat_98320, mat_129166)

        assert mat_98320_a.sample_ids == tuple(r.sample_id for r in meta_98320)
        assert mat_129166_a.sample_ids == tuple(r.sample_id for r in meta_129166)

        mat_biopsy = subset_molecular_matrix(
            mat_129166_a, biopsy_idx_129166, new_dataset_id="GSE129166_BIOPSY"
        )
        mat_blood = subset_molecular_matrix(
            mat_129166_a, blood_idx_129166, new_dataset_id="GSE129166_BLOOD"
        )

        x_98320 = mat_98320_a.values
        x_129166_biopsy = mat_biopsy.values
        x_129166_blood = mat_blood.values
        gene_names = mat_98320_a.gene_names

        args.processed_cache.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            args.processed_cache,
            x_98320=x_98320,
            x_129166_biopsy=x_129166_biopsy,
            x_129166_blood=x_129166_blood,
            gene_names=np.array(gene_names),
        )
        logger.info(
            "Saved compressed processed gene-level cache",
            extra={
                "context": {
                    "cache": str(args.processed_cache),
                    "n_common_genes": len(gene_names),
                    "gse98320_shape": list(x_98320.shape),
                    "gse129166_biopsy_shape": list(x_129166_biopsy.shape),
                    "gse129166_blood_shape": list(x_129166_blood.shape),
                }
            },
        )

    # Quantify platform and compartment covariate shift under both normalizations
    shift_audit: dict[str, Any] = {}
    for norm_mode in ("train_gene_zscore", "sample_then_gene_zscore"):
        mode_typed: NormalizationMode = norm_mode  # type: ignore[assignment]
        shift_audit[norm_mode] = {
            "gse98320_vs_gse129166_biopsy_adv_auroc": compute_adversarial_shift_auroc(
                x_98320, x_129166_biopsy, normalization_mode=mode_typed, random_seed=cfg.random_seed
            ),
            "gse98320_vs_gse129166_blood_adv_auroc": compute_adversarial_shift_auroc(
                x_98320, x_129166_blood, normalization_mode=mode_typed, random_seed=cfg.random_seed
            ),
        }
    logger.info("Completed adversarial shift audit", extra={"context": shift_audit})

    bk_mask = np.array([r.is_bk_confounder for r in meta_98320], dtype=bool)
    endpoints: dict[str, dict[str, Any]] = {
        "abmr_vs_rest": {
            "y_train": np.array([r.abmr_histology_label for r in meta_98320], dtype=np.int64),
            "discordance": [r.discordance_abmr for r in meta_98320],
            "external": {
                "GSE129166_BIOPSY": (
                    x_129166_biopsy,
                    np.array([meta_129166[i].abmr_label for i in biopsy_idx_129166], dtype=np.int64),
                ),
                "GSE129166_BLOOD": (
                    x_129166_blood,
                    np.array([meta_129166[i].abmr_label for i in blood_idx_129166], dtype=np.int64),
                ),
            },
        },
        "any_rejection_vs_no_rejection": {
            "y_train": np.array(
                [r.any_rejection_histology_label for r in meta_98320], dtype=np.int64
            ),
            "discordance": [r.discordance_any_rejection for r in meta_98320],
            "external": {
                "GSE129166_BIOPSY": (
                    x_129166_biopsy,
                    np.array(
                        [meta_129166[i].any_rejection_label for i in biopsy_idx_129166],
                        dtype=np.int64,
                    ),
                ),
                "GSE129166_BLOOD": (
                    x_129166_blood,
                    np.array(
                        [meta_129166[i].any_rejection_label for i in blood_idx_129166],
                        dtype=np.int64,
                    ),
                ),
            },
        },
    }

    runs_spec: list[tuple[ModelFamily, NormalizationMode]] = [
        ("l2_logistic_all_genes", "train_gene_zscore"),
        ("l2_logistic_all_genes", "sample_then_gene_zscore"),
        ("l1_l2_logistic_top2000", "sample_then_gene_zscore"),
        ("hgb_top500", "sample_then_gene_zscore"),
    ]

    endpoint_results: dict[str, list[dict[str, Any]]] = {}
    for ep_name, ep_data in endpoints.items():
        endpoint_results[ep_name] = []
        for family, norm_mode in runs_spec:
            logger.info(
                "Running Stage 1 baseline",
                extra={"context": {"endpoint": ep_name, "family": family, "norm": norm_mode}},
            )
            res = run_cv_and_external_baseline(
                x_train=x_98320,
                y_train=ep_data["y_train"],
                family=family,
                normalization_mode=norm_mode,
                n_splits=cfg.validation.n_splits,
                conformal_alpha=cfg.validation.conformal_alpha,
                random_seed=cfg.random_seed,
                n_bootstrap=args.bootstrap,
                external_cohorts=ep_data["external"],
                discordance_flags_train=ep_data["discordance"],
                bk_mask_train=bk_mask,
            )
            endpoint_results[ep_name].append(res)
            logger.info(
                "Completed Stage 1 baseline run",
                extra={
                    "context": {
                        "endpoint": ep_name,
                        "family": family,
                        "norm": norm_mode,
                        "oof_auroc": res["internal_cv_biopsy_level"]["auroc"]["estimate"],
                        "ext_biopsy_auroc": res["external_cohorts"]["GSE129166_BIOPSY"]["auroc"][
                            "estimate"
                        ],
                        "ext_blood_auroc": res["external_cohorts"]["GSE129166_BLOOD"]["auroc"][
                            "estimate"
                        ],
                    }
                },
            )

    payload = {
        "experiment_name": cfg.experiment_name,
        "generated_utc": datetime.now(UTC).isoformat(),
        "random_seed": cfg.random_seed,
        "is_synthetic": False,
        "cohort_summary": {
            "n_common_genes": len(gene_names),
            "gse98320_biopsies": int(x_98320.shape[0]),
            "gse129166_biopsies": int(x_129166_biopsy.shape[0]),
            "gse129166_blood": int(x_129166_blood.shape[0]),
            "cv_caveat": (
                "Internal CV on GSE98320 is biopsy-level stratified 5-fold CV because public GEO "
                "Series Matrix lacks patient_id (~13.5% repeat biopsies reported in Reeve et al., 2017)."
            ),
        },
        "covariate_shift_audit": shift_audit,
        "endpoints": endpoint_results,
    }

    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    logger.info("Saved Stage 1 results", extra={"context": {"output_json": str(args.output_json)}})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
