"""Stage 0 GEO Series Matrix & Platform Overlap Auditor CLI.

Downloads (only if audited in `data/metadata/dataset_registry.yaml`) and stream-audits
the official NCBI GEO Series Matrix files for GSE98320 and GSE129166 plus their platform
annotations (GPL15207 and GPL570), saving a reproducible JSON audit report under
`data/metadata/stage0_audit_report.json`.
"""

from __future__ import annotations

import argparse
import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from nephrogen.ingestion import (
    audit_platform_soft_gz,
    audit_series_matrix_gz,
    build_platform_annot_url,
    build_platform_self_soft_url,
    build_series_matrix_url,
    compute_platform_gene_overlap,
    download_audited_geo_file,
    load_dataset_registry,
)
from nephrogen.logging_utils import configure_logging


def main() -> int:
    parser = argparse.ArgumentParser(description="Run NEPHROGEN Stage 0 GEO metadata audit.")
    parser.add_argument(
        "--registry",
        type=Path,
        default=Path("data/metadata/dataset_registry.yaml"),
        help="Audited dataset provenance registry YAML.",
    )
    parser.add_argument(
        "--datasets",
        nargs="+",
        default=["GSE98320", "GSE129166"],
        help="Audited GEO series accessions to inspect.",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/geo"),
        help="Local cache directory for downloaded GEO files (gitignored).",
    )
    parser.add_argument(
        "--output-json",
        type=Path,
        default=Path("data/metadata/stage0_audit_report.json"),
        help="Output path for the reproducible Stage 0 audit JSON report.",
    )
    parser.add_argument(
        "--skip-platforms",
        action="store_true",
        help="Skip downloading/auditing GPL platform annotation tables.",
    )
    args = parser.parse_args()

    logger = configure_logging()
    registry = load_dataset_registry(args.registry)

    series_reports: dict[str, dict[str, Any]] = {}
    platforms_to_audit: dict[str, str] = {}  # platform_id -> governing dataset_id

    for dataset_id in args.datasets:
        prov = registry.require_ingestable(dataset_id, allow_synthetic=False)
        dest = args.raw_dir / dataset_id / f"{dataset_id}_series_matrix.txt.gz"
        url = build_series_matrix_url(dataset_id)
        logger.info(
            "Downloading or reusing audited GEO Series Matrix",
            extra={"context": {"dataset_id": dataset_id, "url": url, "destination": str(dest)}},
        )
        try:
            download_audited_geo_file(
                dataset_id=dataset_id,
                registry=registry,
                url=url,
                destination=dest,
            )
        except Exception:
            # Some multi-platform GEO series include the platform ID in the matrix filename
            alt_url = build_series_matrix_url(dataset_id, platform_id=prov.platform_id)
            alt_dest = (
                args.raw_dir / dataset_id / f"{dataset_id}-{prov.platform_id}_series_matrix.txt.gz"
            )
            logger.info(
                "Retrying with platform-qualified Series Matrix filename",
                extra={"context": {"dataset_id": dataset_id, "url": alt_url}},
            )
            dest = download_audited_geo_file(
                dataset_id=dataset_id,
                registry=registry,
                url=alt_url,
                destination=alt_dest,
            )

        report = audit_series_matrix_gz(dataset_id, dest)
        series_reports[dataset_id] = report.to_dict()
        for plat in report.platform_ids or [prov.platform_id]:
            platforms_to_audit.setdefault(plat, dataset_id)

        logger.info(
            "Completed streaming Series Matrix audit",
            extra={
                "context": {
                    "dataset_id": dataset_id,
                    "n_metadata_samples": report.n_metadata_samples,
                    "n_probes": report.expression_summary.n_probes,
                    "estimated_scale": report.expression_summary.estimated_scale,
                    "n_characteristic_fields": len(report.characteristic_fields),
                    "warnings": report.audit_warnings,
                }
            },
        )

    platform_summaries: dict[str, Any] = {}
    platform_objs = {}
    if not args.skip_platforms:
        for plat_id, governing_ds in sorted(platforms_to_audit.items()):
            plat_url = build_platform_annot_url(plat_id)
            plat_dest = args.raw_dir / "platforms" / f"{plat_id}.annot.gz"
            logger.info(
                "Downloading or reusing compact GPL platform annotation",
                extra={"context": {"platform_id": plat_id, "url": plat_url}},
            )
            try:
                download_audited_geo_file(
                    dataset_id=governing_ds,
                    registry=registry,
                    url=plat_url,
                    destination=plat_dest,
                )
            except Exception:
                self_url = build_platform_self_soft_url(plat_id)
                plat_dest = args.raw_dir / "platforms" / f"{plat_id}_self.soft"
                logger.info(
                    "Falling back to self-only GEO platform SOFT table",
                    extra={"context": {"platform_id": plat_id, "url": self_url}},
                )
                download_audited_geo_file(
                    dataset_id=governing_ds,
                    registry=registry,
                    url=self_url,
                    destination=plat_dest,
                )
            ps = audit_platform_soft_gz(plat_id, plat_dest)
            platform_objs[plat_id] = ps
            platform_summaries[plat_id] = {
                "platform_id": ps.platform_id,
                "sha256": ps.sha256,
                "n_probes_total": ps.n_probes_total,
                "n_probes_with_symbol": ps.n_probes_with_symbol,
                "n_unique_gene_symbols": ps.n_unique_gene_symbols,
                "symbol_column_used": ps.symbol_column_used,
            }

    overlaps: list[dict[str, Any]] = []
    plat_keys = sorted(platform_objs.keys())
    for i in range(len(plat_keys)):
        for j in range(i + 1, len(plat_keys)):
            overlaps.append(
                compute_platform_gene_overlap(
                    platform_objs[plat_keys[i]],
                    platform_objs[plat_keys[j]],
                )
            )

    payload = {
        "audit_stage": "stage0_geo_metadata_and_platform_audit",
        "generated_utc": datetime.now(UTC).isoformat(),
        "datasets": series_reports,
        "platforms": platform_summaries,
        "platform_gene_overlaps": overlaps,
    }
    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(payload, indent=2, sort_keys=False), encoding="utf-8")

    logger.info(
        "Stage 0 audit report saved",
        extra={"context": {"output_json": str(args.output_json), "overlaps": overlaps}},
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
