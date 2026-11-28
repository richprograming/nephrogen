"""Read-only FastAPI service exposing verified NEPHROGEN research artifacts.

STRICT NON-CLINICAL BOUNDARY:
This API serves strictly retrospective computational research outputs from audited public
GEO datasets. It exposes NO prediction endpoints for patient input and MUST NOT be used
for clinical diagnosis or patient management.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse

from nephrogen import __version__
from nephrogen.api.gene_service import GeneQueryService
from nephrogen.ingestion import load_dataset_registry

NON_CLINICAL_NOTICE = (
    "NEPHROGEN is a strictly retrospective computational biology research platform. "
    "It is NOT a clinical diagnostic device and must not be used for patient management."
)


def _read_json_artifact(path: Path, label: str) -> dict[str, Any]:
    if not path.exists():
        raise HTTPException(
            status_code=404,
            detail=f"Research artifact '{label}' not found at {path.name}.",
        )
    data: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    return data


def create_app(repo_root: str | Path | None = None) -> FastAPI:
    """Instantiate the read-only NEPHROGEN research artifact API."""
    root = Path(repo_root).resolve() if repo_root else Path(__file__).resolve().parents[3]

    app = FastAPI(
        title="NEPHROGEN Scientific Research API",
        version=__version__,
        description=NON_CLINICAL_NOTICE,
    )

    app.add_middleware(
        CORSMiddleware,
        allow_origins=[
            "http://localhost:3000",
            "http://127.0.0.1:3000",
        ],
        allow_credentials=False,
        allow_methods=["GET"],
        allow_headers=["*"],
    )

    registry_path = root / "data" / "metadata" / "dataset_registry.yaml"
    stage0_path = root / "data" / "metadata" / "stage0_audit_report.json"
    stage1_path = root / "experiments" / "stage1_baselines_v0_2" / "results.json"
    stage2_path = root / "experiments" / "stage2_deconvolution_v0_3" / "results.json"
    stage3_path = root / "experiments" / "stage3_cross_compartment_h3_v0_4" / "results.json"
    atlas_path = root / "experiments" / "atlas_summary_v0_4" / "biopsy_atlas.json"
    figures_dir = root / "docs" / "figures"
    manuscript_path = root / "docs" / "MANUSCRIPT_DRAFT.md"
    gene_service = GeneQueryService(root)

    @app.get("/api/v1/health")
    def health() -> dict[str, Any]:
        return {
            "status": "ok",
            "version": __version__,
            "mode": "read_only_retrospective_research",
            "non_clinical_notice": NON_CLINICAL_NOTICE,
            "artifacts_available": {
                "registry": registry_path.exists(),
                "stage0_audit": stage0_path.exists(),
                "stage1_baselines": stage1_path.exists(),
                "stage2_deconvolution": stage2_path.exists(),
                "stage3_cross_compartment": stage3_path.exists(),
                "biopsy_atlas": atlas_path.exists(),
                "manuscript_draft": manuscript_path.exists(),
                "gene_matrix_17115": (
                    root / "data" / "processed" / "stage1_common_17115_genes.npz"
                ).exists(),
            },
        }

    @app.get("/api/v1/registry")
    def get_registry() -> dict[str, Any]:
        if not registry_path.exists():
            raise HTTPException(status_code=404, detail="Dataset provenance registry not found.")
        reg = load_dataset_registry(registry_path)
        stage0 = json.loads(stage0_path.read_text(encoding="utf-8")) if stage0_path.exists() else None
        return {
            "registry_version": reg.registry_version,
            "last_audited_utc": reg.last_audited_utc,
            "datasets": [d.model_dump(mode="json") for d in reg.datasets],
            "stage0_audit": stage0,
        }

    @app.get("/api/v1/stage1")
    def get_stage1() -> dict[str, Any]:
        return _read_json_artifact(stage1_path, "stage1_baselines")

    @app.get("/api/v1/stage2")
    def get_stage2() -> dict[str, Any]:
        return _read_json_artifact(stage2_path, "stage2_deconvolution")

    @app.get("/api/v1/stage3")
    def get_stage3() -> dict[str, Any]:
        return _read_json_artifact(stage3_path, "stage3_cross_compartment")

    @app.get("/api/v1/atlas/biopsies")
    def get_biopsy_atlas(
        d96: str | None = None,
        discordance_abmr: str | None = None,
        only_bk: bool = False,
    ) -> dict[str, Any]:
        payload = _read_json_artifact(atlas_path, "biopsy_atlas")
        biopsies: list[dict[str, Any]] = payload.get("biopsies", [])
        if d96:
            biopsies = [b for b in biopsies if b.get("d96") == d96]
        if discordance_abmr:
            biopsies = [b for b in biopsies if b.get("discordance_abmr") == discordance_abmr]
        if only_bk:
            biopsies = [b for b in biopsies if b.get("is_bk") is True]
        return {
            **payload,
            "n_biopsies_filtered": len(biopsies),
            "biopsies": biopsies,
        }

    @app.get("/api/v1/atlas/biopsies/{sample_id}")
    def get_biopsy_detail(sample_id: str) -> dict[str, Any]:
        payload = _read_json_artifact(atlas_path, "biopsy_atlas")
        biopsies: list[dict[str, Any]] = payload.get("biopsies", [])
        target = sample_id.strip().upper()
        for rec in biopsies:
            if str(rec.get("sample_id", "")).upper() == target:
                return {
                    "biopsy": rec,
                    "cellular_program_names": payload.get("cellular_program_names", []),
                    "reference_profiles": payload.get("reference_profiles", {}),
                    "non_clinical_notice": NON_CLINICAL_NOTICE,
                }
        raise HTTPException(status_code=404, detail=f"Biopsy '{sample_id}' not found in atlas.")

    @app.get("/api/v1/figures")
    def list_figures() -> dict[str, Any]:
        if not figures_dir.exists():
            return {"figures": []}
        stems = sorted({p.stem for p in figures_dir.iterdir() if p.suffix in {".png", ".svg"}})
        items = []
        for stem in stems:
            png_exists = (figures_dir / f"{stem}.png").exists()
            svg_exists = (figures_dir / f"{stem}.svg").exists()
            items.append(
                {
                    "stem": stem,
                    "png_url": f"/api/v1/figures/{stem}.png" if png_exists else None,
                    "svg_url": f"/api/v1/figures/{stem}.svg" if svg_exists else None,
                }
            )
        return {"figures": items}

    @app.get("/api/v1/figures/{filename}")
    def get_figure_file(filename: str) -> FileResponse:
        # Strict basename allowlist preventing path traversal
        if "/" in filename or "\\" in filename or ".." in filename:
            raise HTTPException(status_code=400, detail="Invalid figure filename.")
        candidate = (figures_dir / filename).resolve()
        if candidate.parent != figures_dir.resolve() or candidate.suffix not in {".png", ".svg"}:
            raise HTTPException(status_code=400, detail="Unsupported figure format.")
        if not candidate.exists():
            raise HTTPException(status_code=404, detail=f"Figure '{filename}' not found.")
        media = "image/png" if candidate.suffix == ".png" else "image/svg+xml"
        return FileResponse(path=candidate, media_type=media, filename=candidate.name)

    @app.get("/api/v1/manuscript")
    def get_manuscript() -> dict[str, Any]:
        if not manuscript_path.exists():
            raise HTTPException(status_code=404, detail="Manuscript draft not found.")
        content = manuscript_path.read_text(encoding="utf-8")
        return {
            "filename": manuscript_path.name,
            "markdown": content,
            "char_count": len(content),
            "non_clinical_notice": NON_CLINICAL_NOTICE,
        }

    @app.get("/api/v1/genes/search")
    def search_genes(q: str = "", limit: int = 20) -> dict[str, Any]:
        return gene_service.search_genes(query=q, limit=limit)

    @app.get("/api/v1/genes/pair")
    def get_gene_pair(x: str, y: str) -> dict[str, Any]:
        if not gene_service.is_available:
            raise HTTPException(
                status_code=404,
                detail="Processed 17,115-gene expression cache not found on server.",
            )
        pair = gene_service.get_gene_pair(x, y)
        if pair is None:
            raise HTTPException(
                status_code=404,
                detail=f"Gene pair ({x.upper()}, {y.upper()}) not found in the 17,115 common genes.",
            )
        return {**pair, "non_clinical_notice": NON_CLINICAL_NOTICE}

    @app.get("/api/v1/genes/signature")
    def score_gene_signature(genes: str) -> dict[str, Any]:
        if not gene_service.is_available:
            raise HTTPException(
                status_code=404,
                detail="Processed 17,115-gene expression cache not found on server.",
            )
        tokens = [tok for tok in genes.replace(";", ",").replace(" ", ",").split(",") if tok.strip()]
        result = gene_service.score_gene_signature(tokens)
        if result is None:
            raise HTTPException(status_code=404, detail="Unable to score signature.")
        return {**result, "non_clinical_notice": NON_CLINICAL_NOTICE}

    @app.get("/api/v1/genes/diff")
    def get_differential_expression(contrast: str = "nomoa_subclinical") -> dict[str, Any]:
        if not gene_service.is_available:
            raise HTTPException(
                status_code=404,
                detail="Processed 17,115-gene expression cache not found on server.",
            )
        result = gene_service.compute_differential_expression(contrast=contrast)
        if result is None:
            raise HTTPException(
                status_code=404,
                detail=f"Unsupported or empty contrast '{contrast}'.",
            )
        return {**result, "non_clinical_notice": NON_CLINICAL_NOTICE}

    @app.get("/api/v1/genes/heatmap")
    def get_pathway_heatmap(genes: str) -> dict[str, Any]:
        if not gene_service.is_available:
            raise HTTPException(
                status_code=404,
                detail="Processed 17,115-gene expression cache not found on server.",
            )
        tokens = [tok for tok in genes.replace(";", ",").replace(" ", ",").split(",") if tok.strip()]
        result = gene_service.get_pathway_heatmap(tokens)
        if result is None:
            raise HTTPException(status_code=404, detail="Unable to compute pathway heatmap.")
        return {**result, "non_clinical_notice": NON_CLINICAL_NOTICE}

    @app.get("/api/v1/genes/triplet")
    def get_gene_triplet(x: str, y: str, z: str) -> dict[str, Any]:
        if not gene_service.is_available:
            raise HTTPException(
                status_code=404,
                detail="Processed 17,115-gene expression cache not found on server.",
            )
        result = gene_service.get_gene_triplet(x, y, z)
        if result is None:
            raise HTTPException(
                status_code=404,
                detail=f"Gene triplet ({x.upper()}, {y.upper()}, {z.upper()}) not found in 17,115 genes.",
            )
        return {**result, "non_clinical_notice": NON_CLINICAL_NOTICE}

    @app.get("/api/v1/genes/leaderboard")
    def get_biomarker_leaderboard(
        sort_by: str = "ext_biopsy_abmr",
        limit: int = 40,
    ) -> dict[str, Any]:
        if not gene_service.is_available:
            raise HTTPException(
                status_code=404,
                detail="Processed 17,115-gene expression cache not found on server.",
            )
        result = gene_service.get_biomarker_leaderboard(sort_by=sort_by, limit=limit)
        if result is None:
            raise HTTPException(
                status_code=404,
                detail=f"Unable to build leaderboard for sort_by='{sort_by}'.",
            )
        return {**result, "non_clinical_notice": NON_CLINICAL_NOTICE}

    @app.get("/api/v1/genes/{symbol}/neighbors")
    def get_gene_neighbors(symbol: str, top_k: int = 12) -> dict[str, Any]:
        if not gene_service.is_available:
            raise HTTPException(
                status_code=404,
                detail="Processed 17,115-gene expression cache not found on server.",
            )
        result = gene_service.get_gene_neighbors(symbol=symbol, top_k=top_k)
        if result is None:
            raise HTTPException(
                status_code=404,
                detail=f"HGNC symbol '{symbol.upper()}' not present in the 17,115 common genes.",
            )
        return {**result, "non_clinical_notice": NON_CLINICAL_NOTICE}

    @app.get("/api/v1/genes/{symbol}")
    def get_gene_profile(symbol: str) -> dict[str, Any]:
        if not gene_service.is_available:
            raise HTTPException(
                status_code=404,
                detail="Processed 17,115-gene expression cache not found on server.",
            )
        profile = gene_service.get_gene_profile(symbol)
        if profile is None:
            raise HTTPException(
                status_code=404,
                detail=f"HGNC symbol '{symbol.upper()}' not present in the 17,115 common genes.",
            )
        return {**profile, "non_clinical_notice": NON_CLINICAL_NOTICE}

    return app


app = create_app()
