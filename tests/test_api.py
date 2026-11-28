"""Unit tests for the read-only NEPHROGEN FastAPI research artifact service."""

from __future__ import annotations

import json
from pathlib import Path

from fastapi.testclient import TestClient

from nephrogen.api import create_app

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_api_health_and_registry_endpoints() -> None:
    app = create_app(repo_root=REPO_ROOT)
    client = TestClient(app)

    resp_health = client.get("/api/v1/health")
    assert resp_health.status_code == 200
    body = resp_health.json()
    assert body["status"] == "ok"
    assert body["mode"] == "read_only_retrospective_research"
    assert "NOT a clinical diagnostic" in body["non_clinical_notice"]

    resp_reg = client.get("/api/v1/registry")
    assert resp_reg.status_code == 200
    reg_body = resp_reg.json()
    ids = {d["dataset_id"] for d in reg_body["datasets"]}
    assert {"GSE98320", "GSE151671", "GSE224445", "GSE298312", "GSE129166"}.issubset(ids)


def test_api_atlas_filtering_on_synthetic_fixture_dir(tmp_path: Path) -> None:
    # Build an isolated synthetic repo layout so CI passes even without real local experiments
    (tmp_path / "data" / "metadata").mkdir(parents=True)
    (tmp_path / "experiments" / "atlas_summary_v0_4").mkdir(parents=True)
    atlas_payload = {
        "atlas_version": "0.4.0-synth",
        "is_synthetic": True,
        "n_biopsies": 3,
        "cellular_program_names": ["nk_innate_fcgr3a"],
        "pca_explained_variance_ratio": [0.6, 0.2],
        "biopsies": [
            {
                "sample_id": "SYNTH_1",
                "pc1": 1.0,
                "pc2": -0.5,
                "d96": "ABMR",
                "archetype_cluster": 5,
                "archetype_label": "C5",
                "discordance_abmr": "concordant",
                "discordance_any_rejection": "concordant",
                "is_bk": False,
                "programs": {"nk_innate_fcgr3a": 1.2},
            },
            {
                "sample_id": "SYNTH_2",
                "pc1": -0.8,
                "pc2": 0.4,
                "d96": "ABMR",
                "archetype_cluster": 1,
                "archetype_label": "C1",
                "discordance_abmr": "discordant",
                "discordance_any_rejection": "discordant",
                "is_bk": False,
                "programs": {"nk_innate_fcgr3a": -0.9},
            },
            {
                "sample_id": "SYNTH_3",
                "pc1": 0.2,
                "pc2": 0.9,
                "d96": "BK",
                "archetype_cluster": 2,
                "archetype_label": "C2",
                "discordance_abmr": "concordant",
                "discordance_any_rejection": "discordant",
                "is_bk": True,
                "programs": {"nk_innate_fcgr3a": 0.1},
            },
        ],
    }
    (tmp_path / "experiments" / "atlas_summary_v0_4" / "biopsy_atlas.json").write_text(
        json.dumps(atlas_payload), encoding="utf-8"
    )

    app = create_app(repo_root=tmp_path)
    client = TestClient(app)

    r_all = client.get("/api/v1/atlas/biopsies")
    assert r_all.status_code == 200
    assert r_all.json()["n_biopsies_filtered"] == 3

    r_disc = client.get("/api/v1/atlas/biopsies?discordance_abmr=discordant")
    assert r_disc.status_code == 200
    assert [b["sample_id"] for b in r_disc.json()["biopsies"]] == ["SYNTH_2"]

    r_bk = client.get("/api/v1/atlas/biopsies?only_bk=true")
    assert r_bk.status_code == 200
    assert [b["sample_id"] for b in r_bk.json()["biopsies"]] == ["SYNTH_3"]

    r_detail = client.get("/api/v1/atlas/biopsies/SYNTH_2")
    assert r_detail.status_code == 200
    assert r_detail.json()["biopsy"]["d96"] == "ABMR"
    assert client.get("/api/v1/atlas/biopsies/UNKNOWN_GSM").status_code == 404

    # Figures endpoint blocks path traversal and handles empty dir cleanly
    assert client.get("/api/v1/figures").json() == {"figures": []}
    assert client.get("/api/v1/figures/..%2Fsecret.png").status_code in {400, 404}
    assert client.get("/api/v1/manuscript").status_code == 404

    # Missing artifact returns clean 404
    assert client.get("/api/v1/stage1").status_code == 404
    assert client.get("/api/v1/genes/search?q=FCGR").json()["available"] is False
    assert client.get("/api/v1/genes/FCGR3A").status_code == 404


def test_api_gene_query_engine_on_synthetic_npz(tmp_path: Path) -> None:
    import numpy as np

    (tmp_path / "data" / "processed").mkdir(parents=True)
    (tmp_path / "experiments" / "atlas_summary_v0_4").mkdir(parents=True)

    atlas_payload = {
        "atlas_version": "0.5.0-synth",
        "cellular_program_names": ["nk_innate_fcgr3a", "endothelial_activated"],
        "biopsies": [
            {
                "sample_id": "S1",
                "d96": "NOMOA",
                "archetype_cluster": 1,
                "programs": {"nk_innate_fcgr3a": -1.2, "endothelial_activated": -0.8},
            },
            {
                "sample_id": "S2",
                "d96": "NOMOA",
                "archetype_cluster": 5,
                "programs": {"nk_innate_fcgr3a": 1.1, "endothelial_activated": 0.9},
            },
            {
                "sample_id": "S3",
                "d96": "ABMR",
                "archetype_cluster": 5,
                "programs": {"nk_innate_fcgr3a": 2.2, "endothelial_activated": 1.8},
            },
            {
                "sample_id": "S4",
                "d96": "ABMR",
                "archetype_cluster": 1,
                "programs": {"nk_innate_fcgr3a": -0.5, "endothelial_activated": -0.3},
            },
        ],
    }
    (tmp_path / "experiments" / "atlas_summary_v0_4" / "biopsy_atlas.json").write_text(
        json.dumps(atlas_payload), encoding="utf-8"
    )
    np.savez_compressed(
        tmp_path / "data" / "processed" / "stage1_common_17115_genes.npz",
        x_98320=np.asarray([[1.0, 5.0], [3.5, 4.0], [5.2, 2.0], [1.8, 4.5]], dtype=np.float32),
        x_129166_biopsy=np.asarray([[1.2, 3.0]], dtype=np.float32),
        x_129166_blood=np.asarray([[2.1, 2.9]], dtype=np.float32),
        gene_names=np.asarray(["FCGR3A", "FKBP5"]),
    )

    app = create_app(repo_root=tmp_path)
    client = TestClient(app)

    s_res = client.get("/api/v1/genes/search?q=FC")
    assert s_res.status_code == 200
    assert s_res.json()["matches"] == ["FCGR3A"]

    g_res = client.get("/api/v1/genes/fcgr3a")
    assert g_res.status_code == 200
    body = g_res.json()
    assert body["symbol"] == "FCGR3A"
    assert body["gse98320_n"] == 4
    assert len(body["gse98320_strata"]) == 4
    assert body["cellular_program_correlations"][0]["spearman_rho"] > 0.8
    assert client.get("/api/v1/genes/NONEXISTENT_GENE").status_code == 404

    pair_res = client.get("/api/v1/genes/pair?x=FCGR3A&y=FKBP5")
    assert pair_res.status_code == 200
    pair_body = pair_res.json()
    assert pair_body["symbol_x"] == "FCGR3A"
    assert pair_body["symbol_y"] == "FKBP5"
    assert pair_body["n_samples"] == 4
    assert len(pair_body["points"]) == 4
    assert pair_body["gse98320_spearman_rho"] < -0.5

    sig_res = client.get("/api/v1/genes/signature?genes=FCGR3A,UNKNOWN_XYZ")
    assert sig_res.status_code == 200
    sig_body = sig_res.json()
    assert sig_body["matched_genes"] == ["FCGR3A"]
    assert sig_body["missing_genes"] == ["UNKNOWN_XYZ"]
    assert sig_body["roc"]["abmr_vs_rest"]["gse98320_biopsy"]["auroc"] is not None

    # Differential expression requires >=2 samples per group; returns clean 404 on tiny 1v1 synthetic
    assert client.get("/api/v1/genes/diff?contrast=unknown").status_code == 404

    hm_res = client.get("/api/v1/genes/heatmap?genes=FCGR3A,FKBP5")
    assert hm_res.status_code == 200
    hm_body = hm_res.json()
    assert hm_body["matched_genes"] == ["FCGR3A", "FKBP5"]
    assert len(hm_body["matrix"]) == 2
    assert len(hm_body["columns"]) >= 4

    trip_res = client.get("/api/v1/genes/triplet?x=FCGR3A&y=FKBP5&z=FCGR3A")
    assert trip_res.status_code == 200
    trip_body = trip_res.json()
    assert trip_body["n_samples"] == 4
    assert trip_body["correlations"]["xz"] == 1.0

    lb_res = client.get("/api/v1/genes/leaderboard?sort_by=gse98320_abmr&limit=5")
    assert lb_res.status_code == 200
    lb_body = lb_res.json()
    assert lb_body["total_genes_ranked"] == 2
    assert len(lb_body["rows"]) == 2

    nb_res = client.get("/api/v1/genes/FCGR3A/neighbors?top_k=5")
    assert nb_res.status_code == 200
    nb_body = nb_res.json()
    assert nb_body["symbol"] == "FCGR3A"
    assert nb_body["top_negative"][0]["symbol"] == "FKBP5"
    assert nb_body["top_negative"][0]["pearson_r"] < -0.5
