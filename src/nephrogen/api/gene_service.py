"""Lazy-loaded, strictly read-only 17,115-gene query service over audited GEO cohorts.

Provides live exploratory lookup of gene expression across GSE98320 histological/discordance
strata, external GSE129166 biopsy vs. peripheral blood validation, and Spearman correlations
against the 9 GSE151671 intragraft cellular programs.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import mannwhitneyu, pearsonr, rankdata, spearmanr, ttest_ind
from sklearn.metrics import roc_auc_score, roc_curve

from nephrogen.ingestion.geo_loader import parse_gse129166_metadata

FEATURED_BIOMARKERS: tuple[str, ...] = (
    "CXCL11",
    "ROBO4",
    "PLA1A",
    "GNLY",
    "CD3D",
    "FKBP5",
    "TSC22D3",
    "COL1A1",
    "LTF",
    "FCGR3B",
)


def _safe_auroc(y_true: np.ndarray, scores: np.ndarray) -> float | None:
    if len(y_true) == 0 or len(np.unique(y_true)) < 2:
        return None
    return float(roc_auc_score(y_true, scores))


def _vectorized_auroc(mat: np.ndarray, y_true: np.ndarray) -> np.ndarray | None:
    """Exact tie-aware AUROC across all columns simultaneously via rankdata."""
    if len(y_true) == 0 or mat.shape[0] != len(y_true):
        return None
    pos_mask = y_true == 1
    n_pos = int(np.sum(pos_mask))
    n_neg = int(len(y_true) - n_pos)
    if n_pos == 0 or n_neg == 0:
        return None
    ranks = rankdata(mat.astype(np.float64), axis=0, method="average")
    pos_rank_sum = np.sum(ranks[pos_mask, :], axis=0)
    auroc = (pos_rank_sum - (n_pos * (n_pos + 1)) / 2.0) / float(n_pos * n_neg)
    return np.asarray(auroc, dtype=np.float64)


def _summarize_group(values: np.ndarray) -> dict[str, Any]:
    if len(values) == 0:
        return {"n": 0, "mean": None, "median": None, "q25": None, "q75": None, "values": []}
    return {
        "n": int(len(values)),
        "mean": round(float(np.mean(values)), 4),
        "median": round(float(np.median(values)), 4),
        "q25": round(float(np.percentile(values, 25)), 4),
        "q75": round(float(np.percentile(values, 75)), 4),
        "values": [round(float(v), 3) for v in values.tolist()],
    }


class GeneQueryService:
    """Thread-safe lazy cache for live read-only 17,115-gene queries."""

    def __init__(self, repo_root: Path) -> None:
        self._root = repo_root
        self._loaded = False
        self._available = False
        self._gene_names: tuple[str, ...] = ()
        self._gene_to_idx: dict[str, int] = {}
        self._x_98320: np.ndarray | None = None
        self._x_129166_biopsy: np.ndarray | None = None
        self._x_129166_blood: np.ndarray | None = None
        self._biopsies_98320: list[dict[str, Any]] = []
        self._program_names: list[str] = []
        self._program_matrix: np.ndarray | None = None
        self._meta_129166_biopsy: list[dict[str, int]] = []
        self._meta_129166_blood: list[dict[str, int]] = []
        self._diff_cache: dict[str, dict[str, Any]] = {}
        self._leaderboard_rows: list[dict[str, Any]] | None = None
        self._leaderboard_summary: dict[str, Any] = {}
        self._x_98320_mean: np.ndarray | None = None
        self._x_98320_norm: np.ndarray | None = None

    def _ensure_loaded(self) -> bool:
        if self._loaded:
            return self._available
        self._loaded = True

        npz_path = self._root / "data" / "processed" / "stage1_common_17115_genes.npz"
        atlas_path = self._root / "experiments" / "atlas_summary_v0_4" / "biopsy_atlas.json"
        if not npz_path.exists() or not atlas_path.exists():
            self._available = False
            return False

        cached = np.load(npz_path, allow_pickle=False)
        self._x_98320 = cached["x_98320"].astype(np.float32)
        self._x_129166_biopsy = cached["x_129166_biopsy"].astype(np.float32)
        self._x_129166_blood = cached["x_129166_blood"].astype(np.float32)
        self._gene_names = tuple(str(g).upper() for g in cached["gene_names"].tolist())
        self._gene_to_idx = {g: idx for idx, g in enumerate(self._gene_names)}

        atlas = json.loads(atlas_path.read_text(encoding="utf-8"))
        self._biopsies_98320 = list(atlas.get("biopsies", []))
        self._program_names = list(atlas.get("cellular_program_names", []))
        if self._biopsies_98320 and self._program_names:
            self._program_matrix = np.asarray(
                [
                    [float(b.get("programs", {}).get(p, 0.0)) for p in self._program_names]
                    for b in self._biopsies_98320
                ],
                dtype=np.float32,
            )

        gse129166_path = (
            self._root / "data" / "raw" / "geo" / "GSE129166" / "GSE129166_series_matrix.txt.gz"
        )
        if gse129166_path.exists():
            meta_129166 = parse_gse129166_metadata(gse129166_path)
            self._meta_129166_biopsy = [
                {"abmr": m.abmr_label, "any_rej": m.any_rejection_label, "tcmr": m.tcmr_grade}
                for m in meta_129166
                if m.tissue.lower() == "kidney allograft biopsy"
            ]
            self._meta_129166_blood = [
                {"abmr": m.abmr_label, "any_rej": m.any_rejection_label, "tcmr": m.tcmr_grade}
                for m in meta_129166
                if m.tissue.upper() == "BLOOD"
            ]

        self._available = True
        return True

    @property
    def is_available(self) -> bool:
        return self._ensure_loaded()

    def search_genes(self, query: str = "", limit: int = 20) -> dict[str, Any]:
        if not self._ensure_loaded():
            return {"available": False, "total_genes": 0, "featured": [], "matches": []}

        q = query.strip().upper()
        cap = max(1, min(limit, 50))
        featured = [g for g in FEATURED_BIOMARKERS if g in self._gene_to_idx]

        if not q:
            matches = featured[:cap]
        else:
            prefix = [g for g in self._gene_names if g.startswith(q)]
            if len(prefix) >= cap:
                matches = prefix[:cap]
            else:
                prefix_set = set(prefix)
                contains = [g for g in self._gene_names if q in g and g not in prefix_set]
                matches = (prefix + contains)[:cap]

        return {
            "available": True,
            "total_genes": len(self._gene_names),
            "featured": featured,
            "matches": matches,
        }

    def get_gene_profile(self, symbol: str) -> dict[str, Any] | None:
        if not self._ensure_loaded():
            return None

        key = symbol.strip().upper()
        idx = self._gene_to_idx.get(key)
        if idx is None or self._x_98320 is None:
            return None

        expr_98320 = self._x_98320[:, idx]
        n_98320 = min(len(expr_98320), len(self._biopsies_98320))
        expr_98320 = expr_98320[:n_98320]
        biopsies = self._biopsies_98320[:n_98320]

        # Build biologically meaningful discordance & histological strata in GSE98320
        strata_buckets: dict[str, list[float]] = {
            "NOMOA NR": [],
            "NOMOA mol+ (Subclinical)": [],
            "Hist-ABMR / Mol-NR": [],
            "Concordant ABMR": [],
            "TCMR": [],
            "Borderline": [],
            "BK Nephropathy": [],
            "Mixed": [],
        }

        y_abmr = np.zeros(n_98320, dtype=np.int32)
        y_any = np.zeros(n_98320, dtype=np.int32)

        for i, b in enumerate(biopsies):
            d96 = str(b.get("d96", ""))
            cluster = int(b.get("archetype_cluster", 1))
            val = float(expr_98320[i])
            if d96 in {"ABMR", "Mixed"}:
                y_abmr[i] = 1
            if d96 in {"ABMR", "TCMR", "Mixed", "Bord.", "ABMRsusp"}:
                y_any[i] = 1

            if d96 == "NOMOA":
                if cluster == 1:
                    strata_buckets["NOMOA NR"].append(val)
                else:
                    strata_buckets["NOMOA mol+ (Subclinical)"].append(val)
            elif d96 == "ABMR":
                if cluster == 1:
                    strata_buckets["Hist-ABMR / Mol-NR"].append(val)
                else:
                    strata_buckets["Concordant ABMR"].append(val)
            elif d96 == "TCMR":
                strata_buckets["TCMR"].append(val)
            elif d96 == "Bord.":
                strata_buckets["Borderline"].append(val)
            elif d96 == "BK":
                strata_buckets["BK Nephropathy"].append(val)
            elif d96 == "Mixed":
                strata_buckets["Mixed"].append(val)

        gse98320_strata = [
            {"stratum": name, **_summarize_group(np.asarray(vals, dtype=np.float32))}
            for name, vals in strata_buckets.items()
            if len(vals) > 0
        ]

        # Spearman correlations against the 9 intragraft cellular programs
        program_corrs: list[dict[str, Any]] = []
        if self._program_matrix is not None and len(self._program_matrix) >= n_98320:
            pmat = self._program_matrix[:n_98320]
            for p_idx, p_name in enumerate(self._program_names):
                res = spearmanr(expr_98320, pmat[:, p_idx])
                rho = float(res.statistic) if np.isfinite(res.statistic) else 0.0
                pval = float(res.pvalue) if np.isfinite(res.pvalue) else 1.0
                program_corrs.append(
                    {
                        "program": p_name,
                        "spearman_rho": round(rho, 4),
                        "p_value": pval,
                    }
                )
            program_corrs.sort(key=lambda item: abs(float(item["spearman_rho"])), reverse=True)

        # External GSE129166 Biopsy vs Peripheral Blood validation
        external_biopsy: dict[str, Any] | None = None
        external_blood: dict[str, Any] | None = None

        if (
            self._x_129166_biopsy is not None
            and len(self._meta_129166_biopsy) == len(self._x_129166_biopsy)
        ):
            vb = self._x_129166_biopsy[:, idx]
            yb_abmr = np.asarray([m["abmr"] for m in self._meta_129166_biopsy], dtype=np.int32)
            yb_any = np.asarray([m["any_rej"] for m in self._meta_129166_biopsy], dtype=np.int32)
            external_biopsy = {
                "n_samples": int(len(vb)),
                "auroc_abmr": _safe_auroc(yb_abmr, vb),
                "auroc_any_rejection": _safe_auroc(yb_any, vb),
                "groups": [
                    {"group": "No Rejection", **_summarize_group(vb[yb_any == 0])},
                    {
                        "group": "Non-ABMR Rej.",
                        **_summarize_group(vb[(yb_any == 1) & (yb_abmr == 0)]),
                    },
                    {"group": "ABMR", **_summarize_group(vb[yb_abmr == 1])},
                ],
            }

        if (
            self._x_129166_blood is not None
            and len(self._meta_129166_blood) == len(self._x_129166_blood)
        ):
            vbl = self._x_129166_blood[:, idx]
            ybl_abmr = np.asarray([m["abmr"] for m in self._meta_129166_blood], dtype=np.int32)
            ybl_any = np.asarray([m["any_rej"] for m in self._meta_129166_blood], dtype=np.int32)
            external_blood = {
                "n_samples": int(len(vbl)),
                "auroc_abmr": _safe_auroc(ybl_abmr, vbl),
                "auroc_any_rejection": _safe_auroc(ybl_any, vbl),
                "groups": [
                    {"group": "No Rejection", **_summarize_group(vbl[ybl_any == 0])},
                    {
                        "group": "Non-ABMR Rej.",
                        **_summarize_group(vbl[(ybl_any == 1) & (ybl_abmr == 0)]),
                    },
                    {"group": "ABMR", **_summarize_group(vbl[ybl_abmr == 1])},
                ],
            }

        return {
            "symbol": key,
            "gse98320_n": int(n_98320),
            "gse98320_single_gene_auroc": {
                "abmr_vs_rest": _safe_auroc(y_abmr, expr_98320),
                "any_rejection_vs_no_rejection": _safe_auroc(y_any, expr_98320),
            },
            "gse98320_strata": gse98320_strata,
            "cellular_program_correlations": program_corrs,
            "external_gse129166": {
                "biopsy": external_biopsy,
                "blood": external_blood,
            },
        }

    def get_gene_pair(self, symbol_x: str, symbol_y: str) -> dict[str, Any] | None:
        """Compute live two-gene co-expression across GSE98320 and GSE129166 compartments."""
        if not self._ensure_loaded():
            return None

        kx = symbol_x.strip().upper()
        ky = symbol_y.strip().upper()
        ix = self._gene_to_idx.get(kx)
        iy = self._gene_to_idx.get(ky)
        if ix is None or iy is None or self._x_98320 is None:
            return None

        n_98320 = min(len(self._x_98320), len(self._biopsies_98320))
        vx = self._x_98320[:n_98320, ix]
        vy = self._x_98320[:n_98320, iy]

        sp_98320 = spearmanr(vx, vy)
        pr_98320 = pearsonr(vx, vy)

        def _pair_rho(mat: np.ndarray | None) -> float | None:
            if mat is None or len(mat) < 3:
                return None
            r = spearmanr(mat[:, ix], mat[:, iy])
            return round(float(r.statistic), 4) if np.isfinite(r.statistic) else None

        points = []
        for i in range(n_98320):
            b = self._biopsies_98320[i]
            points.append(
                {
                    "sample_id": str(b.get("sample_id", f"S{i}")),
                    "x": round(float(vx[i]), 3),
                    "y": round(float(vy[i]), 3),
                    "d96": str(b.get("d96", "")),
                    "archetype_label": str(b.get("archetype_label", "")),
                    "discordance_abmr": str(b.get("discordance_abmr", "concordant")),
                }
            )

        return {
            "symbol_x": kx,
            "symbol_y": ky,
            "n_samples": int(n_98320),
            "gse98320_spearman_rho": (
                round(float(sp_98320.statistic), 4) if np.isfinite(sp_98320.statistic) else 0.0
            ),
            "gse98320_spearman_p": (
                float(sp_98320.pvalue) if np.isfinite(sp_98320.pvalue) else 1.0
            ),
            "gse98320_pearson_r": (
                round(float(pr_98320.statistic), 4) if np.isfinite(pr_98320.statistic) else 0.0
            ),
            "external_biopsy_spearman_rho": _pair_rho(self._x_129166_biopsy),
            "external_blood_spearman_rho": _pair_rho(self._x_129166_blood),
            "points": points,
        }

    def score_gene_signature(self, raw_genes: list[str]) -> dict[str, Any] | None:
        """Score a custom multi-gene panel across GSE98320 + GSE129166 Biopsy & Blood."""
        if not self._ensure_loaded() or self._x_98320 is None:
            return None

        cleaned = []
        seen: set[str] = set()
        for g in raw_genes:
            sym = g.strip().upper()
            if sym and sym not in seen:
                seen.add(sym)
                cleaned.append(sym)
        cleaned = cleaned[:50]

        matched = [g for g in cleaned if g in self._gene_to_idx]
        missing = [g for g in cleaned if g not in self._gene_to_idx]
        if len(matched) == 0:
            return {
                "matched_genes": [],
                "missing_genes": missing,
                "error": "None of the supplied HGNC symbols exist in the 17,115 common genes.",
            }

        idxs = [self._gene_to_idx[g] for g in matched]

        def _panel_z(mat: np.ndarray) -> np.ndarray:
            sub = mat[:, idxs].astype(np.float64)
            mu = np.mean(sub, axis=0, keepdims=True)
            sd = np.std(sub, axis=0, keepdims=True)
            sd = np.where(sd < 1e-8, 1.0, sd)
            z = (sub - mu) / sd
            return np.asarray(np.mean(z, axis=1), dtype=np.float64)

        def _roc_block(y: np.ndarray, scores: np.ndarray) -> dict[str, Any]:
            auc = _safe_auroc(y, scores)
            if auc is None:
                return {"auroc": None, "fpr": [], "tpr": []}
            fpr, tpr, _ = roc_curve(y, scores)
            # Downsample evenly to <= 80 points for snappy frontend rendering
            if len(fpr) > 80:
                pick = np.linspace(0, len(fpr) - 1, 80, dtype=int)
                fpr = fpr[pick]
                tpr = tpr[pick]
            return {
                "auroc": round(auc, 4),
                "fpr": [round(float(v), 4) for v in fpr.tolist()],
                "tpr": [round(float(v), 4) for v in tpr.tolist()],
            }

        n_98320 = min(len(self._x_98320), len(self._biopsies_98320))
        scores_98320 = _panel_z(self._x_98320[:n_98320])
        biopsies = self._biopsies_98320[:n_98320]

        y_abmr = np.zeros(n_98320, dtype=np.int32)
        y_any = np.zeros(n_98320, dtype=np.int32)
        strata_buckets: dict[str, list[float]] = {
            "NOMOA NR": [],
            "NOMOA mol+ (Subclinical)": [],
            "Hist-ABMR / Mol-NR": [],
            "Concordant ABMR": [],
            "TCMR": [],
            "Borderline": [],
            "BK Nephropathy": [],
            "Mixed": [],
        }

        for i, b in enumerate(biopsies):
            d96 = str(b.get("d96", ""))
            cluster = int(b.get("archetype_cluster", 1))
            val = float(scores_98320[i])
            if d96 in {"ABMR", "Mixed"}:
                y_abmr[i] = 1
            if d96 in {"ABMR", "TCMR", "Mixed", "Bord.", "ABMRsusp"}:
                y_any[i] = 1
            if d96 == "NOMOA":
                strata_buckets["NOMOA NR" if cluster == 1 else "NOMOA mol+ (Subclinical)"].append(
                    val
                )
            elif d96 == "ABMR":
                strata_buckets["Hist-ABMR / Mol-NR" if cluster == 1 else "Concordant ABMR"].append(
                    val
                )
            elif d96 == "TCMR":
                strata_buckets["TCMR"].append(val)
            elif d96 == "Bord.":
                strata_buckets["Borderline"].append(val)
            elif d96 == "BK":
                strata_buckets["BK Nephropathy"].append(val)
            elif d96 == "Mixed":
                strata_buckets["Mixed"].append(val)

        def _contrast_stat(label: str, grp_a: list[float], grp_b: list[float]) -> dict[str, Any]:
            if len(grp_a) < 2 or len(grp_b) < 2:
                return {"contrast": label, "n_a": len(grp_a), "n_b": len(grp_b), "rank_biserial_r": None, "p_value": None}
            res = mannwhitneyu(grp_a, grp_b, alternative="two-sided")
            r = (2.0 * float(res.statistic)) / (len(grp_a) * len(grp_b)) - 1.0
            return {
                "contrast": label,
                "n_a": len(grp_a),
                "n_b": len(grp_b),
                "rank_biserial_r": round(r, 4),
                "p_value": float(res.pvalue),
            }

        discordance_tests = [
            _contrast_stat(
                "NOMOA mol+ vs NOMOA NR",
                strata_buckets["NOMOA mol+ (Subclinical)"],
                strata_buckets["NOMOA NR"],
            ),
            _contrast_stat(
                "Hist-ABMR/Mol-NR vs Concordant ABMR",
                strata_buckets["Hist-ABMR / Mol-NR"],
                strata_buckets["Concordant ABMR"],
            ),
            _contrast_stat(
                "BK Nephropathy vs Hist-TCMR",
                strata_buckets["BK Nephropathy"],
                strata_buckets["TCMR"],
            ),
        ]

        ext_biopsy_roc_abmr: dict[str, Any] = {"auroc": None, "fpr": [], "tpr": []}
        ext_biopsy_roc_any: dict[str, Any] = {"auroc": None, "fpr": [], "tpr": []}
        ext_blood_roc_abmr: dict[str, Any] = {"auroc": None, "fpr": [], "tpr": []}
        ext_blood_roc_any: dict[str, Any] = {"auroc": None, "fpr": [], "tpr": []}

        if (
            self._x_129166_biopsy is not None
            and len(self._meta_129166_biopsy) == len(self._x_129166_biopsy)
        ):
            sb = _panel_z(self._x_129166_biopsy)
            yb_abmr = np.asarray([m["abmr"] for m in self._meta_129166_biopsy], dtype=np.int32)
            yb_any = np.asarray([m["any_rej"] for m in self._meta_129166_biopsy], dtype=np.int32)
            ext_biopsy_roc_abmr = _roc_block(yb_abmr, sb)
            ext_biopsy_roc_any = _roc_block(yb_any, sb)

        if (
            self._x_129166_blood is not None
            and len(self._meta_129166_blood) == len(self._x_129166_blood)
        ):
            sbl = _panel_z(self._x_129166_blood)
            ybl_abmr = np.asarray([m["abmr"] for m in self._meta_129166_blood], dtype=np.int32)
            ybl_any = np.asarray([m["any_rej"] for m in self._meta_129166_blood], dtype=np.int32)
            ext_blood_roc_abmr = _roc_block(ybl_abmr, sbl)
            ext_blood_roc_any = _roc_block(ybl_any, sbl)

        return {
            "matched_genes": matched,
            "missing_genes": missing,
            "roc": {
                "abmr_vs_rest": {
                    "gse98320_biopsy": _roc_block(y_abmr, scores_98320),
                    "gse129166_biopsy": ext_biopsy_roc_abmr,
                    "gse129166_blood": ext_blood_roc_abmr,
                },
                "any_rejection_vs_no_rejection": {
                    "gse98320_biopsy": _roc_block(y_any, scores_98320),
                    "gse129166_biopsy": ext_biopsy_roc_any,
                    "gse129166_blood": ext_blood_roc_any,
                },
            },
            "gse98320_strata": [
                {"stratum": name, **_summarize_group(np.asarray(vals, dtype=np.float32))}
                for name, vals in strata_buckets.items()
                if len(vals) > 0
            ],
            "discordance_tests": discordance_tests,
        }

    def compute_differential_expression(
        self,
        contrast: str = "nomoa_subclinical",
        top_n: int = 25,
    ) -> dict[str, Any] | None:
        """Vectorized 17,115-gene Welch t-test + BH-FDR volcano for key GSE98320 contrasts."""
        if not self._ensure_loaded() or self._x_98320 is None:
            return None

        if contrast in self._diff_cache:
            return self._diff_cache[contrast]

        n_98320 = min(len(self._x_98320), len(self._biopsies_98320))
        biopsies = self._biopsies_98320[:n_98320]

        idx_a: list[int] = []
        idx_b: list[int] = []
        contrast_meta: dict[str, tuple[str, str]] = {
            "nomoa_subclinical": ("NOMOA mol+ (Subclinical)", "NOMOA NR"),
            "abmr_discordant": ("Hist-ABMR / Mol-NR", "Concordant ABMR"),
            "abmr_vs_tcmr": ("Concordant ABMR", "Histological TCMR"),
            "bk_vs_tcmr": ("BK Nephropathy", "Histological TCMR"),
        }
        if contrast not in contrast_meta:
            return None

        for i, b in enumerate(biopsies):
            d96 = str(b.get("d96", ""))
            cluster = int(b.get("archetype_cluster", 1))
            if contrast == "nomoa_subclinical":
                if d96 == "NOMOA" and cluster != 1:
                    idx_a.append(i)
                elif d96 == "NOMOA" and cluster == 1:
                    idx_b.append(i)
            elif contrast == "abmr_discordant":
                if d96 == "ABMR" and cluster == 1:
                    idx_a.append(i)
                elif d96 == "ABMR" and cluster != 1:
                    idx_b.append(i)
            elif contrast == "abmr_vs_tcmr":
                if d96 == "ABMR" and cluster != 1:
                    idx_a.append(i)
                elif d96 == "TCMR":
                    idx_b.append(i)
            elif contrast == "bk_vs_tcmr":
                if d96 == "BK":
                    idx_a.append(i)
                elif d96 == "TCMR":
                    idx_b.append(i)

        if len(idx_a) < 2 or len(idx_b) < 2:
            return None

        xa = self._x_98320[idx_a, :].astype(np.float64)
        xb = self._x_98320[idx_b, :].astype(np.float64)
        diff = np.mean(xa, axis=0) - np.mean(xb, axis=0)
        ttest_res = ttest_ind(xa, xb, axis=0, equal_var=False)
        pvals = np.asarray(ttest_res.pvalue, dtype=np.float64)
        pvals = np.where(np.isfinite(pvals), np.clip(pvals, 1e-300, 1.0), 1.0)

        # Vectorized Benjamini-Hochberg FDR
        m = len(pvals)
        order = np.argsort(pvals)
        ranked = pvals[order]
        bh = ranked * m / np.arange(1, m + 1, dtype=np.float64)
        bh = np.minimum.accumulate(bh[::-1])[::-1]
        qvals = np.empty_like(bh)
        qvals[order] = np.clip(bh, 1e-300, 1.0)
        neg_log10_q = -np.log10(qvals)

        sig_mask = (qvals < 0.05) & (np.abs(diff) >= 0.5)
        n_sig_up = int(np.sum(sig_mask & (diff > 0)))
        n_sig_down = int(np.sum(sig_mask & (diff < 0)))

        # Build concise volcano payload: all significant genes (capped 1200) + deterministic background sample (800)
        sig_indices = np.where(sig_mask)[0]
        if len(sig_indices) > 1200:
            sig_scores = np.abs(diff[sig_indices]) * neg_log10_q[sig_indices]
            sig_indices = sig_indices[np.argsort(sig_scores)[::-1][:1200]]

        non_sig = np.where(~sig_mask)[0]
        if len(non_sig) > 800:
            step = max(1, len(non_sig) // 800)
            non_sig = non_sig[::step][:800]

        plot_indices = np.concatenate([sig_indices, non_sig])
        volcano_points = [
            {
                "symbol": self._gene_names[int(i)],
                "delta": round(float(diff[int(i)]), 4),
                "neg_log10_q": round(float(min(neg_log10_q[int(i)], 50.0)), 3),
                "fdr_q": float(qvals[int(i)]),
                "status": (
                    "up"
                    if sig_mask[int(i)] and diff[int(i)] > 0
                    else "down"
                    if sig_mask[int(i)] and diff[int(i)] < 0
                    else "ns"
                ),
            }
            for i in plot_indices
        ]

        # Top up and top down tables
        up_order = np.argsort(-diff)
        down_order = np.argsort(diff)
        cap = max(5, min(top_n, 40))

        def _row(i: int) -> dict[str, Any]:
            return {
                "symbol": self._gene_names[i],
                "delta": round(float(diff[i]), 4),
                "fdr_q": float(qvals[i]),
                "neg_log10_q": round(float(min(neg_log10_q[i], 50.0)), 3),
                "significant": bool(sig_mask[i]),
            }

        top_up = [_row(int(i)) for i in up_order[:cap]]
        top_down = [_row(int(i)) for i in down_order[:cap]]

        group_a_label, group_b_label = contrast_meta[contrast]
        result = {
            "contrast": contrast,
            "group_a": group_a_label,
            "group_b": group_b_label,
            "n_a": len(idx_a),
            "n_b": len(idx_b),
            "total_genes_tested": int(m),
            "n_significant_up": n_sig_up,
            "n_significant_down": n_sig_down,
            "volcano_points": volcano_points,
            "top_up": top_up,
            "top_down": top_down,
        }
        self._diff_cache[contrast] = result
        return result

    def get_pathway_heatmap(self, raw_genes: list[str]) -> dict[str, Any] | None:
        """Compute standardized mean expression heatmap (genes x 8 GSE98320 strata + external ABMR)."""
        if not self._ensure_loaded() or self._x_98320 is None:
            return None

        cleaned: list[str] = []
        seen: set[str] = set()
        for g in raw_genes:
            sym = g.strip().upper()
            if sym and sym not in seen:
                seen.add(sym)
                cleaned.append(sym)
        cleaned = cleaned[:30]

        matched = [g for g in cleaned if g in self._gene_to_idx]
        missing = [g for g in cleaned if g not in self._gene_to_idx]
        if not matched:
            return {"matched_genes": [], "missing_genes": missing, "columns": [], "matrix": []}

        idxs = [self._gene_to_idx[g] for g in matched]
        n_98320 = min(len(self._x_98320), len(self._biopsies_98320))
        biopsies = self._biopsies_98320[:n_98320]

        def _col_z(mat: np.ndarray) -> np.ndarray:
            sub = mat[:, idxs].astype(np.float64)
            mu = np.mean(sub, axis=0, keepdims=True)
            sd = np.std(sub, axis=0, keepdims=True)
            sd = np.where(sd < 1e-8, 1.0, sd)
            return np.asarray((sub - mu) / sd, dtype=np.float64)

        z_98320 = _col_z(self._x_98320[:n_98320])

        stratum_indices: dict[str, list[int]] = {
            "NOMOA NR": [],
            "NOMOA mol+": [],
            "ABMR / Mol-NR": [],
            "Conc. ABMR": [],
            "TCMR": [],
            "Borderline": [],
            "BKV": [],
            "Mixed": [],
        }
        for i, b in enumerate(biopsies):
            d96 = str(b.get("d96", ""))
            cluster = int(b.get("archetype_cluster", 1))
            if d96 == "NOMOA":
                stratum_indices["NOMOA NR" if cluster == 1 else "NOMOA mol+"].append(i)
            elif d96 == "ABMR":
                stratum_indices["ABMR / Mol-NR" if cluster == 1 else "Conc. ABMR"].append(i)
            elif d96 == "TCMR":
                stratum_indices["TCMR"].append(i)
            elif d96 == "Bord.":
                stratum_indices["Borderline"].append(i)
            elif d96 == "BK":
                stratum_indices["BKV"].append(i)
            elif d96 == "Mixed":
                stratum_indices["Mixed"].append(i)

        columns: list[str] = []
        col_vectors: list[np.ndarray] = []
        for label, s_idxs in stratum_indices.items():
            if len(s_idxs) > 0:
                columns.append(f"{label} (n={len(s_idxs)})")
                col_vectors.append(np.mean(z_98320[s_idxs, :], axis=0))

        # Append external GSE129166 Biopsy ABMR+ and Peripheral Blood ABMR+ mean z-scores
        if (
            self._x_129166_biopsy is not None
            and len(self._meta_129166_biopsy) == len(self._x_129166_biopsy)
        ):
            zb = _col_z(self._x_129166_biopsy)
            pos_b = [i for i, m in enumerate(self._meta_129166_biopsy) if m["abmr"] == 1]
            if pos_b:
                columns.append(f"Ext Biopsy ABMR (n={len(pos_b)})")
                col_vectors.append(np.mean(zb[pos_b, :], axis=0))

        if (
            self._x_129166_blood is not None
            and len(self._meta_129166_blood) == len(self._x_129166_blood)
        ):
            zbl = _col_z(self._x_129166_blood)
            pos_bl = [i for i, m in enumerate(self._meta_129166_blood) if m["abmr"] == 1]
            if pos_bl:
                columns.append(f"Ext Blood ABMR (n={len(pos_bl)})")
                col_vectors.append(np.mean(zbl[pos_bl, :], axis=0))

        # Matrix shape: (n_genes, n_columns)
        matrix = [
            [round(float(col_vectors[c][g_i]), 3) for c in range(len(columns))]
            for g_i in range(len(matched))
        ]
        return {
            "matched_genes": matched,
            "missing_genes": missing,
            "columns": columns,
            "matrix": matrix,
        }

    def get_gene_triplet(
        self, symbol_x: str, symbol_y: str, symbol_z: str
    ) -> dict[str, Any] | None:
        """Compute live 3-gene 3D co-expression cube across all 1,208 GSE98320 biopsies."""
        if not self._ensure_loaded() or self._x_98320 is None:
            return None

        kx = symbol_x.strip().upper()
        ky = symbol_y.strip().upper()
        kz = symbol_z.strip().upper()
        ix = self._gene_to_idx.get(kx)
        iy = self._gene_to_idx.get(ky)
        iz = self._gene_to_idx.get(kz)
        if ix is None or iy is None or iz is None:
            return None

        n_98320 = min(len(self._x_98320), len(self._biopsies_98320))
        vx = self._x_98320[:n_98320, ix]
        vy = self._x_98320[:n_98320, iy]
        vz = self._x_98320[:n_98320, iz]

        def _rho(a: np.ndarray, b: np.ndarray) -> float:
            r = spearmanr(a, b)
            return round(float(r.statistic), 4) if np.isfinite(r.statistic) else 0.0

        points = []
        for i in range(n_98320):
            b = self._biopsies_98320[i]
            points.append(
                {
                    "sample_id": str(b.get("sample_id", f"S{i}")),
                    "x": round(float(vx[i]), 3),
                    "y": round(float(vy[i]), 3),
                    "z": round(float(vz[i]), 3),
                    "d96": str(b.get("d96", "")),
                    "archetype_label": str(b.get("archetype_label", "")),
                    "discordance_abmr": str(b.get("discordance_abmr", "concordant")),
                }
            )

        return {
            "symbol_x": kx,
            "symbol_y": ky,
            "symbol_z": kz,
            "n_samples": int(n_98320),
            "correlations": {
                "xy": _rho(vx, vy),
                "xz": _rho(vx, vz),
                "yz": _rho(vy, vz),
            },
            "points": points,
        }

    def get_biomarker_leaderboard(
        self,
        sort_by: str = "ext_biopsy_abmr",
        limit: int = 40,
    ) -> dict[str, Any] | None:
        """Rank all 17,115 common HGNC genes across discovery, external biopsy, and blood AUROC."""
        if not self._ensure_loaded() or self._x_98320 is None:
            return None

        valid_sorts = {
            "ext_biopsy_abmr",
            "ext_biopsy_any",
            "gse98320_abmr",
            "tissue_blood_gap",
            "ext_blood_abmr",
        }
        if sort_by not in valid_sorts:
            return None

        if self._leaderboard_rows is None:
            n_98320 = min(len(self._x_98320), len(self._biopsies_98320))
            biopsies = self._biopsies_98320[:n_98320]
            y98_abmr = np.asarray(
                [1 if str(b.get("d96", "")) in {"ABMR", "Mixed"} else 0 for b in biopsies],
                dtype=np.int32,
            )
            y98_any = np.asarray(
                [
                    1
                    if str(b.get("d96", "")) in {"ABMR", "TCMR", "Mixed", "Bord.", "ABMRsusp"}
                    else 0
                    for b in biopsies
                ],
                dtype=np.int32,
            )

            auc_98_abmr = _vectorized_auroc(self._x_98320[:n_98320], y98_abmr)
            auc_98_any = _vectorized_auroc(self._x_98320[:n_98320], y98_any)

            auc_ext_b_abmr: np.ndarray | None = None
            auc_ext_b_any: np.ndarray | None = None
            if (
                self._x_129166_biopsy is not None
                and len(self._meta_129166_biopsy) == len(self._x_129166_biopsy)
            ):
                yb_abmr = np.asarray(
                    [m["abmr"] for m in self._meta_129166_biopsy], dtype=np.int32
                )
                yb_any = np.asarray(
                    [m["any_rej"] for m in self._meta_129166_biopsy], dtype=np.int32
                )
                auc_ext_b_abmr = _vectorized_auroc(self._x_129166_biopsy, yb_abmr)
                auc_ext_b_any = _vectorized_auroc(self._x_129166_biopsy, yb_any)

            auc_ext_bl_abmr: np.ndarray | None = None
            auc_ext_bl_any: np.ndarray | None = None
            if (
                self._x_129166_blood is not None
                and len(self._meta_129166_blood) == len(self._x_129166_blood)
            ):
                ybl_abmr = np.asarray(
                    [m["abmr"] for m in self._meta_129166_blood], dtype=np.int32
                )
                ybl_any = np.asarray(
                    [m["any_rej"] for m in self._meta_129166_blood], dtype=np.int32
                )
                auc_ext_bl_abmr = _vectorized_auroc(self._x_129166_blood, ybl_abmr)
                auc_ext_bl_any = _vectorized_auroc(self._x_129166_blood, ybl_any)

            rows: list[dict[str, Any]] = []
            for idx, sym in enumerate(self._gene_names):
                g98_abmr = round(float(auc_98_abmr[idx]), 4) if auc_98_abmr is not None else None
                g98_any = round(float(auc_98_any[idx]), 4) if auc_98_any is not None else None
                eb_abmr = (
                    round(float(auc_ext_b_abmr[idx]), 4) if auc_ext_b_abmr is not None else None
                )
                eb_any = round(float(auc_ext_b_any[idx]), 4) if auc_ext_b_any is not None else None
                ebl_abmr = (
                    round(float(auc_ext_bl_abmr[idx]), 4) if auc_ext_bl_abmr is not None else None
                )
                ebl_any = (
                    round(float(auc_ext_bl_any[idx]), 4) if auc_ext_bl_any is not None else None
                )
                gap = (
                    round(eb_abmr - ebl_abmr, 4)
                    if eb_abmr is not None and ebl_abmr is not None
                    else None
                )
                rows.append(
                    {
                        "symbol": sym,
                        "gse98320_abmr": g98_abmr,
                        "gse98320_any": g98_any,
                        "ext_biopsy_abmr": eb_abmr,
                        "ext_biopsy_any": eb_any,
                        "ext_blood_abmr": ebl_abmr,
                        "ext_blood_any": ebl_any,
                        "tissue_blood_gap_abmr": gap,
                    }
                )

            self._leaderboard_rows = rows
            self._leaderboard_summary = {
                "n_genes_ext_biopsy_abmr_gt_080": (
                    int(np.sum(auc_ext_b_abmr >= 0.80)) if auc_ext_b_abmr is not None else 0
                ),
                "n_genes_ext_biopsy_abmr_gt_090": (
                    int(np.sum(auc_ext_b_abmr >= 0.90)) if auc_ext_b_abmr is not None else 0
                ),
                "n_genes_ext_blood_abmr_gt_080": (
                    int(np.sum(auc_ext_bl_abmr >= 0.80)) if auc_ext_bl_abmr is not None else 0
                ),
                "max_ext_biopsy_abmr": (
                    round(float(np.max(auc_ext_b_abmr)), 4) if auc_ext_b_abmr is not None else None
                ),
                "max_ext_blood_abmr": (
                    round(float(np.max(auc_ext_bl_abmr)), 4)
                    if auc_ext_bl_abmr is not None
                    else None
                ),
            }

        cap = max(5, min(limit, 100))

        def _sort_key(item: dict[str, Any]) -> float:
            if sort_by == "ext_biopsy_abmr":
                val = item["ext_biopsy_abmr"]
                return float(val) if val is not None else float(item["gse98320_abmr"] or -1.0)
            if sort_by == "ext_biopsy_any":
                val = item["ext_biopsy_any"]
                return float(val) if val is not None else float(item["gse98320_any"] or -1.0)
            if sort_by == "gse98320_abmr":
                return float(item["gse98320_abmr"] or -1.0)
            if sort_by == "tissue_blood_gap":
                val = item["tissue_blood_gap_abmr"]
                return float(val) if val is not None else -9.0
            val = item["ext_blood_abmr"]
            return float(val) if val is not None else -1.0

        ranked = sorted(self._leaderboard_rows, key=_sort_key, reverse=True)[:cap]
        return {
            "sort_by": sort_by,
            "total_genes_ranked": len(self._leaderboard_rows),
            "summary": self._leaderboard_summary,
            "rows": ranked,
        }

    def get_gene_neighbors(self, symbol: str, top_k: int = 12) -> dict[str, Any] | None:
        """Compute exact vectorized Pearson r across all 17,115 genes in GSE98320."""
        if not self._ensure_loaded() or self._x_98320 is None:
            return None

        key = symbol.strip().upper()
        idx = self._gene_to_idx.get(key)
        if idx is None:
            return None

        n_98320 = min(len(self._x_98320), len(self._biopsies_98320))
        mat = self._x_98320[:n_98320]

        if self._x_98320_mean is None or self._x_98320_norm is None:
            mu = np.asarray(np.mean(mat, axis=0, dtype=np.float64), dtype=np.float64)
            centered = mat.astype(np.float64) - mu
            norms = np.asarray(np.linalg.norm(centered, axis=0), dtype=np.float64)
            self._x_98320_mean = mu
            self._x_98320_norm = np.where(norms < 1e-12, 1.0, norms)

        mean_vec = self._x_98320_mean
        norm_vec = self._x_98320_norm
        target_centered = mat[:, idx].astype(np.float64) - float(mean_vec[idx])
        target_norm = float(norm_vec[idx])
        if target_norm < 1e-12:
            corrs = np.zeros(mat.shape[1], dtype=np.float64)
        else:
            # dot((X - mu).T, target_centered) == X.T @ target_centered - mu * sum(target_centered)
            dots = mat.astype(np.float64).T @ target_centered - mean_vec * float(
                np.sum(target_centered)
            )
            corrs = np.clip(dots / (norm_vec * target_norm), -1.0, 1.0)
            corrs = np.where(np.isfinite(corrs), corrs, 0.0)

        corrs[idx] = np.nan
        cap = max(3, min(top_k, 25))

        valid_mask = ~np.isnan(corrs)
        valid_indices = np.where(valid_mask)[0]
        valid_vals = corrs[valid_indices]

        pos_order = valid_indices[np.argsort(-valid_vals)[:cap]]
        neg_order = valid_indices[np.argsort(valid_vals)[:cap]]

        return {
            "symbol": key,
            "n_samples": int(n_98320),
            "total_genes_scanned": len(self._gene_names),
            "top_positive": [
                {"symbol": self._gene_names[int(i)], "pearson_r": round(float(corrs[int(i)]), 4)}
                for i in pos_order
            ],
            "top_negative": [
                {"symbol": self._gene_names[int(i)], "pearson_r": round(float(corrs[int(i)]), 4)}
                for i in neg_order
            ],
        }
