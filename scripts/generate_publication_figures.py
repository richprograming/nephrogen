"""Generate publication-grade 300 DPI PNG + vector SVG figures directly from verified JSON artifacts.

Outputs under `docs/figures/`:
- fig1_platform_shift_calibration.(png|svg)
- fig2_discordance_cellular_atlas.(png|svg)
- fig3_four_arm_ablations.(png|svg)
- fig4_cross_compartment_h3.(png|svg)
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
        "grid.color": "#e2e8f0",
        "grid.linewidth": 0.7,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    }
)


def _save_fig(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    fig.savefig(out_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(out_dir / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def plot_fig1_platform_shift(stage1: dict[str, Any], out_dir: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    for ax, (ep_key, title) in zip(
        axes,
        [
            ("abmr_vs_rest", "A. ABMR vs Rest (External Biopsy, n=95)"),
            ("any_rejection_vs_no_rejection", "B. Any Rejection vs NR (External Biopsy, n=95)"),
        ],
        strict=True,
    ):
        runs = stage1["endpoints"][ep_key]
        for run in runs:
            ext = run["external_cohorts"]["GSE129166_BIOPSY"]
            auc = ext["auroc"]["estimate"]
            brier = ext["brier_score"]
            cov = (ext.get("conformal_empirical_coverage") or 0.0) * 100
            fam = run["model_family"].replace("_all_genes", "").replace("_top2000", " (2k)").replace("_top500", " (500)")
            norm = "raw-z" if run["normalization_mode"] == "train_gene_zscore" else "sample-z"
            color = "#059669" if brier < 0.16 else "#e11d48"
            ax.scatter(auc, brier, s=110, color=color, edgecolor="#0f172a", linewidth=0.8, zorder=4)
            ax.annotate(
                f"{fam}\n({norm}, cov {cov:.0f}%)",
                (auc, brier),
                xytext=(6, 4 if brier < 0.55 else -18),
                textcoords="offset points",
                fontsize=7.8,
                color="#0f172a",
            )
        ax.axhline(0.15, linestyle="--", color="#64748b", linewidth=0.9, label="Brier = 0.15 reference")
        ax.set_title(title)
        ax.set_xlabel("External Biopsy AUROC (higher = better ranking)")
        ax.set_ylabel("External Biopsy Brier Score (lower = better calibration)")
        ax.set_xlim(0.75, 1.03)
        ax.set_ylim(0.0, 0.76)
        ax.grid(True, alpha=0.7)
    fig.suptitle(
        "Figure 1. Platform-Shift Calibration Trap (GPL15207 → GPL570; Adversarial AUROC = 1.000)",
        fontsize=12,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    _save_fig(fig, out_dir, "fig1_platform_shift_calibration")


def plot_fig2_discordance_atlas(
    atlas: dict[str, Any], stage2: dict[str, Any], out_dir: Path
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8))

    # Panel A: PCA scatter colored by concordant vs discordant ABMR
    ax = axes[0]
    pts = atlas["biopsies"]
    conc = [p for p in pts if p["discordance_abmr"] == "concordant"]
    disc = [p for p in pts if p["discordance_abmr"] == "discordant"]
    ax.scatter(
        [p["pc1"] for p in conc],
        [p["pc2"] for p in conc],
        s=14,
        alpha=0.55,
        color="#0284c7",
        label=f"Concordant (n={len(conc)})",
        rasterized=True,
    )
    ax.scatter(
        [p["pc1"] for p in disc],
        [p["pc2"] for p in disc],
        s=22,
        alpha=0.85,
        color="#e11d48",
        label=f"Discordant ABMR (n={len(disc)})",
        rasterized=True,
    )
    ev = atlas["pca_explained_variance_ratio"]
    ax.set_xlabel(f"PC1 ({ev[0]*100:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({ev[1]*100:.1f}% variance)")
    ax.set_title("A. GSE98320 Cellular-Program PCA (n=1,208)")
    ax.legend(frameon=True, fontsize=8.5)
    ax.grid(True, alpha=0.6)

    # Panel B: Top mechanistic rank-biserial effects for NOMOA subclinical vs Hist-ABMR/Mol-NR
    ax2 = axes[1]
    nomoa = stage2["mechanistic_contrasts_gse98320"]["subclinical_nomoa_mol_pos_vs_nomoa_nr"][:6]
    abmr_d = {
        r["feature"]: r["rank_biserial_r"]
        for r in stage2["mechanistic_contrasts_gse98320"][
            "discordant_hist_abmr_mol_nr_vs_concordant_abmr"
        ]
    }
    feats = [r["feature"] for r in reversed(nomoa)]
    r_nomoa = [r["rank_biserial_r"] for r in reversed(nomoa)]
    r_abmr = [abmr_d.get(f, 0.0) for f in feats]
    y_pos = np.arange(len(feats))
    h = 0.36
    ax2.barh(y_pos + h / 2, r_nomoa, height=h, color="#0284c7", label="NOMOA mol+ vs NOMOA NR")
    ax2.barh(y_pos - h / 2, r_abmr, height=h, color="#e11d48", label="Hist-ABMR/Mol-NR vs Conc. ABMR")
    ax2.axvline(0.0, color="#0f172a", linewidth=0.9)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(feats, fontsize=8.2)
    ax2.set_xlim(-1.0, 1.0)
    ax2.set_xlabel("Mann-Whitney Rank-Biserial Effect Size (r; all q < 0.001)")
    ax2.set_title("B. Mirror-Image Discordance Axis (GSE151671 Priors)")
    ax2.legend(frameon=True, fontsize=8, loc="lower right")
    ax2.grid(True, axis="x", alpha=0.6)

    fig.suptitle(
        "Figure 2. Mechanistic Decomposition of Histology–Molecular Discordance in GSE98320",
        fontsize=12,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    _save_fig(fig, out_dir, "fig2_discordance_cellular_atlas")


def plot_fig3_ablations(stage2: dict[str, Any], out_dir: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    arm_labels = ["A: Bulk\nOnly", "B: Cellular\nOnly (18)", "C: Integrated\n(Bulk+18)", "D: Random\nControl (5x)"]
    x = np.arange(len(arm_labels))
    w = 0.34

    for ax, (ep_key, mk, title) in zip(
        axes,
        [
            ("abmr_vs_rest", "l2_logistic", "A. ABMR vs Rest (L2 Logistic)"),
            ("any_rejection_vs_no_rejection", "l2_logistic", "B. Any Rejection vs NR (L2 Logistic)"),
        ],
        strict=True,
    ):
        blk = stage2["ablation_benchmarks"][ep_key][mk]
        oof = [
            blk["A_bulk_only"]["internal_cv_biopsy_level"]["auroc"]["estimate"],
            blk["B_cellular_prior_only_GSE151671"]["internal_cv_biopsy_level"]["auroc"]["estimate"],
            blk["C_integrated_bulk_plus_cellular"]["internal_cv_biopsy_level"]["auroc"]["estimate"],
            blk["D_random_control_5seeds_summary"]["oof_auroc_mean"],
        ]
        ext = [
            blk["A_bulk_only"]["external_cohorts"]["GSE129166_BIOPSY"]["auroc"]["estimate"],
            blk["B_cellular_prior_only_GSE151671"]["external_cohorts"]["GSE129166_BIOPSY"]["auroc"]["estimate"],
            blk["C_integrated_bulk_plus_cellular"]["external_cohorts"]["GSE129166_BIOPSY"]["auroc"]["estimate"],
            blk["D_random_control_5seeds_summary"]["ext_biopsy_auroc_mean"],
        ]
        ax.bar(x - w / 2, oof, width=w, color="#0284c7", label="Internal OOF (GSE98320, n=1,208)")
        ax.bar(x + w / 2, ext, width=w, color="#059669", label="External Biopsy (GSE129166, n=95)")
        for xi, (vo, ve) in enumerate(zip(oof, ext, strict=True)):
            ax.text(xi - w / 2, vo + 0.012, f"{vo:.3f}", ha="center", va="bottom", fontsize=7.5)
            ax.text(xi + w / 2, ve + 0.012, f"{ve:.3f}", ha="center", va="bottom", fontsize=7.5)
        ax.set_xticks(x)
        ax.set_xticklabels(arm_labels, fontsize=8.5)
        ax.set_ylim(0.45, 1.08)
        ax.set_ylabel("AUROC")
        ax.set_title(title)
        ax.legend(frameon=True, fontsize=8, loc="lower left")
        ax.grid(True, axis="y", alpha=0.6)

    fig.suptitle(
        "Figure 3. Four-Arm Ablation vs. Matched-Size Random Signature Negative Controls (p < 0.001)",
        fontsize=12,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    _save_fig(fig, out_dir, "fig3_four_arm_ablations")


def plot_fig4_cross_compartment(stage3: dict[str, Any], out_dir: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.0))

    # Panel A: Heatmap PBMC vs Intragraft
    ax = axes[0]
    h31 = stage3["h3_1_cross_compartment_concordance_gse98320"]
    pairs = h31["top_15_pairs"] + h31["directional_scores_summary"]
    pbmc_names = sorted({p["pbmc_program"] for p in pairs})
    graft_names = sorted({p["intragraft_axis"] for p in pairs})
    mat = np.full((len(pbmc_names), len(graft_names)), np.nan)
    lookup = {(p["pbmc_program"], p["intragraft_axis"]): p["spearman_rho"] for p in pairs}
    for i, pn in enumerate(pbmc_names):
        for j, gn in enumerate(graft_names):
            if (pn, gn) in lookup:
                mat[i, j] = lookup[(pn, gn)]

    im = ax.imshow(mat, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="auto")
    ax.set_xticks(np.arange(len(graft_names)))
    ax.set_xticklabels(graft_names, rotation=38, ha="right", fontsize=7.8)
    ax.set_yticks(np.arange(len(pbmc_names)))
    ax.set_yticklabels(pbmc_names, fontsize=7.8)
    for i in range(len(pbmc_names)):
        for j in range(len(graft_names)):
            if np.isfinite(mat[i, j]):
                val = mat[i, j]
                ax.text(
                    j,
                    i,
                    f"{val:.2f}",
                    ha="center",
                    va="center",
                    fontsize=6.8,
                    color="white" if abs(val) > 0.55 else "#0f172a",
                )
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Spearman ρ")
    ax.set_title("A. PBMC Programs × Intragraft Axes (GSE98320)")

    # Panel B: Tissue vs Blood discrimination
    ax2 = axes[1]
    h33 = stage3["h3_3_cross_compartment_predictive_ablation"]
    cats = ["Biopsy:\nKidney (9)", "Biopsy:\nPBMC (8)", "Blood CV:\nPBMC (8)", "Blood CV:\nKidney (9)", "Blood CV:\nRandom"]
    abmr_vals = [
        h33["abmr_vs_rest"]["kidney_priors_trained_on_tissue"]["external_cohorts"]["GSE129166_BIOPSY"]["auroc"]["estimate"],
        h33["abmr_vs_rest"]["pbmc_priors_trained_on_tissue"]["external_cohorts"]["GSE129166_BIOPSY"]["auroc"]["estimate"],
        h33["abmr_vs_rest"]["in_compartment_blood_cv_gse129166"]["pbmc_priors_cv"]["auroc"]["estimate"],
        h33["abmr_vs_rest"]["in_compartment_blood_cv_gse129166"]["kidney_priors_cv"]["auroc"]["estimate"],
        h33["abmr_vs_rest"]["in_compartment_blood_cv_gse129166"]["random_control_cv"]["auroc"]["estimate"],
    ]
    any_vals = [
        h33["any_rejection_vs_no_rejection"]["kidney_priors_trained_on_tissue"]["external_cohorts"]["GSE129166_BIOPSY"]["auroc"]["estimate"],
        h33["any_rejection_vs_no_rejection"]["pbmc_priors_trained_on_tissue"]["external_cohorts"]["GSE129166_BIOPSY"]["auroc"]["estimate"],
        h33["any_rejection_vs_no_rejection"]["in_compartment_blood_cv_gse129166"]["pbmc_priors_cv"]["auroc"]["estimate"],
        h33["any_rejection_vs_no_rejection"]["in_compartment_blood_cv_gse129166"]["kidney_priors_cv"]["auroc"]["estimate"],
        h33["any_rejection_vs_no_rejection"]["in_compartment_blood_cv_gse129166"]["random_control_cv"]["auroc"]["estimate"],
    ]
    x = np.arange(len(cats))
    w = 0.35
    ax2.bar(x - w / 2, abmr_vals, width=w, color="#0284c7", label="ABMR (GSE129166)")
    ax2.bar(x + w / 2, any_vals, width=w, color="#059669", label="Any Rejection (GSE129166)")
    ax2.axhline(0.50, linestyle="--", color="#64748b", linewidth=0.9)
    for xi, (va, vn) in enumerate(zip(abmr_vals, any_vals, strict=True)):
        ax2.text(xi - w / 2, va + 0.012, f"{va:.2f}", ha="center", va="bottom", fontsize=7.5)
        ax2.text(xi + w / 2, vn + 0.012, f"{vn:.2f}", ha="center", va="bottom", fontsize=7.5)
    ax2.set_xticks(x)
    ax2.set_xticklabels(cats, fontsize=8.2)
    ax2.set_ylim(0.40, 1.06)
    ax2.set_ylabel("AUROC")
    ax2.set_title("B. Biopsy vs. Peripheral Blood Performance (GSE129166)")
    ax2.legend(frameon=True, fontsize=8)
    ax2.grid(True, axis="y", alpha=0.6)

    fig.suptitle(
        "Figure 4. Cross-Compartment Validation of Hypothesis H3 (PBMC vs. Kidney Allograft)",
        fontsize=12,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    _save_fig(fig, out_dir, "fig4_cross_compartment_h3")


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    out_dir = root / "docs" / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)

    stage1 = json.loads((root / "experiments" / "stage1_baselines_v0_2" / "results.json").read_text(encoding="utf-8"))
    stage2 = json.loads((root / "experiments" / "stage2_deconvolution_v0_3" / "results.json").read_text(encoding="utf-8"))
    stage3 = json.loads((root / "experiments" / "stage3_cross_compartment_h3_v0_4" / "results.json").read_text(encoding="utf-8"))
    atlas = json.loads((root / "experiments" / "atlas_summary_v0_4" / "biopsy_atlas.json").read_text(encoding="utf-8"))

    plot_fig1_platform_shift(stage1, out_dir)
    plot_fig2_discordance_atlas(atlas, stage2, out_dir)
    plot_fig3_ablations(stage2, out_dir)
    plot_fig4_cross_compartment(stage3, out_dir)
    print(f"Generated 4 publication figures (PNG 300 DPI + SVG) in {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
