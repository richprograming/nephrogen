"""Stage 2 ablation study: cellular-prior deconvolution, random negative controls, and discordance decomposition.

Tests Competing Hypotheses H0, H1, and H2 with:
- Paired stratified bootstrap difference tests (ΔAUROC, ΔBrier)
- Matched-size random gene-program negative controls (5 seeds)
- Benjamini-Hochberg FDR-corrected Mann-Whitney U mechanistic contrasts for discordant strata and BK vs. TCMR
"""

from __future__ import annotations

from typing import Any, Literal

import numpy as np
from scipy.stats import mannwhitneyu
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

from nephrogen.cellular.deconvolution import CellularReferenceSignature, deconvolve_bulk_nnls
from nephrogen.cellular.scrna_reference import score_cell_state_programs_samplewise
from nephrogen.molecular.baselines import (
    FoldSafeGenePreprocessor,
    evaluate_binary_predictions,
)
from nephrogen.molecular.expression import MolecularMatrix
from nephrogen.validation.metrics import ConformalPredictor

Stage2ModelKind = Literal["l2_logistic", "hgb"]


def benjamini_hochberg_fdr(p_values: list[float]) -> list[float]:
    """Compute Benjamini-Hochberg FDR-adjusted q-values."""
    m = len(p_values)
    if m == 0:
        return []
    order = np.argsort(p_values)
    ranked = np.asarray(p_values, dtype=np.float64)[order]
    q_ranked = np.empty(m, dtype=np.float64)
    prev = 1.0
    for i in range(m - 1, -1, -1):
        val = min(prev, ranked[i] * m / (i + 1))
        q_ranked[i] = val
        prev = val
    q_out = np.empty(m, dtype=np.float64)
    q_out[order] = np.clip(q_ranked, 0.0, 1.0)
    return [round(float(q), 6) for q in q_out.tolist()]


def compare_cell_features_between_groups(
    features: np.ndarray,
    feature_names: tuple[str, ...],
    group_a_mask: np.ndarray,
    group_b_mask: np.ndarray,
    *,
    group_a_name: str,
    group_b_name: str,
) -> list[dict[str, Any]]:
    """Run two-sided Mann-Whitney U tests with rank-biserial effect size and BH-FDR across cellular features."""
    idx_a = np.flatnonzero(group_a_mask)
    idx_b = np.flatnonzero(group_b_mask)
    if idx_a.size < 3 or idx_b.size < 3:
        return []

    raw_rows: list[dict[str, Any]] = []
    p_vals: list[float] = []
    for col_idx, name in enumerate(feature_names):
        a_vals = features[idx_a, col_idx]
        b_vals = features[idx_b, col_idx]
        stat, p_val = mannwhitneyu(a_vals, b_vals, alternative="two-sided")
        # Rank-biserial correlation r = 2*U / (n1*n2) - 1 in [-1, 1] (>0 means higher in group A)
        r_effect = (2.0 * float(stat) / (idx_a.size * idx_b.size)) - 1.0
        p_vals.append(float(p_val))
        raw_rows.append(
            {
                "feature": name,
                f"mean_{group_a_name}": round(float(np.mean(a_vals)), 4),
                f"mean_{group_b_name}": round(float(np.mean(b_vals)), 4),
                "mean_diff_a_minus_b": round(float(np.mean(a_vals) - np.mean(b_vals)), 4),
                "rank_biserial_r": round(r_effect, 4),
                "p_value": float(p_val),
            }
        )

    q_vals = benjamini_hochberg_fdr(p_vals)
    for row, q in zip(raw_rows, q_vals, strict=True):
        row["fdr_q_value"] = q
        row["significant_fdr_0_05"] = bool(q < 0.05)

    raw_rows.sort(key=lambda r: abs(float(r["rank_biserial_r"])), reverse=True)
    return raw_rows


def paired_bootstrap_delta_test(
    y_true: np.ndarray,
    prob_model: np.ndarray,
    prob_baseline: np.ndarray,
    *,
    n_bootstrap: int = 1000,
    seed: int = 42,
) -> dict[str, Any]:
    """Paired stratified bootstrap test for ΔAUROC and ΔBrier (model - baseline)."""
    y = np.asarray(y_true, dtype=np.int64)
    pm = np.asarray(prob_model, dtype=np.float64)
    pb = np.asarray(prob_baseline, dtype=np.float64)
    pos_idx = np.flatnonzero(y == 1)
    neg_idx = np.flatnonzero(y == 0)

    delta_auc_obs = float(roc_auc_score(y, pm) - roc_auc_score(y, pb))
    delta_brier_obs = float(np.mean((pm - y) ** 2) - np.mean((pb - y) ** 2))

    rng = np.random.default_rng(seed)
    boot_auc = np.empty(n_bootstrap, dtype=np.float64)
    boot_brier = np.empty(n_bootstrap, dtype=np.float64)
    for b in range(n_bootstrap):
        idx = np.concatenate(
            [
                rng.choice(pos_idx, size=pos_idx.size, replace=True),
                rng.choice(neg_idx, size=neg_idx.size, replace=True),
            ]
        )
        boot_auc[b] = float(roc_auc_score(y[idx], pm[idx]) - roc_auc_score(y[idx], pb[idx]))
        boot_brier[b] = float(np.mean((pm[idx] - y[idx]) ** 2) - np.mean((pb[idx] - y[idx]) ** 2))

    # Two-sided bootstrap p-value against zero difference
    p_auc = float(2.0 * min(np.mean(boot_auc <= 0.0), np.mean(boot_auc >= 0.0)))
    p_brier = float(2.0 * min(np.mean(boot_brier <= 0.0), np.mean(boot_brier >= 0.0)))
    auc_lo, auc_hi = np.quantile(boot_auc, [0.025, 0.975])
    br_lo, br_hi = np.quantile(boot_brier, [0.025, 0.975])

    return {
        "delta_auroc": round(delta_auc_obs, 4),
        "delta_auroc_ci95": [round(float(auc_lo), 4), round(float(auc_hi), 4)],
        "delta_auroc_p_value": round(min(1.0, p_auc), 4),
        "delta_brier": round(delta_brier_obs, 4),
        "delta_brier_ci95": [round(float(br_lo), 4), round(float(br_hi), 4)],
        "delta_brier_p_value": round(min(1.0, p_brier), 4),
    }


def extract_cellular_prior_features(
    bulk: MolecularMatrix,
    reference: CellularReferenceSignature,
    state_markers: dict[str, list[str]],
) -> tuple[np.ndarray, tuple[str, ...]]:
    """Compute combined [NNLS cellular proportions | sample-standardized cellular program scores]."""
    # Convert log2 bulk expression to linear scale (2^x) for additive NNLS deconvolution
    linear_bulk = MolecularMatrix(
        dataset_id=bulk.dataset_id,
        sample_ids=bulk.sample_ids,
        gene_names=bulk.gene_names,
        values=np.power(2.0, np.clip(bulk.values, 0.0, 20.0)).astype(np.float32),
        is_synthetic=bulk.is_synthetic,
        normalization_method="linear_2_pow_log2",
    )
    deconv = deconvolve_bulk_nnls(linear_bulk, reference, normalize_proportions=True)
    prog_scores, prog_states = score_cell_state_programs_samplewise(
        bulk.values, bulk.gene_names, state_markers
    )
    feat = np.hstack([deconv.proportions, prog_scores]).astype(np.float32)
    names = tuple(f"nnls::{s}" for s in deconv.cell_states) + tuple(
        f"prog::{s}" for s in prog_states
    )
    return feat, names


def build_matched_random_markers(
    gene_names: tuple[str, ...],
    real_markers: dict[str, list[str]],
    *,
    seed: int,
) -> dict[str, list[str]]:
    """Construct matched-size random gene sets as a rigorous negative control for Hypothesis H1."""
    rng = np.random.default_rng(seed)
    all_genes = list(gene_names)
    out: dict[str, list[str]] = {}
    for state, genes in sorted(real_markers.items()):
        k = min(len(genes), len(all_genes))
        chosen = rng.choice(all_genes, size=k, replace=False).tolist()
        out[state] = [str(g) for g in chosen]
    return out


def _fit_predict_arm(
    *,
    x_bulk_tr: np.ndarray | None,
    x_cell_tr: np.ndarray | None,
    y_tr: np.ndarray,
    x_bulk_ev: np.ndarray | None,
    x_cell_ev: np.ndarray | None,
    model_kind: Stage2ModelKind,
    random_seed: int,
) -> np.ndarray:
    """Fold-safe fit & predict for bulk-only, cellular-only, or integrated prior-mediated arms."""
    tr_blocks: list[np.ndarray] = []
    ev_blocks: list[np.ndarray] = []

    if x_bulk_tr is not None and x_bulk_ev is not None:
        top_k = 500 if model_kind == "hgb" else None
        b_prep = FoldSafeGenePreprocessor(
            normalization_mode="sample_then_gene_zscore",
            top_k_variance=top_k,
        )
        tr_blocks.append(b_prep.fit_transform(x_bulk_tr))
        ev_blocks.append(b_prep.transform(x_bulk_ev))

    if x_cell_tr is not None and x_cell_ev is not None:
        c_mean = np.mean(x_cell_tr, axis=0, dtype=np.float64).astype(np.float32)
        c_std = np.std(x_cell_tr, axis=0, ddof=0, dtype=np.float64).astype(np.float32)
        c_std = np.where(c_std < 1e-6, np.float32(1.0), c_std)
        tr_blocks.append(((x_cell_tr - c_mean) / c_std).astype(np.float32))
        ev_blocks.append(((x_cell_ev - c_mean) / c_std).astype(np.float32))

    x_tr = np.hstack(tr_blocks).astype(np.float32)
    x_ev = np.hstack(ev_blocks).astype(np.float32)

    if model_kind == "l2_logistic":
        # Stronger regularization when high-dimensional bulk is present; lighter on 18-feature cellular arm
        c_val = 0.05 if x_bulk_tr is not None else 0.5
        clf: Any = LogisticRegression(
            C=c_val,
            l1_ratio=0.0,
            solver="lbfgs",
            class_weight="balanced",
            max_iter=1000,
            random_state=random_seed,
        )
    else:
        clf = HistGradientBoostingClassifier(
            max_iter=150,
            max_depth=4,
            learning_rate=0.05,
            min_samples_leaf=20,
            l2_regularization=2.0,
            class_weight="balanced",
            random_state=random_seed,
        )

    clf.fit(x_tr, y_tr)
    probs: np.ndarray = clf.predict_proba(x_ev)[:, 1]
    return probs


def evaluate_stage2_arm(
    *,
    arm_name: str,
    model_kind: Stage2ModelKind,
    x_bulk_train: np.ndarray | None,
    x_cell_train: np.ndarray | None,
    y_train: np.ndarray,
    external_cohorts: dict[str, tuple[np.ndarray | None, np.ndarray | None, np.ndarray]],
    discordance_flags: list[str],
    bk_mask: np.ndarray,
    n_splits: int = 5,
    conformal_alpha: float = 0.10,
    n_bootstrap: int = 1000,
    random_seed: int = 42,
) -> tuple[dict[str, Any], np.ndarray, dict[str, np.ndarray]]:
    """Run 5-fold CV + external evaluation for one ablation arm and return OOF & external probabilities."""
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=random_seed)
    oof_p1 = np.zeros(len(y_train), dtype=np.float64)

    for fold_idx, (tr, va) in enumerate(skf.split(np.zeros(len(y_train)), y_train)):
        oof_p1[va] = _fit_predict_arm(
            x_bulk_tr=x_bulk_train[tr] if x_bulk_train is not None else None,
            x_cell_tr=x_cell_train[tr] if x_cell_train is not None else None,
            y_tr=y_train[tr],
            x_bulk_ev=x_bulk_train[va] if x_bulk_train is not None else None,
            x_cell_ev=x_cell_train[va] if x_cell_train is not None else None,
            model_kind=model_kind,
            random_seed=random_seed + fold_idx,
        )

    oof_2d = np.column_stack([1.0 - oof_p1, oof_p1])
    cp = ConformalPredictor(alpha=conformal_alpha).fit(y_train, oof_2d)
    oof_sets = cp.predict_sets(oof_2d)
    internal = evaluate_binary_predictions(
        y_train,
        oof_p1,
        conformal_sets=oof_sets,
        n_bootstrap=n_bootstrap,
        seed=random_seed,
    ).to_dict()

    flags_arr = np.asarray(discordance_flags)
    disc_out: dict[str, Any] = {}
    for stratum in ("concordant", "discordant"):
        mask = flags_arr == stratum
        if np.any(mask):
            y_s = y_train[mask]
            p_s = oof_p1[mask]
            sets_s = [oof_sets[i] for i in np.flatnonzero(mask)]
            disc_out[stratum] = {
                "n_samples": int(np.sum(mask)),
                "accuracy": round(float(np.mean((p_s >= 0.5).astype(np.int64) == y_s)), 4),
                "brier_score": round(float(np.mean((p_s - y_s) ** 2)), 4),
                "conformal_ambiguous_rate": round(
                    float(np.mean([len(s) > 1 for s in sets_s])),
                    4,
                ),
            }

    bk_fpr = round(float(np.mean(oof_p1[bk_mask] >= 0.5)), 4) if np.any(bk_mask) else None

    ext_metrics: dict[str, Any] = {}
    ext_probs: dict[str, np.ndarray] = {}
    for cohort_name, (xb_ext, xc_ext, y_ext) in external_cohorts.items():
        p_ext = _fit_predict_arm(
            x_bulk_tr=x_bulk_train,
            x_cell_tr=x_cell_train,
            y_tr=y_train,
            x_bulk_ev=xb_ext,
            x_cell_ev=xc_ext,
            model_kind=model_kind,
            random_seed=random_seed,
        )
        ext_probs[cohort_name] = p_ext
        ext_2d = np.column_stack([1.0 - p_ext, p_ext])
        ext_sets = cp.predict_sets(ext_2d)
        ext_metrics[cohort_name] = evaluate_binary_predictions(
            y_ext,
            p_ext,
            conformal_sets=ext_sets,
            n_bootstrap=n_bootstrap,
            seed=random_seed + 100,
        ).to_dict()

    result = {
        "arm_name": arm_name,
        "model_kind": model_kind,
        "internal_cv_biopsy_level": internal,
        "discordance_stratified_oof": disc_out,
        "bk_false_positive_rate": bk_fpr,
        "external_cohorts": ext_metrics,
    }
    return result, oof_p1, ext_probs
