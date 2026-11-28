"""Stage 1 unimodal transcriptomic baselines, platform-shift normalization, and rigorous evaluation.

All preprocessing (sample-wise scaling, variance filtering, gene-level standardization, and
top-K feature selection) is strictly fold-safe. Evaluates internal stratified CV, discordant
vs. concordant strata, BK confounder false-positive rates, external cross-platform cohorts,
and covariate shift (adversarial validation AUROC).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any, Literal

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    roc_auc_score,
)
from sklearn.model_selection import StratifiedKFold

from nephrogen.validation.metrics import (
    ConformalPredictor,
    compute_expected_calibration_error,
)

NormalizationMode = Literal["train_gene_zscore", "sample_then_gene_zscore"]
ModelFamily = Literal["l2_logistic_all_genes", "l1_l2_logistic_top2000", "hgb_top500"]


@dataclass(frozen=True)
class BootstrapCI:
    """Point estimate and non-parametric stratified bootstrap 95% confidence interval."""

    estimate: float
    ci_low: float
    ci_high: float


@dataclass(frozen=True)
class BinaryEvaluationSummary:
    """Comprehensive discrimination, calibration, and conformal uncertainty metrics."""

    n_samples: int
    n_positive: int
    prevalence: float
    auroc: BootstrapCI
    pr_auc: BootstrapCI
    brier_score: float
    ece: float
    balanced_accuracy: float
    mean_entropy: float
    conformal_ambiguous_rate: float | None = None
    conformal_empirical_coverage: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def apply_sample_wise_zscore(x: np.ndarray) -> np.ndarray:
    """Standardize each sample independently across genes (zero cross-sample leakage).

    Mitigates additive and multiplicative microarray platform shifts (e.g. GPL15207 -> GPL570)
    without accessing any external cohort population statistics.
    """
    arr = np.asarray(x, dtype=np.float32)
    means = np.mean(arr, axis=1, keepdims=True, dtype=np.float64)
    stds = np.std(arr, axis=1, ddof=0, keepdims=True, dtype=np.float64)
    stds = np.where(stds < 1e-8, 1.0, stds)
    return np.asarray((arr - means) / stds, dtype=np.float32)


class FoldSafeGenePreprocessor:
    """Fold-safe sample normalization, top-K variance selection, and gene z-scoring."""

    def __init__(
        self,
        *,
        normalization_mode: NormalizationMode = "sample_then_gene_zscore",
        top_k_variance: int | None = None,
    ) -> None:
        self.normalization_mode = normalization_mode
        self.top_k_variance = top_k_variance
        self._selected_indices: np.ndarray | None = None
        self._mean: np.ndarray | None = None
        self._std: np.ndarray | None = None

    def _preprocess_samples(self, x: np.ndarray) -> np.ndarray:
        arr = np.asarray(x, dtype=np.float32)
        if self.normalization_mode == "sample_then_gene_zscore":
            return apply_sample_wise_zscore(arr)
        return arr

    def fit(self, x: np.ndarray, y: np.ndarray | None = None) -> FoldSafeGenePreprocessor:
        del y
        x_s = self._preprocess_samples(x)
        variances = np.var(x_s, axis=0, ddof=0, dtype=np.float64)
        valid_mask = variances > 1e-8
        valid_indices = np.flatnonzero(valid_mask)
        if valid_indices.size == 0:
            raise ValueError("All genes have near-zero variance in training partition.")

        if self.top_k_variance is not None and valid_indices.size > self.top_k_variance:
            order = np.argsort(variances[valid_indices])[::-1][: self.top_k_variance]
            selected = np.sort(valid_indices[order])
        else:
            selected = valid_indices

        sub = x_s[:, selected]
        mean = np.asarray(np.mean(sub, axis=0, dtype=np.float64), dtype=np.float32)
        std_raw = np.asarray(np.std(sub, axis=0, ddof=0, dtype=np.float64), dtype=np.float32)
        std = np.where(std_raw < 1e-8, np.float32(1.0), std_raw).astype(np.float32)

        self._selected_indices = selected
        self._mean = mean
        self._std = std
        return self

    def transform(self, x: np.ndarray) -> np.ndarray:
        if self._selected_indices is None or self._mean is None or self._std is None:
            raise RuntimeError("Call fit() before transform().")
        x_s = self._preprocess_samples(x)
        sub = x_s[:, self._selected_indices]
        return np.asarray((sub - self._mean) / self._std, dtype=np.float32)

    def fit_transform(self, x: np.ndarray, y: np.ndarray | None = None) -> np.ndarray:
        """Fit strictly on training data and return transformed training array."""
        return self.fit(x, y).transform(x)


def _build_estimator(
    family: ModelFamily,
    *,
    random_seed: int,
) -> tuple[FoldSafeGenePreprocessor, Any]:
    """Instantiate a CPU-efficient unimodal baseline paired with its fold-safe preprocessor."""
    if family == "l2_logistic_all_genes":
        prep = FoldSafeGenePreprocessor(
            normalization_mode="sample_then_gene_zscore",
            top_k_variance=None,
        )
        clf: Any = LogisticRegression(
            C=0.05,
            l1_ratio=0.0,
            solver="lbfgs",
            class_weight="balanced",
            max_iter=1000,
            random_state=random_seed,
        )
        return prep, clf
    if family == "l1_l2_logistic_top2000":
        prep = FoldSafeGenePreprocessor(
            normalization_mode="sample_then_gene_zscore",
            top_k_variance=2000,
        )
        clf = LogisticRegression(
            C=0.10,
            l1_ratio=0.30,
            solver="saga",
            class_weight="balanced",
            max_iter=1500,
            random_state=random_seed,
        )
        return prep, clf
    if family == "hgb_top500":
        prep = FoldSafeGenePreprocessor(
            normalization_mode="sample_then_gene_zscore",
            top_k_variance=500,
        )
        clf = HistGradientBoostingClassifier(
            max_iter=150,
            max_depth=4,
            learning_rate=0.05,
            min_samples_leaf=20,
            l2_regularization=2.0,
            class_weight="balanced",
            random_state=random_seed,
        )
        return prep, clf
    raise ValueError(f"Unsupported model family: {family}")


def bootstrap_binary_metric(
    y_true: np.ndarray,
    prob_pos: np.ndarray,
    *,
    metric: Literal["auroc", "pr_auc"],
    n_bootstrap: int = 1000,
    seed: int = 42,
) -> BootstrapCI:
    """Compute stratified non-parametric bootstrap 95% CI for AUROC or PR-AUC."""
    y = np.asarray(y_true, dtype=np.int64)
    p = np.asarray(prob_pos, dtype=np.float64)
    pos_idx = np.flatnonzero(y == 1)
    neg_idx = np.flatnonzero(y == 0)
    if pos_idx.size == 0 or neg_idx.size == 0:
        raise ValueError("Both positive and negative classes are required for bootstrap CI.")

    fn = roc_auc_score if metric == "auroc" else average_precision_score
    point = float(fn(y, p))
    rng = np.random.default_rng(seed)
    boot_vals = np.empty(n_bootstrap, dtype=np.float64)

    for b in range(n_bootstrap):
        b_pos = rng.choice(pos_idx, size=pos_idx.size, replace=True)
        b_neg = rng.choice(neg_idx, size=neg_idx.size, replace=True)
        idx = np.concatenate([b_pos, b_neg])
        boot_vals[b] = float(fn(y[idx], p[idx]))

    low, high = np.quantile(boot_vals, [0.025, 0.975])
    return BootstrapCI(
        estimate=round(point, 4),
        ci_low=round(float(low), 4),
        ci_high=round(float(high), 4),
    )


def evaluate_binary_predictions(
    y_true: np.ndarray,
    prob_pos: np.ndarray,
    *,
    conformal_sets: list[tuple[int, ...]] | None = None,
    n_bootstrap: int = 1000,
    n_bins: int = 10,
    seed: int = 42,
) -> BinaryEvaluationSummary:
    """Compute full discrimination, calibration, and conformal diagnostics for binary predictions."""
    y = np.asarray(y_true, dtype=np.int64)
    p1 = np.clip(np.asarray(prob_pos, dtype=np.float64), 1e-6, 1.0 - 1e-6)
    probs_2d = np.column_stack([1.0 - p1, p1])

    auroc = bootstrap_binary_metric(y, p1, metric="auroc", n_bootstrap=n_bootstrap, seed=seed)
    pr_auc = bootstrap_binary_metric(y, p1, metric="pr_auc", n_bootstrap=n_bootstrap, seed=seed + 1)
    cal = compute_expected_calibration_error(y, probs_2d, n_bins=n_bins)
    bal_acc = float(balanced_accuracy_score(y, (p1 >= 0.5).astype(np.int64)))

    amb_rate: float | None = None
    emp_cov: float | None = None
    if conformal_sets is not None:
        amb_rate = round(float(np.mean([len(s) > 1 for s in conformal_sets])), 4)
        emp_cov = round(
            float(np.mean([int(y[i]) in conformal_sets[i] for i in range(len(y))])),
            4,
        )

    return BinaryEvaluationSummary(
        n_samples=int(len(y)),
        n_positive=int(np.sum(y == 1)),
        prevalence=round(float(np.mean(y == 1)), 4),
        auroc=auroc,
        pr_auc=pr_auc,
        brier_score=round(cal.brier_score / 2.0, 4),  # standard binary Brier E[(p1 - y)^2]
        ece=round(cal.expected_calibration_error, 4),
        balanced_accuracy=round(bal_acc, 4),
        mean_entropy=round(cal.mean_predictive_entropy, 4),
        conformal_ambiguous_rate=amb_rate,
        conformal_empirical_coverage=emp_cov,
    )


def run_cv_and_external_baseline(
    *,
    x_train: np.ndarray,
    y_train: np.ndarray,
    family: ModelFamily,
    normalization_mode: NormalizationMode,
    n_splits: int = 5,
    conformal_alpha: float = 0.10,
    random_seed: int = 42,
    n_bootstrap: int = 1000,
    external_cohorts: dict[str, tuple[np.ndarray, np.ndarray]] | None = None,
    discordance_flags_train: list[str] | None = None,
    bk_mask_train: np.ndarray | None = None,
) -> dict[str, Any]:
    """Run fold-safe internal CV, discordance/BK sensitivity, and external cohort evaluation."""
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=random_seed)
    oof_p1 = np.zeros(len(y_train), dtype=np.float64)

    for fold_idx, (tr_idx, va_idx) in enumerate(skf.split(x_train, y_train)):
        prep, clf = _build_estimator(family, random_seed=random_seed + fold_idx)
        prep.normalization_mode = normalization_mode
        x_tr = prep.fit_transform(x_train[tr_idx])
        x_va = prep.transform(x_train[va_idx])
        clf.fit(x_tr, y_train[tr_idx])
        oof_p1[va_idx] = clf.predict_proba(x_va)[:, 1]

    # Calibrate split conformal predictor using held-out OOF probabilities
    oof_probs_2d = np.column_stack([1.0 - oof_p1, oof_p1])
    conformal = ConformalPredictor(alpha=conformal_alpha).fit(y_train, oof_probs_2d)
    oof_sets = conformal.predict_sets(oof_probs_2d)

    internal_summary = evaluate_binary_predictions(
        y_train,
        oof_p1,
        conformal_sets=oof_sets,
        n_bootstrap=n_bootstrap,
        seed=random_seed,
    )

    # Discordance-stratified diagnostic audit on GSE98320 OOF predictions
    discordance_breakdown: dict[str, Any] = {}
    if discordance_flags_train is not None:
        flags_arr = np.asarray(discordance_flags_train)
        oof_entropies = -(
            np.clip(oof_p1, 1e-12, 1.0 - 1e-12) * np.log(np.clip(oof_p1, 1e-12, 1.0 - 1e-12))
            + np.clip(1.0 - oof_p1, 1e-12, 1.0 - 1e-12)
            * np.log(np.clip(1.0 - oof_p1, 1e-12, 1.0 - 1e-12))
        )
        for stratum in ("concordant", "discordant"):
            mask = flags_arr == stratum
            if not np.any(mask):
                continue
            y_sub = y_train[mask]
            p_sub = oof_p1[mask]
            sets_sub = [oof_sets[i] for i in np.flatnonzero(mask)]
            acc_sub = float(np.mean((p_sub >= 0.5).astype(np.int64) == y_sub))
            entry: dict[str, Any] = {
                "n_samples": int(np.sum(mask)),
                "n_positive": int(np.sum(y_sub == 1)),
                "accuracy": round(acc_sub, 4),
                "brier_score": round(float(np.mean((p_sub - y_sub) ** 2)), 4),
                "mean_entropy": round(float(np.mean(oof_entropies[mask])), 4),
                "conformal_ambiguous_rate": round(
                    float(np.mean([len(s) > 1 for s in sets_sub])),
                    4,
                ),
            }
            if len(np.unique(y_sub)) == 2:
                entry["auroc"] = round(float(roc_auc_score(y_sub, p_sub)), 4)
            discordance_breakdown[stratum] = entry

    # BK polyomavirus nephropathy confounder sensitivity audit
    bk_sensitivity: dict[str, Any] | None = None
    if bk_mask_train is not None and np.any(bk_mask_train):
        p_bk = oof_p1[bk_mask_train]
        bk_sensitivity = {
            "n_bk_samples": int(np.sum(bk_mask_train)),
            "false_positive_rate_at_0_5": round(float(np.mean(p_bk >= 0.5)), 4),
            "mean_predicted_probability": round(float(np.mean(p_bk)), 4),
        }

    # Fit final full-train model strictly on training cohort and evaluate external cohorts
    full_prep, full_clf = _build_estimator(family, random_seed=random_seed)
    full_prep.normalization_mode = normalization_mode
    x_full_tr = full_prep.fit_transform(x_train)
    full_clf.fit(x_full_tr, y_train)

    external_results: dict[str, Any] = {}
    if external_cohorts:
        for cohort_name, (x_ext, y_ext) in external_cohorts.items():
            x_ext_t = full_prep.transform(x_ext)
            p_ext = full_clf.predict_proba(x_ext_t)[:, 1]
            ext_probs_2d = np.column_stack([1.0 - p_ext, p_ext])
            ext_sets = conformal.predict_sets(ext_probs_2d)
            external_results[cohort_name] = evaluate_binary_predictions(
                y_ext,
                p_ext,
                conformal_sets=ext_sets,
                n_bootstrap=n_bootstrap,
                seed=random_seed + 100,
            ).to_dict()

    return {
        "model_family": family,
        "normalization_mode": normalization_mode,
        "internal_cv_biopsy_level": internal_summary.to_dict(),
        "discordance_stratified_oof": discordance_breakdown,
        "bk_confounder_oof": bk_sensitivity,
        "external_cohorts": external_results,
    }


def compute_adversarial_shift_auroc(
    x_source: np.ndarray,
    x_target: np.ndarray,
    *,
    normalization_mode: NormalizationMode,
    random_seed: int = 42,
) -> float:
    """Quantify covariate shift between source and target cohorts via 5-fold adversarial AUROC.

    An AUROC near 0.50 indicates indistinguishable distributions; near 1.00 indicates strong
    platform or compartment shift.
    """
    x_all = np.vstack([x_source, x_target]).astype(np.float32)
    y_domain = np.concatenate(
        [
            np.zeros(x_source.shape[0], dtype=np.int64),
            np.ones(x_target.shape[0], dtype=np.int64),
        ]
    )
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=random_seed)
    oof = np.zeros(len(y_domain), dtype=np.float64)

    for fold_idx, (tr, va) in enumerate(skf.split(x_all, y_domain)):
        prep = FoldSafeGenePreprocessor(
            normalization_mode=normalization_mode,
            top_k_variance=1000,
        )
        x_tr = prep.fit_transform(x_all[tr])
        x_va = prep.transform(x_all[va])
        clf = LogisticRegression(C=0.1, max_iter=500, random_state=random_seed + fold_idx)
        clf.fit(x_tr, y_domain[tr])
        oof[va] = clf.predict_proba(x_va)[:, 1]

    return round(float(roc_auc_score(y_domain, oof)), 4)
