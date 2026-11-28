"""Calibration diagnostics and distribution-free split conformal prediction sets."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class CalibrationSummary:
    """Probability calibration summary metrics."""

    brier_score: float
    expected_calibration_error: float
    mean_predictive_entropy: float


def _validate_probabilities(y_true: np.ndarray, probs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    y = np.asarray(y_true, dtype=np.int64)
    p = np.asarray(probs, dtype=np.float64)
    if p.ndim != 2:
        raise ValueError(f"probs must be 2D (n_samples, n_classes), got shape {p.shape}.")
    if y.ndim != 1 or y.shape[0] != p.shape[0]:
        raise ValueError("y_true length must match probs row count.")
    if np.any((y < 0) | (y >= p.shape[1])):
        raise ValueError("y_true contains out-of-range class indices.")
    if np.any(p < 0.0) or np.any(p > 1.0 + 1e-6):
        raise ValueError("probs must lie in [0, 1].")
    row_sums = np.sum(p, axis=1)
    if not np.allclose(row_sums, 1.0, atol=1e-3):
        raise ValueError("Each probability row must sum to 1.0.")
    return y, p


def compute_multiclass_brier_score(y_true: np.ndarray, probs: np.ndarray) -> float:
    """Compute multi-class Brier score (mean squared error across one-hot class probabilities)."""
    y, p = _validate_probabilities(y_true, probs)
    one_hot = np.zeros_like(p)
    one_hot[np.arange(len(y)), y] = 1.0
    return float(np.mean(np.sum((p - one_hot) ** 2, axis=1)))


def compute_expected_calibration_error(
    y_true: np.ndarray,
    probs: np.ndarray,
    *,
    n_bins: int = 10,
) -> CalibrationSummary:
    """Compute Brier score, top-label Expected Calibration Error (ECE), and mean entropy."""
    y, p = _validate_probabilities(y_true, probs)
    confidences = np.max(p, axis=1)
    predictions = np.argmax(p, axis=1)
    accuracies = (predictions == y).astype(np.float64)

    bin_edges = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    n = len(y)
    for idx in range(n_bins):
        low, high = bin_edges[idx], bin_edges[idx + 1]
        if idx == n_bins - 1:
            mask = (confidences >= low) & (confidences <= high)
        else:
            mask = (confidences >= low) & (confidences < high)
        count = int(np.sum(mask))
        if count > 0:
            avg_conf = float(np.mean(confidences[mask]))
            avg_acc = float(np.mean(accuracies[mask]))
            ece += (count / n) * abs(avg_acc - avg_conf)

    clipped = np.clip(p, 1e-12, 1.0)
    entropy = -np.sum(clipped * np.log(clipped), axis=1)

    return CalibrationSummary(
        brier_score=compute_multiclass_brier_score(y, p),
        expected_calibration_error=float(ece),
        mean_predictive_entropy=float(np.mean(entropy)),
    )


class ConformalPredictor:
    """Split conformal classifier producing distribution-free prediction sets for ambiguity detection."""

    def __init__(self, *, alpha: float = 0.10) -> None:
        if not (0.0 < alpha < 1.0):
            raise ValueError("alpha must lie strictly between 0 and 1.")
        self.alpha = alpha
        self._quantile: float | None = None

    @property
    def quantile(self) -> float:
        if self._quantile is None:
            raise RuntimeError("ConformalPredictor must be calibrated via fit() first.")
        return self._quantile

    def fit(self, y_cal: np.ndarray, probs_cal: np.ndarray) -> ConformalPredictor:
        """Calibrate nonconformity score threshold q_hat on a held-out calibration partition."""
        y, p = _validate_probabilities(y_cal, probs_cal)
        n = len(y)
        nonconformity_scores = 1.0 - p[np.arange(n), y]
        level = min(1.0, float(np.ceil((n + 1) * (1.0 - self.alpha)) / n))
        self._quantile = float(np.quantile(nonconformity_scores, level, method="higher"))
        return self

    def predict_sets(self, probs_eval: np.ndarray) -> list[tuple[int, ...]]:
        """Return conformal class index sets; set size > 1 flags ambiguous/boundary cases."""
        if self._quantile is None:
            raise RuntimeError("Call fit() on calibration data before predict_sets().")
        p = np.asarray(probs_eval, dtype=np.float64)
        if p.ndim != 2:
            raise ValueError("probs_eval must be 2D (n_samples, n_classes).")
        threshold = 1.0 - self._quantile
        prediction_sets: list[tuple[int, ...]] = []
        for row in p:
            included = tuple(int(c) for c in np.flatnonzero(row >= threshold))
            if not included:
                included = (int(np.argmax(row)),)
            prediction_sets.append(included)
        return prediction_sets
