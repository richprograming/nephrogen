"""Fold-safe preprocessing enforcing zero train-to-validation statistics leakage."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


class DataQualityError(ValueError):
    """Raised when an expression matrix violates finite-value or dimensionality contracts."""


@dataclass(frozen=True)
class QCReport:
    """Summary of quality-control filtering fit strictly on a training partition."""

    n_samples_fit: int
    n_features_in: int
    n_features_retained: int
    dropped_low_variance_indices: tuple[int, ...]


def validate_finite_matrix(matrix: np.ndarray, *, name: str = "matrix") -> np.ndarray:
    """Ensure a 2D numeric array contains no NaN or infinite entries."""
    arr = np.asarray(matrix, dtype=np.float32)
    if arr.ndim != 2:
        raise DataQualityError(f"{name} must be 2D (samples x features), got shape {arr.shape}.")
    if arr.shape[0] == 0 or arr.shape[1] == 0:
        raise DataQualityError(f"{name} cannot be empty; got shape {arr.shape}.")
    if not np.all(np.isfinite(arr)):
        n_bad = int(np.sum(~np.isfinite(arr)))
        raise DataQualityError(f"{name} contains {n_bad} non-finite (NaN/Inf) entries.")
    return arr


class FoldSafeExpressionPreprocessor:
    """Variance filter and optional z-score standardizer fit strictly inside training folds."""

    def __init__(
        self,
        *,
        min_variance: float = 1e-6,
        standardize: bool = True,
    ) -> None:
        if min_variance < 0.0:
            raise ValueError("min_variance must be non-negative.")
        self.min_variance = min_variance
        self.standardize = standardize
        self._keep_mask: np.ndarray | None = None
        self._mean: np.ndarray | None = None
        self._std: np.ndarray | None = None
        self._qc_report: QCReport | None = None

    @property
    def is_fitted(self) -> bool:
        return self._keep_mask is not None

    @property
    def qc_report(self) -> QCReport:
        if self._qc_report is None:
            raise RuntimeError("Preprocessor has not been fitted yet.")
        return self._qc_report

    @property
    def retained_feature_mask(self) -> np.ndarray:
        if self._keep_mask is None:
            raise RuntimeError("Preprocessor has not been fitted yet.")
        return self._keep_mask.copy()

    def fit(self, x_train: np.ndarray) -> FoldSafeExpressionPreprocessor:
        """Fit variance mask and standardization statistics exclusively on training samples."""
        arr = validate_finite_matrix(x_train, name="x_train")
        variances = np.var(arr, axis=0, ddof=0)
        keep_mask = variances >= self.min_variance
        if not np.any(keep_mask):
            raise DataQualityError("All features fell below min_variance threshold.")

        filtered = arr[:, keep_mask]
        mean = np.asarray(np.mean(filtered, axis=0, dtype=np.float64), dtype=np.float32)
        std_raw = np.asarray(np.std(filtered, axis=0, ddof=0, dtype=np.float64), dtype=np.float32)
        std = np.where(std_raw < 1e-8, np.float32(1.0), std_raw).astype(np.float32)

        dropped = tuple(int(i) for i in np.flatnonzero(~keep_mask))
        self._keep_mask = keep_mask
        self._mean = mean
        self._std = std
        self._qc_report = QCReport(
            n_samples_fit=int(arr.shape[0]),
            n_features_in=int(arr.shape[1]),
            n_features_retained=int(np.sum(keep_mask)),
            dropped_low_variance_indices=dropped,
        )
        return self

    def transform(self, x: np.ndarray) -> np.ndarray:
        """Apply training-fit variance mask and standardization to a partition."""
        if self._keep_mask is None or self._mean is None or self._std is None:
            raise RuntimeError("Call fit() on training data before transform().")
        arr = validate_finite_matrix(x, name="x")
        if arr.shape[1] != self._keep_mask.shape[0]:
            raise DataQualityError(
                f"Expected {self._keep_mask.shape[0]} features, received {arr.shape[1]}."
            )
        filtered = arr[:, self._keep_mask]
        if self.standardize:
            scaled = (filtered - self._mean) / self._std
            return np.asarray(scaled, dtype=np.float32)
        return np.asarray(filtered, dtype=np.float32)

    def fit_transform(self, x_train: np.ndarray) -> np.ndarray:
        """Fit on training data and return transformed training array."""
        return self.fit(x_train).transform(x_train)
