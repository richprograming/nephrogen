"""Grouped cross-validation, zero-leakage guards, calibration, and conformal uncertainty."""

from nephrogen.validation.metrics import (
    CalibrationSummary,
    ConformalPredictor,
    compute_expected_calibration_error,
    compute_multiclass_brier_score,
)
from nephrogen.validation.splits import (
    DataLeakageError,
    FoldAssignment,
    SplitManifest,
    assert_no_group_leakage,
    build_grouped_stratified_splits,
)

__all__ = [
    "CalibrationSummary",
    "ConformalPredictor",
    "DataLeakageError",
    "FoldAssignment",
    "SplitManifest",
    "assert_no_group_leakage",
    "build_grouped_stratified_splits",
    "compute_expected_calibration_error",
    "compute_multiclass_brier_score",
]
