"""Patient- and center-grouped cross-validation splits with strict zero-leakage assertions."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from sklearn.model_selection import StratifiedGroupKFold

from nephrogen.ingestion.schemas import SampleRecord


class DataLeakageError(RuntimeError):
    """Raised when a subject or center appears in both training and evaluation partitions."""


@dataclass(frozen=True)
class FoldAssignment:
    """Single cross-validation fold with verified disjoint group identifiers."""

    fold_id: int
    train_indices: tuple[int, ...]
    val_indices: tuple[int, ...]
    train_groups: frozenset[str]
    val_groups: frozenset[str]


@dataclass(frozen=True)
class SplitManifest:
    """Auditable record of all cross-validation folds and leakage verification status."""

    group_column: str
    n_splits: int
    random_seed: int
    folds: tuple[FoldAssignment, ...]
    leakage_verified: bool = True


def assert_no_group_leakage(
    train_groups: list[str] | tuple[str, ...] | set[str] | frozenset[str],
    eval_groups: list[str] | tuple[str, ...] | set[str] | frozenset[str],
    *,
    group_name: str = "subject_id",
) -> None:
    """Assert strictly zero overlap between training and evaluation group IDs."""
    overlap = set(train_groups).intersection(eval_groups)
    if overlap:
        sample_leaked = sorted(overlap)[:5]
        raise DataLeakageError(
            f"Leakage detected on '{group_name}': {len(overlap)} shared groups "
            f"(examples: {sample_leaked})."
        )


def build_grouped_stratified_splits(
    samples: list[SampleRecord],
    *,
    n_splits: int = 5,
    group_column: str = "subject_id",
    random_seed: int = 42,
) -> SplitManifest:
    """Create reproducible StratifiedGroupKFold splits with mandatory zero-leakage verification."""
    if not samples:
        raise ValueError("samples cannot be empty.")

    labels = np.array([s.phenotype_label.value for s in samples])
    groups_raw: list[str] = []
    for sample in samples:
        group_val = getattr(sample, group_column, None)
        if not group_val or group_val == "UNKNOWN_POOLED":
            raise DataLeakageError(
                f"Cannot construct grouped CV on '{group_column}': sample '{sample.sample_id}' "
                f"has unresolved group value '{group_val}'."
            )
        groups_raw.append(str(group_val))

    groups = np.array(groups_raw)
    unique_groups = np.unique(groups)
    if len(unique_groups) < n_splits:
        raise ValueError(
            f"Cannot build {n_splits} folds with only {len(unique_groups)} unique '{group_column}' values."
        )

    splitter = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=random_seed)
    folds: list[FoldAssignment] = []

    for fold_id, (train_idx, val_idx) in enumerate(splitter.split(np.zeros(len(samples)), labels, groups)):
        train_grp = frozenset(groups[train_idx].tolist())
        val_grp = frozenset(groups[val_idx].tolist())
        assert_no_group_leakage(train_grp, val_grp, group_name=group_column)
        folds.append(
            FoldAssignment(
                fold_id=fold_id,
                train_indices=tuple(int(i) for i in train_idx.tolist()),
                val_indices=tuple(int(i) for i in val_idx.tolist()),
                train_groups=train_grp,
                val_groups=val_grp,
            )
        )

    return SplitManifest(
        group_column=group_column,
        n_splits=n_splits,
        random_seed=random_seed,
        folds=tuple(folds),
        leakage_verified=True,
    )
