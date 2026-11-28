"""Explainability and discordance-stratified diagnostic summaries for retrospective research."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from nephrogen.ingestion.schemas import DiscordanceFlag, SampleRecord


@dataclass(frozen=True)
class StratifiedPerformance:
    """Accuracy, predictive entropy, and conformal ambiguity rate within a biological stratum."""

    stratum: str
    n_samples: int
    accuracy: float
    mean_entropy: float
    ambiguous_set_rate: float


@dataclass(frozen=True)
class DiscordanceAuditReport:
    """Comparison of model behavior across concordant vs. discordant biopsy strata."""

    strata: dict[str, StratifiedPerformance]
    is_synthetic: bool


@dataclass(frozen=True)
class ModalityContribution:
    """Normalized L1 coefficient share attributable to each modality block."""

    modality: str
    feature_count: int
    l1_share: float


def summarize_discordance_behavior(
    *,
    samples: list[SampleRecord],
    y_true: np.ndarray,
    probs: np.ndarray,
    conformal_sets: list[tuple[int, ...]],
) -> DiscordanceAuditReport:
    """Stratify error, entropy, and conformal set ambiguity by DiscordanceFlag."""
    n = len(samples)
    if not (n == len(y_true) == probs.shape[0] == len(conformal_sets)):
        raise ValueError("Input lengths must match across samples, y_true, probs, and conformal_sets.")

    preds = np.argmax(probs, axis=1)
    clipped = np.clip(probs, 1e-12, 1.0)
    entropies = -np.sum(clipped * np.log(clipped), axis=1)
    set_sizes = np.array([len(s) for s in conformal_sets], dtype=np.int64)

    strata: dict[str, StratifiedPerformance] = {}
    for flag in (DiscordanceFlag.CONCORDANT, DiscordanceFlag.DISCORDANT, DiscordanceFlag.UNKNOWN):
        indices = [idx for idx, rec in enumerate(samples) if rec.discordance_flag == flag]
        if not indices:
            continue
        idx_arr = np.asarray(indices, dtype=np.int64)
        strata[flag.value] = StratifiedPerformance(
            stratum=flag.value,
            n_samples=len(indices),
            accuracy=float(np.mean(preds[idx_arr] == y_true[idx_arr])),
            mean_entropy=float(np.mean(entropies[idx_arr])),
            ambiguous_set_rate=float(np.mean(set_sizes[idx_arr] > 1)),
        )

    is_synthetic = all(rec.is_synthetic for rec in samples)
    return DiscordanceAuditReport(strata=strata, is_synthetic=is_synthetic)


def summarize_linear_modality_contributions(
    coef_matrix: np.ndarray,
    modality_blocks: dict[str, tuple[int, int]],
) -> list[ModalityContribution]:
    """Summarize relative L1 weight share per modality block for linear/regularized models."""
    weights = np.abs(np.asarray(coef_matrix, dtype=np.float64))
    if weights.ndim == 1:
        weights = weights[np.newaxis, :]

    block_norms: dict[str, tuple[int, float]] = {}
    total_norm = 0.0
    for modality, (start, end) in modality_blocks.items():
        if start < 0 or end > weights.shape[1] or start >= end:
            raise ValueError(f"Invalid slice {(start, end)} for modality '{modality}'.")
        norm = float(np.sum(weights[:, start:end]))
        block_norms[modality] = (end - start, norm)
        total_norm += norm

    results: list[ModalityContribution] = []
    for modality, (count, norm) in block_norms.items():
        share = (norm / total_norm) if total_norm > 0.0 else 0.0
        results.append(
            ModalityContribution(
                modality=modality,
                feature_count=count,
                l1_share=float(share),
            )
        )
    return results
