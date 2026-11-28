"""Multimodal pairing guardrails and prior-mediated representation assembly.

SCIENTIFIC GUARDRAIL:
Unpaired public cohorts (e.g., GSE98320 bulk biopsies vs. GSE151671 scRNA-seq vs.
GSE298312 PBMC scRNA-seq) MUST NEVER be joined at the sample level as if they were
patient-paired multimodal measurements. Direct sample-level pairing requires explicit
`PairingStatus.PATIENT_AND_EVENT_PAIRED` provenance verification.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from nephrogen.cellular.deconvolution import CellularStateMatrix
from nephrogen.ingestion.schemas import DatasetProvenance, PairingStatus
from nephrogen.molecular.expression import MolecularMatrix


class UnpairedCohortError(ValueError):
    """Raised when attempting direct sample-level fusion of unpaired cohorts."""


@dataclass(frozen=True)
class IntegratedFeatureBundle:
    """Combined bulk + prior-derived cellular-state feature table with provenance tracking."""

    bulk_dataset_id: str
    reference_dataset_id: str
    sample_ids: tuple[str, ...]
    feature_names: tuple[str, ...]
    modality_blocks: dict[str, tuple[int, int]]  # half-open column slices [start, end)
    features: np.ndarray  # shape: (n_samples, n_total_features), float32
    integration_mode: str
    is_synthetic: bool


def verify_direct_pairing_allowed(
    left: DatasetProvenance,
    right: DatasetProvenance,
) -> None:
    """Enforce that direct sample-level multimodal joining is permitted only for paired cohorts."""
    if left.is_synthetic != right.is_synthetic:
        raise UnpairedCohortError("Cannot mix synthetic and real cohorts.")
    if (
        left.pairing_status != PairingStatus.PATIENT_AND_EVENT_PAIRED
        or right.pairing_status != PairingStatus.PATIENT_AND_EVENT_PAIRED
    ):
        raise UnpairedCohortError(
            f"Direct sample-level pairing forbidden between '{left.dataset_id}' "
            f"({left.pairing_status.value}) and '{right.dataset_id}' "
            f"({right.pairing_status.value}). Use prior-mediated integration (e.g. "
            "deconvolution or gene-module projection) for unpaired cohorts."
        )


def integrate_prior_mediated_features(
    *,
    bulk: MolecularMatrix,
    cellular_states: CellularStateMatrix,
    bulk_features_override: np.ndarray | None = None,
    bulk_feature_names_override: tuple[str, ...] | None = None,
) -> IntegratedFeatureBundle:
    """Assemble bulk molecular features and bulk-projected cellular-state priors on matched samples.

    Unlike naive cross-cohort concatenation, `cellular_states` are already projected onto the
    exact `bulk.sample_ids` via reference-based deconvolution or signature scoring.
    """
    if bulk.is_synthetic != cellular_states.is_synthetic:
        raise UnpairedCohortError("Cannot integrate synthetic and real feature blocks.")
    if bulk.dataset_id != cellular_states.bulk_dataset_id:
        raise UnpairedCohortError(
            f"Dataset mismatch: bulk='{bulk.dataset_id}' vs "
            f"cellular_states.bulk_dataset_id='{cellular_states.bulk_dataset_id}'."
        )
    if bulk.sample_ids != cellular_states.sample_ids:
        raise UnpairedCohortError(
            "Sample ID order/membership mismatch between bulk matrix and deconvolved cellular states."
        )

    mol_values = (
        np.asarray(bulk_features_override, dtype=np.float32)
        if bulk_features_override is not None
        else bulk.values
    )
    mol_names = (
        bulk_feature_names_override
        if bulk_feature_names_override is not None
        else tuple(f"mol::{g}" for g in bulk.gene_names)
    )
    if mol_values.shape[0] != len(bulk.sample_ids) or mol_values.shape[1] != len(mol_names):
        raise ValueError("bulk_features_override dimensions do not match samples or feature names.")

    cell_values = np.asarray(cellular_states.proportions, dtype=np.float32)
    cell_names = tuple(f"cell::{s}" for s in cellular_states.cell_states)

    combined = np.hstack([mol_values, cell_values]).astype(np.float32)
    n_mol = mol_values.shape[1]
    n_cell = cell_values.shape[1]

    return IntegratedFeatureBundle(
        bulk_dataset_id=bulk.dataset_id,
        reference_dataset_id=cellular_states.reference_dataset_id,
        sample_ids=bulk.sample_ids,
        feature_names=mol_names + cell_names,
        modality_blocks={
            "molecular": (0, n_mol),
            "cellular_prior": (n_mol, n_mol + n_cell),
        },
        features=combined,
        integration_mode="prior_mediated_deconvolution",
        is_synthetic=bulk.is_synthetic,
    )
