"""Unit tests for dataset provenance registry, schema validation, and anti-PHI rules."""

from __future__ import annotations

from pathlib import Path

import pytest
from pydantic import ValidationError

from nephrogen.ingestion import (
    BiologicalCompartment,
    DataModality,
    DatasetRegistryError,
    IngestionStatus,
    PairingStatus,
    PhenotypeLabel,
    SampleRecord,
    load_dataset_registry,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
REGISTRY_PATH = REPO_ROOT / "data" / "metadata" / "dataset_registry.yaml"


def test_real_dataset_registry_validates_and_audits_core_cohorts() -> None:
    registry = load_dataset_registry(REGISTRY_PATH)
    ids = set(registry.list_ids())
    assert {"GSE98320", "GSE224445", "GSE151671", "GSE298312"}.issubset(ids)

    gse98320 = registry.get("GSE98320")
    assert gse98320.geo_sample_count == 1208
    assert gse98320.ingestion_status == IngestionStatus.DOWNLOADED_RAW
    assert gse98320.pairing_status == PairingStatus.UNPAIRED

    gse151671 = registry.get("GSE151671")
    assert gse151671.ingestion_status == IngestionStatus.PREPROCESSED

    gse298312_status = registry.get("GSE298312")
    assert gse298312_status.ingestion_status == IngestionStatus.PREPROCESSED

    gse36059_status = registry.get("GSE36059")
    assert gse36059_status.ingestion_status == IngestionStatus.AUDITED_NOT_DOWNLOADED

    # Verify critical audit correction: GSE224445 is targeted PBMC scRNA/AbSeq, NOT spatial
    gse224445 = registry.get("GSE224445")
    assert gse224445.modality == DataModality.SCRNA_ABSEQ_TARGETED
    assert gse224445.compartment == BiologicalCompartment.PERIPHERAL_BLOOD_PBMC
    assert gse224445.is_pooled_samples is True

    # Verify pooled library flag on GSE298312
    gse298312 = registry.get("GSE298312")
    assert gse298312.geo_sample_count == 2
    assert gse298312.is_pooled_samples is True


def test_unregistered_dataset_is_rejected() -> None:
    registry = load_dataset_registry(REGISTRY_PATH)
    with pytest.raises(DatasetRegistryError, match="not registered"):
        registry.require_ingestable("GSE999999")


def test_sample_record_rejects_phi_like_identifiers() -> None:
    with pytest.raises(ValidationError, match="anti-PHI"):
        SampleRecord(
            sample_id="SYNTH_S001",
            dataset_id="SYNTH_BULK_001",
            subject_id="john.doe@hospital.org",
            compartment=BiologicalCompartment.SYNTHETIC,
            modality=DataModality.BULK_MICROARRAY,
            phenotype_label=PhenotypeLabel.NO_REJECTION_STABLE,
            is_synthetic=True,
        )


def test_sample_record_enforces_synthetic_prefix_consistency() -> None:
    with pytest.raises(ValidationError, match="prefixed with 'SYNTH_'"):
        SampleRecord(
            sample_id="GSM123456",
            dataset_id="SYNTH_BULK_001",
            subject_id="SYNTH_SUBJ_001",
            compartment=BiologicalCompartment.SYNTHETIC,
            modality=DataModality.BULK_MICROARRAY,
            phenotype_label=PhenotypeLabel.TCMR,
            is_synthetic=True,
        )
