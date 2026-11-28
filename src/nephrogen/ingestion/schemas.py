"""Strict Pydantic schemas enforcing dataset provenance and anti-PHI governance."""

from __future__ import annotations

import re
from enum import StrEnum

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

_FORBIDDEN_ID_PATTERNS = re.compile(
    r"(@|ssn|cpf|mrn|patient_name|\s{2,})",
    flags=re.IGNORECASE,
)


class RepositorySource(StrEnum):
    NCBI_GEO = "NCBI_GEO"
    SRA = "SRA"
    ARRAYEXPRESS = "ARRAYEXPRESS"
    ZENODO = "ZENODO"
    SYNTHETIC = "SYNTHETIC"


class DataModality(StrEnum):
    BULK_MICROARRAY = "bulk_microarray"
    BULK_RNASEQ = "bulk_rnaseq"
    SCRNA_SEQ = "scrna_seq"
    SCRNA_ABSEQ_TARGETED = "scrna_abseq_targeted"
    SPATIAL_TRANSCRIPTOMICS = "spatial_transcriptomics"
    HISTOPATHOLOGY_SCORES = "histopathology_scores"
    CLINICAL_METADATA = "clinical_metadata"


class BiologicalCompartment(StrEnum):
    KIDNEY_ALLOGRAFT_BIOPSY = "kidney_allograft_biopsy"
    NATIVE_KIDNEY_BIOPSY = "native_kidney_biopsy"
    PERIPHERAL_BLOOD_PBMC = "peripheral_blood_pbmc"
    URINE_SEDIMENT = "urine_sediment"
    SYNTHETIC = "synthetic"


class PairingStatus(StrEnum):
    UNPAIRED = "UNPAIRED"
    PATIENT_PAIRED_CROSS_TIME = "PATIENT_PAIRED_CROSS_TIME"
    PATIENT_AND_EVENT_PAIRED = "PATIENT_AND_EVENT_PAIRED"


class AccessStatus(StrEnum):
    PUBLIC_OPEN = "PUBLIC_OPEN"
    CONTROLLED_ACCESS = "CONTROLLED_ACCESS"
    SYNTHETIC_INTERNAL = "SYNTHETIC_INTERNAL"


class IngestionStatus(StrEnum):
    AUDITED_NOT_DOWNLOADED = "AUDITED_NOT_DOWNLOADED"
    DOWNLOADED_RAW = "DOWNLOADED_RAW"
    PREPROCESSED = "PREPROCESSED"
    REJECTED_OUT_OF_SCOPE = "REJECTED_OUT_OF_SCOPE"


class PhenotypeLabel(StrEnum):
    NO_REJECTION_STABLE = "no_rejection_stable"
    TCMR = "tcmr"
    ABMR = "abmr"
    MIXED_REJECTION = "mixed_rejection"
    BORDERLINE_SUSPICIOUS = "borderline_suspicious"
    GRAFT_DYSFUNCTION_UNSPECIFIED = "graft_dysfunction_unspecified"
    OPERATIONAL_TOLERANCE = "operational_tolerance"
    NATIVE_CONTROL = "native_control"
    UNLABELED = "unlabeled"


class DiscordanceFlag(StrEnum):
    CONCORDANT = "concordant"
    DISCORDANT = "discordant"
    NOT_APPLICABLE = "not_applicable"
    UNKNOWN = "unknown"


class DatasetProvenance(BaseModel):
    """Audited provenance metadata required before any dataset may be ingested."""

    model_config = ConfigDict(extra="forbid")

    dataset_id: str = Field(..., min_length=3, max_length=64)
    repository: RepositorySource
    source_url: str = Field(..., min_length=8)
    modality: DataModality
    compartment: BiologicalCompartment
    platform_id: str = Field(..., min_length=2, max_length=64)
    organism: str = Field(..., min_length=3)
    geo_sample_count: int = Field(..., ge=1)
    reported_patient_count: int | None = Field(default=None, ge=1)
    is_pooled_samples: bool = False
    pairing_status: PairingStatus = PairingStatus.UNPAIRED
    access_status: AccessStatus
    license_or_terms: str = Field(..., min_length=5)
    primary_doi: str | None = None
    pubmed_ids: list[str] = Field(default_factory=list)
    ingestion_status: IngestionStatus
    is_synthetic: bool = False
    audit_notes: str = Field(..., min_length=10)

    @model_validator(mode="after")
    def validate_synthetic_and_human_rules(self) -> DatasetProvenance:
        if self.is_synthetic:
            if self.repository != RepositorySource.SYNTHETIC:
                raise ValueError("Synthetic datasets must set repository=SYNTHETIC.")
            if not self.dataset_id.startswith("SYNTH_"):
                raise ValueError("Synthetic dataset_id must start with 'SYNTH_'.")
        else:
            if self.repository == RepositorySource.SYNTHETIC:
                raise ValueError("Real datasets cannot use repository=SYNTHETIC.")
            if self.organism.lower() != "homo sapiens":
                raise ValueError("Real NEPHROGEN cohorts must be Homo sapiens.")
            if self.compartment == BiologicalCompartment.SYNTHETIC:
                raise ValueError("Real datasets cannot use compartment=synthetic.")
        return self


class SampleRecord(BaseModel):
    """Harmonized per-sample metadata contract with anti-PHI identifier checks."""

    model_config = ConfigDict(extra="forbid")

    sample_id: str = Field(..., min_length=3, max_length=64)
    dataset_id: str = Field(..., min_length=3, max_length=64)
    subject_id: str = Field(..., min_length=3, max_length=64)
    biopsy_event_id: str | None = Field(default=None, max_length=64)
    center_id: str | None = Field(default=None, max_length=64)
    compartment: BiologicalCompartment
    modality: DataModality
    phenotype_label: PhenotypeLabel
    histology_label: str | None = None
    molecular_label: str | None = None
    discordance_flag: DiscordanceFlag = DiscordanceFlag.UNKNOWN
    time_post_transplant_days: float | None = Field(default=None, ge=0.0)
    batch_id: str | None = None
    is_synthetic: bool = False

    @field_validator("sample_id", "subject_id", "biopsy_event_id")
    @classmethod
    def reject_phi_like_identifiers(cls, value: str | None) -> str | None:
        if value is not None and _FORBIDDEN_ID_PATTERNS.search(value):
            raise ValueError(
                f"Identifier '{value}' violates anti-PHI naming rules; use opaque study tokens."
            )
        return value

    @model_validator(mode="after")
    def validate_synthetic_tag_consistency(self) -> SampleRecord:
        if self.is_synthetic and not self.sample_id.startswith("SYNTH_"):
            raise ValueError("Synthetic sample_id must be explicitly prefixed with 'SYNTH_'.")
        if not self.is_synthetic and self.sample_id.startswith("SYNTH_"):
            raise ValueError("Non-synthetic sample cannot carry 'SYNTH_' prefix.")
        return self
