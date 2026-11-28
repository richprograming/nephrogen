"""Data provenance validation, cohort metadata schemas, and labeled synthetic test fixtures."""

from nephrogen.ingestion.geo_audit import (
    ExpressionTableSummary,
    FieldSummary,
    PlatformAnnotationSummary,
    SeriesMatrixAuditReport,
    audit_platform_soft_gz,
    audit_series_matrix_gz,
    build_platform_annot_url,
    build_platform_self_soft_url,
    build_series_matrix_url,
    compute_platform_gene_overlap,
    download_audited_geo_file,
)
from nephrogen.ingestion.registry import (
    DatasetRegistry,
    DatasetRegistryError,
    load_dataset_registry,
)
from nephrogen.ingestion.schemas import (
    AccessStatus,
    BiologicalCompartment,
    DataModality,
    DatasetProvenance,
    DiscordanceFlag,
    IngestionStatus,
    PairingStatus,
    PhenotypeLabel,
    RepositorySource,
    SampleRecord,
)
from nephrogen.ingestion.synthetic import (
    SyntheticStudyBundle,
    generate_synthetic_allograft_bundle,
)

__all__ = [
    "AccessStatus",
    "BiologicalCompartment",
    "DataModality",
    "DatasetProvenance",
    "DatasetRegistry",
    "DatasetRegistryError",
    "DiscordanceFlag",
    "ExpressionTableSummary",
    "FieldSummary",
    "IngestionStatus",
    "PairingStatus",
    "PhenotypeLabel",
    "PlatformAnnotationSummary",
    "RepositorySource",
    "SampleRecord",
    "SeriesMatrixAuditReport",
    "SyntheticStudyBundle",
    "audit_platform_soft_gz",
    "audit_series_matrix_gz",
    "build_platform_annot_url",
    "build_platform_self_soft_url",
    "build_series_matrix_url",
    "compute_platform_gene_overlap",
    "download_audited_geo_file",
    "generate_synthetic_allograft_bundle",
    "load_dataset_registry",
]
