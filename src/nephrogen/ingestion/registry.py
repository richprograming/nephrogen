"""Dataset provenance registry loader and audit enforcement helpers."""

from __future__ import annotations

from pathlib import Path

import yaml
from pydantic import BaseModel, ConfigDict, Field, model_validator

from nephrogen.ingestion.schemas import DatasetProvenance, IngestionStatus


class DatasetRegistryError(RuntimeError):
    """Raised when dataset provenance governance checks fail."""


class DatasetRegistry(BaseModel):
    """Validated collection of audited datasets."""

    model_config = ConfigDict(extra="forbid")

    registry_version: str
    last_audited_utc: str
    datasets: list[DatasetProvenance] = Field(default_factory=list)

    @model_validator(mode="after")
    def ensure_unique_dataset_ids(self) -> DatasetRegistry:
        seen: set[str] = set()
        for entry in self.datasets:
            if entry.dataset_id in seen:
                raise ValueError(f"Duplicate dataset_id in provenance registry: {entry.dataset_id}")
            seen.add(entry.dataset_id)
        return self

    def get(self, dataset_id: str) -> DatasetProvenance:
        """Retrieve a validated DatasetProvenance entry or raise DatasetRegistryError."""
        for entry in self.datasets:
            if entry.dataset_id == dataset_id:
                return entry
        raise DatasetRegistryError(
            f"Dataset '{dataset_id}' is not registered in the provenance audit registry. "
            "Document its source, access restrictions, and metadata before ingestion."
        )

    def list_ids(self) -> list[str]:
        """Return all registered dataset IDs in declaration order."""
        return [entry.dataset_id for entry in self.datasets]

    def require_ingestable(self, dataset_id: str, *, allow_synthetic: bool = False) -> DatasetProvenance:
        """Verify that a dataset is audited and permitted under current execution policy."""
        entry = self.get(dataset_id)
        if entry.ingestion_status == IngestionStatus.REJECTED_OUT_OF_SCOPE:
            raise DatasetRegistryError(f"Dataset '{dataset_id}' is marked REJECTED_OUT_OF_SCOPE.")
        if entry.is_synthetic and not allow_synthetic:
            raise DatasetRegistryError(
                f"Dataset '{dataset_id}' is SYNTHETIC and cannot be used when allow_synthetic=False."
            )
        return entry


def load_dataset_registry(path: str | Path) -> DatasetRegistry:
    """Load and validate a YAML dataset provenance registry."""
    registry_path = Path(path)
    if not registry_path.exists():
        raise FileNotFoundError(f"Dataset registry file not found: {registry_path}")
    with registry_path.open("r", encoding="utf-8") as handle:
        raw = yaml.safe_load(handle)
    if not isinstance(raw, dict):
        raise DatasetRegistryError(
            f"Invalid registry format in {registry_path}: expected YAML mapping."
        )
    return DatasetRegistry.model_validate(raw)
