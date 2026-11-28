"""Strongly typed experiment configuration and deterministic reproducibility utilities."""

from __future__ import annotations

import os
import random
from pathlib import Path
from typing import Literal

import numpy as np
import yaml
from pydantic import BaseModel, ConfigDict, Field


class ComputeConfig(BaseModel):
    """Hardware envelope guardrails preventing accidental OOM on local workstations."""

    model_config = ConfigDict(extra="forbid")

    device: Literal["cpu", "cuda"] = "cpu"
    max_workers: int = Field(default=4, ge=1, le=64)
    memory_budget_gb: float = Field(default=8.0, gt=0.5, le=1024.0)
    require_sparse_single_cell: bool = True


class ValidationConfig(BaseModel):
    """Cross-validation, leakage-guard, and uncertainty calibration configuration."""

    model_config = ConfigDict(extra="forbid")

    n_splits: int = Field(default=5, ge=2, le=20)
    group_column: Literal["subject_id", "center_id"] = "subject_id"
    conformal_alpha: float = Field(default=0.10, gt=0.0, lt=1.0)
    calibration_bins: int = Field(default=10, ge=2, le=50)


class PreprocessingConfig(BaseModel):
    """Fold-safe preprocessing controls."""

    model_config = ConfigDict(extra="forbid")

    min_gene_variance: float = Field(default=1e-6, ge=0.0)
    standardize_within_fold: bool = True


class DeconvolutionConfig(BaseModel):
    """Reference-based cellular deconvolution configuration."""

    model_config = ConfigDict(extra="forbid")

    normalize_proportions: bool = True
    non_negative: bool = True


class ExperimentConfig(BaseModel):
    """Top-level reproducible study configuration."""

    model_config = ConfigDict(extra="forbid")

    experiment_name: str = Field(..., min_length=3)
    description: str = Field(..., min_length=10)
    random_seed: int = Field(default=42, ge=0)
    allow_synthetic_data: bool = False
    compute: ComputeConfig = Field(default_factory=ComputeConfig)
    validation: ValidationConfig = Field(default_factory=ValidationConfig)
    preprocessing: PreprocessingConfig = Field(default_factory=PreprocessingConfig)
    deconvolution: DeconvolutionConfig = Field(default_factory=DeconvolutionConfig)


def load_experiment_config(path: str | Path) -> ExperimentConfig:
    """Load and validate an ExperimentConfig from a YAML file."""
    config_path = Path(path)
    if not config_path.exists():
        raise FileNotFoundError(f"Experiment configuration not found: {config_path}")
    with config_path.open("r", encoding="utf-8") as handle:
        raw = yaml.safe_load(handle)
    if not isinstance(raw, dict):
        raise ValueError(f"Expected YAML mapping in {config_path}, got {type(raw).__name__}")
    return ExperimentConfig.model_validate(raw)


def set_global_seed(seed: int) -> np.random.Generator:
    """Set deterministic seeds for Python and NumPy and return an explicit RNG instance."""
    os.environ["PYTHONHASHSEED"] = str(seed)
    random.seed(seed)
    np.random.seed(seed)
    return np.random.default_rng(seed)
