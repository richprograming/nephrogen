"""NEPHROGEN: Reproducible computational medicine research platform for kidney allograft biology.

This package provides scientific data governance, fold-safe preprocessing, bulk molecular
representation, sparse single-cell prior deconvolution, leakage-guarded validation, and
explainability utilities for strictly retrospective kidney transplantation research.

NON-CLINICAL NOTICE: NEPHROGEN is a research instrument and is NOT intended for clinical
diagnosis, prognosis, or patient management.
"""

from nephrogen.config import ExperimentConfig, load_experiment_config, set_global_seed

__version__ = "0.1.0"

__all__ = [
    "__version__",
    "ExperimentConfig",
    "load_experiment_config",
    "set_global_seed",
]
