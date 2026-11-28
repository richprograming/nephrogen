"""Pairing-compatibility enforcement and prior-mediated multimodal feature integration."""

from nephrogen.multimodal.integration import (
    IntegratedFeatureBundle,
    UnpairedCohortError,
    integrate_prior_mediated_features,
    verify_direct_pairing_allowed,
)

__all__ = [
    "IntegratedFeatureBundle",
    "UnpairedCohortError",
    "integrate_prior_mediated_features",
    "verify_direct_pairing_allowed",
]
