"""Modality contribution summaries and concordant-vs-discordant error decomposition."""

from nephrogen.explainability.discordance import (
    DiscordanceAuditReport,
    ModalityContribution,
    StratifiedPerformance,
    summarize_discordance_behavior,
    summarize_linear_modality_contributions,
)

__all__ = [
    "DiscordanceAuditReport",
    "ModalityContribution",
    "StratifiedPerformance",
    "summarize_discordance_behavior",
    "summarize_linear_modality_contributions",
]
