"""Explicitly labeled SYNTHETIC data fixtures for software verification ONLY.

CRITICAL SCIENTIFIC RULE:
Every sample, gene, and cellular signature created by this module is synthetic,
explicitly marked `is_synthetic=True`, and prefixed with `SYNTH_`. Synthetic outputs
validate engineering correctness (schemas, leakage guards, mathematical APIs) and
MUST NEVER be interpreted or reported as biological findings.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import sparse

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


@dataclass(frozen=True)
class SyntheticStudyBundle:
    """Self-contained synthetic bulk + single-cell reference bundle for software testing."""

    bulk_provenance: DatasetProvenance
    reference_provenance: DatasetProvenance
    samples: list[SampleRecord]
    bulk_expression: np.ndarray  # shape: (n_samples, n_genes), float32
    gene_names: list[str]
    sc_reference_sparse: sparse.csr_matrix  # shape: (n_cells, n_genes), float32
    sc_cell_states: list[str]
    true_cell_proportions: np.ndarray  # shape: (n_samples, n_cell_states), float32
    is_synthetic: bool = True


def generate_synthetic_allograft_bundle(
    *,
    n_subjects: int = 36,
    repeat_biopsy_fraction: float = 0.25,
    n_genes: int = 60,
    n_cells_per_state: int = 25,
    seed: int = 42,
) -> SyntheticStudyBundle:
    """Generate a deterministic, explicitly labeled SYNTHETIC dataset for unit/integration tests.

    Simulates repeat biopsies per subject (to exercise patient-level grouping and leakage guards),
    explicit concordant vs discordant strata, and a sparse single-cell reference matrix.
    """
    rng = np.random.default_rng(seed)

    cell_state_names = [
        "SYNTH_STATE_PARENCHYMAL",
        "SYNTH_STATE_CYTOTOXIC_T",
        "SYNTH_STATE_INNATE_FCGR3A",
        "SYNTH_STATE_INFILTRATING_FIBROBLAST",
    ]
    n_states = len(cell_state_names)
    gene_names = [f"SYNTH_GENE_{idx:03d}" for idx in range(n_genes)]

    # Construct distinct non-negative gene signatures per synthetic cell state
    signature_matrix = rng.uniform(0.05, 0.30, size=(n_states, n_genes)).astype(np.float32)
    genes_per_block = max(1, n_genes // n_states)
    for state_idx in range(n_states):
        start = state_idx * genes_per_block
        end = min(n_genes, start + genes_per_block)
        signature_matrix[state_idx, start:end] += rng.uniform(2.0, 4.0, size=(end - start)).astype(
            np.float32
        )

    # Sparse single-cell reference counts (kept in CSR format to test sparse workflows)
    cell_rows: list[np.ndarray] = []
    sc_cell_states: list[str] = []
    for state_idx, state_name in enumerate(cell_state_names):
        lam = signature_matrix[state_idx] * 1.5
        counts = rng.poisson(lam=lam, size=(n_cells_per_state, n_genes)).astype(np.float32)
        # Introduce realistic zero-inflation sparsity (~60% zeros)
        dropout_mask = rng.random(size=counts.shape) < 0.60
        counts[dropout_mask] = 0.0
        cell_rows.append(counts)
        sc_cell_states.extend([state_name] * n_cells_per_state)
    sc_reference_sparse = sparse.csr_matrix(np.vstack(cell_rows), dtype=np.float32)

    # Generate subject-grouped bulk biopsy samples with repeat biopsies and discordant strata
    phenotype_cycle = [
        PhenotypeLabel.NO_REJECTION_STABLE,
        PhenotypeLabel.TCMR,
        PhenotypeLabel.ABMR,
        PhenotypeLabel.MIXED_REJECTION,
    ]
    state_dirichlet_priors: dict[PhenotypeLabel, np.ndarray] = {
        PhenotypeLabel.NO_REJECTION_STABLE: np.array([6.0, 1.0, 1.0, 1.0]),
        PhenotypeLabel.TCMR: np.array([1.5, 6.0, 1.5, 1.5]),
        PhenotypeLabel.ABMR: np.array([1.5, 1.5, 6.0, 1.5]),
        PhenotypeLabel.MIXED_REJECTION: np.array([1.2, 3.5, 3.5, 3.0]),
    }

    samples: list[SampleRecord] = []
    proportions_list: list[np.ndarray] = []
    bulk_rows: list[np.ndarray] = []

    sample_counter = 0
    for subj_idx in range(n_subjects):
        subject_id = f"SYNTH_SUBJ_{subj_idx:03d}"
        center_id = f"SYNTH_CENTER_{(subj_idx % 3) + 1:02d}"
        phenotype = phenotype_cycle[subj_idx % len(phenotype_cycle)]
        n_biopsies = 2 if (rng.random() < repeat_biopsy_fraction) else 1

        for biopsy_idx in range(n_biopsies):
            sample_counter += 1
            sample_id = f"SYNTH_BULK_S{sample_counter:04d}"
            props = rng.dirichlet(state_dirichlet_priors[phenotype]).astype(np.float32)
            # Linear mixture + technical noise
            noise = rng.normal(loc=0.0, scale=0.18, size=n_genes).astype(np.float32)
            expr = np.clip(props @ signature_matrix + noise, a_min=0.0, a_max=None).astype(
                np.float32
            )

            is_discordant = (phenotype == PhenotypeLabel.MIXED_REJECTION) or (
                sample_counter % 5 == 0
            )
            hist_label = (
                "SYNTH_HIST_BORDERLINE" if is_discordant else f"SYNTH_HIST_{phenotype.value.upper()}"
            )
            mol_label = f"SYNTH_MOL_{phenotype.value.upper()}"

            samples.append(
                SampleRecord(
                    sample_id=sample_id,
                    dataset_id="SYNTH_BULK_001",
                    subject_id=subject_id,
                    biopsy_event_id=f"SYNTH_EVT_{subj_idx:03d}_{biopsy_idx:02d}",
                    center_id=center_id,
                    compartment=BiologicalCompartment.SYNTHETIC,
                    modality=DataModality.BULK_MICROARRAY,
                    phenotype_label=phenotype,
                    histology_label=hist_label,
                    molecular_label=mol_label,
                    discordance_flag=(
                        DiscordanceFlag.DISCORDANT if is_discordant else DiscordanceFlag.CONCORDANT
                    ),
                    time_post_transplant_days=float(30 + biopsy_idx * 180 + subj_idx * 5),
                    batch_id=f"SYNTH_BATCH_{(sample_counter % 2) + 1}",
                    is_synthetic=True,
                )
            )
            proportions_list.append(props)
            bulk_rows.append(expr)

    bulk_provenance = DatasetProvenance(
        dataset_id="SYNTH_BULK_001",
        repository=RepositorySource.SYNTHETIC,
        source_url="synthetic://nephrogen/bulk_test_fixture",
        modality=DataModality.BULK_MICROARRAY,
        compartment=BiologicalCompartment.SYNTHETIC,
        platform_id="SYNTH_ARRAY_V1",
        organism="Synthetic",
        geo_sample_count=len(samples),
        reported_patient_count=n_subjects,
        is_pooled_samples=False,
        pairing_status=PairingStatus.UNPAIRED,
        access_status=AccessStatus.SYNTHETIC_INTERNAL,
        license_or_terms="SYNTHETIC TEST DATA ONLY - NO BIOLOGICAL VALIDITY",
        primary_doi=None,
        pubmed_ids=[],
        ingestion_status=IngestionStatus.PREPROCESSED,
        is_synthetic=True,
        audit_notes="Generated solely for automated software testing of NEPHROGEN pipelines.",
    )

    reference_provenance = DatasetProvenance(
        dataset_id="SYNTH_SCRNA_REF_001",
        repository=RepositorySource.SYNTHETIC,
        source_url="synthetic://nephrogen/scrna_reference_fixture",
        modality=DataModality.SCRNA_SEQ,
        compartment=BiologicalCompartment.SYNTHETIC,
        platform_id="SYNTH_10X_V1",
        organism="Synthetic",
        geo_sample_count=n_states,
        reported_patient_count=n_states,
        is_pooled_samples=False,
        pairing_status=PairingStatus.UNPAIRED,
        access_status=AccessStatus.SYNTHETIC_INTERNAL,
        license_or_terms="SYNTHETIC TEST DATA ONLY - NO BIOLOGICAL VALIDITY",
        primary_doi=None,
        pubmed_ids=[],
        ingestion_status=IngestionStatus.PREPROCESSED,
        is_synthetic=True,
        audit_notes="Sparse synthetic scRNA-seq reference matrix for software deconvolution tests.",
    )

    return SyntheticStudyBundle(
        bulk_provenance=bulk_provenance,
        reference_provenance=reference_provenance,
        samples=samples,
        bulk_expression=np.vstack(bulk_rows),
        gene_names=gene_names,
        sc_reference_sparse=sc_reference_sparse,
        sc_cell_states=sc_cell_states,
        true_cell_proportions=np.vstack(proportions_list),
        is_synthetic=True,
    )
