# NEPHROGEN — Data Dictionary & Provenance Standard

**Version:** 0.1.0  
**Scope:** Canonical data contracts for dataset provenance, harmonized sample metadata, molecular expression matrices, single-cell cellular state profiles, and validation split manifests.

---

## 1. Core Data Governance Rules

1. **No Raw Data Without Provenance:** Every dataset stored under `data/raw/` MUST first have a validated provenance entry in `data/metadata/dataset_registry.yaml`.
2. **Strict Separation of Synthetic vs. Real Data:** Synthetic fixtures used in automated tests MUST declare `is_synthetic: true` and `data_origin: "SYNTHETIC_TEST_ONLY"`. Pipeline code rejects mixing synthetic and real cohorts in any experiment run.
3. **Zero PHI / PII Policy:** No patient names, dates of birth, medical record numbers, or re-identifiable hospital keys may ever enter the repository, logs, configs, or tests. All subject identifiers must be opaque public study tokens (e.g., `GSM...` or anonymized cohort-scoped IDs).
4. **No Implicit Multimodal Pairing:** Two records from different modalities may only be joined on `(cohort_id, subject_id, biopsy_event_id)` when `pairing_status == "PATIENT_AND_EVENT_PAIRED"` is explicitly verified in provenance metadata. Unpaired cohorts are integrated strictly via reference priors (e.g., cellular deconvolution or gene-module projection).

---

## 2. Dataset Provenance Schema (`DatasetProvenance`)

Stored in `data/metadata/dataset_registry.yaml` and validated by `nephrogen.ingestion.schemas.DatasetProvenance`.

| Field | Type | Required | Description |
| :--- | :--- | :--- | :--- |
| `dataset_id` | `str` | Yes | Canonical accession or synthetic ID (e.g., `GSE98320`, `SYNTH_BULK_001`). |
| `repository` | `enum` | Yes | `NCBI_GEO`, `SRA`, `ARRAYEXPRESS`, `ZENODO`, `SYNTHETIC`. |
| `source_url` | `str` | Yes | Canonical stable URL (or `synthetic://local` for test fixtures). |
| `modality` | `enum` | Yes | `bulk_microarray`, `bulk_rnaseq`, `scrna_seq`, `scrna_abseq_targeted`, `spatial_transcriptomics`, `histopathology_scores`, `clinical_metadata`. |
| `compartment` | `enum` | Yes | `kidney_allograft_biopsy`, `native_kidney_biopsy`, `peripheral_blood_pbmc`, `urine_sediment`, `synthetic`. |
| `platform_id` | `str` | Yes | Platform accession (e.g., `GPL15207`, `GPL16791`, `GPL18573`, `GPL20795`, `SYNTH_PLATFORM`). |
| `organism` | `str` | Yes | Must be `Homo sapiens` for real research datasets (`Synthetic` allowed only when `is_synthetic: true`). |
| `geo_sample_count` | `int` | Yes | Exact number of repository sample records (`GSM` count). |
| `reported_patient_count` | `int \| null` | No | Reported unique patient count if distinct from sample count (e.g., pooled libraries or serial biopsies). |
| `is_pooled_samples` | `bool` | Yes | `true` if a single repository sample mixes multiple donors (e.g., `GSE298312`, `GSE224445`). |
| `pairing_status` | `enum` | Yes | `UNPAIRED`, `PATIENT_PAIRED_CROSS_TIME`, `PATIENT_AND_EVENT_PAIRED`. |
| `access_status` | `enum` | Yes | `PUBLIC_OPEN`, `CONTROLLED_ACCESS`, `SYNTHETIC_INTERNAL`. |
| `license_or_terms` | `str` | Yes | Verified license / repository usage terms. |
| `primary_doi` | `str \| null` | No | Verified peer-reviewed DOI (never fabricated). |
| `pubmed_ids` | `list[str]` | No | Verified PubMed IDs. |
| `ingestion_status` | `enum` | Yes | `AUDITED_NOT_DOWNLOADED`, `DOWNLOADED_RAW`, `PREPROCESSED`, `REJECTED_OUT_OF_SCOPE`. |
| `is_synthetic` | `bool` | Yes | Must be `false` for real studies, `true` for software test fixtures. |
| `audit_notes` | `str` | Yes | Explicit methodological caveats, overlap warnings, and limitations. |

---

## 3. Harmonized Sample Metadata Schema (`SampleRecord`)

Validated by `nephrogen.ingestion.schemas.SampleRecord`.

| Field | Type | Required | Constraints / Allowed Values |
| :--- | :--- | :--- | :--- |
| `sample_id` | `str` | Yes | Unique sample key (e.g., `GSM...` or `SYNTH_S001`). |
| `dataset_id` | `str` | Yes | Foreign key referencing `DatasetProvenance.dataset_id`. |
| `subject_id` | `str` | Yes | Opaque patient/donor identifier for grouped cross-validation (`train ∩ test == ∅`). Must be `"UNKNOWN_POOLED"` if donor identity cannot be resolved. |
| `biopsy_event_id` | `str \| null` | No | Optional event key linking paired assays from the exact same biopsy. |
| `center_id` | `str \| null` | No | Study site/center code for leave-one-center-out evaluation and batch auditing. |
| `compartment` | `enum` | Yes | `kidney_allograft_biopsy`, `native_kidney_biopsy`, `peripheral_blood_pbmc`, `urine_sediment`, `synthetic`. |
| `modality` | `enum` | Yes | Matches `DatasetProvenance.modality`. |
| `phenotype_label` | `enum` | Yes | Harmonized high-level label: `no_rejection_stable`, `tcmr`, `abmr`, `mixed_rejection`, `borderline_suspicious`, `graft_dysfunction_unspecified`, `operational_tolerance`, `native_control`, `unlabeled`. |
| `histology_label` | `str \| null` | No | Raw reported histological category (e.g., Banff category) if publicly available. |
| `molecular_label` | `str \| null` | No | Raw reported molecular archetype/category if publicly available. |
| `discordance_flag` | `enum` | Yes | `concordant`, `discordant`, `not_applicable`, `unknown`. |
| `time_post_transplant_days` | `float \| null` | No | Non-negative days post-transplant if available in public metadata. |
| `batch_id` | `str \| null` | No | Sequencing run, array batch, or processing wave identifier. |
| `is_synthetic` | `bool` | Yes | Explicitly distinguishes synthetic test samples from real samples. |

---

## 4. Molecular & Cellular Representation Contracts

### 4.1 Bulk Molecular Expression Matrix (`MolecularMatrix`)
- **Orientation:** `samples × features` (`N × G`), indexed by `sample_id` and HGNC gene symbol (uppercase, deduplicated via documented aggregation policy).
- **Values:** Finite floating-point values (`float32` / `float64`); no `NaN` or `±Inf` permitted post-QC.
- **Provenance Metadata Attached:** `dataset_id`, `normalization_method`, `feature_namespace` (`HGNC_SYMBOL` or `SYNTH_GENE`), `is_synthetic`, `sha256_digest`.

### 4.2 Cellular State Profile (`CellularStateMatrix`)
- **Single-Cell Reference Format:** Sparse CSR matrix (`scipy.sparse.csr_matrix` / `AnnData` `.h5ad` backed mode) to respect local 14 GB RAM envelopes.
- **Derived Bulk Deconvolution / Cellular Profile Format:** `samples × cell_states` (`N × K`), where each column represents either a non-negative cellular proportion (`[0, 1]`, optionally simplex-normalized) or a standardized cellular-state gene-module enrichment score.

### 4.3 Validation Split Manifest (`SplitManifest`)
- Records exact fold assignments (`fold_id`, `split_role ∈ {train, validation, calibration, test}`), `group_key` (`subject_id` or `center_id`), `random_seed`, and an automated **leakage audit certificate** confirming zero subject overlap across splits.
