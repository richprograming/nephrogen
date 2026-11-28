# NEPHROGEN — System & Research Engineering Architecture

**Version:** 0.1.0  
**Design Principle:** *Scientific research is the product; software is the instrument.* Every module enforces schema validation, provenance tracking, zero-leakage experimental splits, and deterministic reproducibility.

---

## 1. High-Level Layered Architecture

```mermaid
flowchart TD
    subgraph DATA["1. Research Data & Provenance Layer"]
        REG["Dataset Provenance Registry\n(data/metadata/dataset_registry.yaml)"]
        RAW["Immutable Raw Data\n(data/raw/ — gitignored)"]
        PROC["Validated Processed Artifacts\n(data/processed/ — Parquet / H5AD)"]
        REG --> RAW --> PROC
    end

    subgraph CORE["2. NEPHROGEN Python Research Core (src/nephrogen/)"]
        ING["ingestion/\nProvenance & Schema Validation"]
        PREP["preprocessing/\nFold-Safe QC & Normalization"]
        MOL["molecular/\nBulk Signatures & Pathway Scoring"]
        CELL["cellular/\nSparse scRNA-seq Priors & Deconvolution"]
        MULTI["multimodal/\nPrior-Mediated Feature Alignment"]
        VAL["validation/\nGrouped CV, Leakage Guards & Uncertainty"]
        EXP["explainability/\nAttribution & Discordance Decomposition"]

        ING --> PREP
        PREP --> MOL
        PREP --> CELL
        MOL --> MULTI
        CELL --> MULTI
        MULTI --> VAL
        VAL --> EXP
    end

    subgraph OBS["3. Experiment Tracking & Reproducibility"]
        CFG["configs/\nYAML Study Protocols"]
        LOG["Structured JSON Logging"]
        EXPDIR["experiments/\nManifests, Seeds & Hashes"]
        CFG --> CORE
        CORE --> LOG
        CORE --> EXPDIR
    end

    subgraph UI["4. Future Research Interface (Deferred to Milestone 03+)"]
        API["FastAPI Read-Only Research API"]
        WEB["Next.js + Plotly/D3 Explorer\n(Non-Clinical Research Only)"]
        EXPDIR -.-> API -.-> WEB
    end

    PROC --> ING
```

---

## 2. Local Workstation Hardware Sizing & Compute Strategy

Audited primary development workstation (`2026-11-24`):
- **CPU:** AMD Ryzen 5 4600G (6 physical cores / 12 logical threads)
- **Usable System RAM:** ~13.89 GB (16 GB physical minus ~2 GB reserved for integrated GPU)
- **GPU:** AMD Radeon Integrated Graphics (2 GB shared VRAM — **no discrete NVIDIA CUDA GPU**)
- **Available Runtime Tooling:** Python 3.11.9, Docker 29.8.2, Node.js v22.19.0, Git

### Architectural Consequences of Hardware Envelope
To ensure NEPHROGEN runs reliably on this machine without out-of-memory (OOM) failures or unusable training times:

1. **Sparse & Columnar Memory Discipline:**
   - Single-cell count matrices MUST remain in `scipy.sparse.csr_matrix` / `AnnData` backed (`backed="r"`) format. Converting a 50,000-cell × 25,000-gene matrix to dense `float64` requires ~10 GB RAM and will crash a 14 GB system; sparse `float32` representation reduces memory footprint by 15–30×.
   - Bulk microarray matrices (`GSE98320`: 1,208 × ~20,000 genes) occupy ~96 MB as `float32` and fit comfortably in local RAM.
2. **CPU-First Statistical & Classical ML Core (Milestones 01–02):**
   - Local experimentation prioritizes fast, interpretable, high-rigor statistical and tabular models (`scikit-learn`, `scipy`, `statsmodels`, regularized ElasticNet, NNLS deconvolution, NMF/PCA latent projections, gradient boosting, conformal calibration) parallelized across 4–6 CPU workers (`n_jobs=4` default to preserve OS responsiveness).
3. **Deferred / Offloaded Deep Learning Profile (Milestone 03+):**
   - PyTorch is listed as an optional dependency group (`pip install -e ".[deep]"`). Any heavy neural architecture (e.g., scVI / multimodal variational autoencoders) is architected behind clean interfaces so it can be developed and unit-tested locally on tiny synthetic tensors while executing full-scale training on external GPU compute (cloud/HPC) only if simpler baselines are empirically justified to be insufficient.

---

## 3. Module Responsibilities (`src/nephrogen/`)

| Package | Scientific & Engineering Responsibility | Explicit Non-Goals (Milestone 01) |
| :--- | :--- | :--- |
| `nephrogen.config` | Strongly typed YAML/Pydantic experiment configuration, deterministic seed management, hardware resource guardrails (`max_workers`, memory budgets). | No hardcoded file paths or secrets. |
| `nephrogen.logging_utils` | Structured JSON logging with UTC timestamps, run IDs, and event payloads for reproducible audit trails. | No patient-identifiable data in log streams. |
| `nephrogen.ingestion` | Provenance registry loading/validation (`dataset_registry.yaml`), strict schema checks (`DatasetProvenance`, `SampleRecord`), cohort compatibility guardrails, and synthetic fixture generation explicitly tagged `SYNTHETIC`. | No automatic scraping or downloading of GEO data without prior audited registry entries. |
| `nephrogen.preprocessing` | Fold-safe QC filters (missingness, variance, finite checks) and fit/transform normalization pipelines (`StandardScaler`, rank/z-score gene normalization) designed to prevent train→test leakage. | Never fit transformers on combined train+test data. |
| `nephrogen.molecular` | Bulk transcriptomic expression container (`MolecularMatrix`), gene-signature scoring (e.g., standardized mean z-score / pathway activity), and gene-namespace alignment across platforms. | No speculative deep diagnostic models. |
| `nephrogen.cellular` | Sparse cellular-state reference signatures and regularized non-negative least squares (`NNLS`) bulk deconvolution interface to project bulk biopsies onto single-cell kidney/immune states. | No dense full-atlas in-memory conversion. |
| `nephrogen.multimodal` | Explicit pairing auditor (`verify_pairing_compatibility`) and prior-mediated feature integration (combining bulk molecular representations with deconvolved cellular-state priors while rejecting invalid unpaired sample joins). | Strictly forbids naive concatenation of unpaired patient cohorts. |
| `nephrogen.validation` | Patient-level and center-level `StratifiedGroupKFold` splitting, automated zero-leakage assertion guards, calibration metrics (Brier score, ECE), and split-conformal uncertainty set scoring. | No clinical threshold claims or unvalidated AUC marketing. |
| `nephrogen.explainability` | Deterministic feature attribution interfaces, modality contribution summaries, and concordant-vs-discordant error/uncertainty decomposition reports. | No black-box clinical narratives. |

---

## 4. Reproducibility & Verification Controls

- **Configuration as Code:** All experiments run from versioned YAML files under `configs/` specifying dataset IDs, feature modes, CV grouping keys, and integer random seeds.
- **Deterministic Seeding:** Single utility (`set_global_seed`) controls Python `random` and NumPy RNG instances.
- **Automated Quality Gates (`.github/workflows/ci.yml`):**
  - Runs on every push/pull request on Python 3.11.
  - Executes `pytest` unit & integration tests (all strictly using labeled `SYNTHETIC` fixtures).
  - Enforces static linting (`ruff`) and type checking (`mypy`).
- **Containerization (`Dockerfile`, `docker-compose.yml`):**
  - Reproducible CPU research container (`python:3.11-slim`) plus optional PostgreSQL metadata/experiment store service configured for local development without exposing clinical endpoints.

---

## 5. Frontend & API Boundary

The `frontend/` directory is intentionally kept as a documented placeholder during Milestone 01. In accordance with NEPHROGEN's core rule (*no fake medical diagnostic interface*), UI development will begin only after:
1. Stage 0 real-dataset metadata audits are completed,
2. Stage 1 unimodal baselines and Stage 2 deconvolution ablations are reproducibly evaluated under patient-grouped and external validation, and
3. Any interactive visualization strictly presents **retrospective research exploratory outputs** (molecular maps, calibration curves, uncertainty distributions, ablation tables) with explicit non-clinical disclaimers.
