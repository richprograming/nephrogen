<p align="center">
  <img src="docs/brand/nephrogen-github-banner.png" alt="NEPHROGEN — Computational Medicine Research Platform for Kidney Allograft Immunobiology" width="100%" />
</p>

<p align="center">
  <img src="https://img.shields.io/badge/Python-3.11-3776AB?style=flat-square&logo=python&logoColor=white" alt="Python 3.11" />
  <img src="https://img.shields.io/badge/FastAPI-Read--Only_API-009688?style=flat-square&logo=fastapi&logoColor=white" alt="FastAPI" />
  <img src="https://img.shields.io/badge/Next.js_15-Plotly_Explorer-0B1120?style=flat-square&logo=nextdotjs&logoColor=white" alt="Next.js" />
  <img src="https://img.shields.io/badge/Mypy-strict_0_errors-22D3EE?style=flat-square" alt="Mypy strict" />
  <img src="https://img.shields.io/badge/Pytest-31_passed-10B981?style=flat-square" alt="Pytest 31 passed" />
  <img src="https://img.shields.io/badge/License-MIT-64748B?style=flat-square" alt="MIT License" />
  <img src="https://img.shields.io/badge/Scope-Retrospective_Research_Only-F59E0B?style=flat-square" alt="Non-Clinical Research" />
</p>

# NEPHROGEN

**Computational Medicine Research Platform for Kidney Allograft Immunobiology**

> **Research Notice:** NEPHROGEN is strictly a retrospective computational biology research platform. It is **not** a clinical diagnostic device, clinical decision support tool, or medical product. No outputs from this repository may be used for patient diagnosis or clinical management.

---

## 1. Scientific Objective

> *"Scientific research is the product. Software is the instrument."*

NEPHROGEN investigates whether integrating **bulk kidney allograft transcriptomics**, **single-cell–derived cellular state priors** (via sparse reference deconvolution and pathway projection), and available **histological/clinical annotations** improves the computational characterization, probability calibration, and uncertainty stratification of kidney allograft dysfunction—specifically focusing on **diagnostically or biologically discordant phenotypes**.

Rather than competing with mature single-modality rejection classifiers (such as MMDx or continuous Banff histological indices), NEPHROGEN targets three documented open questions detailed in [`docs/SCIENTIFIC_FOUNDATION.md`](docs/SCIENTIFIC_FOUNDATION.md):
1. **Discordant-Case Decomposition:** Explaining histology–molecular and archetype-boundary discordance via inferred intragraft cellular states.
2. **Uncertainty & Calibration:** Evaluating whether prior-mediated representations improve Brier score, Expected Calibration Error (ECE), and split-conformal ambiguity detection on mixed/borderline biopsies.
3. **Cross-Compartment Transferability:** Testing which immune axes are conserved between allograft tissue and peripheral blood mononuclear cells (PBMCs) versus parenchymal/fibrotic remodeling axes that remain graft-specific.

---

## 2. Current Development Status — Milestone 03 Complete (Stages 0–4 Verified)

| Deliverable | Status | Location |
| :--- | :--- | :--- |
| Scientific Review, Competing Hypotheses & Study Protocol | **Completed (v0.1)** | [`docs/SCIENTIFIC_FOUNDATION.md`](docs/SCIENTIFIC_FOUNDATION.md) |
| Verified NCBI GEO Dataset Provenance Registry | **Updated (v0.2)** | [`data/metadata/dataset_registry.yaml`](data/metadata/dataset_registry.yaml) |
| Stage 0 Real GEO Series Matrix & Platform Overlap Audit (`GSE98320`, `GSE129166`) | **Completed** | [`docs/STAGE0_METADATA_AUDIT.md`](docs/STAGE0_METADATA_AUDIT.md) |
| Stage 1 Real Unimodal Baselines & Cross-Platform Validation (`GSE98320` → `GSE129166`) | **Completed** | [`docs/STAGE1_BASELINE_RESULTS.md`](docs/STAGE1_BASELINE_RESULTS.md) |
| Stage 2 Sparse scRNA-seq Reference (`GSE151671`), Deconvolution & H0/H1/H2 Ablations | **Completed** | [`docs/STAGE2_DECONVOLUTION_RESULTS.md`](docs/STAGE2_DECONVOLUTION_RESULTS.md) |
| Stage 3 PBMC Cross-Compartment Validation (`GSE298312`, `GSE224445` — Hypothesis H3) | **Completed** | [`docs/STAGE3_CROSS_COMPARTMENT_H3.md`](docs/STAGE3_CROSS_COMPARTMENT_H3.md) |
| Stage 4 Read-Only FastAPI Service + Next.js/Plotly Scientific Explorer | **Completed (v0.4)** | `src/nephrogen/api/`, [`frontend/`](frontend/) |
| IMRaD Scientific Manuscript Draft (Consolidating Stages 0–3) | **Completed (v0.4)** | [`docs/MANUSCRIPT_DRAFT.md`](docs/MANUSCRIPT_DRAFT.md) |
| Canonical Data Dictionary & Anti-PHI Schema | **Completed** | [`docs/DATA_DICTIONARY.md`](docs/DATA_DICTIONARY.md) |
| System Architecture & Local Hardware Sizing | **Completed** | [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) |
| Modular Python Core & Automated Test Suite | **Completed (31 Tests)** | `src/nephrogen/`, `tests/` |

### Critical Findings from the Pre-Ingestion Dataset Audit
Direct verification against official NCBI GEO E-utilities (`2026-11-24`) surfaced essential scientific constraints before writing any modeling code:
- **`GSE98320`** (`GPL15207`, 1,208 biopsies, ~1,045 patients, 13 centers; Reeve et al., *JCI Insight* 2017): Primary bulk allograft discovery cohort; repeat biopsies require strict patient-level grouped cross-validation.
- **`GSE224445`** (`GPL20795`, 4 multiplexed GSMs / 12 KTRs; *HLA* 2023, DOI `10.1111/tan.15061`): **Verified as targeted 399-gene PBMC scRNA-seq + 20-antibody surface sequencing — NOT spatial transcriptomics.** Restricted to secondary PBMC immune validation.
- **`GSE151671`** (`GPL16791`, 3 GSMs; Suryawanshi et al., *PLOS ONE* 2022): Pilot 10x human native/allograft kidney scRNA-seq reference; small donor count requires additional audited kidney atlases in Milestone 02.
- **`GSE298312`** (`GPL18573`, 2 pooled GSMs / 20 KTRs; Liu et al., *Front Genet* 2025): Pooled PBMC scRNA-seq (stable vs. graft dysfunction); pooled structure prohibits patient-level CV without verified donor demultiplexing.
- **No Unpaired Concatenation:** None of these cohorts are patient-paired across modalities. NEPHROGEN enforces programmatic guardrails (`verify_direct_pairing_allowed`) preventing naive cross-cohort sample concatenation.

---

## 3. Repository Structure

```text
nephrogen/
├── docs/
│   ├── SCIENTIFIC_FOUNDATION.md   # Literature review, hypotheses, audit, SAP & validation plan
│   ├── DATA_DICTIONARY.md         # Canonical schemas & anti-PHI governance
│   └── ARCHITECTURE.md            # Layered architecture & local CPU hardware sizing
├── data/
│   ├── metadata/
│   │   └── dataset_registry.yaml  # Audited provenance registry (pre-ingestion)
│   ├── raw/                       # Gitignored raw cohort storage
│   └── processed/                 # Gitignored validated Parquet/H5AD outputs
├── src/nephrogen/
│   ├── config.py                  # Pydantic study config & deterministic seeding
│   ├── logging_utils.py           # Structured UTC JSON logging
│   ├── ingestion/                 # Provenance schemas, registry & labeled SYNTHETIC fixtures
│   ├── preprocessing/             # Fold-safe QC & normalization (zero train->val leakage)
│   ├── molecular/                 # MolecularMatrix container, gene alignment & pathway scores
│   ├── cellular/                  # Sparse scRNA-seq reference builder & NNLS deconvolution
│   ├── multimodal/                # Pairing guardrails & prior-mediated feature integration
│   ├── validation/                # StratifiedGroupKFold leakage guards, ECE/Brier, conformal sets
│   └── explainability/            # Modality contribution & concordant/discordant summaries
├── tests/                         # Unit & integration tests (SYNTHETIC data only)
├── configs/                       # Reproducible YAML study & hardware configs
├── scripts/                       # Verification & reproducibility CLI entrypoints
├── notebooks/                     # Reserved for post-audit exploratory analyses
├── experiments/                   # Versioned experiment manifests
├── frontend/                      # Reserved for future non-clinical research explorer
├── .github/workflows/ci.yml       # Automated Ruff, Mypy, Pytest & smoke verification
├── Dockerfile
├── docker-compose.yml
└── pyproject.toml
```

---

## 4. Hardware Profile & Quickstart

NEPHROGEN's core package is engineered to run cleanly on a **local CPU workstation** (tested on AMD Ryzen 5 4600G 6C/12T, ~13.89 GB usable RAM, no discrete NVIDIA GPU) by keeping single-cell reference workflows sparse (`scipy.sparse`) and using regularized CPU-efficient statistical pipelines.

### Local Setup (Python 3.11+)
```bash
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\Activate.ps1
# Linux / macOS:
# source .venv/bin/activate

pip install -e ".[dev]"
```

### Run Automated Verification
```bash
# Static checks
ruff check src tests scripts
mypy src/nephrogen

# Unit & integration tests (explicitly labeled SYNTHETIC fixtures only)
pytest

# End-to-end engineering smoke verification
python scripts/verify_foundation.py
```

### Docker Execution
```bash
docker compose run --rm nephrogen-core
```

---

## 5. Explicit Limitations

- **No Real Research Results Yet:** All current test runs use exclusively `SYNTH_`-prefixed synthetic data to validate software contracts and statistical safeguards. No biological claims are made.
- **No Raw Public Datasets Downloaded Yet:** Dataset downloads are gated on Stage 0 Series Matrix metadata verification and explicit provenance approval.
- **No Speculative AI Models or Clinical UI:** Deep multimodal models and interactive visualizations are deferred until rigorous unimodal baselines and ablation benchmarks justify them.
