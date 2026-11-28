# NEPHROGEN — Stage 1 Unimodal Baselines & Cross-Platform Validation Results

**Experiment ID:** `stage1_unimodal_baselines_v0_2`  
**Executed:** 2026-11-25 UTC (`random_seed = 42`, `is_synthetic = false`)  
**Machine-Readable Artifact:** `experiments/stage1_baselines_v0_2/results.json`  
**Scope Notice:** Retrospective computational biology benchmark only. Not validated or intended for clinical diagnosis or patient management.

---

## 1. Experimental Setup & Safeguards

- **Discovery Cohort:** `GSE98320` (`GPL15207`, `n = 1,208` kidney allograft biopsies) evaluated via 5-fold stratified **biopsy-level** CV (explicit caveat: public GEO metadata lacks `patient_id`; ~13.5% repeat biopsies reported in Reeve et al., 2017).
- **External Tissue Validation Cohort:** `GSE129166` `kidney allograft biopsy` subset (`GPL570`, `n = 95`; 22 ABMR+, 35 Any Rejection/Borderline).
- **External Cross-Compartment Transfer Cohort:** `GSE129166` `BLOOD` subset (`GPL570`, `n = 117`; 30 ABMR+, 47 Any Rejection/Borderline).
- **Feature Space:** Exact unambiguous HGNC gene intersection across `GPL15207` and `GPL570` (**17,115 genes**, log2 probe-mean collapse, 0 missing cells).
- **Zero-Leakage Discipline:** All preprocessing, variance selection (`top-K`), scaling, and conformal thresholds were fit strictly inside training folds (or strictly on `GSE98320` prior to external evaluation). `GSE98320` molecular archetype clusters (`archetype cluster`) were **never** used as features or training labels; they were reserved exclusively for post-hoc concordant vs. discordant stratification.
- **Uncertainty:** 95% confidence intervals computed via 1,000 stratified non-parametric bootstrap resamples; conformal sets calibrated at $\alpha = 0.10$ (target 90% coverage).

---

## 2. Covariate Shift Audit (`GPL15207` → `GPL570`)

| Normalization Strategy | `GSE98320` vs. `GSE129166_BIOPSY` (Adversarial AUROC) | `GSE98320` vs. `GSE129166_BLOOD` (Adversarial AUROC) |
| :--- | ---: | ---: |
| `train_gene_zscore` | **1.0000** | **1.0000** |
| `sample_then_gene_zscore` | **1.0000** | **1.0000** |

**Interpretation:** Probe-design and array-generation differences between Affymetrix PrimeView (`GPL15207`) and HG-U133 Plus 2.0 (`GPL570`) create near-complete domain separability even after sample-wise standardization. Consequently, **calibration stability under platform shift** must be evaluated alongside rank discrimination (AUROC/PR-AUC).

---

## 3. Endpoint A — Histological ABMR vs. Rest (`abmr_vs_rest`)

- **GSE98320 prevalence:** `256 / 1,208` (`21.2%`; `d96 ∈ {ABMR, Mixed}`).
- **GSE129166 Biopsy prevalence:** `22 / 95` (`23.2%`).
- **GSE129166 Blood prevalence:** `30 / 117` (`25.6%`).

### 3.1 Discrimination, Calibration & External Generalization

| Model Family & Normalization | Internal OOF AUROC (95% CI) | Internal Brier / ECE | External Biopsy AUROC (95% CI) | External Biopsy PR-AUC | External Biopsy Brier / ECE | External Biopsy Bal. Acc. | External Biopsy Conformal Cov. | External **Blood** AUROC (95% CI) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `L2 Logistic (17,115 genes)` + `train_gene_zscore` | 0.8579 (0.831–0.881) | 0.1238 / 0.0854 | **0.9857** (0.963–0.999) | 0.9510 | 0.4769 / 0.4967 | 0.6233 | 0.5789 | 0.5180 (0.409–0.637) |
| `L2 Logistic (17,115 genes)` + `sample_then_gene_zscore` | 0.8577 (0.831–0.882) | 0.1238 / 0.0862 | 0.9832 (0.958–0.999) | 0.9407 | 0.2791 / 0.2320 | 0.7534 | 0.8000 | 0.5280 (0.418–0.648) |
| `ElasticNet (top-2000)` + `sample_then_gene_zscore` | **0.8669** (0.840–0.893) | 0.1237 / 0.0386 | 0.9851 (0.963–1.000) | **0.9601** | 0.6847 / 0.7150 | 0.5068 | 0.2526 | 0.5249 (0.403–0.643) |
| `HistGradientBoosting (top-500)` + `sample_then_gene_zscore` | 0.8552 (0.828–0.881) | **0.1221 / 0.0340** | 0.9626 (0.920–0.991) | 0.8676 | **0.0844 / 0.1438** | **0.8976** | **0.9895** | 0.5307 (0.410–0.656) |

*Note on `ElasticNet (saga)`: reached `max_iter=600` with `ConvergenceWarning`; `max_iter` has been increased in code for subsequent stages.*

---

## 4. Endpoint B — Any Histological Rejection / Borderline vs. No Rejection (`any_rejection_vs_no_rejection`)

- **GSE98320 prevalence:** `476 / 1,208` (`39.4%`; `d96 ∈ {ABMR, TCMR, Mixed, Bord., ABMRsusp}`).
- **GSE129166 Biopsy prevalence:** `35 / 95` (`36.8%`).
- **GSE129166 Blood prevalence:** `47 / 117` (`40.2%`).

| Model Family & Normalization | Internal OOF AUROC (95% CI) | Internal Brier / ECE | External Biopsy AUROC (95% CI) | External Biopsy PR-AUC | External Biopsy Brier / ECE | External Biopsy Bal. Acc. | External Biopsy Conformal Cov. | External **Blood** AUROC (95% CI) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `L2 Logistic (17,115 genes)` + `train_gene_zscore` | 0.8035 (0.778–0.827) | 0.1956 / 0.1380 | 0.8300 (0.740–0.909) | **0.8077** | 0.3673 / 0.3679 | 0.5000 | 0.6316 | 0.5778 (0.466–0.678) |
| `L2 Logistic (17,115 genes)` + `sample_then_gene_zscore` | 0.8028 (0.777–0.826) | 0.1967 / 0.1398 | 0.8171 (0.728–0.897) | 0.7907 | 0.3676 / 0.3680 | 0.5000 | 0.6316 | 0.5824 (0.473–0.681) |
| `ElasticNet (top-2000)` + `sample_then_gene_zscore` | 0.8025 (0.777–0.825) | 0.1842 / 0.0766 | 0.7952 (0.688–0.885) | 0.7621 | 0.3094 / 0.3045 | 0.6262 | 0.8316 | 0.5277 (0.412–0.636) |
| `HistGradientBoosting (top-500)` + `sample_then_gene_zscore` | **0.8103** (0.785–0.834) | **0.1757 / 0.0525** | **0.8805** (0.807–0.939) | 0.7876 | **0.1370 / 0.0605** | **0.7869** | **0.9368** | **0.6173** (0.509–0.724) |

---

## 5. Key Scientific Findings Directly Informing Stage 2

### Finding 1 — Severe Calibration Collapse of Linear Models Under Platform Shift (Hidden by AUROC Alone)
While linear classifiers (`L2 Logistic`, `ElasticNet`) achieved near-ceiling external rank discrimination on `GSE129166_BIOPSY` ABMR (**AUROC = 0.983–0.986**), their probability calibration degraded severely under `GPL15207 → GPL570` shift (**Brier = 0.477–0.685**, **ECE = 0.497–0.715**, conformal coverage dropping from 90.2% to 25.3%–57.9%).
- Sample-wise Z-scoring (`sample_then_gene_zscore`) cut L2 external Brier error nearly in half (`0.4769 → 0.2791`) and improved balanced accuracy (`0.623 → 0.753`) without touching external population statistics.
- **Tree-based `HistGradientBoosting` (top-500)** preserved strong calibration across platforms (**ABMR Brier = 0.0844, Bal. Acc. = 0.8976, Coverage = 98.95%**; **Any Rejection AUROC = 0.8805, Brier = 0.1370, ECE = 0.0605, Coverage = 93.68%**), likely because split thresholds on sample-standardized features are far less sensitive to residual linear probe-offset drift than dot-product logits.

### Finding 2 — Histology–Molecular Discordance Drives Almost All Internal Error & Uncertainty
Stratifying `GSE98320` OOF predictions by histology–molecular concordance reveals a stark biological split:

| Endpoint (`HistGradientBoosting` OOF) | Stratum (`n`) | Accuracy | AUROC | Brier Score | Mean Entropy | Conformal Ambiguity Rate (`{0, 1}`) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `abmr_vs_rest` | **Concordant (`n = 981`)** | **91.95%** | **0.9560** | **0.0631** | 0.2976 | 14.68% |
| `abmr_vs_rest` | **Discordant (`n = 227`)** | **46.26%** | **0.3389** | **0.3771** | **0.4659** | **29.96%** |
| `any_rejection` | **Concordant (`n = 902`)** | **89.36%** | **0.9587** | **0.0852** | 0.4195 | 31.15% |
| `any_rejection` | **Discordant (`n = 306`)** | **30.07%** | **0.2337** | **0.4424** | **0.5334** | **57.84%** |

**Interpretation:** Even when trained exclusively on histological labels (`d96`), transcriptomic models systematically follow the latent molecular biology rather than discordant histological labels (explaining AUROC < 0.40 inside the discordant stratum), while conformal ambiguity rates roughly **double** in discordant biopsies (`14.7% → 30.0%` for ABMR; `31.2% → 57.8%` for Any Rejection). This directly motivates Stage 2: using single-cell kidney allograft cellular-state deconvolution to biologically decompose these 227–306 discordant biopsies.

### Finding 3 — Quantitative Proof of BK Polyomavirus Confounding (`n = 37`)
- On **`abmr_vs_rest`**, false-positive rate in BK nephropathy is low (**2.7%–5.4%**), consistent with BK not inducing microvascular/endothelial ABMR biology.
- On **`any_rejection_vs_no_rejection`**, false-positive rate in BK nephropathy rises sharply to **24.3% (L2)**, **35.1% (ElasticNet)**, and **56.8% (HGB)** — empirically demonstrating that generic bulk rejection classifiers conflate BK viral tubulointerstitial inflammation with T-cell–mediated rejection.

### Finding 4 — Direct Empirical Support for Hypothesis H3 (Tissue vs. Peripheral Blood Divergence)
On the **exact same platform (`GPL570`) and clinical cohort (`GSE129166`)**, tissue-trained models transfer strongly to external kidney biopsies (`ABMR AUROC = 0.963–0.986`, `Any Rejection AUROC = 0.881`) but collapse to near-chance in peripheral blood (`ABMR Blood AUROC = 0.518–0.531`, 95% CI spanning `0.50`; `Any Rejection Blood AUROC = 0.528–0.617`). Intragraft ABMR transcriptomic signatures do **not** transfer directly to bulk peripheral blood.

---

## 6. Stage 2 Direction (Cellular-State Deconvolution & Mechanistic Discordance Decomposition)

Stage 1 establishes strict unimodal benchmarks that Stage 2 must beat or scientifically illuminate:
1. Audit and ingest `GSE151671` (sparse human kidney allograft scRNA-seq reference) and evaluate whether an additional larger audited human kidney allograft scRNA-seq atlas is required to stabilize deconvolution priors.
2. Project `GSE98320` (`n = 1,208`) and `GSE129166_BIOPSY` (`n = 95`) onto cellular-state proportions (NNLS deconvolution) and B-HOT/pathway gene modules, testing **H1** (improvement in calibration/discordant-case characterization over Stage 1 baselines + matched random-signature negative controls) and **H2** (continuous latent cellular-molecular representation vs. categorical discretization).
3. Test whether specific inferred cellular states (e.g., `FcγRIII+` innate immune cells, infiltrating fibroblasts, cytotoxic T cells, endothelial activation) distinguish (a) **histology-negative / molecular-positive subclinical rejection**, (b) **histology-positive / molecular-negative discordant biopsies**, and (c) **BK nephropathy vs. true TCMR**.
