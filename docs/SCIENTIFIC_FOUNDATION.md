# NEPHROGEN — Scientific Foundation & Retrospective Study Protocol

**Version:** 0.1.0-draft  
**Status:** Pre-ingestion scientific specification (no external datasets downloaded or models trained yet)  
**Research Domain:** Computational Medicine / Kidney Allograft Immunobiology  
**Scope Notice:** NEPHROGEN is a strictly retrospective computational biology research platform. It is **not** a clinical diagnostic device, clinical decision support system, or medical product, and must not be used for patient diagnosis or treatment decisions.

---

## 1. Abstract

Kidney allograft survival remains constrained by heterogeneous immune-mediated and non-immune injury processes whose biological continuum is imperfectly captured by categorical histopathological scoring systems. While established molecular diagnostic platforms (e.g., microarray-based archetypal classifiers and targeted transcript panels) and recent large-scale continuous histological indices have substantially advanced rejection phenotyping, clinically consequential discordance persists between histological Banff lesions, bulk tissue gene expression, cellular state composition, and peripheral blood immune signatures.

NEPHROGEN proposes a reproducible, retrospective computational research framework to test whether integrating bulk allograft transcriptomics, single-cell cellular state priors (via reference-based deconvolution and gene-module projection), and available histological/clinical annotations improves the characterization of kidney allograft dysfunction—specifically targeting diagnostically or biologically discordant phenotypes. Crucially, an initial audit of four candidate public Gene Expression Omnibus (GEO) datasets (`GSE98320`, `GSE224445`, `GSE151671`, and `GSE298312`) revealed critical structural constraints: **none of these cohorts are patient-paired across modalities**, `GSE224445` is a targeted 399-gene peripheral blood mononuclear cell (PBMC) scRNA-seq + antibody-sequencing study rather than spatial transcriptomics, and both PBMC single-cell series contain pooled/multiplexed GEO sample records. Accordingly, this protocol explicitly rejects naive cross-dataset concatenation and instead formalizes four falsifiable competing hypotheses, a strict zero-leakage validation framework, and a staged retrospective study design anchored in verifiable public evidence.

---

## 2. Background

### 2.1 Established Clinical and Pathological Context
Chronic and acute allograft dysfunction represent the principal barriers to long-term kidney transplant survival. Conventional evaluation relies on percutaneous allograft biopsy graded under the **Banff Classification for Allograft Pathology**, which categorizes lesions into phenotypes such as T-cell–mediated rejection (TCMR), active or chronic active antibody-mediated rejection (ABMR), borderline/suspicious changes, microvascular inflammation (MVI), and interstitial fibrosis and tubular atrophy (IFTA) (Naesens et al., 2024).

Established limitations of conventional categorical histopathology include:
1. **Inter-observer variability and sampling noise**, particularly in borderline and microvascular lesions.
2. **Artificial threshold effects**, whereby continuous biological injury processes are binarized into discrete diagnostic categories (Vaulet et al., 2025).
3. **Diagnostic discordance**, including histology-negative/molecular-positive rejection, DSA-negative MVI, and persistent subclinical molecular inflammation following antirejection therapy (Reeve et al., 2017; Naesens et al., 2024; Weidmann et al., 2025).

### 2.2 Epistemic Boundaries of This Document
To maintain international computational biology standards, every claim in this document is categorized into one of three epistemic tiers:
- **[Established Evidence]:** Results directly supported by peer-reviewed publications or verified official repository metadata.
- **[Hypothesis]:** Testable scientific claims not yet validated by NEPHROGEN experiments.
- **[Engineering / Methodological Proposal]:** Experimental designs, modeling choices, and software safeguards proposed to test the hypotheses rigorously.

---

## 3. Literature Review & Competing Methods

### 3.1 Bulk Molecular Diagnostics and Archetypal Phenotyping [Established Evidence]
- **Molecular Microscope Diagnostic System (MMDx):** Reeve et al. (2017; *JCI Insight*, DOI: `10.1172/jci.insight.94197`) analyzed **1,208 prospectively collected kidney transplant biopsies across 13 centers** (`GSE98320`) using Affymetrix PrimeView microarrays (`GPL15207`) and archetypal analysis derived from cross-validated classifier ensembles. They identified six molecular archetypes (no rejection, TCMR, early-stage ABMR, fully-developed ABMR, late-stage ABMR, and mixed rejection) and reported **32% disagreement** between molecular archetypes and conventional histologic Banff diagnoses, with molecular archetype scores showing stronger association with graft survival than histology alone.
- **Banff Human Organ Transplant (B-HOT) Panel:** Mengel et al. (2020; *Am J Transplant*, DOI: `10.1111/ajt.16059`) established a consensus 770-gene targeted expression panel (NanoString nCounter) covering rejection, injury, innate/adaptive immune cell abundance, and viral infection pathways to facilitate multicenter reproducibility.
- **Banff 2022 Reappraisal:** Naesens et al. (2024; *Am J Transplant*, DOI: `10.1016/j.ajt.2023.10.016`) formally reappraised microvascular inflammation (including DSA-negative MVI / probable AMR) and refined the role of biopsy-based transcript diagnostics, emphasizing that molecular tests require rigorous cross-platform standardization and clinical-context integration.

### 3.2 Continuous Histological Indices and Longitudinal Monitoring [Established Evidence]
- **Continuous Rejection Indices (19,500 Biopsies):** Vaulet et al. (2025; *Nature Communications*, 16:10417, DOI: `10.1038/s41467-025-65153-9`) analyzed **19,500 biopsies from 8,873 patients across 10 international centers**, introducing four continuous histological indices (AMR/MVI, TCMR/tubulointerstitial inflammation, overall activity, and chronicity). These continuous indices achieved AUCs of 0.95–0.99 against categorical diagnoses and independently predicted graft failure within existing categorical strata.
- **Repeated Biopsy Transcriptomics:** Weidmann et al. (2025; *Kidney International Reports*, DOI: `10.1016/j.ekir.2025.04.043`) examined **80 serial kidney allograft biopsy series** (2018–2025) assessed by both Banff histology and MMDx. Among initially histologically "rejection-free" biopsies, 36% developed subsequent histological rejection at follow-up (median 9 months), and baseline molecular scores helped stratify future rejection risk. Treated molecular TCMR generally declined, whereas molecular AMR often persisted despite therapy.

### 3.3 Single-Cell and Spatial Resolution of Allograft Biology [Established Evidence]
- **Single-Cell Allograft Fibrosis & Microenvironment:** Suryawanshi et al. (2022; *PLOS ONE*, DOI: `10.1371/journal.pone.0267704`, `GSE151671`) profiled human native and transplanted kidney biopsies by 10x scRNA-seq, leveraging donor-recipient sex mismatch to demonstrate that recipient-derived infiltrating fibroblasts constitute over half of fibroblasts in severe fibrotic allografts alongside persistent cytotoxic T cells and activated endothelium.
- **Spatial & Transcriptional Profiling of Innate Immunity:** Lamarthée et al. (2023; *Nature Communications*, DOI: `10.1038/s41467-023-39859-7`) combined single-cell and spatial transcriptomics in human kidney allografts, identifying `FcγRIII+` (CD16+) NK cells and monocytes/macrophages as central drivers of microvascular inflammation and rejection.
- **Peripheral Blood Immune Landscapes:**
  - **Operational Tolerance (scRNA-seq + AbSeq):** A 2023 study in *HLA* (PMID: `37038287`, DOI: `10.1111/tan.15061`, `GSE224445`) used a 399-gene immune panel plus 20 surface antibodies on PBMCs from 12 kidney transplant recipients (operational tolerance, stable function, biopsy-proven rejection), reporting elevated immature B cells and `CCR6+` Tregs in operational tolerance.
  - **T-Cell Stemness & Th17 Axis in Dysfunction:** Liu et al. (2025; *Frontiers in Genetics*, DOI: `10.3389/fgene.2025.1588941`, `GSE298312`) profiled PBMCs from stable (`n=10`) vs. biopsy-proven graft dysfunction (`n=10`) recipients via 10x 3' v3 scRNA-seq, implicating reduced T-cell stemness and Th17 expansion in graft dysfunction.

### 3.4 Methodological Weaknesses in Existing Literature
1. **Unimodal Silos:** Large histological cohorts (Vaulet et al., 2025) lack paired genome-wide molecular profiles on all biopsies; large bulk transcriptomic cohorts (`GSE98320`) lack single-cell and spatial resolution; single-cell studies (`GSE151671`, `GSE224445`, `GSE298312`) have very small patient counts (`n = 3` to `20`) and cannot independently support high-dimensional clinical outcome modeling.
2. **Discordant-Case Under-Characterization:** The ~32% discrepancy between Banff histology and bulk molecular archetypes (Reeve et al., 2017) is frequently treated as labeling noise rather than decomposed into distinct biological mechanisms (e.g., parenchymal injury, subthreshold innate immune infiltration, or fibrotic remodeling).
3. **Cross-Cohort Leakage & Center Confounding:** Secondary machine learning papers reusing GEO transplant cohorts frequently pool `GSE98320`, `GSE36059`, and `GSE48581` without auditing overlapping Edmonton/INTERCOM centers or repeat biopsies from the same patient, inflating apparent external validation metrics.
4. **Absence of Calibrated Uncertainty:** Few computational transplant models report well-calibrated epistemic/aleatoric uncertainty or abstention behavior specifically on ambiguous/discordant biopsies.

---

## 4. Research Gap & Potential Original Contribution

Given mature single-modality benchmarks (MMDx for bulk microarray phenotyping; Vaulet et al. 2025 for continuous histology scoring), **NEPHROGEN will NOT attempt to build a generic rejection classifier.**

Instead, the documented research gap lies at the intersection of three open questions:
1. **Mechanistic Decomposition of Discordant Biopsies:** Can cellular-state priors derived from kidney allograft scRNA-seq (`GSE151671` and future audited kidney scRNA-seq atlases) deconvolve bulk biopsy transcriptomes (`GSE98320`) to explain *why* specific biopsies show histology-molecular or archetype-boundary discordance?
2. **Uncertainty-Aware Phenotype Stratification:** Do cellular-state features and pathway-level representations reduce calibration error (Brier score / ECE) and improve ambiguity detection on discordant or mixed-rejection biopsies compared with gene-level bulk models alone?
3. **Biological Conservation vs. Divergence Across Compartments:** Which molecular and cellular signatures of graft dysfunction are conserved between allograft tissue (`GSE98320`, `GSE151671`) and peripheral blood (`GSE224445`, `GSE298312`), and where does peripheral blood fundamentally fail as a proxy for intragraft biology?

*Novelty Discipline:* NEPHROGEN claims **no novelty prior to empirical benchmarking** against documented unimodal baselines (bulk expression ElasticNet/GBDT, Banff/B-HOT gene-set scores, and published archetype structures).

---

## 5. Primary Research Question & Competing Hypotheses

### Primary Research Question
> **RQ1:** In retrospective kidney allograft cohorts, does incorporating single-cell–derived cellular-state representations and pathway priors alongside bulk tissue transcriptomics measurably improve biological characterization, phenotype calibration, and uncertainty stratification—specifically in diagnostically discordant or mixed allograft dysfunction cases—under strict patient-level and cross-cohort validation?

### Competing Hypotheses & Explicit Falsification Criteria

#### **H0 (Null / Sufficiency of Unimodal Bulk Transcriptomics)**
- **Statement [Hypothesis]:** Bulk tissue gene expression features alone (or established targeted panels such as B-HOT gene subsets) capture all predictive and stratifying information available in retrospective bulk cohorts; adding single-cell deconvolution features, cellular-state modules, or cross-compartment PBMC priors adds zero statistically significant improvement in discrimination, calibration, or discordant-case stratification.
- **Falsification Criterion:** Reject H0 only if an integrated representation achieves statistically significant improvement on held-out, patient-grouped and external validation cohorts (two-sided paired bootstrap / DeLong `p < 0.05` after Benjamini-Hochberg FDR correction across endpoints, with non-trivial effect size ΔAUROC ≥ 0.02 or ΔBrier ≤ −0.01 or significantly improved uncertainty-error correlation in discordant strata).

#### **H1 (Cellular-State Deconvolution Improves Discordant-Case Characterization)**
- **Statement [Hypothesis]:** Projecting bulk allograft biopsies (`GSE98320`, external validation `GSE129166`) onto single-cell kidney allograft cellular states (e.g., infiltrating fibroblasts, endothelial activation, cytotoxic T cells, innate immune states from `GSE151671`) improves discrimination and probability calibration specifically within ambiguous/mixed or histology-molecular discordant biopsy strata compared to raw bulk gene-expression baselines.
- **Falsification Criterion:** H1 is **falsified** if (a) deconvolution-augmented models fail to outperform regularized bulk-only baselines (matched for hyperparameter budget and dimensionality) on discordant/mixed strata, OR (b) shuffled/random gene-set projections of matched size produce equivalent gains (ablation failure).

#### **H2 (Continuous Latent Representation Outperforms Categorical Discretization for Ambiguous Cases)**
- **Statement [Hypothesis]:** A regularized continuous latent representation (jointly encoding molecular pathway scores and inferred cellular-state proportions) yields better-calibrated uncertainty estimates and clearer separation of mixed/borderline states than hard-threshold categorical classifiers trained on the same inputs.
- **Falsification Criterion:** H2 is **falsified** if Expected Calibration Error (ECE), Brier score, and selective-prediction risk-coverage curves (AURC) show no improvement over calibrated unimodal categorical baselines across nested CV and external cohorts.

#### **H3 (Peripheral Blood Immune States Reflect Systemic Alloimmune Activation but Not Intragraft Tissue Remodeling)**
- **Statement [Hypothesis]:** Immune-activation signatures extracted from PBMC scRNA-seq cohorts (`GSE224445`, `GSE298312`) exhibit partial positive concordance with intragraft immune-infiltration axes in bulk tissue (`GSE98320`), whereas parenchymal injury and fibrotic remodeling axes show weak or null cross-compartment transferability.
- **Falsification Criterion:** H3 is **falsified** if PBMC-derived signatures either (a) show no above-chance concordance with intragraft immune axes (permutation `p ≥ 0.05`) OR (b) unexpectedly explain parenchymal/fibrotic variance as strongly as kidney-derived cellular priors.

---

## 6. Public Dataset Audit (Verified via NCBI GEO E-utilities & Primary Publications)

> **Audit Date:** 2026-11-24  
> **Audit Method:** Official NCBI GEO E-utilities metadata queries (`esearch`/`esummary` on `gds` and `pubmed`) cross-referenced against primary peer-reviewed publications. **No raw expression matrices have been downloaded or processed.**

### 6.1 Summary Audit Table (Core Candidate Datasets)

| Accession | Verified Title / Primary Paper | Verified Modality & Platform | GEO Sample Count (`GSM`) | Biological Compartment & Phenotypes | Access & Restrictions | Role in NEPHROGEN |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`GSE98320`** | *Assessing rejection-related disease in kidney transplant biopsies based on archetypal analysis of molecular phenotypes* (Reeve et al., *JCI Insight* 2017; PMID `28614805`; DOI `10.1172/jci.insight.94197`) | Bulk mRNA Microarray — Affymetrix PrimeView (`GPL15207`) | **1,208** biopsies (13 centers; NCT01299168) | **Kidney allograft biopsies:** No rejection, TCMR, early/fully-developed/late ABMR, mixed rejection | Public NCBI GEO (de-identified expression & series metadata; full clinical/histological fields require Series Matrix audit before modeling) | **Primary bulk discovery & internal CV cohort** |
| **`GSE224445`** | *Discovery of cellular and genetic signatures of immune tolerance in kidney transplant recipients through single cell RNA sequencing analysis* (*HLA* 2023; PMID `37038287`; DOI `10.1111/tan.15061`) | **Targeted scRNA-seq (399 immune genes) + 20-Ab CITE-seq/AbSeq** (`GPL20795`, Illumina) — **NOT spatial transcriptomics** | **4** GEO samples (representing 12 KTRs: 4 TOT, 4 STA, 4 BPAR; multiplexed) | **Peripheral blood (PBMCs):** Operational tolerance (TOT), stable (STA), biopsy-proven rejection (BPAR) | Public NCBI GEO; verify supplementary files & sample demultiplexing tags before ingestion | **Secondary cross-compartment PBMC immune signature validation ONLY** |
| **`GSE151671`** | *Single Cell Transcriptomics of Human Native Kidney and Kidney Allografts* (Suryawanshi et al., *PLOS ONE* 2022; PMID `35657798`; DOI `10.1371/journal.pone.0267704`) | Whole-transcriptome **scRNA-seq** (10x Genomics; `GPL16791`, Illumina HiSeq 2500) | **3** GEO samples (native kidney + kidney allograft biopsies) | **Kidney tissue (native & allograft):** Transplant glomerulopathy/fibrosis, post-ABMR follow-up, native control | Public NCBI GEO / SRA (`PRJNA636807`); small donor count (`n = 3`) limits population generalizability | **Cellular-state reference pilot for kidney tissue deconvolution** (must be augmented with additional audited kidney scRNA-seq cohorts in Milestone 02) |
| **`GSE298312`** | *Single-cell RNA-seq of peripheral blood mononuclear cells from kidney-transplant recipients with stable renal function versus graft dysfunction* (Liu et al., *Front Genet* 2025; PMID `40584830`, `40734709`; DOI `10.3389/fgene.2025.1588941`) | Whole-transcriptome **scRNA-seq** (10x Genomics 3' v3; `GPL18573`, Illumina NextSeq 500) | **2** GEO samples (**pooled libraries** representing Ctrl `n=10` vs. PTRI `n=10`) | **Peripheral blood (PBMCs):** Stable renal function (Ctrl) vs. biopsy-proven graft dysfunction (PTRI) | Public NCBI GEO; pooled GSM structure prohibits patient-level CV unless per-donor demultiplexing metadata exists | **Cross-compartment PBMC immune state signature extraction ONLY** |

### 6.2 Critical Audit Findings & Corrections
1. **Correction Regarding `GSE224445`:** Earlier project notes tentatively listed `GSE224445` as a spatial transcriptomics dataset. Direct NCBI GEO audit proves `GSE224445` is **targeted PBMC scRNA-seq (399-gene immune panel + 20 surface antibodies)** investigating operational tolerance, **not** kidney tissue spatial transcriptomics. Spatial transcriptomics analysis is therefore **deferred** until a verified human kidney allograft spatial dataset (e.g., datasets linked to Lamarthée et al., 2023, DOI `10.1038/s41467-023-39859-7`, or formally audited GEO Visium/GeoMx/CosMx accessions) passes provenance audit.
2. **Non-Paired Multi-Cohort Reality:** `GSE98320`, `GSE224445`, `GSE151671`, and `GSE298312` come from **different centers, different patients, different timepoints, different biological compartments (tissue vs. blood), and different assay platforms** (Affymetrix PrimeView microarray, 10x whole-transcriptome scRNA-seq, targeted 399-gene scRNA-seq). **They MUST NOT be naively concatenated into a single paired multimodal table.**
3. **Pooled / Small-N Single-Cell Constraints:** `GSE151671` (`n = 3` samples) and `GSE298312` (`2` pooled GSM libraries for 20 donors) suffer from severe pseudoreplication risk if cells are treated as independent observations. Single-cell cohorts must be used strictly as **biological reference atlases / gene-module generators** (with cell-level clustering validated against donor identity where available), never as naive cell-level train/test splits for clinical outcome classifiers.

### 6.3 Audited Candidate External Validation Cohorts (Bulk Tissue)
To enable genuine external validation of models developed on `GSE98320`, three additional public bulk microarray cohorts were audited via NCBI E-utilities:
- **`GSE129166`** (*212 samples*, `GPL570`, PMID `31378695`, 2019 — independent European cohort): **Primary recommended external validation cohort** due to independent clinical centers and platform shift (`GPL15207` → `GPL570`), enabling a true stress test of cross-platform and cross-center generalization.
- **`GSE36059`** (*411 samples*, `GPL570`, PMIDs `23356949`, `24700874`, `25377077`, 2013) and **`GSE48581`** (*306 samples*, `GPL570`, INTERCOM study, PMIDs `23915426`, `25377077`, 2013): **Caution — Potential Sample/Center Overlap.** Both originate from the Alberta/INTERCOM consortium associated with `GSE98320`. Before any use as external validation, sample/patient deduplication and center provenance checks are mandatory; otherwise they risk covert data leakage.

---

## 7. Proposed Retrospective Study Methodology

### 7.1 Staged Experimental Architecture
Because the audited datasets are **unpaired across modalities**, NEPHROGEN implements **biological prior-mediated multimodal integration** rather than naive matrix concatenation:

1. **Stage 0 — Metadata & Provenance Audit (Pre-Modeling Gate):**
   - Inspect GEO Series Matrix metadata (`GSE98320`, `GSE129166`, `GSE151671`, `GSE224445`, `GSE298312`) for available labels, patient/biopsy multiplicity, center IDs, assay batch dates, and gene-symbol mapping overlap.
   - Verify exact label availability (e.g., whether Banff lesion scores, histological diagnosis, and/or molecular archetype scores are publicly present in `GSE98320` sample characteristics) before finalizing endpoint definitions.
2. **Stage 1 — Rigorous Unimodal Baselines (Bulk Tissue):**
   - Harmonize probe-to-HGNC gene mappings (`GPL15207` and `GPL570`) using strict intersecting gene sets computed inside training folds.
   - Train interpretable, CPU-efficient baseline models on `GSE98320`:
     - L1/L2-regularized multinomial logistic regression (ElasticNet) on whole-transcriptome and B-HOT–restricted gene subsets.
     - Gradient-boosted decision trees (LightGBM / HistGradientBoosting) with nested hyperparameter tuning.
     - Unsupervised/semi-supervised archetype or NMF/PCA continuous latent representations.
3. **Stage 2 — Cellular-State Reference & Deconvolution Integration:**
   - Extract quality-controlled cell-type/cell-state gene signatures from `GSE151671` (and subsequently audited larger kidney allograft scRNA-seq atlases) using `Scanpy` / `AnnData` in sparse representation.
   - Compute bulk biopsy cellular-state abundance estimates and pathway activity scores (non-negative least squares / regularized deconvolution + ssGSEA / AUCell-style gene-module scores) strictly using reference signatures **independent of the bulk labels**.
   - Test **late fusion** and **regularized intermediate latent fusion** (concatenating bulk transcriptomic principal/pathway representations + deconvolved cellular-state proportions) against Stage 1 baselines.
4. **Stage 3 — Discordant-Phenotype & Uncertainty Analysis:**
   - Stratify held-out biopsies into **concordant** vs. **discordant / mixed / boundary** subsets (based on available clinical/histological vs. molecular labels, or high predictive entropy / multi-archetype ambiguity).
   - Quantify whether cellular-state features improve calibration, error detection, and biological interpretability (SHAP / feature attribution + pathway enrichment) specifically in discordant strata.
5. **Stage 4 — Cross-Compartment Transfer Audit (Tissue vs. Peripheral Blood):**
   - Extract immune-state gene programs from PBMC scRNA-seq (`GSE224445` targeted immune panel; `GSE298312` whole-transcriptome PBMC states) and test concordance against intragraft immune vs. parenchymal/fibrotic axes in `GSE98320` (testing Hypothesis H3).

---

## 8. Statistical Analysis Plan

### 8.1 Primary & Secondary Evaluation Metrics
- **Discrimination:** Macro-averaged and per-class One-vs-Rest **AUROC** and **PR-AUC** (essential under class imbalance, e.g., rare mixed rejection or early ABMR).
- **Calibration:** Multi-class **Brier Score**, **Log-Loss**, and **Expected Calibration Error (ECE)** with reliability diagrams.
- **Uncertainty & Selective Prediction:** **Area Under the Risk-Coverage Curve (AURC)** and rank correlation (Spearman ρ) between predictive uncertainty (ensemble variance / conformal prediction set size) and classification error, evaluated separately on concordant vs. discordant strata.
- **Survival / Outcome Association (Conditional):** Only if verified time-to-event graft failure metadata is present in audited cohorts, evaluate Harrell's C-index and Cox proportional hazards models adjusted for baseline confounders.

### 8.2 Hypothesis Testing & Multiple-Testing Control
- Paired comparisons between unimodal baselines and integrated models use **stratified non-parametric bootstrap (B = 2,000 resamples, clustered by patient ID)** for 95% confidence intervals and **DeLong's test** (for correlated AUROCs).
- Differential pathway/cellular-state associations apply **Benjamini-Hochberg False Discovery Rate (FDR < 0.05)**.

### 8.3 Mandatory Ablation Studies
Every claim of multimodal benefit must survive four ablations:
1. **Modality-drop ablation:** Bulk-only vs. Cellular-deconvolution-only vs. Bulk + Cellular-deconvolution.
2. **Matched-size random-signature control:** Replace kidney scRNA-seq cellular signatures with random gene sets of identical size and expression distribution.
3. **Cross-compartment negative control:** Compare kidney-tissue scRNA-seq priors (`GSE151671`) against PBMC scRNA-seq priors (`GSE298312` / `GSE224445`).
4. **Dimensionality-matched control:** Ensure integrated models do not outperform baselines merely through higher effective feature capacity or extra tuning iterations.

### 8.4 Uncertainty Estimation
- **Bootstrap / Seed Ensembles** (epistemic uncertainty) combined with **Split Conformal Prediction** (distribution-free finite-sample coverage guarantees producing prediction sets—identifying multi-label ambiguous/discordant biopsies directly).

---

## 9. Validation Strategy & Bias Mitigation

| Methodological Threat | Concrete Mitigation Protocol in NEPHROGEN |
| :--- | :--- |
| **Patient-Level Data Leakage** | Enforce `StratifiedGroupKFold` grouped strictly by `patient_id` (if repeat biopsies exist per patient). Automated validation test verifies `train_patients ∩ val_patients == ∅`. Where patient IDs are absent from public GEO metadata, flag explicitly as a study limitation and prohibit claiming patient-disjoint CV. |
| **Preprocessing Leakage** | All scaling, imputation, gene filtering, variance stabilization, PCA/NMF, batch correction, and feature selection must be fit **exclusively inside each training fold** and applied via `transform()` to validation/test folds. |
| **Batch Effects & Platform Shift** | Quantify batch/center variance via PCA/PVCA/silhouette diagnostics before and after fold-safe normalization (e.g., quantile/rank normalization or reference-based ComBat where valid). Validate cross-platform generalization from `GPL15207` (`GSE98320`) to `GPL570` (`GSE129166`). |
| **Class Imbalance** | Never use naive random oversampling before CV splitting. Evaluate PR-AUC, balanced accuracy, and per-class Brier score; compare class-weighted losses and post-hoc temperature/isotonic calibration fit on nested calibration folds. |
| **Confounding** | Audit available metadata for time post-transplant, center, protocol vs. indication biopsy status, donor/recipient age, sex, and immunosuppression regimen. Perform subgroup sensitivity analyses and report unmeasured confounders transparently. |
| **Dataset Shift** | Quantify covariate shift (gene expression distribution drift via MMD / adversarial validation AUROC) and label shift between `GSE98320` and external cohorts (`GSE129166`), reporting conformal coverage degradation under shift. |

---

## 10. Ethical Considerations & Governance

1. **No Clinical Deployment:** NEPHROGEN outputs are research hypotheses and statistical analyses only. No UI, API, or report may present outputs as medical diagnoses, clinical risk scores for patient management, or treatment recommendations.
2. **Public Data Compliance & Privacy:** Only publicly accessible, de-identified datasets (e.g., NCBI GEO) complying with institutional and NCBI usage terms will be ingested after formal provenance logging. No protected health information (PHI), patient names, or re-identification attempts are permitted.
3. **Bias & Health Equity:** Public transplant cohorts disproportionately represent North American and European academic centers. Findings cannot be assumed to generalize globally across ancestries, donor types, or resource settings without dedicated external validation.
4. **Reproducibility & Anti-Fabrication Policy:** All experimental runs must log dataset hashes, software versions, random seeds, and negative results. Synthetic data used in software unit/integration tests must be explicitly labeled `SYNTHETIC` and physically isolated from research result artifacts.

---

## 11. Limitations

1. **Lack of Patient-Paired Multimodal Cohorts:** The initial four public datasets do not provide paired bulk RNA, scRNA-seq, spatial transcriptomics, and digital whole-slide histopathology from the same biopsies. True end-to-end paired multimodal representation learning will require future audited paired datasets or controlled-access consortia.
2. **Limited Sample Size of Tissue scRNA-seq (`GSE151671`):** Three biopsy samples cannot capture the full biological spectrum of kidney allograft rejection; additional audited human kidney allograft scRNA-seq atlases should be incorporated before drawing definitive biological conclusions.
3. **Metadata Completeness Uncertainty:** Exact per-sample clinical covariates (e.g., Banff lesion subscores, donor-specific antibodies, graft survival time) vary across GEO submissions and must be verified during Stage 0 metadata inspection before locking statistical endpoints.
4. **Local Compute Constraints:** On the primary development workstation (6-core/12-thread CPU, ~13.89 GB usable RAM, no discrete CUDA GPU), workflows must operate on sparse representations and regularized statistical/ML models locally, deferring any deep representation models to external GPU compute if warranted by empirical baseline results.

---

## 12. References

1. Reeve J, Böhmig GA, Eskandary F, Einecke G, Lefaucheur C, Loupy A, Halloran PF, et al. Assessing rejection-related disease in kidney transplant biopsies based on archetypal analysis of molecular phenotypes. *JCI Insight*. 2017;2(12):e94197. DOI: [10.1172/jci.insight.94197](https://doi.org/10.1172/jci.insight.94197) | GEO: [GSE98320](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98320)
2. Mengel M, Loupy A, Haas M, Roufosse C, Naesens M, Akalin E, et al. Banff 2019 Meeting Report: Molecular diagnostics in solid organ transplantation—Consensus for the Banff Human Organ Transplant (B-HOT) gene panel and open source multicenter validation. *American Journal of Transplantation*. 2020;20(9):2305–2317. DOI: [10.1111/ajt.16059](https://doi.org/10.1111/ajt.16059)
3. Suryawanshi H, Yang H, Lubetzky M, Morozov P, Lagman M, Thareja G, et al. Detection of infiltrating fibroblasts by single-cell transcriptomics in human kidney allografts. *PLOS ONE*. 2022;17(6):e0267704. DOI: [10.1371/journal.pone.0267704](https://doi.org/10.1371/journal.pone.0267704) | GEO: [GSE151671](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151671)
4. Lamarthée B, Callemeyn J, Van Herck Y, Antoranz A, Anglicheau D, Boada P, et al. Transcriptional and spatial profiling of the kidney allograft unravels a central role for FcγRIII+ innate immune cells in rejection. *Nature Communications*. 2023;14:4359. DOI: [10.1038/s41467-023-39859-7](https://doi.org/10.1038/s41467-023-39859-7)
5. Discovery of cellular and genetic signatures of immune tolerance in kidney transplant recipients through single cell RNA sequencing analysis. *HLA*. 2023;102(3). PMID: [37038287](https://pubmed.ncbi.nlm.nih.gov/37038287/) | DOI: [10.1111/tan.15061](https://doi.org/10.1111/tan.15061) | GEO: [GSE224445](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224445)
6. Naesens M, Roufosse C, Haas M, Lefaucheur C, Mannon RB, Adam BA, et al. The Banff 2022 Kidney Meeting Report: Reappraisal of microvascular inflammation and the role of biopsy-based transcript diagnostics. *American Journal of Transplantation*. 2024;24(3):338–349. DOI: [10.1016/j.ajt.2023.10.016](https://doi.org/10.1016/j.ajt.2023.10.016)
7. Weidmann L, et al. Biopsy-Based Transcriptomics Support Rejection Monitoring Through Repeated Kidney Allograft Biopsies. *Kidney International Reports*. 2025. DOI: [10.1016/j.ekir.2025.04.043](https://doi.org/10.1016/j.ekir.2025.04.043)
8. Liu C, Jiang H, Zhu A, et al. Reduced T-cell stemness underlies Th17 expansion and graft dysfunction in kidney transplant recipients. *Frontiers in Genetics*. 2025;16:1588941. DOI: [10.3389/fgene.2025.1588941](https://doi.org/10.3389/fgene.2025.1588941) | GEO: [GSE298312](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE298312)
9. Vaulet T, Koshy P, Wellekens K, Aubert O, Bottomley C, Callemeyn J, Naesens M, et al. Continuous indices to assess the phenotypic spectrum of kidney transplant rejection. *Nature Communications*. 2025;16:10417. DOI: [10.1038/s41467-025-65153-9](https://doi.org/10.1038/s41467-025-65153-9)
10. NCBI GEO External Validation Candidates (metadata verified 2026-11-24): [GSE129166](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129166) (PMID `31378695`), [GSE36059](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36059) (PMID `23356949`), [GSE48581](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48581) (PMID `23915426`).
