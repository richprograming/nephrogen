# Single-Cell Cellular-State Priors Decompose Histology–Molecular Discordance and Expose Platform-Shift and Blood–Graft Boundaries in Kidney Allograft Transcriptomics

**Working Manuscript Draft — NEPHROGEN Computational Medicine Study (v0.4.0)**  
**Format:** IMRaD Retrospective Computational Biology Preprint Draft  
**Status:** Internal scientific manuscript draft derived strictly from audited public NCBI GEO cohorts (`GSE98320`, `GSE129166`, `GSE151671`, `GSE298312`, `GSE224445`). Not yet peer-reviewed; strictly retrospective research, not intended for clinical diagnosis or patient management.

---

## Abstract

**Background:** Molecular diagnostics and continuous histological indices have improved kidney allograft phenotyping beyond categorical Banff thresholds, yet substantial discordance persists between histopathology, bulk biopsy transcriptomics, cellular microenvironments, and peripheral blood profiles. Furthermore, secondary machine-learning studies frequently evaluate bulk classifiers solely by rank discrimination (AUROC), overlooking probability calibration collapse under microarray platform shift, biological confounding by BK polyomavirus nephropathy (BKVAN), and cross-compartment divergence between peripheral blood mononuclear cells (PBMCs) and allograft tissue.

**Methods:** We developed **NEPHROGEN**, an open, leakage-guarded computational framework integrating five audited, non-paired public NCBI GEO cohorts spanning 1,420 bulk transcriptomes (`GSE98320`, `n = 1,208` biopsies on `GPL15207`; `GSE129166`, `n = 95` independent biopsies and `n = 117` peripheral blood samples on `GPL570`; 17,115 unambiguous shared HGNC genes) and 55,267 post-QC sparse single cells (`GSE151671`, 7,423 kidney native/allograft cells across 9 canonical states; `GSE298312`, 15,763 PBMCs; `GSE224445`, 32,081 demultiplexed targeted PBMCs). Four pre-specified, falsifiable hypotheses (`H0`–`H3`) were evaluated using fold-safe preprocessing, stratified bootstrap confidence intervals ($B = 1,000$), split conformal prediction ($\alpha = 0.10$), matched-size random gene-set negative controls (5 seeds), and Benjamini-Hochberg FDR-corrected Mann-Whitney and permutation tests.

**Results:** First, despite strong external rank discrimination on `GSE129166` biopsies for antibody-mediated rejection (ABMR; linear `L2` AUROC `0.983–0.986`), severe microarray platform shift (`GPL15207 → GPL570`, adversarial AUROC `1.000`) caused linear probability calibration to collapse (Brier `0.279–0.685`, conformal coverage `25.3%–80.0%`), whereas tree-based `HistGradientBoosting` maintained calibrated external performance (ABMR AUROC `0.963`, Brier `0.084`, coverage `99.0%`; Any Rejection AUROC `0.881`, Brier `0.137`, coverage `93.7%`). Second, in `GSE98320`, histology–molecular discordant strata (`n = 227` ABMR; `n = 306` Any Rejection) accounted for nearly all model error and doubled conformal ambiguity (`14.7% → 30.0%` ABMR; `31.2% → 57.8%` Any Rejection), while BKVAN (`n = 37`) triggered `24.3%–56.8%` false-positive rates on generic rejection classifiers. Third, cellular-state programs extracted from `GSE151671` decomposed both subclinical rejection in histologically normal biopsies (`NOMOA` mol+, `n = 34` vs `n = 240`) and histology-ABMR/molecular-NR discordance (`n = 54` vs `n = 156`) along the same `FcγRIII+` NK/innate (`r = +0.859` and `−0.780`, $q < 10^{-4}$), activated endothelium (`r = +0.698` and `−0.654`), and macrophage axes, while showing no FDR-significant separation between BKVAN and TCMR. Fourth, while naive concatenation of 18 cellular features to 17,115 bulk genes did not reject the null hypothesis (`H0`, $p = 0.346–1.000$), a compact 9-program kidney cellular-only model achieved the highest external biopsy discrimination for Any Rejection (AUROC `0.921`, PR-AUC `0.903`, outperforming random controls by `+0.19` to `+0.32` AUROC, $p < 0.001$). Finally, testing `H3` confirmed strong conservation of PBMC immune cell-state programs with intragraft immune axes (mean $|\rho| = 0.687$, max `0.978`, $q = 0.002$) alongside null concordance with fibrotic remodeling ($\rho = -0.013$ to $+0.036$, NS); zero-shot PBMC dysfunction signatures failed in external blood (`AUROC 0.43–0.54`) due to glucocorticoid-response (`FKBP5`, `TSC22D3`) and peripheral T-cell trafficking confounding.

**Conclusions:** Prior-mediated cellular-state representations do not supersede whole-transcriptome models via naive feature stacking, but provide a 950×–1,900× biologically regularized, cross-platform competitive representation and mechanistically resolve histology–molecular discordance. Reliable computational kidney transplant research requires reporting external calibration under platform shift, explicit BKVAN sensitivity audits, and strict separation of blood and graft compartments.

---

## 1. Introduction

Long-term kidney allograft survival remains limited by immune-mediated rejection and progressive parenchymal fibrosis. Histopathological grading under the **Banff Classification for Allograft Pathology** provides the clinical foundation for diagnosing T-cell–mediated rejection (TCMR), antibody-mediated rejection (ABMR), borderline lesions, and interstitial fibrosis and tubular atrophy (IFTA), but exhibits well-documented inter-observer variability, sampling error, and artificial threshold dichotomization across what is biologically a continuous injury spectrum (Naesens et al., 2024; Vaulet et al., 2025).

Two major methodological paradigms have advanced allograft assessment over the past decade:
1. **Biopsy-based bulk molecular diagnostics**, exemplified by the Molecular Microscope Diagnostic System (MMDx; Reeve et al., 2017) on 1,208 multicenter biopsies (`GSE98320`) and the consensus 770-gene Banff Human Organ Transplant (B-HOT) panel (Mengel et al., 2020), which demonstrated ~32% disagreement between molecular archetypes and conventional Banff histology alongside superior graft-survival association and prognostic utility in serial repeated biopsies (Weidmann et al., 2025).
2. **Large-scale continuous histological indices** (Vaulet et al., 2025; 19,500 biopsies from 8,873 patients across 10 centers), demonstrating that continuous lesion scoring captures rejection biology more faithfully than discrete Banff cutoffs.
3. **Single-cell and spatial allograft profiling**, uncovering recipient-derived infiltrating fibroblasts in chronic fibrosis (`GSE151671`; Suryawanshi et al., 2022), a central role for `FcγRIII+` (CD16+) NK and innate myeloid cells in microvascular inflammation (Lamarthée et al., 2023), and peripheral blood immune shifts in operational tolerance (`GSE224445`; *HLA* 2023) and graft dysfunction (`GSE298312`; Liu et al., 2025).

Despite these advances, four critical translational and computational gaps remain unresolved:
- **Unexplained Histology–Molecular Discordance:** Discrepancies between histology and molecular archetypes are rarely decomposed into concrete cellular-state mechanisms or audited with distribution-free uncertainty quantification.
- **Unmeasured Platform-Shift Calibration Failure:** Cross-platform microarray benchmarks frequently report only rank metrics (AUROC), masking severe probability miscalibration and decision-threshold collapse when moving between array generations (`GPL15207` to `GPL570`).
- **Biological Confounding by Viral Nephropathy:** BK polyomavirus nephropathy (BKVAN) shares tubulointerstitial T-cell transcriptional pathways with TCMR, yet few classifiers quantify BKVAN false-positive rates explicitly.
- **Compartment Conflation and Naive Multimodal Fusion:** Public kidney transplant cohorts are almost universally **unpaired** across patients, platforms, and tissues (graft biopsy vs. peripheral blood). Treating unpaired matrices as paired multimodal data or assuming direct blood-to-tissue signature transferability introduces silent methodological bias.

To address these gaps without constructing yet another unimodal rejection classifier, we designed a staged, falsification-driven retrospective computational study testing four competing hypotheses (`H0`–`H3`) across five rigorously audited public GEO cohorts.

---

## 2. Methods

### 2.1 Pre-Ingestion Provenance Audit & Cohort Selection (Stage 0)
Before downloading or modeling any expression matrix, all candidate datasets were audited via official NCBI GEO E-utilities and streaming Series Matrix inspection (`nephrogen.ingestion.geo_audit`), enforcing a 512 MB download guardrail and SHA-256 checksum logging:
- **`GSE98320`** (`GPL15207`, Affymetrix PrimeView; Reeve et al., 2017): 1,208 kidney allograft biopsies × 49,395 probes (0 missing cells, log2 scale `[0.68, 15.38]`). Public metadata provides both histological diagnosis (`d96`, 13 categories), 10 Banff lesion subscores (requiring explicit cleaning of 1 literal `"#N/A!"` per score), and 6 molecular archetype clusters (`C1` NR `n=774`, `C2` TCMR `n=81`, `C3` Mixed `n=27`, `C4` Early ABMR `n=139`, `C5` Fully-developed ABMR `n=136`, `C6` Late ABMR `n=51`). **Governance caveat:** public GEO metadata contains no `patient_id` or `center_id` (~13.5% repeat biopsies reported across ~1,045 patients in the primary publication); internal cross-validation is therefore explicitly designated *biopsy-level*, making independent external validation mandatory.
- **`GSE129166`** (`GPL570`, Affymetrix HG-U133 Plus 2.0; independent European cohort): 212 samples × 54,675 probes (0 missing cells, log2 `[2.32, 15.30]`). Stage 0 audit revealed that `GSE129166` **mixes two biological compartments**: `95` kidney allograft biopsies (`22` ABMR+, `16` Borderline, `4` TCMR) and `117` peripheral blood samples (`30` ABMR+, `19` Borderline, `7` TCMR), with zero shared numeric patient IDs linking blood and biopsy titles (`BIOPSY_XXXX` vs `Blood_YYYY`). Compartments were therefore strictly separated into `GSE129166_BIOPSY` (`n=95`) and `GSE129166_BLOOD` (`n=117`).
- **`GSE151671`** (10x scRNA-seq; Suryawanshi et al., 2022): 3 human kidney biopsies (`HK` native control, `AK1` severe MVI + transplant glomerulopathy, `AK2` active ABMR), streamed from `.dge.txt.gz` directly into sparse CSR (`float32`).
- **`GSE298312`** (10x 3' v3 PBMC scRNA-seq; Liu et al., 2025): 2 pooled libraries (`PTRI` biopsy-proven graft dysfunction, `n=10` donors; `Ctrl` stable function, `n=10` donors), loaded natively from MatrixMarket `.mtx.gz` into CSR.
- **`GSE224445`** (BD Rhapsody targeted 399-gene immune mRNA + 20 AbSeq; *HLA* 2023): **Audit correction** — verified as targeted PBMC scRNA-seq + surface antibodies across 4 cartridges (`Bead0`–`Bead3`), *not* kidney spatial transcriptomics. Demultiplexing via `Sample_Tag_Calls.csv.gz` revealed that `BPAR` and `STA` share cartridges `Bead0` and `Bead2`, whereas operational tolerance (`TOT`) resides exclusively in `Bead1` and `Bead3`. To prevent cartridge batch confounding, differential extraction in `GSE224445` was restricted strictly to within-cartridge `BPAR` vs `STA` (`Bead0 + Bead2`).

### 2.2 Cross-Platform Gene Harmonization & Endpoint Definitions
Probe-to-HGNC mappings for `GPL15207` (`18,838` unique symbols) and `GPL570` (`20,843` unique symbols) excluded ambiguous multi-gene probes (`///` with distinct symbols) and unmapped entries, yielding an exact unambiguous intersection of **17,115 HGNC genes** (`90.85%` coverage of `GPL15207`; Jaccard `0.7584`). Multi-probe genes were collapsed deterministically via arithmetic mean in log2 space.

Two harmonized histological binary endpoints were defined strictly from pathology labels without ever exposing `GSE98320` molecular archetype clusters to model fitting:
1. **`abmr_vs_rest`:** `GSE98320` `d96 ∈ {ABMR, Mixed}` (`256/1,208`, 21.2%); `GSE129166_BIOPSY` `abmr == 1` (`22/95`, 23.2%); `GSE129166_BLOOD` `abmr == 1` (`30/117`, 25.6%).
2. **`any_rejection_vs_no_rejection`:** `GSE98320` `d96 ∈ {ABMR, TCMR, Mixed, Bord., ABMRsusp}` (`476/1,208`, 39.4%); `GSE129166_BIOPSY` `abmr == 1 or tcmr ≥ 1` (`35/95`, 36.8%); `GSE129166_BLOOD` (`47/117`, 40.2%).

Post-hoc discordance strata in `GSE98320` compared histological labels against molecular archetypes (`C3–C6` for ABMR/Mixed; `C2–C6` for Any Rejection), yielding `227` discordant ABMR biopsies and `306` discordant Any-Rejection biopsies, plus `37` BKVAN biopsies audited as a dedicated confounder stratum.

### 2.3 Unimodal Baselines, Sparse Single-Cell Priors & Statistical Analysis Plan
- **Stage 1 Unimodal Baselines:** We compared `L2 LogisticRegression` (17,115 genes; `train_gene_zscore` vs `sample_then_gene_zscore`), `ElasticNet` (`top-2000` variance genes selected inside each fold), and `HistGradientBoostingClassifier` (`top-500` fold-selected genes) under 5-fold stratified CV on `GSE98320` and frozen external testing on `GSE129166_BIOPSY` and `GSE129166_BLOOD`. Covariate shift was quantified by 5-fold adversarial validation AUROC.
- **Stage 2 Sparse Kidney Reference & Deconvolution:** `GSE151671` underwent sparse QC (`≥200` genes, `≥500` UMI, `≤25%` mitochondrial UMI; `18,000 → 7,423` cells × `16,063` genes), sparse `log1p(CP10k)` normalization, and deterministic canonical annotation into 9 kidney allograft states (`6,670` assigned cells; `753` ambiguous excluded). Top state-specific markers (`360` genes) yielded 18 cellular-prior features per bulk biopsy: `9` linear-scale NNLS proportions (`scipy.optimize.nnls`) plus `9` sample-standardized cellular-state program scores (`prog::*`). We executed a **4-arm ablation** (`A` Bulk-only, `B` Cellular-prior-only, `C` Integrated Bulk + Cellular, `D` Matched-size random gene-set negative control across 5 seeds) with paired stratified bootstrap tests ($B = 1,000$) for $\Delta\text{AUROC}$ and $\Delta\text{Brier}$. Mechanistic contrasts used two-sided Mann-Whitney U tests with rank-biserial effect size ($r$) and Benjamini-Hochberg FDR ($q < 0.05$).
- **Stage 3 PBMC Cross-Compartment Validation (`H3`):** Sparse QC retained `15,763` PBMCs (`16,432` genes, 6 canonical states) in `GSE298312` and `32,081` demultiplexed PBMCs (`370` mRNA genes, excluding 20 `|pAbO` AbSeq columns) in `GSE224445`. Directional dysfunction/rejection scores (`PTRI vs Ctrl`, `50` up/`50` down; within-cartridge `BPAR vs STA`, `30` up/`30` down) and PBMC state programs were tested for Spearman concordance with the 9 kidney axes in `GSE98320` (500 rank permutations + BH-FDR), zero-shot blood transfer, and in-compartment 5-fold CV inside `GSE129166_BLOOD` (`n = 117`).
- **Uncertainty & Calibration:** All models were evaluated by AUROC (95% bootstrap CI), PR-AUC, binary Brier score, Expected Calibration Error (ECE), balanced accuracy, predictive entropy, and split conformal prediction sets ($\alpha = 0.10$, target 90% coverage).

---

## 3. Results

### 3.1 Stage 1: Platform-Shift Calibration Collapse, Discordance Concentration & BKVAN Confounding
Adversarial domain discrimination between `GSE98320` (`GPL15207`) and `GSE129166` (`GPL570`) reached **AUROC = `1.0000`** for both biopsy and blood subsets under both gene-level and sample-then-gene Z-scoring, confirming pervasive cross-platform distribution shift.

**Table 1. Stage 1 Unimodal Baseline Performance Across Internal CV (`GSE98320`, `n = 1,208`), External Biopsy (`GSE129166`, `n = 95`), and External Blood (`GSE129166`, `n = 117`).**

| Endpoint & Model | Internal OOF AUROC (95% CI) | Internal Brier / ECE | External Biopsy AUROC (95% CI) | External Biopsy Brier / ECE | External Biopsy Bal. Acc. / Cov. | External Blood AUROC (95% CI) | BKVAN FPR (`n=37`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **ABMR** — `L2` (`train_z`) | 0.858 (0.831–0.881) | 0.124 / 0.085 | **0.986** (0.963–0.999) | 0.477 / 0.497 | 0.623 / 57.9% | 0.518 (0.409–0.637) | 2.7% |
| **ABMR** — `L2` (`sample_z`) | 0.858 (0.831–0.882) | 0.124 / 0.086 | 0.983 (0.958–0.999) | 0.279 / 0.232 | 0.753 / 80.0% | 0.528 (0.418–0.648) | 2.7% |
| **ABMR** — `ElasticNet` (top-2000) | **0.867** (0.840–0.893) | 0.124 / 0.039 | 0.985 (0.963–1.000) | 0.685 / 0.715 | 0.507 / 25.3% | 0.525 (0.403–0.643) | 2.7% |
| **ABMR** — `HGB` (top-500) | 0.855 (0.828–0.881) | **0.122 / 0.034** | 0.963 (0.920–0.991) | **0.084 / 0.144** | **0.898 / 99.0%** | 0.531 (0.410–0.656) | 5.4% |
| **Any Rej.** — `L2` (`sample_z`) | 0.803 (0.777–0.826) | 0.197 / 0.140 | 0.817 (0.728–0.897) | 0.368 / 0.368 | 0.500 / 63.2% | 0.582 (0.473–0.681) | 24.3% |
| **Any Rej.** — `ElasticNet` | 0.803 (0.777–0.825) | 0.184 / 0.077 | 0.795 (0.688–0.885) | 0.309 / 0.305 | 0.626 / 83.2% | 0.528 (0.412–0.636) | 35.1% |
| **Any Rej.** — `HGB` (top-500) | **0.810** (0.785–0.834) | **0.176 / 0.053** | **0.881** (0.807–0.939) | **0.137 / 0.061** | **0.787 / 93.7%** | **0.617** (0.509–0.724) | **56.8%** |

Three key findings emerged:
1. **AUROC Masks Calibration Collapse:** Linear classifiers achieved near-perfect external ABMR ranking (`0.983–0.986`), yet suffered severe external calibration failure (`Brier 0.279–0.685`, `ECE 0.232–0.715`). Conversely, `HistGradientBoosting` preserved strong external calibration (`Brier 0.084` ABMR, `0.137` Any Rejection; conformal coverage `99.0%` and `93.7%`).
2. **Discordance Concentrates Error & Conformal Ambiguity:** Stratifying `GSE98320` OOF predictions (`HGB`) showed concordant accuracy of `92.0%` (AUROC `0.956`, ambiguity `14.7%`) for ABMR versus `46.3%` (AUROC `0.339`, ambiguity `30.0%`) in the `227` discordant biopsies; for Any Rejection, concordant accuracy was `89.4%` (AUROC `0.959`, ambiguity `31.2%`) versus `30.1%` (AUROC `0.234`, ambiguity `57.8%`) in the `306` discordant biopsies.
3. **BKVAN Confounding:** False-positive rates in BKVAN (`n=37`) remained low for ABMR (`2.7%–5.4%`) but rose to `24.3%–56.8%` for Any Rejection.

### 3.2 Stage 2: Mechanistic Cellular Decomposition & Four-Arm Ablation (`H0`, `H1`, `H2`)
Sparse processing of `GSE151671` recovered all 9 canonical states (`proximal_tubule` `1,579`, `fibroblast_myofibroblast` `1,052`, `monocyte_macrophage` `960`, `cytotoxic_t_cell` `888`, `endothelial_activated` `626`, `loop_distal_collecting` `548`, `injury_dedifferentiated_epithelium` `457`, `nk_innate_fcgr3a` `344`, `b_cell_plasmablast` `216`).

**Table 2. BH-FDR–Corrected Mechanistic Cellular Contrasts Across Discordant Strata and BKVAN in `GSE98320`.**

| Biological Contrast (`GSE98320`) | Dominant Cellular-Prior Features (`GSE151671`) | Rank-Biserial $r$ | Raw $p$ | BH-FDR $q$ |
| :--- | :--- | ---: | ---: | ---: |
| **Subclinical Rejection:** `NOMOA` mol+ (`n=34`) vs `NOMOA` NR (`n=240`) | `prog::nk_innate_fcgr3a` / `nnls::endothelial_activated` / `prog::monocyte_macrophage` / `prog::cytotoxic_t_cell` / `nnls::proximal_tubule` | **+0.859 / +0.698 / +0.697 / +0.685 / −0.387** | `5.3e-16` to `2.6e-4` | **< 0.001** |
| **Discordant ABMR:** `Hist-ABMR / Mol-NR` (`n=54`) vs Concordant `ABMR` (`n=156`) | `prog::nk_innate_fcgr3a` / `nnls::endothelial_activated` / `prog::endothelial_activated` / `prog::monocyte_macrophage` / `prog::cytotoxic_t_cell` | **−0.780 / −0.654 / −0.649 / −0.516 / −0.421** | `1.4e-17` to `4.2e-6` | **< 0.0001** |
| **Borderline:** `Bord.` mol+ (`n=30`) vs `Bord.` NR (`n=79`) | `prog::nk_innate_fcgr3a` / `nnls::endothelial_activated` / `prog::loop_distal_collecting` / `nnls::injury_dedifferentiated_epithelium` | **+0.819 / +0.679 / −0.567 / +0.328** | `4.6e-11` to `8.3e-3` | **< 0.015** |
| **Confounder Audit (Negative):** `BK` (`n=37`) vs `TCMR` (`n=87`) | `prog::b_cell_plasmablast` (strongest nominal signal; all 18 features NS) | +0.272 | `0.0168` | **0.288 (NS)** |

**Table 3. Four-Arm Ablation Results and Paired Bootstrap Hypothesis Tests (`GSE98320` → `GSE129166_BIOPSY`).**

| Endpoint & Model | Arm A: Bulk-Only (OOF / Ext AUROC; Ext Brier) | Arm B: Cellular-Only 18 feat. (OOF / Ext AUROC; Ext Brier) | Arm C: Integrated Bulk+18 (OOF / Ext AUROC; Ext Brier) | Arm D: Random Control 5 seeds (OOF / Ext AUROC) | Paired B vs D Ext $\Delta\text{AUROC}$ ($p$) | Paired C vs A OOF $\Delta\text{AUROC}$ ($p$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **ABMR** (`L2`) | 0.858 / **0.983**; 0.279 | 0.833 / 0.968; 0.360 | **0.858** / 0.983; **0.269** | 0.653 / 0.686 | **+0.301** ($<0.001$) | +0.0003 (0.346, NS) |
| **ABMR** (`HGB`) | 0.855 / 0.963; **0.084** | 0.825 / 0.864; 0.239 | **0.857 / 0.965**; 0.089 | 0.646 / 0.597 | **+0.220** ($0.002$) | +0.0016 (0.590, NS) |
| **Any Rej.** (`L2`) | 0.803 / 0.817; 0.368 | **0.811 / 0.902; 0.235** | 0.803 / 0.817; 0.367 | 0.680 / 0.785 | **+0.176** ($<0.001$) | −0.0001 (0.744, NS) |
| **Any Rej.** (`HGB`) | 0.810 / 0.881; 0.137 | 0.794 / **0.906**; 0.206 | **0.813** / 0.887; **0.134** | 0.676 / 0.557 | **+0.324** ($<0.001$) | +0.0030 (0.346, NS) |

Crucially, **Arm B defeated matched random gene controls in every test ($p \le 0.002$)**, and on `Any Rejection (L2)` reduced external biopsy Brier score by **−0.1322** (`0.368 → 0.235`, $p < 0.001$), restoring conformal coverage from `63.2%` to `90.5%` and slashing internal ECE from `0.140` to `0.026`. By contrast, naive concatenation (`Arm C vs Arm A`) failed to reject `H0` across all OOF and external AUROC tests ($p = 0.346–1.000$). Unregularized linear NNLS suffered collinearity collapse on rare `nnls::nk_innate_fcgr3a` estimates (`0.0` in most biopsies), whereas sample-standardized `prog::nk_innate_fcgr3a` carried the strongest biological signal.

### 3.3 Stage 3: Cross-Compartment Validation of Hypothesis H3 (PBMC vs. Kidney Tissue)
In `GSE98320`, PBMC cell-state programs (`GSE298312`) showed strong permutation-validated concordance with intragraft immune axes (**mean $|\rho| = 0.6867$**, peak `pbmc_t_cd8_cytotoxic ↔ cytotoxic_t_cell` $\rho = +0.9775$, `pbmc_nk_fcgr3a ↔ nk_innate_fcgr3a` $\rho = +0.9631$, `pbmc_monocyte_cd14 ↔ monocyte_macrophage` $\rho = +0.8843$, `pbmc_b_cell ↔ b_cell_plasmablast` $\rho = +0.8502$; all $q = 0.0022$), but nearly two-fold weaker concordance with parenchymal/stromal axes (**mean $|\rho| = 0.3538$**) and **null concordance** between PBMC dysfunction/rejection signatures and `fibroblast_myofibroblast` (`GSE298312` $\rho = -0.0129$, $p = 0.647$; `GSE224445` $\rho = +0.0356$, $p = 0.220$).

Inspection of top differential PBMC transcripts exposed two confounding mechanisms explaining **zero-shot failure** in `GSE129166_BLOOD` (`AUROC 0.430–0.544`, all 95% CIs crossing `0.50`) and inverted directionality in tissue (`AUROC 0.225–0.450`):
1. **`GSE298312` (`PTRI vs Ctrl`):** Top upregulated genes in `PTRI` were dominated by glucocorticoid-response markers (**`FKBP5`, `TSC22D3`**) and erythroid RNA (`HBB`), with myeloid inflammatory transcripts (`S100A8`, `FCGR3B`, `CXCL8`) relatively lower in blood.
2. **`GSE224445` (`BPAR vs STA` within `Bead0+Bead2`):** `BPAR` exhibited peripheral T-cell depletion (`IL32`, `IL7R`, `LCK`, `CD3D`, `CD3E`, `CCR7`, `LEF1` downregulated in blood alongside monocyte `CD14/S100A9` elevation), inverting directly against intragraft T-cell infiltration ($\rho = -0.5435$, $q = 0.0022$).

**Table 4. Cross-Compartment Predictive Comparison (`L2 Logistic`, Compact Cellular Program Scores Only).**

| Endpoint | Tissue → Ext Biopsy: Kidney Priors (9 prog.) | Tissue → Ext Biopsy: PBMC Priors (8 prog.) | In-Blood CV (`n=117`): PBMC Priors | In-Blood CV (`n=117`): Kidney Priors | In-Blood CV (`n=117`): Random Control |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`abmr_vs_rest`** | **0.9689** (PR-AUC `0.9027`) | 0.9271 (PR-AUC `0.8633`) | 0.5590 (0.437–0.676) | 0.4904 (0.361–0.612) | 0.5590 (0.438–0.681) |
| **`any_rejection`** | **0.9214** (PR-AUC `0.9032`) | 0.9114 (PR-AUC `0.8907`) | **0.6468** (0.538–0.746) | 0.5897 (0.488–0.693) | 0.5204 (0.410–0.628) |

Dropping collinear linear NNLS columns and retaining only the **9 kidney cellular-state program scores** achieved the study's highest external Any-Rejection performance (**AUROC `0.9214`, PR-AUC `0.9032`**). Within `GSE129166_BLOOD`, ABMR remained indistinguishable from random chance (`0.559` vs `0.559`), while Any Rejection reached a modest signal (`0.647` vs `0.921` in biopsy).

---

## 4. Discussion

This study demonstrates that rigorous, falsification-first computational auditing produces insights that generic classifier competitions miss. First, **reporting external AUROC without calibration and conformal coverage is dangerously misleading** in cross-platform transplant transcriptomics: linear models achieving `0.985` ABMR AUROC across platforms can still exhibit `0.48–0.68` Brier scores and `25%–58%` conformal coverage. Scale-invariant tree splits (`HistGradientBoosting`) and low-dimensional sample-standardized cellular-state programs substantially mitigate this failure mode.

Second, our results clarify **what single-cell priors can and cannot add to bulk allograft transcriptomics**. Naive feature concatenation (`Bulk + Cellular`) does not beat whole-transcriptome bulk baselines (`H0` not rejected) because linear combinations of 360 markers already reside within the 17,115-gene space. However, compressing 17,115 genes into **9 biologically interpretable kidney cellular-state programs** (a ~1,900× reduction) matched or exceeded whole-transcriptome external biopsy generalization (`0.921` Any Rejection, `0.969` ABMR), decisively beat matched random controls ($p < 0.001$), and mechanistically resolved histology–molecular discordance along the `FcγRIII+` NK / activated endothelium / macrophage axis—independently corroborating spatial findings by Lamarthée et al. (2023).

Third, our honest negative findings define clear boundaries for future research: (1) generic kidney cell-type proportions **do not separate BKVAN from TCMR** after FDR correction ($q = 0.288$), underscoring the need for viral transcript detection or dedicated antiviral pathways; and (2) **bulk peripheral blood cannot substitute for allograft tissue in ABMR detection** (`AUROC 0.559` in blood vs `0.969` in biopsy), while PBMC differential signatures are heavily confounded by steroid therapy (`FKBP5`/`TSC22D3`) and leukocyte trafficking out of circulation.

---

## 5. Limitations

1. **Absence of Public `patient_id` in `GSE98320`:** Internal CV in `GSE98320` is biopsy-level (~13.5% repeat biopsies reported in Reeve et al., 2017); all generalizability claims therefore rely primarily on the independent external cohort `GSE129166`.
2. **Small Donor Count in `GSE151671` (`n = 3`):** Although 7,423 post-QC cells cleanly resolved all 9 canonical states, incorporating larger multi-donor human kidney allograft scRNA-seq atlases is required to verify stability across diverse rejection phenotypes.
3. **Unpaired Multi-Cohort Architecture & Deferred Spatial Transcriptomics:** None of the audited cohorts are patient-paired across modalities, and direct NCBI GEO audit proved `GSE224445` is targeted PBMC scRNA-seq + AbSeq rather than spatial transcriptomics. True multimodal representation learning requires future audited paired tissue/spatial/histology cohorts.
4. **Underpowered Pure TCMR in `GSE129166` Biopsy (`n = 4`):** External validation could not reliably benchmark isolated pure TCMR; endpoints were therefore restricted to well-powered ABMR (`22/95`) and Any Rejection/Borderline (`35/95`).
5. **Pooled PBMC Libraries (`GSE298312`) & Cartridge Confounding (`GSE224445`):** Pooled donor libraries preclude patient-level inference within `GSE298312`, and `TOT` samples in `GSE224445` could not be compared differentially against `BPAR`/`STA` without cartridge batch confounding.

---

## 6. Ethical Statement, Code & Data Availability

- **Non-Clinical Research Boundary:** NEPHROGEN is strictly a retrospective computational biology research instrument. No model, API endpoint, or visualization in this repository is cleared, validated, or intended for clinical diagnosis or patient management.
- **Data Provenance:** All datasets are publicly available, de-identified NCBI GEO series (`GSE98320`, `GSE129166`, `GSE151671`, `GSE298312`, `GSE224445`) documented with SHA-256 checksums and audit caveats in `data/metadata/dataset_registry.yaml`.
- **Reproducibility:** Complete typed Python source code (`src/nephrogen/`), deterministic YAML configs (`configs/`), automated unit/integration tests (`30` passing tests, `mypy --strict`, `ruff`), Docker manifests, and a read-only FastAPI + Next.js/Plotly explorer are archived in the NEPHROGEN repository.

---

## 7. References

1. Reeve J, Böhmig GA, Eskandary F, Einecke G, Lefaucheur C, Loupy A, Halloran PF, et al. Assessing rejection-related disease in kidney transplant biopsies based on archetypal analysis of molecular phenotypes. *JCI Insight*. 2017;2(12):e94197. DOI: [10.1172/jci.insight.94197](https://doi.org/10.1172/jci.insight.94197)
2. Mengel M, Loupy A, Haas M, Roufosse C, Naesens M, Akalin E, et al. Banff 2019 Meeting Report: Molecular diagnostics in solid organ transplantation—Consensus for the Banff Human Organ Transplant (B-HOT) gene panel and open source multicenter validation. *American Journal of Transplantation*. 2020;20(9):2305–2317. DOI: [10.1111/ajt.16059](https://doi.org/10.1111/ajt.16059)
3. Suryawanshi H, Yang H, Lubetzky M, Morozov P, Lagman M, Thareja G, et al. Detection of infiltrating fibroblasts by single-cell transcriptomics in human kidney allografts. *PLOS ONE*. 2022;17(6):e0267704. DOI: [10.1371/journal.pone.0267704](https://doi.org/10.1371/journal.pone.0267704)
4. Lamarthée B, Callemeyn J, Van Herck Y, Antoranz A, Anglicheau D, Boada P, et al. Transcriptional and spatial profiling of the kidney allograft unravels a central role for FcγRIII+ innate immune cells in rejection. *Nature Communications*. 2023;14:4359. DOI: [10.1038/s41467-023-39859-7](https://doi.org/10.1038/s41467-023-39859-7)
5. Discovery of cellular and genetic signatures of immune tolerance in kidney transplant recipients through single cell RNA sequencing analysis. *HLA*. 2023;102(3). PMID: [37038287](https://pubmed.ncbi.nlm.nih.gov/37038287/) | DOI: [10.1111/tan.15061](https://doi.org/10.1111/tan.15061)
6. Naesens M, Roufosse C, Haas M, Lefaucheur C, Mannon RB, Adam BA, et al. The Banff 2022 Kidney Meeting Report: Reappraisal of microvascular inflammation and the role of biopsy-based transcript diagnostics. *American Journal of Transplantation*. 2024;24(3):338–349. DOI: [10.1016/j.ajt.2023.10.016](https://doi.org/10.1016/j.ajt.2023.10.016)
7. Weidmann L, et al. Biopsy-Based Transcriptomics Support Rejection Monitoring Through Repeated Kidney Allograft Biopsies. *Kidney International Reports*. 2025. DOI: [10.1016/j.ekir.2025.04.043](https://doi.org/10.1016/j.ekir.2025.04.043)
8. Liu C, Jiang H, Zhu A, et al. Reduced T-cell stemness underlies Th17 expansion and graft dysfunction in kidney transplant recipients. *Frontiers in Genetics*. 2025;16:1588941. DOI: [10.3389/fgene.2025.1588941](https://doi.org/10.3389/fgene.2025.1588941)
9. Vaulet T, Koshy P, Wellekens K, Aubert O, Bottomley C, Callemeyn J, Naesens M, et al. Continuous indices to assess the phenotypic spectrum of kidney transplant rejection. *Nature Communications*. 2025;16:10417. DOI: [10.1038/s41467-025-65153-9](https://doi.org/10.1038/s41467-025-65153-9)
10. NCBI GEO Cohort Records (verified 2026-11-24/25): [GSE98320](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98320), [GSE129166](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129166) (PMID `31378695`), [GSE151671](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151671), [GSE298312](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE298312), [GSE224445](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224445).
