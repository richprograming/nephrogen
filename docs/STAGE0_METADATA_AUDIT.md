# NEPHROGEN — Stage 0 Real GEO Metadata & Platform Audit Report

**Audit Executed:** 2026-11-25 UTC  
**Machine-Readable Artifact:** `data/metadata/stage0_audit_report.json`  
**Scope:** Pre-modeling streaming inspection of official NCBI GEO Series Matrix files (`GSE98320`, `GSE129166`) and platform probe annotations (`GPL15207`, `GPL570`). **Zero models have been trained on real data in this stage.**

---

## 1. Audited File Integrity & Matrix Health

| Dataset / Platform | File Size | SHA-256 Digest (prefix) | Samples (`N`) | Probes / Features | Missing / Non-Numeric | Value Range & Scale |
| :--- | ---: | :--- | ---: | ---: | ---: | :--- |
| **`GSE98320`** (`GPL15207`) | 317.4 MB | `182b4846ab77...` | **1,208** | **49,395** probes | **0** / **0** | `[0.6818, 15.3805]` (log2 / normalized) |
| **`GSE129166`** (`GPL570`) | 63.1 MB | `e5f5ab8eb686...` | **212** | **54,675** probes | **0** / **0** | `[2.3154, 15.3006]` (log2 / normalized) |
| **`GPL15207`** (self SOFT) | — | `c2b0e23aa012...` | — | **49,395** probes (**18,838** unique symbols) | — | Column: `Gene Symbol` |
| **`GPL570`** (`.annot.gz`) | 8.1 MB | `d7cd44352127...` | — | **54,675** probes (**20,843** unique symbols) | — | Column: `Gene symbol` |

### Cross-Platform Gene Overlap (`GPL15207` ↔ `GPL570`)
Excluding ambiguous multi-gene probes (`///` with distinct symbols) and unmapped entries (`---`):
- **Unambiguous HGNC gene intersection:** **17,115 genes**
- **Coverage of `GPL15207` (`GSE98320`):** **90.85%** (17,115 / 18,838)
- **Coverage of `GPL570` (`GSE129166`):** **82.11%** (17,115 / 20,843)
- **Jaccard similarity:** **0.7584**

**Engineering Implication:** Cross-platform external validation from `GSE98320` → `GSE129166` retains >90% of the PrimeView transcriptome without requiring imputation of unmeasured genes.

---

## 2. Deep Metadata Findings — `GSE98320` (Primary Bulk Biopsy Discovery Cohort)

### 2.1 Verified Public Labels Available in Series Matrix
Inspection of all 19 metadata fields confirms that **`GSE98320` publicly provides BOTH histological Banff labels/lesion scores AND molecular archetype labels on the exact same 1,208 kidney allograft biopsies**:

1. **Histological Diagnosis (`d96`, `n = 1,208`, 0 missing):**
   - `NOMOA` (274), `ABMR` (215), `IFTA` (145), `Bord.` (109), `GN` (97), `AKI` (96), `TCMR` (87), `Mixed` (41), `TG` (40), `BK` (37), `Other` (25), `ABMRsusp` (24), `DiabNeph` (18).
2. **Individual Banff Histological Lesion Scores:**
   - `i` (955 non-missing), `t` (954), `g` (945), `cg` (940), `ct` (940), `ci` (939), `ptc` (937), `ah` (918), `v` (904), `cv` (863), `c4d` (1,208 with heterogeneous string codings: `0/1/2/3`, `Pos/pos`, `Neg/neg`, `Not done`, `Pending`, `trace`).
   - **Data Hygiene Catch:** Every numeric Banff lesion field contains exactly 1 literal `"#N/A!"` string requiring strict cleaning during Stage 1 ingestion.
3. **Molecular Archetype Cluster (`archetype cluster`, `n = 1,208`, 0 missing):**
   - Cluster `1` = 774 (No Rejection), Cluster `2` = 81 (TCMR), Cluster `3` = 27 (Mixed), Cluster `4` = 139 (Early ABMR), Cluster `5` = 136 (Fully-developed ABMR), Cluster `6` = 51 (Late ABMR).
4. **i-IFTA Subcohort (`in i-ifta set n=234?`, `mmdx`, `ifta`):**
   - 234 biopsies carry explicit `mmdx` labels (`NR=132`, `ABMR=66`, `TCMR=24`, `Mixed=12`) and `ifta` strata (`0`, `<10%`, `≥10%`).

### 2.2 Directly Observed Histology × Molecular Discordance (`d96` vs. `archetype cluster`)
Cross-tabulating `d96` against `archetype cluster` directly validates the scientific motivation of NEPHROGEN's primary research question:

| Histological `d96` (`n`) | Cluster 1 (NR) | Cluster 2 (TCMR) | Cluster 3 (Mixed) | Clusters 4–6 (ABMR spectrum) | Key Biological / Discordance Observation |
| :--- | ---: | ---: | ---: | ---: | :--- |
| `NOMOA` (274) | 240 (87.6%) | 3 | 0 | 31 (11.3%) | **12.4% subclinical molecular rejection** despite normal histology |
| `ABMR` (215) | **54 (25.1%)** | 2 | 3 | 156 (72.6%) | **25.1% histology-ABMR / molecular-NR discordance** |
| `TCMR` (87) | **27 (31.0%)** | 37 (42.5%) | 12 (13.8%) | **11 (12.6%)** | **31.0% molecular-NR** and **12.6% molecular Early-ABMR** |
| `Bord.` (109) | 79 (72.5%) | 7 (6.4%) | 1 | **22 (20.2%)** | Majority NR, but **27.5% show molecular rejection** (mostly Early-ABMR) |
| `Mixed` (41) | 3 | 6 | 9 | 23 | Distributed across TCMR, Mixed, and ABMR archetypes |
| `TG` (40) | 16 (40.0%) | 1 | 0 | 23 (57.5%) | Splits sharply between molecularly active ABMR vs. quiescent TG |
| `BK` (37) | 20 (54.1%) | **15 (40.5%)** | 0 | 2 | **Critical Confounder:** BK polyomavirus mimics molecular TCMR |

### 2.3 Confirmed Governance & Validation Constraints in `GSE98320`
- **No public `patient_id` or `center_id` field exists in the Series Matrix.** Although Reeve et al. (2017) report 1,208 biopsies from ~1,045 patients across 13 centers (~13.5% repeat biopsies), repeat-biopsy links cannot be reconstructed from public GEO metadata alone.
- **Methodological Consequence:** Internal CV on `GSE98320` **must be explicitly reported as biopsy-level stratified CV with potential repeat-biopsy overlap (~13.5%)**, NOT claimed as strictly patient-disjoint CV. External validation on an independent cohort (`GSE129166`) is therefore mandatory for every claim.

---

## 3. Deep Metadata Findings — `GSE129166` (Independent External Cohort)

### 3.1 Critical Compartment Split Caught by Stage 0 Audit
Contrary to naive assumptions that all 212 samples in `GSE129166` are kidney biopsies, the `tissue` field reveals **two distinct biological compartments**:
- **`kidney allograft biopsy`: `n = 95`**
- **`BLOOD` (peripheral blood): `n = 117`**

Pooling all 212 samples as a tissue validation set would have silently contaminated external evaluation with 55.2% peripheral blood profiles.

### 3.2 Label Distributions by Compartment (`abmr` and `tcmr`)

| Compartment (`n`) | No Rejection (`abmr=0, tcmr=0`) | Borderline Only (`abmr=0, tcmr=1`) | TCMR Only (`abmr=0, tcmr=2`) | ABMR Only (`abmr=1, tcmr=0`) | ABMR + Borderline (`abmr=1, tcmr=1`) | ABMR + TCMR (`abmr=1, tcmr=2`) | Total ABMR+ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Kidney Biopsy (`n = 95`)** | 60 | 11 | 2 | 15 | 5 | 2 | **22 (23.2%)** |
| **Peripheral Blood (`n = 117`)** | 70 | 13 | 4 | 21 | 6 | 3 | **30 (25.6%)** |

### 3.3 Pairing & Statistical Power Implications for Stage 1–2
1. **No Public 1:1 Blood–Biopsy Patient Key:** Sample titles (`BIOPSY_XXXX` vs. `Blood_YYYY`) share **0 identical numeric IDs**, despite sharing 72 `(date of sample, abmr, tcmr)` combinations. Without verified patient IDs, `GSE129166` blood and biopsy subsets will be evaluated as **separate compartment cohorts**, never assumed 1:1 paired.
2. **External Validation Endpoint Design:**
   - **Primary well-powered external endpoints on `GSE129166` Biopsy (`n = 95`):**
     - **Endpoint A:** `ABMR` (`n = 22`) vs. `No-ABMR` (`n = 73`)
     - **Endpoint B:** `Any Rejection / Borderline` (`n = 35`) vs. `No Rejection` (`n = 60`)
   - **Underpowered Endpoint (Exploratory Only):** Pure `TCMR` (`tcmr=2`) has only **4 biopsy cases** (`2` pure + `2` mixed); results on pure TCMR must carry wide bootstrap CIs and cannot support strong comparative claims.
   - **Cross-Compartment Transfer Stress Test (Hypothesis H3):** Models and cellular signatures trained on `GSE98320` kidney tissue will be evaluated separately on `GSE129166` Biopsy (`n = 95`) vs. `GSE129166` Blood (`n = 117`) to measure exact performance degradation across compartments on the same platform (`GPL570`) and clinical center.

---

## 4. Stage 0 Gate Verdict — Readiness for Stage 1 Unimodal Baselines

- **Gate Passed:** `GSE98320` and `GSE129166` have clean numeric matrices (0 NaNs), 17,115 overlapping unambiguous HGNC genes, rich paired histology + molecular labels in `GSE98320` (allowing direct discordance stratification), and an independent external cohort (`GSE129166`) split cleanly into Biopsy (`n = 95`) and Blood (`n = 117`).
- **Required Safeguards Locked for Stage 1:**
  1. Never treat `GSE98320` internal CV as patient-disjoint (explicitly disclose ~13.5% repeat-biopsy caveat).
  2. Never mix `GSE129166` Blood and Biopsy samples.
  3. Clean `"#N/A!"` and heterogeneous `c4d` strings in `GSE98320` explicitly.
  4. Treat `BK` nephropathy (`n = 37`) as a dedicated confounder-sensitivity stratum when evaluating TCMR signatures.
  5. Keep all `GSE98320` **archetype labels strictly separated** from histological training targets when evaluating histology prediction (zero target leakage between molecular cluster and histology outcome).
