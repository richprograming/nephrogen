# NEPHROGEN — Visual Identity & Communication Kit (GitHub + LinkedIn)

## 1. Brand Palette & Typography

| Token | Hex | Scientific Meaning |
| :--- | :--- | :--- |
| **Deep Lab Obsidian** | `#0B1120` | Primary dark research canvas |
| **Slate Panel** | `#0F172A` / `#1E293B` | Data cards, grids, and structural dividers |
| **Molecular Cyan** | `#22D3EE` | Bulk transcriptomics & concordant signals |
| **Cellular Emerald** | `#10B981` | Single-cell reference priors & validated calibration |
| **Discordance Rose** | `#FB7185` | Histology–molecular discordant strata & innate `FcγRIII+` highlight |

- **Primary UI / Editorial Font:** `Inter`
- **Metrics, Accessions (`GSE...`), p-values & Code:** `JetBrains Mono`

## 2. Official Brand Assets
- **Vector Logo (SVG):** `docs/brand/nephrogen-logo.svg` (also wired into `frontend/public/nephrogen-logo.svg` and `frontend/src/app/icon.svg`)
- **GitHub README Hero & Social Preview:** `docs/brand/nephrogen-github-banner.png`
- **LinkedIn Announcement Graphic:** `docs/brand/nephrogen-linkedin-card.png`
- **Publication Figures (300 DPI PNG + Vector SVG):** `docs/figures/fig1..fig4`

---

## 3. Ready-to-Use LinkedIn Post Draft (Português)

> **NEPHROGEN: quando a pesquisa científica é o produto — e o software é o instrumento.**
>
> Nas últimas semanas construí o **NEPHROGEN**, uma plataforma aberta de pesquisa em medicina computacional dedicada à imunobiologia de enxertos renais — partindo de uma regra rígida: nenhuma hipótese sem critério de falseamento, nenhum dado público usado sem auditoria de proveniência e nenhum resultado negativo escondido.
>
> Auditamos e integramos **5 coortes públicas reais do NCBI GEO** (1.420 perfis bulk em `GSE98320` e `GSE129166`, além de **55.267 células single-cell pós-QC** em matrizes esparsas de `GSE151671`, `GSE298312` e `GSE224445`), testando quatro hipóteses concorrentes (`H0`–`H3`) com controles negativos aleatórios, *split conformal prediction* e validação externa *cross-platform* (`GPL15207 → GPL570`).
>
> **Quatro achados concretos que chamaram atenção:**
> 1. **Armadilha de calibração sob *platform shift*:** modelos lineares atingiram AUROC externo de `0,983–0,986` para ABMR em `GSE129166`, mas colapsaram em calibração (Brier `0,28–0,68`) — enquanto `HistGradientBoosting` preservou calibração (Brier `0,084`, cobertura conformal `99%`).
> 2. **Decomposição mecanística da discordância:** 9 programas celulares derivados de scRNA-seq renal (`GSE151671`) separaram tanto rejeição subclínica em biópsias histologicamente normais (`NOMOA`, $r = +0,859$, $q < 10^{-4}$) quanto ABMR histológico molecularmente negativo ($r = -0,780$) pelo eixo `FcγRIII+ NK / endotélio ativado / macrófagos`.
> 3. **Compressão biológica de ~1.900×:** apenas 9 programas celulares renais atingiram o maior AUROC externo em `Any Rejection` (`0,921`, superando controles aleatórios com $p < 0,001$), mas empilhar features celulares ao bulk não rejeitou `H0` — e proporções celulares genéricas não separaram nefrite por poliomavírus BK de TCMR após correção FDR (resultado negativo reportado integralmente).
> 4. **Limites do sangue periférico (`H3`):** programas imunes de PBMC correlacionam fortemente com eixos imunes intragraft (até $\rho = 0,978$), mas falham em remodelamento fibrótico ($\rho \approx 0$) e em transferência *zero-shot* devido a confundimento por esteroides (`FKBP5`/`TSC22D3`) e tráfico periférico de células T.
>
> O repositório inclui código Python tipado (`mypy --strict`, `ruff`, 30 testes automatizados), figuras 300 DPI/SVG, rascunho de manuscrito IMRaD e um Explorer interativo somente-leitura (FastAPI + Next.js + Plotly) — estritamente para pesquisa computacional retrospectiva (não clínico).
>
> `#ComputationalMedicine #Bioinformatics #SingleCell #KidneyTransplantation #MachineLearning #OpenScience #AIResearch`

---

## 4. Ready-to-Use LinkedIn Post Draft (English)

> **Introducing NEPHROGEN — an open, falsification-first computational medicine platform for kidney allograft immunobiology.**
>
> Instead of building yet another unimodal rejection classifier, NEPHROGEN started with a strict rule: *scientific research is the product; software is the instrument.*
>
> Across **5 audited public NCBI GEO cohorts** (1,420 bulk transcriptomes from `GSE98320` & `GSE129166`, plus **55,267 post-QC sparse single cells** from `GSE151671`, `GSE298312`, and `GSE224445`), we tested four pre-specified competing hypotheses (`H0`–`H3`) under strict zero-leakage pipelines, matched random controls, and cross-platform external validation (`GPL15207 → GPL570`):
>
> - **Platform-Shift Calibration Trap:** Linear models achieved `0.983–0.986` external ABMR AUROC yet collapsed in probability calibration (`Brier 0.28–0.68`), whereas tree-based `HistGradientBoosting` maintained `Brier 0.084` and `99%` conformal coverage.
> - **Mechanistic Discordance Decomposition:** Kidney single-cell priors (`GSE151671`) resolved both subclinical rejection in histologically normal `NOMOA` biopsies (`r = +0.859`, $q < 10^{-4}$) and histology-ABMR/molecular-NR cases (`r = −0.780`) along the `FcγRIII+ NK / activated endothelium` axis.
> - **Honest Null & Negative Findings:** Naive bulk+cellular stacking did not reject `H0` ($p = 0.35–1.00$), and generic cell proportions did not separate BK polyomavirus nephropathy from TCMR after BH-FDR — while 9 kidney cellular programs alone reached our top external Any-Rejection AUROC (`0.921`, $p < 0.001$ vs random controls).
> - **Blood vs. Graft Boundaries (`H3`):** PBMC immune programs mirror intragraft immune axes ($\rho$ up to `0.978`) but show null fibrotic concordance and fail zero-shot in blood (`AUROC 0.43–0.54`) due to steroid (`FKBP5`/`TSC22D3`) and T-cell trafficking confounding.
>
> Full reproducible Python core (`mypy --strict`, 30 tests), 300 DPI/SVG figures, IMRaD manuscript draft, and a read-only FastAPI + Next.js/Plotly Explorer (strictly retrospective research — not for clinical diagnosis).
>
> `#ComputationalBiology #TransplantImmunology #SingleCell #MachineLearning #ReproducibleResearch #OpenScience`
