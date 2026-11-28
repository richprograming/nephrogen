"use client";

import { createContext, useCallback, useContext, useEffect, useState } from "react";

export type Locale = "en" | "pt" | "es";

export interface Messages {
  nav: {
    overview: string;
    overviewTitle: string;
    atlas: string;
    atlasTitle: string;
    genes: string;
    genesTitle: string;
    ablations: string;
    ablationsTitle: string;
    h3: string;
    h3Title: string;
    figures: string;
    figuresTitle: string;
    lab3d: string;
    lab3dTitle: string;
  };
  shell: {
    sidebarNotice: string;
    searchPlaceholder: string;
    researchOnly: string;
    copyLink: string;
    linkCopied: string;
    exportReport: string;
    guidedStory: string;
    exitStory: string;
    apiErrorTitle: string;
    apiErrorRun: string;
  };
  palette: {
    placeholder: string;
    noMatches: string;
    footerHint: string;
    groupViews: string;
    groupGenes: string;
    groupPresets: string;
    groupBiopsies: string;
  };
  overview: {
    statCohorts: string;
    statCohortsSub: string;
    statBulk: string;
    statCells: string;
    statExtAuc: string;
    discordanceTitle: string;
    discordanceSub: string;
    concordant: string;
    discordant: string;
    hypothesesTitle: string;
    provenanceTitle: string;
    colAccession: string;
    colPlatform: string;
    colState: string;
    colAudit: string;
    stateActive: string;
    stateAudited: string;
    h0Title: string;
    h0Status: string;
    h0Evidence: string;
    h1Title: string;
    h1Status: string;
    h1Evidence: string;
    h2Title: string;
    h2Status: string;
    h2Evidence: string;
    h3Title: string;
    h3Status: string;
    h3Evidence: string;
  };
  atlas: {
    allStratum: string;
    filterGsm: string;
    banffQuery: string;
    exportCsv: string;
    minMvi: string;
    minTubulitis: string;
    discordanceLabel: string;
    clearQuery: string;
    pcaMap: string;
    manifold3d: string;
    manifold3dSub: string;
    cohortTable: string;
    banffMatrix: string;
    banffMatrixSub: string;
    groupDiff: string;
    groupDiffSub: string;
    inspectorTitle: string;
    pinCompare: string;
    pinnedA: string;
    unpin: string;
    comparingVs: string;
    copy: string;
    copied: string;
    exportCard: string;
    histology: string;
    archetype: string;
    banffHeading: string;
    cellularHeading: string;
    tabRadar: string;
    tabZScores: string;
    tabNeighbors: string;
    compareBtn: string;
    emptyTitle: string;
    emptySub: string;
    resetFilters: string;
    mechanisticTitle: string;
  };
  genes: {
    modeSingle: string;
    modePair: string;
    modeSignature: string;
    modeVolcano: string;
    modeHeatmap: string;
    modeLeaderboard: string;
    leaderboardTitle: string;
    leaderboardSub: string;
    neighborsTitle: string;
    neighborsSub: string;
    neighborsLoadSig: string;
    heatmapTitle: string;
    heatmapSub: string;
    sigInputPlaceholder: string;
    sigRunBtn: string;
    sigPresetsLabel: string;
    sigRocTitle: string;
    sigDistTitle: string;
    sigDiscordanceTitle: string;
    volcanoTitle: string;
    volcanoSub: string;
    volcanoUp: string;
    volcanoDown: string;
    queryBtn: string;
    markersLabel: string;
    exportJson: string;
    statSymbol: string;
    statGse98320Auc: string;
    statExternal: string;
    statTopAxis: string;
    strataChartTitle: string;
    strataLegendNote: string;
    corrTitle: string;
    corrFooter: string;
    extBiopsyTitle: string;
    extBloodTitle: string;
    pairTitle: string;
    pairSub: string;
    pairSwap: string;
    pairGeneX: string;
    pairGeneY: string;
    pairDiscoveryRho: string;
    pairDiscoveryR: string;
    pairExtBiopsyRho: string;
    pairExtBloodRho: string;
    pairPresets: string;
  };
  ablations: {
    endpointA: string;
    endpointB: string;
    bkFprTitle: string;
    bkFprSub: string;
    conformalTitle: string;
    conformalSub: string;
    extBrierTitle: string;
    extBrierSub: string;
    trapTitle: string;
    trapSub: string;
    fourArmTitle: string;
    fourArmSub: string;
    bootstrapTitle: string;
    colComparison: string;
    cutoffTitle: string;
    cutoffSub: string;
  };
  h3: {
    immuneAxis: string;
    parenchymalAxis: string;
    tissueVsBlood: string;
    heatmapTitle: string;
    heatmapSub: string;
    confirmed: string;
    discrimTitle: string;
    discrimSub: string;
    failTitle: string;
    failSub: string;
    upIn: string;
    downIn: string;
  };
  figures: {
    barIntro: string;
    citationsTitle: string;
    citationsSub: string;
    copyBibtex: string;
    bibtexCopied: string;
    fitView: string;
    zoom100: string;
    tabFigures: string;
    tabManuscript: string;
    downloadMd: string;
    printManuscript: string;
  };
  lab3d: {
    modeTerrain: string;
    modeNephron: string;
    modeGeneCube: string;
    autoOrbit: string;
    stopOrbit: string;
    terrainTitle: string;
    terrainSub: string;
    beaconLabel: string;
    openInAtlas: string;
    elevationValues: string;
    archetypesLabel: string;
    nephronTitle: string;
    nephronSub: string;
    cubeTitle: string;
  };
  workspace: {
    savedBtn: string;
    drawerTitle: string;
    exportBtn: string;
    savedBiopsies: string;
    savedGenes: string;
    emptyBiopsies: string;
    emptyGenes: string;
    notesTitle: string;
    autoSaved: string;
    notesPlaceholder: string;
    clearAll: string;
    saveItem: string;
    savedItem: string;
    systemStatus: string;
    recentTitle: string;
  };
  shortcuts: {
    title: string;
    cmdPalette: string;
    switchViews: string;
    guidedStory: string;
    toggleNotebook: string;
    toggleSidebar: string;
    stepBiopsies: string;
    printPdf: string;
    openHelp: string;
    closeModal: string;
  };
}

const EN: Messages = {
  nav: {
    overview: "Overview",
    overviewTitle: "Study Overview",
    atlas: "Discordance Atlas",
    atlasTitle: "Discordance Atlas",
    genes: "Gene Explorer",
    genesTitle: "Gene Explorer (17,115 HGNC)",
    ablations: "Ablations & Shift",
    ablationsTitle: "Platform-Shift & Ablations",
    h3: "Cross-Compartment",
    h3Title: "Cross-Compartment Validation (H3)",
    figures: "Figures & Cite",
    figuresTitle: "Manuscript Figures & Citations",
    lab3d: "3D Allograft Lab",
    lab3dTitle: "3D Allograft Microenvironment & Terrain Lab",
  },
  shell: {
    sidebarNotice: "Retrospective research workbench on public GEO cohorts. Not for clinical diagnosis.",
    searchPlaceholder: "Search gene, GSM, or view...",
    researchOnly: "Research only",
    copyLink: "Copy link",
    linkCopied: "Link copied",
    exportReport: "Export .md",
    guidedStory: "Guided Story",
    exitStory: "Exit tour",
    apiErrorTitle: "Could not connect to the local NEPHROGEN FastAPI server.",
    apiErrorRun: "Run:",
  },
  palette: {
    placeholder: "Search 17,115 genes (CXCL11), GSM biopsy, or view...",
    noMatches: "No views, genes, or biopsies match your query.",
    footerHint: "↑↓ navigate · ↵ select · 1–6 switch views",
    groupViews: "Views",
    groupGenes: "Gene Queries (17,115 HGNC)",
    groupPresets: "Clinical Presets",
    groupBiopsies: "Biopsies (GSE98320)",
  },
  overview: {
    statCohorts: "Audited GEO cohorts",
    statCohortsSub: "Microarray + 10x + BD Rhapsody",
    statBulk: "Bulk transcriptomes",
    statCells: "Post-QC single cells",
    statExtAuc: "External biopsy AUROC (9 priors)",
    discordanceTitle: "GSE98320 Histology–Molecular Discordance by Stratum",
    discordanceSub: "Click any diagnostic stratum to open the Discordance Atlas filtered to that subgroup.",
    concordant: "Concordant",
    discordant: "Discordant",
    hypothesesTitle: "Hypothesis Evaluation (H0–H3)",
    provenanceTitle: "Audited Dataset Provenance",
    colAccession: "Accession",
    colPlatform: "Platform",
    colState: "State",
    colAudit: "Audit Findings & DOI",
    stateActive: "Active",
    stateAudited: "Audited",
    h0Title: "Sufficiency of Unimodal Bulk Transcriptomics",
    h0Status: "Not rejected",
    h0Evidence:
      "Appending 18 cellular priors directly to 17,115-gene bulk classifiers yielded non-significant ΔAUROC (p = 0.346–1.000); those linear projections already lie inside the bulk expression subspace.",
    h1Title: "Cellular-State Deconvolution & Discordance",
    h1Status: "Partially supported",
    h1Evidence:
      "9–18 kidney cellular priors (GSE151671) beat matched random controls everywhere (p < 0.001), reached 0.9214 external Any-Rejection AUROC, and resolved NOMOA subclinical and Hist-ABMR / Mol-NR discordance along FcγRIII+ NK / activated endothelium (r = +0.859 / −0.780, q < 0.0001).",
    h2Title: "Calibration Under Cross-Platform Shift",
    h2Status: "Supported",
    h2Evidence:
      "Linear bulk models collapsed externally under GPL15207 → GPL570 shift (Brier 0.477–0.685), while HistGradientBoosting held Brier 0.084 (ABMR) / 0.137 (Any Rej.) and 18 cellular priors cut L2 external Brier by −0.132 (p < 0.001).",
    h3Title: "Cross-Compartment Conservation (PBMC vs. Graft)",
    h3Status: "Confirmed",
    h3Evidence:
      "PBMC immune programs track intragraft immune axes strongly (mean |ρ| = 0.687, max 0.978, q = 0.002) with null fibrotic concordance (ρ = −0.013 to +0.036). Zero-shot PBMC dysfunction scores fail in blood (AUROC 0.43–0.54) due to steroid (FKBP5/TSC22D3) and T-cell trafficking confounding.",
  },
  atlas: {
    allStratum: "All (1,208)",
    filterGsm: "Filter GSM ID...",
    banffQuery: "Banff Query",
    exportCsv: "Export CSV",
    minMvi: "Min MVI (g+ptc):",
    minTubulitis: "Min Tubulitis (i+t):",
    discordanceLabel: "Discordance:",
    clearQuery: "Clear query",
    pcaMap: "PCA Map",
    manifold3d: "3D Manifold",
    manifold3dSub: "Interactive 3D WebGL cellular space — drag to orbit, click any biopsy to inspect",
    cohortTable: "Cohort Table",
    banffMatrix: "Banff Matrix",
    banffMatrixSub: "Dynamic 10×10 Spearman lesion correlation across the filtered biopsies",
    groupDiff: "Group Diff",
    groupDiffSub: "Live cellular & Banff mean difference (Group A − Group B) across any two cohorts",
    inspectorTitle: "Biopsy Inspector",
    pinCompare: "Pin to compare",
    pinnedA: "Pinned [A]",
    unpin: "Unpin",
    comparingVs: "Comparing vs pinned",
    copy: "Copy",
    copied: "Copied",
    exportCard: "Card .md",
    histology: "Histology",
    archetype: "Archetype",
    banffHeading: "Banff lesion subscores (0–3)",
    cellularHeading: "9-state cellular profile",
    tabRadar: "Radar",
    tabZScores: "Z-Scores",
    tabNeighbors: "Nearest (6)",
    compareBtn: "Compare",
    emptyTitle: "No biopsies match the current Banff / stratum criteria.",
    emptySub: "Relax the MVI/tubulitis thresholds or switch back to all 1,208 biopsies.",
    resetFilters: "Reset all filters",
    mechanisticTitle: "Mechanistic Cellular Decomposition (Mann-Whitney Rank-Biserial r, BH-FDR)",
  },
  genes: {
    modeSingle: "Single Gene",
    modePair: "Co-Expression (A × B)",
    modeSignature: "Signature Lab",
    modeVolcano: "Volcano DE (17,115)",
    modeHeatmap: "Pathway Heatmap",
    modeLeaderboard: "Top Biomarkers (17k)",
    leaderboardTitle: "Genome-Wide Biomarker Leaderboard (17,115 Harmonized HGNC Genes)",
    leaderboardSub: "Exact tie-aware AUROC across GSE98320 discovery, GSE129166 external biopsy, and peripheral blood — exposing the H3 tissue-blood gap gene by gene.",
    neighborsTitle: "Transcriptional Co-Expression Network (All 17,115 Genes in GSE98320)",
    neighborsSub: "Top positively and negatively correlated HGNC genes (exact Pearson r, n = 1,208). Click any symbol to pivot.",
    neighborsLoadSig: "Score top module in Signature Lab →",
    heatmapTitle: "Multi-Axis Allograft Pathway Heatmap (Mean Z-Score: GSE98320 Strata + External Biopsy vs Blood)",
    heatmapSub: "Click any gene row in the matrix or paste custom HGNC symbols to inspect multi-compartment divergence.",
    sigInputPlaceholder: "Paste HGNC genes (e.g. CXCL11, PLA1A, ROBO4, GNLY)...",
    sigRunBtn: "Score panel",
    sigPresetsLabel: "Panels:",
    sigRocTitle: "Multi-Cohort ROC Curve (Tissue vs. Peripheral Blood)",
    sigDistTitle: "Custom Signature Score Across GSE98320 Strata",
    sigDiscordanceTitle: "Discordance Subgroup Separation (Mann-Whitney r)",
    volcanoTitle: "Genome-Wide Differential Expression (17,115 Genes, Welch t-test + BH-FDR)",
    volcanoSub: "Click any gene dot or table row to inspect Tissue vs. Blood AUROC in Single Gene mode.",
    volcanoUp: "Top Upregulated",
    volcanoDown: "Top Downregulated",
    queryBtn: "Query",
    markersLabel: "Markers:",
    exportJson: "Export gene JSON",
    statSymbol: "Queried HGNC symbol",
    statGse98320Auc: "GSE98320 single-gene AUROC",
    statExternal: "External GSE129166 (Biopsy vs Blood)",
    statTopAxis: "Top intragraft cellular axis",
    strataChartTitle: "Expression Across GSE98320 Discordance & Histological Strata",
    strataLegendNote: "Crimson = discordant subgroups · Blue = concordant ABMR",
    corrTitle: "Spearman Correlation With 9 Kidney Cellular States",
    corrFooter: "Computed live across all 1,208 GSE98320 biopsies from the 17,115-gene harmonized matrix.",
    extBiopsyTitle: "External Kidney Biopsy Validation (GSE129166, n=95)",
    extBloodTitle: "External Peripheral Blood Compartment (GSE129166, n=117)",
    pairTitle: "Live Two-Gene Co-Expression Across 1,208 GSE98320 Biopsies",
    pairSub: "Each point is an audited allograft biopsy colored by ABMR histological–molecular concordance.",
    pairSwap: "Swap X/Y",
    pairGeneX: "Gene X",
    pairGeneY: "Gene Y",
    pairDiscoveryRho: "GSE98320 Spearman ρ (n=1,208)",
    pairDiscoveryR: "GSE98320 Pearson r (n=1,208)",
    pairExtBiopsyRho: "External Biopsy ρ (GSE129166, n=95)",
    pairExtBloodRho: "Peripheral Blood ρ (GSE129166, n=117)",
    pairPresets: "Pairs:",
  },
  ablations: {
    endpointA: "Endpoint A: ABMR vs Rest",
    endpointB: "Endpoint B: Any Rejection vs NR",
    bkFprTitle: "BKV nephropathy FPR",
    bkFprSub: "Viral tubulointerstitial mimicry rate at p ≥ 0.5",
    conformalTitle: "Conformal ambiguity (Concordant vs Discordant)",
    conformalSub: "Split-conformal ambiguous set rate (α = 0.10)",
    extBrierTitle: "External GSE129166 Biopsy Brier (Bulk → Cellular)",
    extBrierSub: "Lower is better calibrated",
    trapTitle: "Platform-Shift Calibration Trap (GSE129166 Biopsy, n=95)",
    trapSub: "High AUROC (right) with high Brier (top) exposes linear collapse; calibrated models sit bottom-right.",
    fourArmTitle: "Four-Arm Ablation vs. Random Controls",
    fourArmSub: "18 cellular priors (Arm B) outperform matched-size random gene sets (Arm D, p < 0.001) everywhere.",
    bootstrapTitle: "Paired Bootstrap Hypothesis Tests (1,000 Stratified Resamples)",
    colComparison: "Comparison",
    cutoffTitle: "Live Operating-Point & BKV Confounder Threshold Simulator (GSE98320, n = 1,208)",
    cutoffSub: "Slide the z-score cutoff on any kidney cellular program to inspect real Sensitivity, Specificity, Subclinical NOMOA+ capture, and BKV false-positive tradeoff.",
  },
  h3: {
    immuneAxis: "Immune axis conservation",
    parenchymalAxis: "Parenchymal / fibrotic axis",
    tissueVsBlood: "External tissue vs. blood ceiling",
    heatmapTitle: "Spearman Concordance Matrix (PBMC Programs × Intragraft Axes in GSE98320)",
    heatmapSub: "Cell-type immune programs conserve across compartments; raw blood differential signatures invert or collapse.",
    confirmed: "H3 confirmed",
    discrimTitle: "Tissue vs. Peripheral Blood Discrimination (GSE129166)",
    discrimSub: "In peripheral blood (n=117), ABMR equals random control (0.559); Any Rejection reaches 0.647 vs 0.921 in biopsy.",
    failTitle: "Why Zero-Shot PBMC Dysfunction Signatures Fail",
    failSub: "Top differentially expressed genes extracted directly from GSE298312 and GSE224445:",
    upIn: "Up in",
    downIn: "Down in",
  },
  figures: {
    barIntro: "300 DPI PNG and vector SVG figures generated from audited artifacts. Click any figure to inspect full-screen.",
    citationsTitle: "Verified Cohort Citations & Reproducibility Reference",
    citationsSub: "Exact NCBI GEO accessions and peer-reviewed DOIs audited in Stage 0–3.",
    copyBibtex: "Copy BibTeX",
    bibtexCopied: "BibTeX copied",
    fitView: "Fit view",
    zoom100: "100% zoom",
    tabFigures: "Figures & BibTeX",
    tabManuscript: "Full IMRaD Manuscript",
    downloadMd: "Download .md",
    printManuscript: "Print / PDF",
  },
  lab3d: {
    modeTerrain: "3D Rejection Terrain",
    modeNephron: "3D Nephron Twin",
    modeGeneCube: "3D Gene Cube (X×Y×Z)",
    autoOrbit: "Auto-Orbit 3D",
    stopOrbit: "Stop Orbit",
    terrainTitle: "3D Topographic Rejection Landscape (GSE98320 Cellular Manifold)",
    terrainSub: "Smooth Gaussian elevation surface over 1,208 biopsies with projected floor contours and live biopsy beacon.",
    beaconLabel: "Active 3D biopsy beacon",
    openInAtlas: "Open in Atlas →",
    elevationValues: "Click any biological elevation field to project onto Z:",
    archetypesLabel: "Archetypes:",
    nephronTitle: "3D Kidney Allograft Micro-Anatomy Twin",
    nephronSub: "Parametric 3D glomerulus, peritubular capillaries, renal tubule & immune infiltrate driven live by Banff + scRNA z-scores.",
    cubeTitle: "3D Gene Co-Expression Cube (1,208 GSE98320 Biopsies)",
  },
  workspace: {
    savedBtn: "Notebook",
    drawerTitle: "Research Notebook & Saved Items",
    exportBtn: "Export .md",
    savedBiopsies: "Saved Biopsies",
    savedGenes: "Saved Genes",
    emptyBiopsies: "Click Save inside the Biopsy Inspector to bookmark samples here.",
    emptyGenes: "Click Save inside Gene Explorer to bookmark HGNC symbols here.",
    notesTitle: "Session Notes",
    autoSaved: "Auto-saved",
    notesPlaceholder: "Record discordant GSM IDs, candidate biomarkers, or hypotheses...",
    clearAll: "Clear notebook",
    saveItem: "Save",
    savedItem: "Saved",
    systemStatus: "API & Artifacts",
    recentTitle: "Recently Viewed",
  },
  shortcuts: {
    title: "Keyboard Shortcuts",
    cmdPalette: "Open Command Palette (genes, GSM, views)",
    switchViews: "Switch between modules 1–7",
    guidedStory: "Toggle Guided Presentation Story",
    toggleNotebook: "Open Research Notebook & Bookmarks",
    toggleSidebar: "Collapse / expand navigation rail",
    stepBiopsies: "Step previous / next biopsy in Atlas",
    printPdf: "Print clean PDF report of current view",
    openHelp: "Show this shortcuts reference",
    closeModal: "Close active dialog or drawer",
  },
};

const PT: Messages = {
  nav: {
    overview: "Visão Geral",
    overviewTitle: "Visão Geral do Estudo",
    atlas: "Atlas de Discordância",
    atlasTitle: "Atlas de Discordância",
    genes: "Explorador de Genes",
    genesTitle: "Explorador de Genes (17.115 HGNC)",
    ablations: "Ablações & Desvio",
    ablationsTitle: "Desvio de Plataforma & Ablações",
    h3: "Cross-Compartment",
    h3Title: "Validação Entre Compartimentos (H3)",
    figures: "Figuras & Citação",
    figuresTitle: "Figuras do Manuscrito & Citações",
    lab3d: "Lab 3D do Enxerto",
    lab3dTitle: "Laboratório 3D do Aloenxerto & Microambiente",
  },
  shell: {
    sidebarNotice: "Bancada de pesquisa retrospectiva em coortes públicas GEO. Não é para diagnóstico clínico.",
    searchPlaceholder: "Buscar gene, GSM ou tela...",
    researchOnly: "Uso científico",
    copyLink: "Copiar link",
    linkCopied: "Link copiado",
    exportReport: "Exportar .md",
    guidedStory: "Tour Guiado",
    exitStory: "Sair do tour",
    apiErrorTitle: "Não foi possível conectar ao servidor local FastAPI do NEPHROGEN.",
    apiErrorRun: "Execute:",
  },
  palette: {
    placeholder: "Buscar nos 17.115 genes (CXCL11), biópsia GSM ou módulo...",
    noMatches: "Nenhum módulo, gene ou biópsia corresponde à busca.",
    footerHint: "↑↓ navegar · ↵ selecionar · 1–6 trocar módulo",
    groupViews: "Módulos",
    groupGenes: "Consultas de Genes (17.115 HGNC)",
    groupPresets: "Atalhos Clínicos",
    groupBiopsies: "Biópsias (GSE98320)",
  },
  overview: {
    statCohorts: "Coortes GEO auditadas",
    statCohortsSub: "Microarray + 10x + BD Rhapsody",
    statBulk: "Transcriptomas bulk",
    statCells: "Células únicas pós-QC",
    statExtAuc: "AUROC externo em biópsia (9 priors)",
    discordanceTitle: "Discordância Histologia–Molecular no GSE98320 por Estrato",
    discordanceSub: "Clique em qualquer estrato diagnóstico para abrir o Atlas de Discordância já filtrado.",
    concordant: "Concordante",
    discordant: "Discordante",
    hypothesesTitle: "Avaliação Empírica das Hipóteses (H0–H3)",
    provenanceTitle: "Proveniência das Coortes Auditadas",
    colAccession: "Acesso GEO",
    colPlatform: "Plataforma",
    colState: "Estado",
    colAudit: "Achados de Auditoria & DOI",
    stateActive: "Ativa",
    stateAudited: "Auditada",
    h0Title: "Suficiência da Transcriptômica Bulk Unimodal",
    h0Status: "Não rejeitada",
    h0Evidence:
      "Empilhar 18 priors celulares diretamente nos classificadores bulk (17.115 genes) gerou ΔAUROC não significativo (p = 0,346–1,000), pois essas projeções lineares já residem no subespaço bulk.",
    h1Title: "Deconvolução Celular & Resolução de Discordância",
    h1Status: "Parcialmente suportada",
    h1Evidence:
      "9–18 priors renais (GSE151671) superaram controles aleatórios em todos os cenários (p < 0,001), atingiram 0,9214 de AUROC externo em Qualquer Rejeição e decompuseram NOMOA subclínica e Hist-ABMR / Mol-NR no eixo NK FcγRIII+ / endotélio ativado (r = +0,859 / −0,780, q < 0,0001).",
    h2Title: "Calibração sob Desvio Entre Plataformas",
    h2Status: "Suportada",
    h2Evidence:
      "Modelos lineares bulk colapsaram na calibração externa sob desvio GPL15207 → GPL570 (Brier 0,477–0,685), enquanto HistGradientBoosting manteve Brier 0,084 (ABMR) / 0,137 (Qualquer Rej.) e 18 priors celulares reduziram o Brier externo L2 em −0,132 (p < 0,001).",
    h3Title: "Conservação Entre Compartimentos (PBMC vs. Enxerto)",
    h3Status: "Confirmada",
    h3Evidence:
      "Programas imunes de PBMC acompanham fortemente os eixos imunes intra-enxerto (média |ρ| = 0,687, máx 0,978, q = 0,002), com concordância fibrótica nula (ρ = −0,013 a +0,036). Assinaturas brutas de PBMC falham no sangue (AUROC 0,43–0,54) por confusão de corticoides (FKBP5/TSC22D3) e tráfego de linfócitos T.",
  },
  atlas: {
    allStratum: "Todas (1.208)",
    filterGsm: "Filtrar ID GSM...",
    banffQuery: "Filtro Banff",
    exportCsv: "Exportar CSV",
    minMvi: "MVI mín. (g+ptc):",
    minTubulitis: "Tubulite mín. (i+t):",
    discordanceLabel: "Discordância:",
    clearQuery: "Limpar filtro",
    pcaMap: "Mapa PCA",
    manifold3d: "Espaço 3D",
    manifold3dSub: "Espaço celular WebGL 3D interativo — arraste para girar e clique em qualquer biópsia",
    cohortTable: "Tabela da Coorte",
    banffMatrix: "Matriz Banff",
    banffMatrixSub: "Correlação Spearman 10×10 dinâmica das lesões Banff nas biópsias filtradas",
    groupDiff: "Comparar Grupos",
    groupDiffSub: "Diferença média ao vivo (Grupo A − Grupo B) em 9 estados celulares e 10 lesões Banff",
    inspectorTitle: "Inspetor de Biópsia",
    pinCompare: "Fixar p/ comparar",
    pinnedA: "Fixada [A]",
    unpin: "Soltar",
    comparingVs: "Comparando com fixada",
    copy: "Copiar",
    copied: "Copiado",
    exportCard: "Ficha .md",
    histology: "Histologia",
    archetype: "Arquétipo",
    banffHeading: "Subescores Banff (0–3)",
    cellularHeading: "Perfil celular em 9 estados",
    tabRadar: "Radar",
    tabZScores: "Escores Z",
    tabNeighbors: "Vizinhos (6)",
    compareBtn: "Comparar",
    emptyTitle: "Nenhuma biópsia atende aos critérios Banff / estrato atuais.",
    emptySub: "Reduza os limiares de MVI/tubulite ou volte para todas as 1.208 biópsias.",
    resetFilters: "Resetar filtros",
    mechanisticTitle: "Decomposição Celular Mecanística (Mann-Whitney Rank-Biserial r, BH-FDR)",
  },
  genes: {
    modeSingle: "Gene Único",
    modePair: "Co-Expressão (A × B)",
    modeSignature: "Lab de Assinaturas",
    modeVolcano: "Volcano DE (17.115)",
    modeHeatmap: "Heatmap de Vias",
    modeLeaderboard: "Ranking 17k Genes",
    leaderboardTitle: "Ranking Genômico de Biomarcadores (17.115 Genes HGNC Harmonizados)",
    leaderboardSub: "AUROC exato nos 17.115 genes entre descoberta (GSE98320), biópsia externa (GSE129166) e sangue periférico — evidenciando o abismo tecido vs. sangue (H3).",
    neighborsTitle: "Rede de Co-Expressão Transcricional (Todos os 17.115 Genes no GSE98320)",
    neighborsSub: "Genes mais correlacionados positiva e negativamente (Pearson r exato, n = 1.208). Clique em qualquer gene para navegar.",
    neighborsLoadSig: "Avaliar módulo no Lab de Assinaturas →",
    heatmapTitle: "Heatmap Multi-Eixo de Vias do Aloenxerto (Escore Z Médio: Estratos GSE98320 + Biópsia Externa vs Sangue)",
    heatmapSub: "Compare em uma única matriz os módulos IFN-γ/NK, Célula T, Fibrose e Corticoide entre tecido e sangue.",
    sigInputPlaceholder: "Cole genes HGNC (ex: CXCL11, PLA1A, ROBO4, GNLY)...",
    sigRunBtn: "Avaliar painel",
    sigPresetsLabel: "Painéis:",
    sigRocTitle: "Curva ROC Multi-Coorte (Tecido vs. Sangue Periférico)",
    sigDistTitle: "Escore da Assinatura nos Estratos do GSE98320",
    sigDiscordanceTitle: "Separação nos Subgrupos Discordantes (Mann-Whitney r)",
    volcanoTitle: "Expressão Diferencial Genômica (17.115 Genes, Welch t + BH-FDR)",
    volcanoSub: "Clique em qualquer ponto ou gene da tabela para abrir a validação Tecido vs. Sangue.",
    volcanoUp: "Mais Aumentados",
    volcanoDown: "Mais Reduzidos",
    queryBtn: "Consultar",
    markersLabel: "Marcadores:",
    exportJson: "Exportar JSON",
    statSymbol: "Símbolo HGNC consultado",
    statGse98320Auc: "AUROC univariado (GSE98320)",
    statExternal: "Externo GSE129166 (Biópsia vs Sangue)",
    statTopAxis: "Principal eixo celular intra-enxerto",
    strataChartTitle: "Expressão nos Estratos de Discordância e Histologia (GSE98320)",
    strataLegendNote: "Carmesim = subgrupos discordantes · Azul = ABMR concordante",
    corrTitle: "Correlação de Spearman com 9 Estados Celulares Renais",
    corrFooter: "Calculado ao vivo nas 1.208 biópsias do GSE98320 sobre a matriz harmonizada de 17.115 genes.",
    extBiopsyTitle: "Validação Externa em Biópsia Renal (GSE129166, n=95)",
    extBloodTitle: "Compartimento de Sangue Periférico (GSE129166, n=117)",
    pairTitle: "Co-Expressão Ao Vivo Entre Dois Genes nas 1.208 Biópsias (GSE98320)",
    pairSub: "Cada ponto é uma biópsia auditada colorida por concordância histologia–molecular de ABMR.",
    pairSwap: "Inverter X/Y",
    pairGeneX: "Gene X",
    pairGeneY: "Gene Y",
    pairDiscoveryRho: "Spearman ρ GSE98320 (n=1.208)",
    pairDiscoveryR: "Pearson r GSE98320 (n=1.208)",
    pairExtBiopsyRho: "ρ Biópsia Externa (GSE129166, n=95)",
    pairExtBloodRho: "ρ Sangue Periférico (GSE129166, n=117)",
    pairPresets: "Pares:",
  },
  ablations: {
    endpointA: "Desfecho A: ABMR vs Resto",
    endpointB: "Desfecho B: Qualquer Rejeição vs NR",
    bkFprTitle: "Falso-positivo em Nefropatia por BKV",
    bkFprSub: "Taxa de mimetismo viral tubulointersticial em p ≥ 0,5",
    conformalTitle: "Ambiguidade Conformal (Concordante vs Discordante)",
    conformalSub: "Taxa de conjuntos ambíguos split-conformal (α = 0,10)",
    extBrierTitle: "Brier Externo Biópsia GSE129166 (Bulk → Celular)",
    extBrierSub: "Menor indica melhor calibração probabilística",
    trapTitle: "Armadilha de Calibração sob Desvio de Plataforma (GSE129166, n=95)",
    trapSub: "AUROC alto (direita) com Brier alto (topo) expõe colapso linear; modelos calibrados ficam embaixo à direita.",
    fourArmTitle: "Ablação em 4 Braços vs. Controles Aleatórios Pareados",
    fourArmSub: "18 priors celulares (Braço B) superam genes aleatórios de mesmo tamanho (Braço D, p < 0,001).",
    bootstrapTitle: "Testes de Hipótese Bootstrap Pareados (1.000 Reamostragens Estratificadas)",
    colComparison: "Comparação",
    cutoffTitle: "Simulador Ao Vivo de Ponto de Corte & Confusão por BKV (GSE98320, n = 1.208)",
    cutoffSub: "Deslize o limiar z-score em qualquer programa celular renal para medir Sensibilidade, Especificidade, captura de NOMOA subclínica e falso-positivo em BKV.",
  },
  h3: {
    immuneAxis: "Conservação do eixo imune",
    parenchymalAxis: "Eixo parenquimatoso / fibrótico",
    tissueVsBlood: "Teto externo tecido vs. sangue",
    heatmapTitle: "Matriz de Concordância Spearman (Programas PBMC × Eixos Intra-Enxerto no GSE98320)",
    heatmapSub: "Programas celulares imunes conservam entre compartimentos; assinaturas brutas de sangue invertem ou colapsam.",
    confirmed: "H3 confirmada",
    discrimTitle: "Discriminação Tecido vs. Sangue Periférico (GSE129166)",
    discrimSub: "No sangue (n=117), ABMR equivale ao acaso (0,559); Qualquer Rejeição atinge 0,647 contra 0,921 na biópsia.",
    failTitle: "Por Que Assinaturas Brutas de PBMC Falham em Zero-Shot",
    failSub: "Principais genes diferencialmente expressos extraídos diretamente do GSE298312 e GSE224445:",
    upIn: "Aumentados em",
    downIn: "Reduzidos em",
  },
  figures: {
    barIntro: "Figuras em PNG 300 DPI e SVG vetorial geradas dos artefatos auditados. Clique em qualquer figura para ampliar.",
    citationsTitle: "Citações Verificadas das Coortes & Referência de Reprodutibilidade",
    citationsSub: "Acessos oficiais NCBI GEO e DOIs revisados por pares auditados nas Etapas 0–3.",
    copyBibtex: "Copiar BibTeX",
    bibtexCopied: "BibTeX copiado",
    fitView: "Ajustar tela",
    zoom100: "Zoom 100%",
    tabFigures: "Figuras & BibTeX",
    tabManuscript: "Manuscrito IMRaD Completo",
    downloadMd: "Baixar .md",
    printManuscript: "Imprimir / PDF",
  },
  lab3d: {
    modeTerrain: "Terreno 3D de Rejeição",
    modeNephron: "Gêmeo 3D do Néfron",
    modeGeneCube: "Cubo 3D de Genes (X×Y×Z)",
    autoOrbit: "Girar 3D",
    stopOrbit: "Parar Giro",
    terrainTitle: "Paisagem Topográfica 3D de Rejeição (Espaço Celular GSE98320)",
    terrainSub: "Superfície Gaussiana contínua sobre 1.208 biópsias com curvas de nível projetadas e pino-guia da biópsia selecionada.",
    beaconLabel: "Biópsia ativa no terreno 3D",
    openInAtlas: "Abrir no Atlas →",
    elevationValues: "Clique em qualquer eixo biológico para projetar na altura Z:",
    archetypesLabel: "Arquétipos:",
    nephronTitle: "Gêmeo 3D Microanatômico do Aloenxerto Renal",
    nephronSub: "Glomérulo, capilares peritubulares, túbulo renal e infiltrado imune em 3D guiados ao vivo pelos escores Banff + z-scores single-cell.",
    cubeTitle: "Cubo 3D de Co-Expressão Gênica (1.208 Biópsias GSE98320)",
  },
  workspace: {
    savedBtn: "Caderno",
    drawerTitle: "Caderno de Pesquisa & Itens Salvos",
    exportBtn: "Exportar .md",
    savedBiopsies: "Biópsias Salvas",
    savedGenes: "Genes Salvos",
    emptyBiopsies: "Clique em Salvar no Inspetor de Biópsia para guardar amostras aqui.",
    emptyGenes: "Clique em Salvar no Explorador de Genes para favoritar símbolos HGNC.",
    notesTitle: "Anotações da Sessão",
    autoSaved: "Salvo automaticamente",
    notesPlaceholder: "Anote GSMs discordantes, biomarcadores candidatos ou observações...",
    clearAll: "Limpar caderno",
    saveItem: "Salvar",
    savedItem: "Salvo",
    systemStatus: "Status API & Artefatos",
    recentTitle: "Visualizados Recentemente",
  },
  shortcuts: {
    title: "Atalhos de Teclado",
    cmdPalette: "Abrir busca rápida (genes, GSMs, módulos)",
    switchViews: "Alternar entre os módulos 1–7",
    guidedStory: "Abrir / fechar Tour Guiado de apresentação",
    toggleNotebook: "Abrir Caderno de Pesquisa & Salvos",
    toggleSidebar: "Recolher / expandir barra lateral",
    stepBiopsies: "Avançar / voltar biópsia no Atlas",
    printPdf: "Imprimir / salvar PDF limpo da tela atual",
    openHelp: "Mostrar esta janela de atalhos",
    closeModal: "Fechar modal ou painel aberto",
  },
};

const ES: Messages = {
  nav: {
    overview: "Resumen",
    overviewTitle: "Resumen del Estudio",
    atlas: "Atlas de Discordancia",
    atlasTitle: "Atlas de Discordancia",
    genes: "Explorador de Genes",
    genesTitle: "Explorador de Genes (17.115 HGNC)",
    ablations: "Ablaciones y Cambio",
    ablationsTitle: "Cambio de Plataforma y Ablaciones",
    h3: "Inter-Compartimento",
    h3Title: "Validación Inter-Compartimento (H3)",
    figures: "Figuras y Citas",
    figuresTitle: "Figuras del Manuscrito y Citas",
    lab3d: "Lab 3D del Injerto",
    lab3dTitle: "Laboratorio 3D del Aloinjerto y Microambiente",
  },
  shell: {
    sidebarNotice: "Plataforma de investigación retrospectiva sobre cohortes GEO públicas. No apta para diagnóstico clínico.",
    searchPlaceholder: "Buscar gen, GSM o vista...",
    researchOnly: "Solo investigación",
    copyLink: "Copiar enlace",
    linkCopied: "Enlace copiado",
    exportReport: "Exportar .md",
    guidedStory: "Recorrido Guiado",
    exitStory: "Salir",
    apiErrorTitle: "No se pudo conectar con el servidor local FastAPI de NEPHROGEN.",
    apiErrorRun: "Ejecuta:",
  },
  palette: {
    placeholder: "Buscar en 17.115 genes (CXCL11), biopsia GSM o vista...",
    noMatches: "Ninguna vista, gen o biopsia coincide con la búsqueda.",
    footerHint: "↑↓ navegar · ↵ seleccionar · 1–6 cambiar vista",
    groupViews: "Vistas",
    groupGenes: "Consultas de Genes (17.115 HGNC)",
    groupPresets: "Accesos Clínicos",
    groupBiopsies: "Biopsias (GSE98320)",
  },
  overview: {
    statCohorts: "Cohortes GEO auditadas",
    statCohortsSub: "Microarray + 10x + BD Rhapsody",
    statBulk: "Transcriptomas bulk",
    statCells: "Células únicas post-QC",
    statExtAuc: "AUROC externo en biopsia (9 priors)",
    discordanceTitle: "Discordancia Histología–Molecular en GSE98320 por Estrato",
    discordanceSub: "Haz clic en cualquier estrato diagnóstico para abrir el Atlas filtrado en ese subgrupo.",
    concordant: "Concordante",
    discordant: "Discordante",
    hypothesesTitle: "Evaluación Empírica de Hipótesis (H0–H3)",
    provenanceTitle: "Procedencia de Cohortes Auditadas",
    colAccession: "Acceso GEO",
    colPlatform: "Plataforma",
    colState: "Estado",
    colAudit: "Hallazgos de Auditoría y DOI",
    stateActive: "Activa",
    stateAudited: "Auditada",
    h0Title: "Suficiencia de la Transcriptómica Bulk Unimodal",
    h0Status: "No rechazada",
    h0Evidence:
      "Añadir 18 priors celulares a clasificadores bulk de 17.115 genes produjo ΔAUROC no significativo (p = 0,346–1,000), ya que esas proyecciones lineales residen en el subespacio bulk.",
    h1Title: "Deconvolución Celular y Resolución de Discordancia",
    h1Status: "Parcialmente respaldada",
    h1Evidence:
      "9–18 priors renales (GSE151671) superaron controles aleatorios en todos los casos (p < 0,001), alcanzaron 0,9214 de AUROC externo en Cualquier Rechazo y resolvieron NOMOA subclínica e Hist-ABMR / Mol-NR mediante NK FcγRIII+ / endotelio activado (r = +0,859 / −0,780, q < 0,0001).",
    h2Title: "Calibración bajo Cambio de Plataforma",
    h2Status: "Respaldada",
    h2Evidence:
      "Los modelos lineales bulk colapsaron en calibración externa bajo GPL15207 → GPL570 (Brier 0,477–0,685), mientras HistGradientBoosting mantuvo Brier 0,084 (ABMR) / 0,137 (Cualquier Rech.) y 18 priors celulares redujeron el Brier externo L2 en −0,132 (p < 0,001).",
    h3Title: "Conservación Inter-Compartimento (PBMC vs. Injerto)",
    h3Status: "Confirmada",
    h3Evidence:
      "Los programas inmunes de PBMC siguen los ejes inmunes intragraft (media |ρ| = 0,687, máx 0,978, q = 0,002) con concordancia fibrótica nula (ρ = −0,013 a +0,036). Las firmas brutas de PBMC fallan en sangre (AUROC 0,43–0,54) por confusión esteroidea (FKBP5/TSC22D3) y tráfico de células T.",
  },
  atlas: {
    allStratum: "Todas (1.208)",
    filterGsm: "Filtrar ID GSM...",
    banffQuery: "Filtro Banff",
    exportCsv: "Exportar CSV",
    minMvi: "MVI mín. (g+ptc):",
    minTubulitis: "Tubulitis mín. (i+t):",
    discordanceLabel: "Discordancia:",
    clearQuery: "Limpiar filtro",
    pcaMap: "Mapa PCA",
    manifold3d: "Espacio 3D",
    manifold3dSub: "Espacio celular WebGL 3D interactivo — arrastra para rotar y haz clic en cualquier biopsia",
    cohortTable: "Tabla de Cohorte",
    banffMatrix: "Matriz Banff",
    banffMatrixSub: "Correlación Spearman 10×10 dinámica de lesiones Banff en biopsias filtradas",
    groupDiff: "Comparar Grupos",
    groupDiffSub: "Diferencia media en vivo (Grupo A − Grupo B) en 9 estados celulares y 10 lesiones Banff",
    inspectorTitle: "Inspector de Biopsia",
    pinCompare: "Fijar p/ comparar",
    pinnedA: "Fijada [A]",
    unpin: "Soltar",
    comparingVs: "Comparando con fijada",
    copy: "Copiar",
    copied: "Copiado",
    exportCard: "Ficha .md",
    histology: "Histología",
    archetype: "Arquetipo",
    banffHeading: "Subpuntuaciones Banff (0–3)",
    cellularHeading: "Perfil celular en 9 estados",
    tabRadar: "Radar",
    tabZScores: "Puntajes Z",
    tabNeighbors: "Vecinos (6)",
    compareBtn: "Comparar",
    emptyTitle: "Ninguna biopsia cumple los criterios Banff / estrato actuales.",
    emptySub: "Relaja los umbrales de MVI/tubulitis o vuelve a las 1.208 biopsias.",
    resetFilters: "Restablecer filtros",
    mechanisticTitle: "Descomposición Celular Mecanística (Mann-Whitney Rank-Biserial r, BH-FDR)",
  },
  genes: {
    modeSingle: "Gen Único",
    modePair: "Co-Expresión (A × B)",
    modeSignature: "Lab de Firmas",
    modeVolcano: "Volcano DE (17.115)",
    modeHeatmap: "Heatmap de Vías",
    modeLeaderboard: "Ranking 17k Genes",
    leaderboardTitle: "Ranking Genómico de Biomarcadores (17.115 Genes HGNC Armonizados)",
    leaderboardSub: "AUROC exacto en 17.115 genes entre descubrimiento (GSE98320), biopsia externa (GSE129166) y sangre periférica — exponiendo la brecha tejido-sangre (H3).",
    neighborsTitle: "Red de Co-Expresión Transcripcional (Todos los 17.115 Genes en GSE98320)",
    neighborsSub: "Genes más correlacionados positiva y negativamente (Pearson r exacto, n = 1.208). Haz clic en cualquier gen para pivotar.",
    neighborsLoadSig: "Evaluar módulo en Lab de Firmas →",
    heatmapTitle: "Heatmap Multi-Eje de Vías del Aloinjerto (Z Medio: Estratos GSE98320 + Biopsia Externa vs Sangre)",
    heatmapSub: "Compara en una sola matriz los módulos IFN-γ/NK, Célula T, Fibrosis y Esteroide entre tejido y sangre.",
    sigInputPlaceholder: "Pega genes HGNC (ej: CXCL11, PLA1A, ROBO4, GNLY)...",
    sigRunBtn: "Evaluar panel",
    sigPresetsLabel: "Paneles:",
    sigRocTitle: "Curva ROC Multi-Cohorte (Tejido vs. Sangre Periférica)",
    sigDistTitle: "Puntaje de Firma en Estratos de GSE98320",
    sigDiscordanceTitle: "Separación en Subgrupos Discordantes (Mann-Whitney r)",
    volcanoTitle: "Expresión Diferencial Genómica (17.115 Genes, Welch t + BH-FDR)",
    volcanoSub: "Haz clic en cualquier punto o fila para inspeccionar AUROC Tejido vs. Sangre.",
    volcanoUp: "Más Aumentados",
    volcanoDown: "Más Reducidos",
    queryBtn: "Consultar",
    markersLabel: "Marcadores:",
    exportJson: "Exportar JSON",
    statSymbol: "Símbolo HGNC consultado",
    statGse98320Auc: "AUROC univariado (GSE98320)",
    statExternal: "Externo GSE129166 (Biopsia vs Sangre)",
    statTopAxis: "Eje celular intragraft principal",
    strataChartTitle: "Expresión en Estratos de Discordancia e Histología (GSE98320)",
    strataLegendNote: "Carmesí = subgrupos discordantes · Azul = ABMR concordante",
    corrTitle: "Correlación de Spearman con 9 Estados Celulares Renales",
    corrFooter: "Calculado en vivo en las 1.208 biopsias de GSE98320 desde la matriz armonizada de 17.115 genes.",
    extBiopsyTitle: "Validación Externa en Biopsia Renal (GSE129166, n=95)",
    extBloodTitle: "Compartimento de Sangre Periférica (GSE129166, n=117)",
    pairTitle: "Co-Expresión en Vivo entre Dos Genes en 1.208 Biopsias (GSE98320)",
    pairSub: "Cada punto es una biopsia auditada coloreada por concordancia histología–molecular de ABMR.",
    pairSwap: "Intercambiar X/Y",
    pairGeneX: "Gen X",
    pairGeneY: "Gen Y",
    pairDiscoveryRho: "Spearman ρ GSE98320 (n=1.208)",
    pairDiscoveryR: "Pearson r GSE98320 (n=1.208)",
    pairExtBiopsyRho: "ρ Biopsia Externa (GSE129166, n=95)",
    pairExtBloodRho: "ρ Sangre Periférica (GSE129166, n=117)",
    pairPresets: "Pares:",
  },
  ablations: {
    endpointA: "Criterio A: ABMR vs Resto",
    endpointB: "Criterio B: Cualquier Rechazo vs NR",
    bkFprTitle: "Falso positivo en Nefropatía BKV",
    bkFprSub: "Tasa de mimetismo viral tubulointersticial en p ≥ 0,5",
    conformalTitle: "Ambigüedad Conformal (Concordante vs Discordante)",
    conformalSub: "Tasa de conjuntos ambiguos split-conformal (α = 0,10)",
    extBrierTitle: "Brier Externo Biopsia GSE129166 (Bulk → Celular)",
    extBrierSub: "Menor indica mejor calibración probabilística",
    trapTitle: "Trampa de Calibración por Cambio de Plataforma (GSE129166, n=95)",
    trapSub: "AUROC alto (derecha) con Brier alto (arriba) expone colapso lineal; modelos calibrados están abajo a la derecha.",
    fourArmTitle: "Ablación en 4 Brazos vs. Controles Aleatorios Emparejados",
    fourArmSub: "18 priors celulares (Brazo B) superan conjuntos aleatorios de igual tamaño (Brazo D, p < 0,001).",
    bootstrapTitle: "Pruebas de Hipótesis Bootstrap Pareadas (1.000 Remuestreos Estratificados)",
    colComparison: "Comparación",
    cutoffTitle: "Simulador en Vivo de Punto de Corte y Confusión por BKV (GSE98320, n = 1.208)",
    cutoffSub: "Desliza el umbral z-score en cualquier programa celular renal para ver Sensibilidad, Especificidad, captura de NOMOA subclínica y falso positivo en BKV.",
  },
  h3: {
    immuneAxis: "Conservación del eje inmune",
    parenchymalAxis: "Eje parenquimatoso / fibrótico",
    tissueVsBlood: "Techo externo tejido vs. sangre",
    heatmapTitle: "Matriz de Concordancia Spearman (Programas PBMC × Ejes Intragraft en GSE98320)",
    heatmapSub: "Los programas inmunes celulares se conservan entre compartimentos; las firmas brutas de sangre se invierten o colapsan.",
    confirmed: "H3 confirmada",
    discrimTitle: "Discriminación Tejido vs. Sangre Periférica (GSE129166)",
    discrimSub: "En sangre (n=117), ABMR equivale al azar (0,559); Cualquier Rechazo alcanza 0,647 frente a 0,921 en biopsia.",
    failTitle: "Por Qué Fallan las Firmas Brutas de PBMC en Zero-Shot",
    failSub: "Principales genes diferencialmente expresados extraídos directamente de GSE298312 y GSE224445:",
    upIn: "Aumentados en",
    downIn: "Reducidos en",
  },
  figures: {
    barIntro: "Figuras en PNG 300 DPI y SVG vectorial generadas de artefactos auditados. Haz clic en cualquier figura para ampliar.",
    citationsTitle: "Citas Verificadas de Cohortes y Referencia de Reproducibilidad",
    citationsSub: "Accesos oficiales NCBI GEO y DOIs revisados por pares auditados en las Etapas 0–3.",
    copyBibtex: "Copiar BibTeX",
    bibtexCopied: "BibTeX copiado",
    fitView: "Ajustar vista",
    zoom100: "Zoom 100%",
    tabFigures: "Figuras y BibTeX",
    tabManuscript: "Manuscrito IMRaD Completo",
    downloadMd: "Descargar .md",
    printManuscript: "Imprimir / PDF",
  },
  lab3d: {
    modeTerrain: "Terreno 3D de Rechazo",
    modeNephron: "Gemelo 3D de Nefrona",
    modeGeneCube: "Cubo 3D de Genes (X×Y×Z)",
    autoOrbit: "Rotar 3D",
    stopOrbit: "Detener",
    terrainTitle: "Paisaje Topográfico 3D de Rechazo (Espacio Celular GSE98320)",
    terrainSub: "Superficie Gaussiana continua sobre 1.208 biopsias con curvas de nivel proyectadas y baliza activa.",
    beaconLabel: "Biopsia activa en terreno 3D",
    openInAtlas: "Abrir en Atlas →",
    elevationValues: "Haz clic en cualquier campo biológico para proyectarlo en el eje Z:",
    archetypesLabel: "Arquetipos:",
    nephronTitle: "Gemelo 3D Microanatómico del Aloinjerto Renal",
    nephronSub: "Glomérulo, capilares peritubulares, túbulo renal e infiltrado inmune en 3D guiados en vivo por Banff + z-scores single-cell.",
    cubeTitle: "Cubo 3D de Co-Expresión Génica (1.208 Biopsias GSE98320)",
  },
  workspace: {
    savedBtn: "Cuaderno",
    drawerTitle: "Cuaderno de Investigación y Guardados",
    exportBtn: "Exportar .md",
    savedBiopsies: "Biopsias Guardadas",
    savedGenes: "Genes Guardados",
    emptyBiopsies: "Haz clic en Guardar en el Inspector de Biopsia para marcar muestras.",
    emptyGenes: "Haz clic en Guardar en el Explorador de Genes para guardar símbolos HGNC.",
    notesTitle: "Notas de Sesión",
    autoSaved: "Autoguardado",
    notesPlaceholder: "Anota IDs GSM discordantes, biomarcadores o hipótesis...",
    clearAll: "Limpiar cuaderno",
    saveItem: "Guardar",
    savedItem: "Guardado",
    systemStatus: "Estado API y Artefactos",
    recentTitle: "Vistos Recientemente",
  },
  shortcuts: {
    title: "Atajos de Teclado",
    cmdPalette: "Abrir paleta rápida (genes, GSM, vistas)",
    switchViews: "Cambiar entre los módulos 1–7",
    guidedStory: "Abrir / cerrar Recorrido Guiado",
    toggleNotebook: "Abrir Cuaderno de Investigación",
    toggleSidebar: "Contraer / expandir barra lateral",
    stepBiopsies: "Biopsia anterior / siguiente en el Atlas",
    printPdf: "Imprimir / guardar PDF limpio de la vista actual",
    openHelp: "Mostrar esta guía de atajos",
    closeModal: "Cerrar diálogo o panel activo",
  },
};

const DICT: Record<Locale, Messages> = { en: EN, pt: PT, es: ES };

interface I18nContextValue {
  locale: Locale;
  setLocale: (loc: Locale) => void;
  t: Messages;
}

const I18nContext = createContext<I18nContextValue>({
  locale: "en",
  setLocale: () => undefined,
  t: EN,
});

export function I18nProvider({ children }: { children: React.ReactNode }) {
  const [locale, setLocaleState] = useState<Locale>("en");

  useEffect(() => {
    try {
      const params = new URLSearchParams(window.location.search);
      const urlLang = params.get("lang");
      if (urlLang === "en" || urlLang === "pt" || urlLang === "es") {
        setLocaleState(urlLang);
        window.localStorage.setItem("nephrogen_locale", urlLang);
        return;
      }
      const saved = window.localStorage.getItem("nephrogen_locale");
      if (saved === "en" || saved === "pt" || saved === "es") {
        setLocaleState(saved);
      }
    } catch {
      // Ignore storage errors
    }
  }, []);

  const setLocale = useCallback((loc: Locale) => {
    setLocaleState(loc);
    try {
      window.localStorage.setItem("nephrogen_locale", loc);
    } catch {
      // Ignore storage errors
    }
  }, []);

  return (
    <I18nContext.Provider value={{ locale, setLocale, t: DICT[locale] }}>
      {children}
    </I18nContext.Provider>
  );
}

export function useI18n(): I18nContextValue {
  return useContext(I18nContext);
}
