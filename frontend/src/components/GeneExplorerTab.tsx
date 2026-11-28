"use client";

import { useCallback, useEffect, useMemo, useState } from "react";
import { PlotlyChart } from "@/components/PlotlyChart";
import {
  fetchBiomarkerLeaderboard,
  fetchDifferentialExpression,
  fetchGeneNeighbors,
  fetchGenePair,
  fetchGeneProfile,
  fetchPathwayHeatmap,
  scoreGeneSignature,
  searchGenes,
} from "@/lib/api";
import { useI18n } from "@/lib/i18n";
import { useWorkspace } from "@/lib/workspace";
import type {
  BiomarkerLeaderboardResponse,
  DifferentialExpressionResponse,
  GeneExternalCompartment,
  GeneNeighborsResponse,
  GenePairResponse,
  GeneProfileResponse,
  GeneSignatureResponse,
  PathwayHeatmapResponse,
} from "@/types/research";

export type GeneMode = "single" | "pair" | "signature" | "volcano" | "heatmap" | "leaderboard";
type SigEndpoint = "abmr_vs_rest" | "any_rejection_vs_no_rejection";

const LEADERBOARD_SORTS: Array<{ id: string; label: string }> = [
  { id: "ext_biopsy_abmr", label: "External Biopsy ABMR AUROC (GSE129166)" },
  { id: "ext_biopsy_any", label: "External Biopsy Any Rejection AUROC" },
  { id: "gse98320_abmr", label: "Discovery Cohort ABMR AUROC (GSE98320, n=1,208)" },
  { id: "tissue_blood_gap", label: "Largest Tissue − Blood Gap (H3 Compartment Breakdown)" },
  { id: "ext_blood_abmr", label: "External Peripheral Blood ABMR AUROC (n=117)" },
];

const DEFAULT_HEATMAP_GENES =
  "CXCL11, CXCL9, CXCL10, GBP5, PLA1A, ROBO4, GNLY, KLRD1, CD3D, CD8A, GZMB, COL1A1, COL3A1, FN1, FKBP5, TSC22D3";

const FEATURED_GENES = [
  { symbol: "CXCL11", note: "IFN-γ / ABMR" },
  { symbol: "ROBO4", note: "Endothelial" },
  { symbol: "PLA1A", note: "Microvascular" },
  { symbol: "GNLY", note: "Cytotoxic NK/CD8" },
  { symbol: "CD3D", note: "T-cell" },
  { symbol: "FKBP5", note: "Steroid confounder" },
  { symbol: "COL1A1", note: "Fibrosis" },
  { symbol: "LTF", note: "Neutrophil" },
];

const FEATURED_PAIRS: Array<{ x: string; y: string; label: string }> = [
  { x: "CXCL11", y: "ROBO4", label: "CXCL11 × ROBO4" },
  { x: "PLA1A", y: "GNLY", label: "PLA1A × GNLY" },
  { x: "CD3D", y: "GNLY", label: "CD3D × GNLY" },
  { x: "FKBP5", y: "CXCL11", label: "FKBP5 × CXCL11" },
  { x: "COL1A1", y: "ROBO4", label: "COL1A1 × ROBO4" },
];

const SIGNATURE_PRESETS: Array<{ label: string; genes: string }> = [
  { label: "ABMR NK-Endothelial (5)", genes: "CXCL11, PLA1A, ROBO4, GNLY, KLRD1" },
  { label: "T-Cell Infiltration (5)", genes: "CD3D, CD3E, CD8A, GZMB, LCK" },
  { label: "Steroid / Glucocorticoid (4)", genes: "FKBP5, TSC22D3, DUSP1, ZBTB16" },
  { label: "Fibrosis / ECM (5)", genes: "COL1A1, COL1A2, COL3A1, FN1, TIMP1" },
];

const VOLCANO_CONTRASTS: Array<{ id: string; label: string }> = [
  { id: "nomoa_subclinical", label: "Subclinical Rejection: NOMOA mol+ vs NOMOA NR" },
  { id: "abmr_discordant", label: "Discordant ABMR: Hist-ABMR / Mol-NR vs Concordant ABMR" },
  { id: "abmr_vs_tcmr", label: "Mechanistic Axis: Concordant ABMR vs Histological TCMR" },
  { id: "bk_vs_tcmr", label: "Confounder Audit: BK Nephropathy vs Histological TCMR" },
];

function fmtNum(val: number | null | undefined): string {
  if (val === null || val === undefined) return "—";
  return val.toFixed(3);
}

function buildExternalBoxTraces(comp: GeneExternalCompartment | null, color: string) {
  if (!comp) return [];
  return comp.groups
    .filter((g) => g.values.length > 0)
    .map((g) => ({
      type: "box",
      name: `${g.group ?? ""} (n=${g.n})`,
      y: g.values,
      boxpoints: "outliers",
      marker: { color: g.group === "ABMR" ? "#be123c" : g.group === "No Rejection" ? "#71717a" : color, size: 4 },
      line: { width: 1.5 },
    }));
}

export function GeneExplorerTab({
  initialSymbol,
  onInitialSymbolConsumed,
  externalMode,
  onExternalModeConsumed,
  onInspectBiopsy,
}: {
  initialSymbol: string | null;
  onInitialSymbolConsumed: () => void;
  externalMode?: GeneMode | null;
  onExternalModeConsumed?: () => void;
  onInspectBiopsy: (sampleId: string) => void;
}) {
  const { t } = useI18n();
  const { toggleSaveGene, isGeneSaved, recordRecentGene, notify } = useWorkspace();
  const [mode, setMode] = useState<GeneMode>("single");

  // Single-gene state
  const [symbol, setSymbol] = useState<string>("CXCL11");
  const [searchInput, setSearchInput] = useState<string>("");
  const [matches, setMatches] = useState<string[]>([]);
  const [totalGenes, setTotalGenes] = useState<number>(17115);
  const [dropdownOpen, setDropdownOpen] = useState<boolean>(false);
  const [profile, setProfile] = useState<GeneProfileResponse | null>(null);
  const [neighbors, setNeighbors] = useState<GeneNeighborsResponse | null>(null);
  const [loading, setLoading] = useState<boolean>(false);
  const [error, setError] = useState<string | null>(null);

  // Pair co-expression state
  const [geneX, setGeneX] = useState<string>("CXCL11");
  const [geneY, setGeneY] = useState<string>("ROBO4");
  const [inputX, setInputX] = useState<string>("CXCL11");
  const [inputY, setInputY] = useState<string>("ROBO4");
  const [pairData, setPairData] = useState<GenePairResponse | null>(null);
  const [pairLoading, setPairLoading] = useState<boolean>(false);
  const [pairError, setPairError] = useState<string | null>(null);

  // Signature Lab state
  const [sigInput, setSigInput] = useState<string>(SIGNATURE_PRESETS[0].genes);
  const [sigQuery, setSigQuery] = useState<string>(SIGNATURE_PRESETS[0].genes);
  const [sigEndpoint, setSigEndpoint] = useState<SigEndpoint>("abmr_vs_rest");
  const [sigData, setSigData] = useState<GeneSignatureResponse | null>(null);
  const [sigLoading, setSigLoading] = useState<boolean>(false);

  // Volcano DE state
  const [volcanoContrast, setVolcanoContrast] = useState<string>("nomoa_subclinical");
  const [volcanoData, setVolcanoData] = useState<DifferentialExpressionResponse | null>(null);
  const [volcanoLoading, setVolcanoLoading] = useState<boolean>(false);

  // Pathway Heatmap state
  const [hmInput, setHmInput] = useState<string>(DEFAULT_HEATMAP_GENES);
  const [hmQuery, setHmQuery] = useState<string>(DEFAULT_HEATMAP_GENES);
  const [hmData, setHmData] = useState<PathwayHeatmapResponse | null>(null);
  const [hmLoading, setHmLoading] = useState<boolean>(false);

  // Genome-wide 17k Biomarker Leaderboard state
  const [lbSort, setLbSort] = useState<string>("ext_biopsy_abmr");
  const [lbData, setLbData] = useState<BiomarkerLeaderboardResponse | null>(null);
  const [lbLoading, setLbLoading] = useState<boolean>(false);

  useEffect(() => {
    if (externalMode) {
      setMode(externalMode);
      onExternalModeConsumed?.();
    }
  }, [externalMode, onExternalModeConsumed]);

  useEffect(() => {
    if (initialSymbol) {
      setMode("single");
      setSymbol(initialSymbol.toUpperCase());
      setSearchInput(initialSymbol.toUpperCase());
      onInitialSymbolConsumed();
    }
  }, [initialSymbol, onInitialSymbolConsumed]);

  useEffect(() => {
    let active = true;
    const timer = setTimeout(() => {
      void searchGenes(searchInput, 14)
        .then((res) => {
          if (!active) return;
          setMatches(res.matches);
          if (res.total_genes > 0) setTotalGenes(res.total_genes);
        })
        .catch(() => {
          if (active) setMatches([]);
        });
    }, 100);
    return () => {
      active = false;
      clearTimeout(timer);
    };
  }, [searchInput]);

  useEffect(() => {
    if (mode !== "single") return;
    let active = true;
    setLoading(true);
    setError(null);
    void Promise.all([fetchGeneProfile(symbol), fetchGeneNeighbors(symbol, 12).catch(() => null)])
      .then(([res, nb]) => {
        if (!active) return;
        setProfile(res);
        setNeighbors(nb);
        recordRecentGene(res.symbol);
        setLoading(false);
      })
      .catch((err: unknown) => {
        if (!active) return;
        setError(err instanceof Error ? err.message : `Gene ${symbol} not found.`);
        setNeighbors(null);
        setLoading(false);
      });
    return () => {
      active = false;
    };
  }, [symbol, mode, recordRecentGene]);

  useEffect(() => {
    if (mode !== "pair") return;
    let active = true;
    setPairLoading(true);
    setPairError(null);
    void fetchGenePair(geneX, geneY)
      .then((res) => {
        if (!active) return;
        setPairData(res);
        setPairLoading(false);
      })
      .catch((err: unknown) => {
        if (!active) return;
        setPairError(err instanceof Error ? err.message : `Pair (${geneX}, ${geneY}) not found.`);
        setPairLoading(false);
      });
    return () => {
      active = false;
    };
  }, [geneX, geneY, mode]);

  useEffect(() => {
    if (mode !== "signature") return;
    let active = true;
    setSigLoading(true);
    void scoreGeneSignature(sigQuery)
      .then((res) => {
        if (!active) return;
        setSigData(res);
        setSigLoading(false);
      })
      .catch(() => {
        if (active) setSigLoading(false);
      });
    return () => {
      active = false;
    };
  }, [sigQuery, mode]);

  useEffect(() => {
    if (mode !== "volcano") return;
    let active = true;
    setVolcanoLoading(true);
    void fetchDifferentialExpression(volcanoContrast)
      .then((res) => {
        if (!active) return;
        setVolcanoData(res);
        setVolcanoLoading(false);
      })
      .catch(() => {
        if (active) setVolcanoLoading(false);
      });
    return () => {
      active = false;
    };
  }, [volcanoContrast, mode]);

  useEffect(() => {
    if (mode !== "heatmap") return;
    let active = true;
    setHmLoading(true);
    void fetchPathwayHeatmap(hmQuery)
      .then((res) => {
        if (!active) return;
        setHmData(res);
        setHmLoading(false);
      })
      .catch(() => {
        if (active) setHmLoading(false);
      });
    return () => {
      active = false;
    };
  }, [hmQuery, mode]);

  useEffect(() => {
    if (mode !== "leaderboard") return;
    let active = true;
    setLbLoading(true);
    void fetchBiomarkerLeaderboard(lbSort, 40)
      .then((res) => {
        if (!active) return;
        setLbData(res);
        setLbLoading(false);
      })
      .catch(() => {
        if (active) setLbLoading(false);
      });
    return () => {
      active = false;
    };
  }, [lbSort, mode]);

  const handleSelectGene = useCallback((gene: string) => {
    const clean = gene.trim().toUpperCase();
    if (!clean) return;
    setMode("single");
    setSymbol(clean);
    setSearchInput(clean);
    setDropdownOpen(false);
  }, []);

  const handleDownloadJson = useCallback(() => {
    const payload =
      mode === "single"
        ? profile
        : mode === "pair"
          ? pairData
          : mode === "signature"
            ? sigData
            : mode === "volcano"
              ? volcanoData
              : mode === "heatmap"
                ? hmData
                : lbData;
    if (!payload) return;
    const filename =
      mode === "single"
        ? `nephrogen_gene_${profile?.symbol ?? symbol}.json`
        : mode === "pair"
          ? `nephrogen_coexpr_${geneX}_${geneY}.json`
          : mode === "signature"
            ? `nephrogen_signature_${(sigData?.matched_genes ?? []).length}genes.json`
            : mode === "volcano"
              ? `nephrogen_volcano_${volcanoContrast}.json`
              : mode === "heatmap"
                ? `nephrogen_pathway_heatmap.json`
                : `nephrogen_leaderboard_${lbSort}.json`;
    const blob = new Blob([JSON.stringify(payload, null, 2)], { type: "application/json" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    a.click();
    URL.revokeObjectURL(url);
    notify(`Exported ${filename}`);
  }, [mode, profile, pairData, sigData, volcanoData, hmData, lbData, symbol, geneX, geneY, volcanoContrast, lbSort, notify]);

  const handleExportLeaderboardCsv = useCallback(() => {
    if (!lbData || lbData.rows.length === 0) return;
    const headers = [
      "rank",
      "symbol",
      "gse98320_abmr_auroc",
      "gse98320_any_auroc",
      "ext_biopsy_abmr_auroc",
      "ext_biopsy_any_auroc",
      "ext_blood_abmr_auroc",
      "tissue_blood_gap_abmr",
    ];
    const rows = lbData.rows.map((r, i) =>
      [
        i + 1,
        r.symbol,
        r.gse98320_abmr ?? "",
        r.gse98320_any ?? "",
        r.ext_biopsy_abmr ?? "",
        r.ext_biopsy_any ?? "",
        r.ext_blood_abmr ?? "",
        r.tissue_blood_gap_abmr ?? "",
      ].join(",")
    );
    const filename = `nephrogen_biomarker_leaderboard_${lbSort}.csv`;
    const blob = new Blob([[headers.join(","), ...rows].join("\n")], { type: "text/csv;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    a.click();
    URL.revokeObjectURL(url);
    notify(`Exported ${filename}`);
  }, [lbData, lbSort, notify]);

  const gse98320BoxTraces = useMemo(() => {
    if (!profile) return [];
    return profile.gse98320_strata.map((s) => {
      const name = s.stratum ?? "";
      const isDiscordant = name.includes("Subclinical") || name.includes("Mol-NR");
      const isAbmr = name === "Concordant ABMR" || name === "Mixed";
      const color = isDiscordant ? "#be123c" : isAbmr ? "#1d4ed8" : name === "NOMOA NR" ? "#71717a" : "#3f3f46";
      return {
        type: "box",
        name: `${name} (${s.n})`,
        y: s.values,
        boxpoints: "outliers",
        marker: { color, size: 3.5 },
        line: { width: 1.5 },
      };
    });
  }, [profile]);

  const extBiopsyTraces = useMemo(
    () => buildExternalBoxTraces(profile?.external_gse129166.biopsy ?? null, "#1d4ed8"),
    [profile]
  );

  const extBloodTraces = useMemo(
    () => buildExternalBoxTraces(profile?.external_gse129166.blood ?? null, "#1d4ed8"),
    [profile]
  );

  const pairScatterTraces = useMemo(() => {
    if (!pairData) return [];
    const concordant = pairData.points.filter((p) => p.discordance_abmr !== "discordant");
    const discordant = pairData.points.filter((p) => p.discordance_abmr === "discordant");
    return [
      {
        type: "scattergl",
        mode: "markers",
        name: `Concordant (${concordant.length})`,
        x: concordant.map((p) => p.x),
        y: concordant.map((p) => p.y),
        customdata: concordant.map((p) => p.sample_id),
        text: concordant.map(
          (p) => `${p.sample_id}<br>${p.d96} · ${p.archetype_label}<br>${pairData.symbol_x}: ${p.x} | ${pairData.symbol_y}: ${p.y}`
        ),
        hoverinfo: "text",
        marker: { size: 5.5, opacity: 0.6, color: "#1d4ed8" },
      },
      {
        type: "scattergl",
        mode: "markers",
        name: `Discordant (${discordant.length})`,
        x: discordant.map((p) => p.x),
        y: discordant.map((p) => p.y),
        customdata: discordant.map((p) => p.sample_id),
        text: discordant.map(
          (p) => `${p.sample_id}<br>${p.d96} · ${p.archetype_label}<br>${pairData.symbol_x}: ${p.x} | ${pairData.symbol_y}: ${p.y}`
        ),
        hoverinfo: "text",
        marker: { size: 6.8, opacity: 0.88, color: "#be123c" },
      },
    ];
  }, [pairData]);

  const sigRocTraces = useMemo(() => {
    const block = sigData?.roc?.[sigEndpoint];
    if (!block) return [];
    const traces: Array<Record<string, unknown>> = [
      {
        type: "scatter",
        mode: "lines",
        name: "Chance (0.500)",
        x: [0, 1],
        y: [0, 1],
        line: { color: "#d4d4d8", width: 1.2, dash: "dot" },
        hoverinfo: "skip",
      },
    ];
    if (block.gse98320_biopsy.fpr.length > 0) {
      traces.push({
        type: "scatter",
        mode: "lines",
        name: `GSE98320 Biopsy (AUROC ${fmtNum(block.gse98320_biopsy.auroc)})`,
        x: block.gse98320_biopsy.fpr,
        y: block.gse98320_biopsy.tpr,
        line: { color: "#09090b", width: 2.2 },
      });
    }
    if (block.gse129166_biopsy.fpr.length > 0) {
      traces.push({
        type: "scatter",
        mode: "lines",
        name: `GSE129166 Ext. Biopsy (AUROC ${fmtNum(block.gse129166_biopsy.auroc)})`,
        x: block.gse129166_biopsy.fpr,
        y: block.gse129166_biopsy.tpr,
        line: { color: "#1d4ed8", width: 2.4 },
      });
    }
    if (block.gse129166_blood.fpr.length > 0) {
      traces.push({
        type: "scatter",
        mode: "lines",
        name: `GSE129166 Blood (AUROC ${fmtNum(block.gse129166_blood.auroc)})`,
        x: block.gse129166_blood.fpr,
        y: block.gse129166_blood.tpr,
        line: { color: "#be123c", width: 2.0, dash: "dash" },
      });
    }
    return traces;
  }, [sigData, sigEndpoint]);

  const sigBoxTraces = useMemo(() => {
    if (!sigData?.gse98320_strata) return [];
    return sigData.gse98320_strata.map((s) => {
      const name = s.stratum ?? "";
      const isDiscordant = name.includes("Subclinical") || name.includes("Mol-NR");
      const isAbmr = name === "Concordant ABMR" || name === "Mixed";
      const color = isDiscordant ? "#be123c" : isAbmr ? "#1d4ed8" : name === "NOMOA NR" ? "#71717a" : "#3f3f46";
      return {
        type: "box",
        name: `${name} (${s.n})`,
        y: s.values,
        boxpoints: "outliers",
        marker: { color, size: 3.5 },
        line: { width: 1.5 },
      };
    });
  }, [sigData]);

  const volcanoTraces = useMemo(() => {
    if (!volcanoData) return [];
    const up = volcanoData.volcano_points.filter((p) => p.status === "up");
    const down = volcanoData.volcano_points.filter((p) => p.status === "down");
    const ns = volcanoData.volcano_points.filter((p) => p.status === "ns");
    return [
      {
        type: "scattergl",
        mode: "markers",
        name: `NS (${ns.length} sampled)`,
        x: ns.map((p) => p.delta),
        y: ns.map((p) => p.neg_log10_q),
        customdata: ns.map((p) => p.symbol),
        text: ns.map((p) => `${p.symbol} (click to inspect)<br>Δ=${p.delta} | q=${p.fdr_q.toExponential(2)}`),
        hoverinfo: "text",
        marker: { size: 4.5, opacity: 0.45, color: "#a1a1aa" },
      },
      {
        type: "scattergl",
        mode: "markers",
        name: `Down (${volcanoData.n_significant_down})`,
        x: down.map((p) => p.delta),
        y: down.map((p) => p.neg_log10_q),
        customdata: down.map((p) => p.symbol),
        text: down.map((p) => `${p.symbol} (click to inspect)<br>Δ=${p.delta} | q=${p.fdr_q.toExponential(2)}`),
        hoverinfo: "text",
        marker: { size: 6, opacity: 0.82, color: "#1d4ed8" },
      },
      {
        type: "scattergl",
        mode: "markers",
        name: `Up (${volcanoData.n_significant_up})`,
        x: up.map((p) => p.delta),
        y: up.map((p) => p.neg_log10_q),
        customdata: up.map((p) => p.symbol),
        text: up.map((p) => `${p.symbol} (click to inspect)<br>Δ=${p.delta} | q=${p.fdr_q.toExponential(2)}`),
        hoverinfo: "text",
        marker: { size: 6, opacity: 0.85, color: "#be123c" },
      },
    ];
  }, [volcanoData]);

  const pathwayHeatmapTraces = useMemo(() => {
    if (!hmData || hmData.matched_genes.length === 0) return [];
    return [
      {
        type: "heatmap",
        x: hmData.columns,
        y: hmData.matched_genes,
        z: hmData.matrix,
        zmin: -1.6,
        zmax: 1.6,
        colorscale: "RdBu",
        reversescale: true,
        texttemplate: "%{z:.2f}",
        textfont: { size: 9.5 },
        colorbar: { title: "Mean z", thickness: 12 },
      },
    ];
  }, [hmData]);

  const leaderboardBarTraces = useMemo(() => {
    if (!lbData || lbData.rows.length === 0) return [];
    const top20 = [...lbData.rows.slice(0, 20)].reverse();
    const isAny = lbSort === "ext_biopsy_any";
    return [
      {
        type: "bar",
        orientation: "h",
        name: isAny ? "Ext. Biopsy Any Rej. (n=95)" : "Ext. Biopsy ABMR (n=95)",
        y: top20.map((r) => r.symbol),
        x: top20.map((r) => (isAny ? r.ext_biopsy_any : r.ext_biopsy_abmr) ?? 0),
        customdata: top20.map((r) => r.symbol),
        marker: { color: "#1d4ed8" },
      },
      {
        type: "bar",
        orientation: "h",
        name: isAny ? "Ext. Blood Any Rej. (n=117)" : "Ext. Blood ABMR (n=117)",
        y: top20.map((r) => r.symbol),
        x: top20.map((r) => (isAny ? r.ext_blood_any : r.ext_blood_abmr) ?? 0),
        customdata: top20.map((r) => r.symbol),
        marker: { color: "#be123c" },
      },
    ];
  }, [lbData, lbSort]);

  const topAxis = profile?.cellular_program_correlations[0] ?? null;

  return (
    <div className="divide-y divide-zinc-200">
      {/* Top 4-Mode Switcher & Mode-Specific Controls */}
      <div className="space-y-2.5 bg-[#FAFAFA] px-6 py-3">
        <div className="flex flex-wrap items-center justify-between gap-3">
          <div className="inline-flex flex-wrap border border-zinc-200 bg-white">
            {(
              [
                { id: "single", label: t.genes.modeSingle },
                { id: "pair", label: t.genes.modePair },
                { id: "signature", label: t.genes.modeSignature },
                { id: "volcano", label: t.genes.modeVolcano },
                { id: "heatmap", label: t.genes.modeHeatmap },
                { id: "leaderboard", label: t.genes.modeLeaderboard },
              ] as const
            ).map((m, idx) => (
              <button
                key={m.id}
                type="button"
                onClick={() => setMode(m.id)}
                className={`px-3 py-1 text-xs transition ${idx > 0 ? "border-l border-zinc-200" : ""} ${
                  mode === m.id
                    ? "bg-zinc-900 font-medium text-white"
                    : "text-zinc-600 hover:bg-zinc-100 hover:text-zinc-950"
                }`}
              >
                {m.label}
              </button>
            ))}
          </div>

          <div className="flex items-center gap-2">
            {mode === "single" && (
              <button
                type="button"
                onClick={() => toggleSaveGene(profile?.symbol ?? symbol)}
                className={`border px-3 py-1 text-xs font-medium transition ${
                  isGeneSaved(profile?.symbol ?? symbol)
                    ? "border-zinc-900 bg-zinc-900 text-white"
                    : "border-zinc-300 bg-white text-zinc-800 hover:bg-zinc-100"
                }`}
              >
                {isGeneSaved(profile?.symbol ?? symbol) ? `★ ${t.workspace.savedItem}` : `☆ ${t.workspace.saveItem}`}
              </button>
            )}
            <button
              type="button"
              onClick={handleDownloadJson}
              className="border border-zinc-300 bg-white px-3 py-1 text-xs font-medium text-zinc-800 transition hover:bg-zinc-100"
            >
              {t.genes.exportJson}
            </button>
          </div>
        </div>

        {/* Sub-Toolbar for Active Mode */}
        {mode === "single" && (
          <div className="flex flex-wrap items-center gap-3 pt-1">
            <div className="relative">
              <form
                onSubmit={(e) => {
                  e.preventDefault();
                  if (searchInput.trim()) handleSelectGene(searchInput);
                }}
                className="flex items-center"
              >
                <input
                  type="text"
                  value={searchInput}
                  onFocus={() => setDropdownOpen(true)}
                  onBlur={() => setTimeout(() => setDropdownOpen(false), 160)}
                  onChange={(e) => {
                    setSearchInput(e.target.value);
                    setDropdownOpen(true);
                  }}
                  placeholder={`${totalGenes.toLocaleString()} HGNC...`}
                  className="w-48 border border-zinc-300 bg-white px-3 py-1 font-mono text-xs text-zinc-950 placeholder:text-zinc-400 focus:border-zinc-900 focus:outline-none"
                />
                <button
                  type="submit"
                  className="border border-l-0 border-zinc-900 bg-zinc-900 px-3 py-1 text-xs font-medium text-white hover:bg-zinc-800"
                >
                  {t.genes.queryBtn}
                </button>
              </form>

              {dropdownOpen && matches.length > 0 && (
                <div className="absolute left-0 top-full z-30 mt-1 max-h-60 w-48 overflow-y-auto border border-zinc-300 bg-white">
                  {matches.map((g) => (
                    <button
                      key={g}
                      type="button"
                      onMouseDown={() => handleSelectGene(g)}
                      className={`flex w-full items-center justify-between px-3 py-1.5 text-left font-mono text-xs ${
                        g === symbol ? "bg-zinc-900 text-white" : "text-zinc-800 hover:bg-zinc-100"
                      }`}
                    >
                      <span>{g}</span>
                    </button>
                  ))}
                </div>
              )}
            </div>

            <div className="flex flex-wrap items-center gap-1.5 text-xs">
              <span className="text-zinc-400">{t.genes.markersLabel}</span>
              {FEATURED_GENES.map((fg) => (
                <button
                  key={fg.symbol}
                  type="button"
                  onClick={() => handleSelectGene(fg.symbol)}
                  title={fg.note}
                  className={`border px-2 py-0.5 font-mono transition ${
                    symbol === fg.symbol
                      ? "border-zinc-900 bg-zinc-900 text-white"
                      : "border-zinc-200 bg-white text-zinc-700 hover:border-zinc-400 hover:text-zinc-950"
                  }`}
                >
                  {fg.symbol}
                </button>
              ))}
            </div>
          </div>
        )}

        {mode === "pair" && (
          <div className="flex flex-wrap items-center gap-3 pt-1">
            <form
              onSubmit={(e) => {
                e.preventDefault();
                if (inputX.trim() && inputY.trim()) {
                  setGeneX(inputX.trim().toUpperCase());
                  setGeneY(inputY.trim().toUpperCase());
                }
              }}
              className="flex flex-wrap items-center gap-2"
            >
              <input
                type="text"
                value={inputX}
                onChange={(e) => setInputX(e.target.value)}
                placeholder={t.genes.pairGeneX}
                className="w-28 border border-zinc-300 bg-white px-2.5 py-1 font-mono text-xs text-zinc-950 focus:border-zinc-900 focus:outline-none"
              />
              <span className="text-xs text-zinc-400">×</span>
              <input
                type="text"
                value={inputY}
                onChange={(e) => setInputY(e.target.value)}
                placeholder={t.genes.pairGeneY}
                className="w-28 border border-zinc-300 bg-white px-2.5 py-1 font-mono text-xs text-zinc-950 focus:border-zinc-900 focus:outline-none"
              />
              <button
                type="submit"
                className="border border-zinc-900 bg-zinc-900 px-3 py-1 text-xs font-medium text-white hover:bg-zinc-800"
              >
                {t.genes.queryBtn}
              </button>
              <button
                type="button"
                onClick={() => {
                  setGeneX(geneY);
                  setGeneY(geneX);
                  setInputX(geneY);
                  setInputY(geneX);
                }}
                className="border border-zinc-200 bg-white px-2.5 py-1 text-xs text-zinc-700 hover:border-zinc-400"
              >
                {t.genes.pairSwap}
              </button>
            </form>

            <div className="flex flex-wrap items-center gap-1.5 text-xs">
              <span className="text-zinc-400">{t.genes.pairPresets}</span>
              {FEATURED_PAIRS.map((fp) => (
                <button
                  key={fp.label}
                  type="button"
                  onClick={() => {
                    setGeneX(fp.x);
                    setGeneY(fp.y);
                    setInputX(fp.x);
                    setInputY(fp.y);
                  }}
                  className={`border px-2 py-0.5 font-mono transition ${
                    geneX === fp.x && geneY === fp.y
                      ? "border-zinc-900 bg-zinc-900 text-white"
                      : "border-zinc-200 bg-white text-zinc-700 hover:border-zinc-400"
                  }`}
                >
                  {fp.label}
                </button>
              ))}
            </div>
          </div>
        )}

        {mode === "signature" && (
          <div className="space-y-2 pt-1">
            <form
              onSubmit={(e) => {
                e.preventDefault();
                if (sigInput.trim()) setSigQuery(sigInput.trim());
              }}
              className="flex flex-wrap items-center gap-2"
            >
              <input
                type="text"
                value={sigInput}
                onChange={(e) => setSigInput(e.target.value)}
                placeholder={t.genes.sigInputPlaceholder}
                className="min-w-[280px] flex-1 border border-zinc-300 bg-white px-3 py-1 font-mono text-xs text-zinc-950 placeholder:text-zinc-400 focus:border-zinc-900 focus:outline-none"
              />
              <button
                type="submit"
                className="border border-zinc-900 bg-zinc-900 px-3.5 py-1 text-xs font-medium text-white hover:bg-zinc-800"
              >
                {t.genes.sigRunBtn}
              </button>
            </form>
            <div className="flex flex-wrap items-center gap-1.5 text-xs">
              <span className="text-zinc-400">{t.genes.sigPresetsLabel}</span>
              {SIGNATURE_PRESETS.map((p) => (
                <button
                  key={p.label}
                  type="button"
                  onClick={() => {
                    setSigInput(p.genes);
                    setSigQuery(p.genes);
                  }}
                  className={`border px-2 py-0.5 transition ${
                    sigQuery === p.genes
                      ? "border-zinc-900 bg-zinc-900 text-white"
                      : "border-zinc-200 bg-white text-zinc-700 hover:border-zinc-400"
                  }`}
                >
                  {p.label}
                </button>
              ))}
            </div>
          </div>
        )}

        {mode === "volcano" && (
          <div className="flex flex-wrap items-center justify-between gap-3 pt-1">
            <select
              value={volcanoContrast}
              onChange={(e) => setVolcanoContrast(e.target.value)}
              className="border border-zinc-300 bg-white px-3 py-1 text-xs text-zinc-800 focus:border-zinc-900 focus:outline-none"
            >
              {VOLCANO_CONTRASTS.map((c) => (
                <option key={c.id} value={c.id}>
                  {c.label}
                </option>
              ))}
            </select>
            {volcanoData && (
              <span className="font-mono text-xs text-zinc-500">
                {volcanoData.group_a} (n={volcanoData.n_a}) vs {volcanoData.group_b} (n={volcanoData.n_b}) ·{" "}
                <span className="text-rose-700">↑{volcanoData.n_significant_up}</span> /{" "}
                <span className="text-blue-800">↓{volcanoData.n_significant_down}</span> (q&lt;0.05, |Δ|≥0.5)
              </span>
            )}
          </div>
        )}

        {mode === "heatmap" && (
          <form
            onSubmit={(e) => {
              e.preventDefault();
              if (hmInput.trim()) setHmQuery(hmInput.trim());
            }}
            className="flex flex-wrap items-center gap-2 pt-1"
          >
            <input
              type="text"
              value={hmInput}
              onChange={(e) => setHmInput(e.target.value)}
              placeholder={t.genes.sigInputPlaceholder}
              className="min-w-[280px] flex-1 border border-zinc-300 bg-white px-3 py-1 font-mono text-xs text-zinc-950 focus:border-zinc-900 focus:outline-none"
            />
            <button
              type="submit"
              className="border border-zinc-900 bg-zinc-900 px-3.5 py-1 text-xs font-medium text-white hover:bg-zinc-800"
            >
              {t.genes.queryBtn}
            </button>
            <button
              type="button"
              onClick={() => {
                setHmInput(DEFAULT_HEATMAP_GENES);
                setHmQuery(DEFAULT_HEATMAP_GENES);
              }}
              className="border border-zinc-200 bg-white px-2.5 py-1 text-xs text-zinc-700 hover:border-zinc-400"
            >
              Default 16-gene panel
            </button>
          </form>
        )}

        {mode === "leaderboard" && (
          <div className="flex flex-wrap items-center justify-between gap-3 pt-1">
            <select
              value={lbSort}
              onChange={(e) => setLbSort(e.target.value)}
              className="border border-zinc-300 bg-white px-3 py-1 text-xs text-zinc-900 focus:border-zinc-900 focus:outline-none"
            >
              {LEADERBOARD_SORTS.map((s) => (
                <option key={s.id} value={s.id}>
                  Rank by: {s.label}
                </option>
              ))}
            </select>
            <button
              type="button"
              onClick={handleExportLeaderboardCsv}
              disabled={!lbData || lbData.rows.length === 0}
              className="border border-zinc-300 bg-white px-3 py-1 text-xs font-medium text-zinc-800 transition hover:bg-zinc-100 disabled:opacity-40"
            >
              {t.atlas.exportCsv} (Top 40)
            </button>
          </div>
        )}
      </div>

      {/* MODE 1: SINGLE GENE */}
      {mode === "single" && (
        <>
          {error && (
            <div className="bg-rose-50/50 px-6 py-4 text-xs text-rose-800">
              {error} — e.g. CXCL11, ROBO4, PLA1A, GNLY, FKBP5.
            </div>
          )}

          <section className="grid grid-cols-1 divide-y divide-zinc-200 sm:grid-cols-2 sm:divide-y-0 lg:grid-cols-4 lg:divide-x">
            <div className="px-6 py-4">
              <p className="text-xs text-zinc-500">{t.genes.statSymbol}</p>
              <p className="mt-1 font-mono text-2xl font-semibold text-zinc-950">
                {profile?.symbol ?? symbol}
                {loading && <span className="ml-2 font-sans text-xs font-normal text-zinc-400">...</span>}
              </p>
              <p className="mt-0.5 text-xs text-zinc-500">
                n = {profile?.gse98320_n.toLocaleString() ?? "1,208"} (GSE98320)
              </p>
            </div>

            <div className="px-6 py-4">
              <p className="text-xs text-zinc-500">{t.genes.statGse98320Auc}</p>
              <p className="mt-1 font-mono text-2xl font-semibold text-zinc-950 tabular-nums">
                {fmtNum(profile?.gse98320_single_gene_auroc.abmr_vs_rest)}
                <span className="mx-1.5 text-zinc-300">/</span>
                {fmtNum(profile?.gse98320_single_gene_auroc.any_rejection_vs_no_rejection)}
              </p>
              <p className="mt-0.5 text-xs text-zinc-500">ABMR / Any Rejection</p>
            </div>

            <div className="px-6 py-4">
              <p className="text-xs text-zinc-500">{t.genes.statExternal}</p>
              <p className="mt-1 font-mono text-2xl font-semibold text-zinc-950 tabular-nums">
                <span className="text-blue-800">{fmtNum(profile?.external_gse129166.biopsy?.auroc_abmr)}</span>
                <span className="mx-1.5 text-sm font-normal text-zinc-400">vs</span>
                <span className="text-rose-700">{fmtNum(profile?.external_gse129166.blood?.auroc_abmr)}</span>
              </p>
              <p className="mt-0.5 text-xs text-zinc-500">ABMR AUROC: n=95 vs n=117</p>
            </div>

            <div className="px-6 py-4">
              <p className="text-xs text-zinc-500">{t.genes.statTopAxis}</p>
              <p className="mt-1 font-mono text-lg font-semibold text-zinc-950 tabular-nums">
                {topAxis ? `${topAxis.spearman_rho >= 0 ? "+" : ""}${topAxis.spearman_rho.toFixed(3)}` : "—"}
              </p>
              <p className="mt-0.5 truncate font-mono text-xs text-zinc-600" title={topAxis?.program ?? ""}>
                {topAxis?.program ?? "—"}
              </p>
            </div>
          </section>

          <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-12 xl:divide-x xl:divide-y-0">
            <section className="p-6 xl:col-span-7">
              <div className="mb-3 flex flex-wrap items-baseline justify-between gap-2">
                <h2 className="text-sm font-semibold text-zinc-950">
                  {profile?.symbol ?? symbol} — {t.genes.strataChartTitle}
                </h2>
                <span className="text-xs text-zinc-500">{t.genes.strataLegendNote}</span>
              </div>
              <PlotlyChart
                height={390}
                data={gse98320BoxTraces}
                layout={{
                  showlegend: false,
                  margin: { t: 14, r: 16, b: 96, l: 54 },
                  xaxis: { tickangle: -25, gridcolor: "#f4f4f5" },
                  yaxis: { title: "Normalized log2 expression", gridcolor: "#f4f4f5" },
                }}
              />
            </section>

            <section className="p-6 xl:col-span-5">
              <div className="mb-3 flex items-baseline justify-between gap-2">
                <h2 className="text-sm font-semibold text-zinc-950">{t.genes.corrTitle}</h2>
                <span className="font-mono text-xs text-zinc-500">GSE151671</span>
              </div>
              <div className="space-y-2.5 border border-zinc-200 p-4">
                {(profile?.cellular_program_correlations ?? []).map((item) => {
                  const pct = Math.min(50, Math.abs(item.spearman_rho) * 50);
                  const pos = item.spearman_rho >= 0;
                  return (
                    <div key={item.program} className="grid grid-cols-12 items-center gap-2 text-xs">
                      <span className="col-span-5 truncate font-mono text-zinc-800" title={item.program}>
                        {item.program}
                      </span>
                      <div className="relative col-span-5 h-2.5 bg-zinc-100">
                        <div className="absolute inset-y-0 left-1/2 w-px bg-zinc-300" />
                        <div
                          className={`absolute inset-y-0 ${pos ? "bg-blue-700" : "bg-rose-700"}`}
                          style={pos ? { left: "50%", width: `${pct}%` } : { left: `${50 - pct}%`, width: `${pct}%` }}
                        />
                      </div>
                      <span
                        className={`col-span-2 text-right font-mono font-medium tabular-nums ${
                          pos ? "text-blue-800" : "text-rose-800"
                        }`}
                      >
                        {item.spearman_rho >= 0 ? "+" : ""}
                        {item.spearman_rho.toFixed(3)}
                      </span>
                    </div>
                  );
                })}
              </div>
              <p className="mt-3 text-xs leading-relaxed text-zinc-500">{t.genes.corrFooter}</p>
            </section>
          </div>

          <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-2 xl:divide-x xl:divide-y-0">
            <section className="p-6">
              <div className="mb-3 flex flex-wrap items-baseline justify-between gap-2">
                <h3 className="text-sm font-semibold text-zinc-950">{t.genes.extBiopsyTitle}</h3>
                <span className="font-mono text-xs text-zinc-500">
                  ABMR {fmtNum(profile?.external_gse129166.biopsy?.auroc_abmr)} · Any Rej.{" "}
                  {fmtNum(profile?.external_gse129166.biopsy?.auroc_any_rejection)}
                </span>
              </div>
              <PlotlyChart
                height={300}
                data={extBiopsyTraces}
                layout={{
                  showlegend: false,
                  margin: { t: 12, r: 16, b: 44, l: 54 },
                  yaxis: { title: "GPL570 expression", gridcolor: "#f4f4f5" },
                  xaxis: { gridcolor: "#f4f4f5" },
                }}
              />
            </section>

            <section className="p-6">
              <div className="mb-3 flex flex-wrap items-baseline justify-between gap-2">
                <h3 className="text-sm font-semibold text-zinc-950">{t.genes.extBloodTitle}</h3>
                <span className="font-mono text-xs text-zinc-500">
                  ABMR {fmtNum(profile?.external_gse129166.blood?.auroc_abmr)} · Any Rej.{" "}
                  {fmtNum(profile?.external_gse129166.blood?.auroc_any_rejection)}
                </span>
              </div>
              <PlotlyChart
                height={300}
                data={extBloodTraces}
                layout={{
                  showlegend: false,
                  margin: { t: 12, r: 16, b: 44, l: 54 },
                  yaxis: { title: "GPL570 blood expression", gridcolor: "#f4f4f5" },
                  xaxis: { gridcolor: "#f4f4f5" },
                }}
              />
            </section>
          </div>

          {/* Genome-Wide Transcriptional Co-Expression Network (All 17,115 Genes) */}
          {neighbors && (
            <section className="p-6">
              <div className="mb-3 flex flex-wrap items-baseline justify-between gap-3">
                <div>
                  <h3 className="text-sm font-semibold text-zinc-950">
                    {neighbors.symbol} — {t.genes.neighborsTitle}
                  </h3>
                  <p className="mt-0.5 text-xs text-zinc-500">{t.genes.neighborsSub}</p>
                </div>
                <button
                  type="button"
                  onClick={() => {
                    const topMod = [
                      neighbors.symbol,
                      ...neighbors.top_positive.slice(0, 7).map((n) => n.symbol),
                    ].join(", ");
                    setSigInput(topMod);
                    setSigQuery(topMod);
                    setMode("signature");
                    notify(`Loaded ${neighbors.symbol} 8-gene module into Signature Lab`);
                  }}
                  className="border border-zinc-900 bg-zinc-900 px-3 py-1 text-xs font-medium text-white transition hover:bg-zinc-800"
                >
                  {t.genes.neighborsLoadSig}
                </button>
              </div>

              <div className="grid grid-cols-1 gap-4 lg:grid-cols-2">
                <div className="border border-zinc-200">
                  <div className="flex items-center justify-between border-b border-zinc-200 bg-[#FAFAFA] px-3.5 py-2 text-xs">
                    <span className="font-semibold text-blue-800">Top 12 Positively Co-Expressed</span>
                    <span className="font-mono text-zinc-500">Pearson r</span>
                  </div>
                  <div className="grid grid-cols-2 gap-1.5 p-3 sm:grid-cols-3">
                    {neighbors.top_positive.map((item) => (
                      <button
                        key={item.symbol}
                        type="button"
                        onClick={() => handleSelectGene(item.symbol)}
                        className="flex items-center justify-between border border-zinc-200 bg-white px-2.5 py-1.5 font-mono text-xs transition hover:border-zinc-900 hover:bg-zinc-50"
                      >
                        <span className="truncate font-semibold text-zinc-950">{item.symbol}</span>
                        <span className="ml-1.5 text-blue-800 tabular-nums">+{item.pearson_r.toFixed(2)}</span>
                      </button>
                    ))}
                  </div>
                </div>

                <div className="border border-zinc-200">
                  <div className="flex items-center justify-between border-b border-zinc-200 bg-[#FAFAFA] px-3.5 py-2 text-xs">
                    <span className="font-semibold text-rose-800">Top 12 Anti-Correlated</span>
                    <span className="font-mono text-zinc-500">Pearson r</span>
                  </div>
                  <div className="grid grid-cols-2 gap-1.5 p-3 sm:grid-cols-3">
                    {neighbors.top_negative.map((item) => (
                      <button
                        key={item.symbol}
                        type="button"
                        onClick={() => handleSelectGene(item.symbol)}
                        className="flex items-center justify-between border border-zinc-200 bg-white px-2.5 py-1.5 font-mono text-xs transition hover:border-zinc-900 hover:bg-zinc-50"
                      >
                        <span className="truncate font-semibold text-zinc-950">{item.symbol}</span>
                        <span className="ml-1.5 text-rose-700 tabular-nums">{item.pearson_r.toFixed(2)}</span>
                      </button>
                    ))}
                  </div>
                </div>
              </div>
            </section>
          )}
        </>
      )}

      {/* MODE 2: CO-EXPRESSION A x B */}
      {mode === "pair" && (
        <>
          {pairError && <div className="bg-rose-50/50 px-6 py-4 text-xs text-rose-800">{pairError}</div>}

          <section className="grid grid-cols-1 divide-y divide-zinc-200 sm:grid-cols-2 sm:divide-y-0 lg:grid-cols-4 lg:divide-x">
            <div className="px-6 py-4">
              <p className="text-xs text-zinc-500">{t.genes.pairDiscoveryRho}</p>
              <p className="mt-1 font-mono text-2xl font-semibold text-zinc-950 tabular-nums">
                {pairData ? `${pairData.gse98320_spearman_rho >= 0 ? "+" : ""}${pairData.gse98320_spearman_rho.toFixed(3)}` : "—"}
                {pairLoading && <span className="ml-2 font-sans text-xs font-normal text-zinc-400">...</span>}
              </p>
              <p className="mt-0.5 font-mono text-xs text-zinc-500">
                {pairData ? `${pairData.symbol_x} × ${pairData.symbol_y}` : `${geneX} × ${geneY}`}
              </p>
            </div>

            <div className="px-6 py-4">
              <p className="text-xs text-zinc-500">{t.genes.pairDiscoveryR}</p>
              <p className="mt-1 font-mono text-2xl font-semibold text-zinc-950 tabular-nums">
                {pairData ? `${pairData.gse98320_pearson_r >= 0 ? "+" : ""}${pairData.gse98320_pearson_r.toFixed(3)}` : "—"}
              </p>
              <p className="mt-0.5 text-xs text-zinc-500">Linear correlation</p>
            </div>

            <div className="px-6 py-4">
              <p className="text-xs text-zinc-500">{t.genes.pairExtBiopsyRho}</p>
              <p className="mt-1 font-mono text-2xl font-semibold text-blue-800 tabular-nums">
                {pairData?.external_biopsy_spearman_rho !== null && pairData?.external_biopsy_spearman_rho !== undefined
                  ? `${pairData.external_biopsy_spearman_rho >= 0 ? "+" : ""}${pairData.external_biopsy_spearman_rho.toFixed(3)}`
                  : "—"}
              </p>
              <p className="mt-0.5 text-xs text-zinc-500">GPL570 external biopsy</p>
            </div>

            <div className="px-6 py-4">
              <p className="text-xs text-zinc-500">{t.genes.pairExtBloodRho}</p>
              <p className="mt-1 font-mono text-2xl font-semibold text-rose-700 tabular-nums">
                {pairData?.external_blood_spearman_rho !== null && pairData?.external_blood_spearman_rho !== undefined
                  ? `${pairData.external_blood_spearman_rho >= 0 ? "+" : ""}${pairData.external_blood_spearman_rho.toFixed(3)}`
                  : "—"}
              </p>
              <p className="mt-0.5 text-xs text-zinc-500">GPL570 peripheral blood</p>
            </div>
          </section>

          <section className="p-6">
            <div className="mb-3 flex flex-wrap items-baseline justify-between gap-2">
              <div>
                <h2 className="text-sm font-semibold text-zinc-950">
                  {t.genes.pairTitle}: {pairData?.symbol_x ?? geneX} × {pairData?.symbol_y ?? geneY}
                </h2>
                <p className="mt-0.5 text-xs text-zinc-500">{t.genes.pairSub}</p>
              </div>
              <span className="font-mono text-xs text-zinc-500">Click any point → Biopsy Inspector</span>
            </div>
            <PlotlyChart
              height={470}
              data={pairScatterTraces}
              onPointClick={onInspectBiopsy}
              layout={{
                xaxis: { title: `${pairData?.symbol_x ?? geneX} (log2 expression)`, gridcolor: "#f4f4f5" },
                yaxis: { title: `${pairData?.symbol_y ?? geneY} (log2 expression)`, gridcolor: "#f4f4f5" },
                legend: { orientation: "h", y: -0.14 },
              }}
            />
          </section>
        </>
      )}

      {/* MODE 3: CUSTOM SIGNATURE LAB (LIVE MULTI-COHORT ROC) */}
      {mode === "signature" && (
        <>
          {sigData?.error && (
            <div className="bg-rose-50/50 px-6 py-4 text-xs text-rose-800">{sigData.error}</div>
          )}

          {sigData && !sigData.error && (
            <>
              <div className="flex flex-wrap items-center justify-between gap-3 px-6 py-3 text-xs">
                <div className="flex flex-wrap items-center gap-2">
                  <span className="text-zinc-500">Matched ({sigData.matched_genes.length}):</span>
                  <span className="font-mono font-medium text-zinc-950">{sigData.matched_genes.join(", ")}</span>
                  {sigData.missing_genes.length > 0 && (
                    <span className="font-mono text-amber-800">
                      · Not in 17,115: {sigData.missing_genes.join(", ")}
                    </span>
                  )}
                  {sigLoading && <span className="text-zinc-400">...</span>}
                </div>

                <div className="inline-flex border border-zinc-200 bg-white">
                  <button
                    type="button"
                    onClick={() => setSigEndpoint("abmr_vs_rest")}
                    className={`border-r border-zinc-200 px-2.5 py-1 text-xs ${
                      sigEndpoint === "abmr_vs_rest"
                        ? "bg-zinc-900 font-medium text-white"
                        : "text-zinc-600 hover:bg-zinc-100"
                    }`}
                  >
                    ABMR vs Rest
                  </button>
                  <button
                    type="button"
                    onClick={() => setSigEndpoint("any_rejection_vs_no_rejection")}
                    className={`px-2.5 py-1 text-xs ${
                      sigEndpoint === "any_rejection_vs_no_rejection"
                        ? "bg-zinc-900 font-medium text-white"
                        : "text-zinc-600 hover:bg-zinc-100"
                    }`}
                  >
                    Any Rejection vs NR
                  </button>
                </div>
              </div>

              <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-12 xl:divide-x xl:divide-y-0">
                <section className="p-6 xl:col-span-5">
                  <h2 className="mb-3 text-sm font-semibold text-zinc-950">{t.genes.sigRocTitle}</h2>
                  <PlotlyChart
                    height={370}
                    data={sigRocTraces}
                    layout={{
                      margin: { t: 12, r: 16, b: 64, l: 52 },
                      xaxis: { title: "False Positive Rate", range: [0, 1], gridcolor: "#f4f4f5" },
                      yaxis: { title: "True Positive Rate", range: [0, 1.02], gridcolor: "#f4f4f5" },
                      legend: { orientation: "h", y: -0.24, font: { size: 10.5 } },
                    }}
                  />
                </section>

                <section className="p-6 xl:col-span-7">
                  <h2 className="mb-3 text-sm font-semibold text-zinc-950">{t.genes.sigDistTitle}</h2>
                  <PlotlyChart
                    height={370}
                    data={sigBoxTraces}
                    layout={{
                      showlegend: false,
                      margin: { t: 12, r: 16, b: 96, l: 54 },
                      xaxis: { tickangle: -25, gridcolor: "#f4f4f5" },
                      yaxis: { title: "Mean standardized panel z-score", gridcolor: "#f4f4f5" },
                    }}
                  />
                </section>
              </div>

              <section className="p-6">
                <h3 className="mb-3 text-sm font-semibold text-zinc-950">{t.genes.sigDiscordanceTitle}</h3>
                <div className="overflow-x-auto border border-zinc-200">
                  <table className="w-full text-left text-xs">
                    <thead className="border-b border-zinc-200 bg-[#FAFAFA] font-medium text-zinc-500">
                      <tr>
                        <th className="px-4 py-2.5">Contrast</th>
                        <th className="px-4 py-2.5 text-right">n (A vs B)</th>
                        <th className="px-4 py-2.5 text-right">Rank-Biserial r</th>
                        <th className="px-4 py-2.5 text-right">Mann-Whitney p</th>
                      </tr>
                    </thead>
                    <tbody className="divide-y divide-zinc-200 font-mono tabular-nums">
                      {(sigData.discordance_tests ?? []).map((row) => (
                        <tr key={row.contrast} className="hover:bg-zinc-50">
                          <td className="px-4 py-2.5 font-sans font-medium text-zinc-900">{row.contrast}</td>
                          <td className="px-4 py-2.5 text-right text-zinc-600">
                            {row.n_a} vs {row.n_b}
                          </td>
                          <td
                            className={`px-4 py-2.5 text-right font-semibold ${
                              row.rank_biserial_r !== null && row.rank_biserial_r >= 0
                                ? "text-blue-800"
                                : "text-rose-700"
                            }`}
                          >
                            {row.rank_biserial_r !== null
                              ? `${row.rank_biserial_r >= 0 ? "+" : ""}${row.rank_biserial_r.toFixed(3)}`
                              : "—"}
                          </td>
                          <td className="px-4 py-2.5 text-right text-zinc-600">
                            {row.p_value !== null ? row.p_value.toExponential(2) : "—"}
                          </td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              </section>
            </>
          )}
        </>
      )}

      {/* MODE 4: GENOME-WIDE VOLCANO DE (17,115 GENES) */}
      {mode === "volcano" && (
        <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-12 xl:divide-x xl:divide-y-0">
          <section className="p-6 xl:col-span-7">
            <div className="mb-3">
              <h2 className="text-sm font-semibold text-zinc-950">
                {t.genes.volcanoTitle}
                {volcanoLoading && <span className="ml-2 text-xs font-normal text-zinc-400">...</span>}
              </h2>
              <p className="mt-0.5 text-xs text-zinc-500">{t.genes.volcanoSub}</p>
            </div>
            <PlotlyChart
              height={490}
              data={volcanoTraces}
              onPointClick={handleSelectGene}
              layout={{
                shapes: [
                  {
                    type: "line",
                    x0: -0.5,
                    x1: -0.5,
                    y0: 0,
                    y1: 1,
                    yref: "paper",
                    line: { color: "#d4d4d8", width: 1, dash: "dot" },
                  },
                  {
                    type: "line",
                    x0: 0.5,
                    x1: 0.5,
                    y0: 0,
                    y1: 1,
                    yref: "paper",
                    line: { color: "#d4d4d8", width: 1, dash: "dot" },
                  },
                  {
                    type: "line",
                    y0: 1.301,
                    y1: 1.301,
                    x0: 0,
                    x1: 1,
                    xref: "paper",
                    line: { color: "#d4d4d8", width: 1, dash: "dot" },
                  },
                ],
                xaxis: { title: "Mean log2 expression difference (A − B)", gridcolor: "#f4f4f5" },
                yaxis: { title: "−log10(BH-FDR q-value)", gridcolor: "#f4f4f5" },
                legend: { orientation: "h", y: -0.15 },
              }}
            />
          </section>

          <section className="divide-y divide-zinc-200 xl:col-span-5">
            <div className="p-5">
              <h3 className="mb-2 text-xs font-semibold text-rose-800">
                {t.genes.volcanoUp} ({volcanoData?.group_a ?? ""})
              </h3>
              <div className="max-h-56 overflow-y-auto border border-zinc-200">
                <table className="w-full text-left font-mono text-xs tabular-nums">
                  <thead className="sticky top-0 border-b border-zinc-200 bg-[#FAFAFA] font-sans text-zinc-500">
                    <tr>
                      <th className="px-3 py-1.5">Gene</th>
                      <th className="px-3 py-1.5 text-right">Δ expr</th>
                      <th className="px-3 py-1.5 text-right">FDR q</th>
                    </tr>
                  </thead>
                  <tbody className="divide-y divide-zinc-200">
                    {(volcanoData?.top_up ?? []).slice(0, 15).map((r) => (
                      <tr
                        key={r.symbol}
                        onClick={() => handleSelectGene(r.symbol)}
                        className="cursor-pointer hover:bg-zinc-50"
                      >
                        <td className="px-3 py-1.5 font-semibold text-zinc-950 underline decoration-zinc-300 underline-offset-2">
                          {r.symbol}
                        </td>
                        <td className="px-3 py-1.5 text-right text-rose-700">+{r.delta.toFixed(2)}</td>
                        <td className="px-3 py-1.5 text-right text-zinc-500">{r.fdr_q.toExponential(1)}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </div>

            <div className="p-5">
              <h3 className="mb-2 text-xs font-semibold text-blue-800">
                {t.genes.volcanoDown} ({volcanoData?.group_a ?? ""})
              </h3>
              <div className="max-h-56 overflow-y-auto border border-zinc-200">
                <table className="w-full text-left font-mono text-xs tabular-nums">
                  <thead className="sticky top-0 border-b border-zinc-200 bg-[#FAFAFA] font-sans text-zinc-500">
                    <tr>
                      <th className="px-3 py-1.5">Gene</th>
                      <th className="px-3 py-1.5 text-right">Δ expr</th>
                      <th className="px-3 py-1.5 text-right">FDR q</th>
                    </tr>
                  </thead>
                  <tbody className="divide-y divide-zinc-200">
                    {(volcanoData?.top_down ?? []).slice(0, 15).map((r) => (
                      <tr
                        key={r.symbol}
                        onClick={() => handleSelectGene(r.symbol)}
                        className="cursor-pointer hover:bg-zinc-50"
                      >
                        <td className="px-3 py-1.5 font-semibold text-zinc-950 underline decoration-zinc-300 underline-offset-2">
                          {r.symbol}
                        </td>
                        <td className="px-3 py-1.5 text-right text-blue-800">{r.delta.toFixed(2)}</td>
                        <td className="px-3 py-1.5 text-right text-zinc-500">{r.fdr_q.toExponential(1)}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </div>
          </section>
        </div>
      )}

      {/* MODE 5: MULTI-AXIS PATHWAY HEATMAP */}
      {mode === "heatmap" && (
        <section className="p-6">
          <div className="mb-3 flex flex-wrap items-baseline justify-between gap-2">
            <div>
              <h2 className="text-sm font-semibold text-zinc-950">
                {t.genes.heatmapTitle}
                {hmLoading && <span className="ml-2 text-xs font-normal text-zinc-400">...</span>}
              </h2>
              <p className="mt-0.5 text-xs text-zinc-500">{t.genes.heatmapSub}</p>
            </div>
            {hmData && hmData.missing_genes.length > 0 && (
              <span className="font-mono text-xs text-amber-800">
                Not in 17,115: {hmData.missing_genes.join(", ")}
              </span>
            )}
          </div>

          <PlotlyChart
            height={Math.max(430, (hmData?.matched_genes.length ?? 16) * 28 + 120)}
            data={pathwayHeatmapTraces}
            layout={{
              margin: { t: 16, r: 24, b: 118, l: 88 },
              xaxis: { tickangle: -30 },
              yaxis: { autorange: "reversed" },
            }}
          />

          {hmData && hmData.matched_genes.length > 0 && (
            <div className="mt-4 flex flex-wrap items-center gap-1.5 border-t border-zinc-200 pt-3 text-xs">
              <span className="text-zinc-500">Inspect gene:</span>
              {hmData.matched_genes.map((g) => (
                <button
                  key={g}
                  type="button"
                  onClick={() => handleSelectGene(g)}
                  className="border border-zinc-200 bg-white px-2 py-0.5 font-mono text-zinc-800 hover:border-zinc-900 hover:bg-zinc-900 hover:text-white"
                >
                  {g}
                </button>
              ))}
            </div>
          )}
        </section>
      )}

      {/* MODE 6: GENOME-WIDE 17,115-GENE BIOMARKER LEADERBOARD */}
      {mode === "leaderboard" && (
        <div>
          <section className="grid grid-cols-1 divide-y divide-zinc-200 border-b border-zinc-200 sm:grid-cols-2 sm:divide-y-0 lg:grid-cols-4 lg:divide-x">
            <div className="px-6 py-4">
              <p className="text-xs text-zinc-500">Genes Ranked (HGNC)</p>
              <p className="mt-1 font-mono text-2xl font-semibold text-zinc-950 tabular-nums">
                {lbData?.total_genes_ranked.toLocaleString() ?? "17,115"}
                {lbLoading && <span className="ml-2 font-sans text-xs font-normal text-zinc-400">...</span>}
              </p>
              <p className="mt-0.5 text-xs text-zinc-500">Exact rankdata AUROC</p>
            </div>
            <div className="px-6 py-4">
              <p className="text-xs text-zinc-500">Ext. Biopsy ABMR ≥ 0.80 / ≥ 0.90</p>
              <p className="mt-1 font-mono text-2xl font-semibold text-blue-800 tabular-nums">
                {lbData?.summary.n_genes_ext_biopsy_abmr_gt_080.toLocaleString() ?? "—"}
                <span className="mx-1.5 text-zinc-300">/</span>
                {lbData?.summary.n_genes_ext_biopsy_abmr_gt_090.toLocaleString() ?? "—"}
              </p>
              <p className="mt-0.5 text-xs text-zinc-500">GSE129166 biopsy (n=95)</p>
            </div>
            <div className="px-6 py-4">
              <p className="text-xs text-zinc-500">Ext. Blood ABMR ≥ 0.80</p>
              <p className="mt-1 font-mono text-2xl font-semibold text-rose-700 tabular-nums">
                {lbData?.summary.n_genes_ext_blood_abmr_gt_080.toLocaleString() ?? "—"}
              </p>
              <p className="mt-0.5 text-xs text-zinc-500">GSE129166 blood (n=117)</p>
            </div>
            <div className="px-6 py-4">
              <p className="text-xs text-zinc-500">Single-Gene Ceiling (Biopsy vs Blood)</p>
              <p className="mt-1 font-mono text-2xl font-semibold text-zinc-950 tabular-nums">
                <span className="text-blue-800">{fmtNum(lbData?.summary.max_ext_biopsy_abmr)}</span>
                <span className="mx-1.5 text-sm font-normal text-zinc-400">vs</span>
                <span className="text-rose-700">{fmtNum(lbData?.summary.max_ext_blood_abmr)}</span>
              </p>
              <p className="mt-0.5 text-xs text-zinc-500">Direct empirical H3 proof</p>
            </div>
          </section>

          <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-12 xl:divide-x xl:divide-y-0">
            <section className="p-6 xl:col-span-5">
              <h2 className="text-sm font-semibold text-zinc-950">{t.genes.leaderboardTitle}</h2>
              <p className="mb-3 mt-0.5 text-xs text-zinc-500">{t.genes.leaderboardSub}</p>
              <PlotlyChart
                height={540}
                data={leaderboardBarTraces}
                onPointClick={(sym) => handleSelectGene(sym)}
                layout={{
                  barmode: "group",
                  margin: { t: 10, r: 16, b: 44, l: 74 },
                  xaxis: { title: "External AUROC (GSE129166)", range: [0.3, 1.02], gridcolor: "#f4f4f5" },
                  yaxis: { gridcolor: "#f4f4f5" },
                  legend: { orientation: "h", y: -0.14, font: { size: 11 } },
                }}
              />
            </section>

            <section className="min-w-0 xl:col-span-7">
              <div className="max-h-[620px] overflow-auto">
                <table className="w-full text-left font-mono text-xs tabular-nums">
                  <thead className="sticky top-0 border-b border-zinc-200 bg-[#FAFAFA] font-sans font-medium text-zinc-500">
                    <tr>
                      <th className="px-4 py-2.5">#</th>
                      <th className="px-3 py-2.5">HGNC</th>
                      <th className="px-3 py-2.5 text-right">GSE98320 ABMR</th>
                      <th className="px-3 py-2.5 text-right">Ext. Biopsy ABMR</th>
                      <th className="px-3 py-2.5 text-right">Ext. Biopsy Any</th>
                      <th className="px-3 py-2.5 text-right">Ext. Blood ABMR</th>
                      <th className="px-3 py-2.5 text-right">Δ Tissue−Blood</th>
                      <th className="px-4 py-2.5 text-right">Save</th>
                    </tr>
                  </thead>
                  <tbody className="divide-y divide-zinc-200">
                    {(lbData?.rows ?? []).map((row, idx) => (
                      <tr key={row.symbol} className="transition-colors hover:bg-zinc-50">
                        <td className="px-4 py-2 text-zinc-400">{idx + 1}</td>
                        <td className="px-3 py-2">
                          <button
                            type="button"
                            onClick={() => handleSelectGene(row.symbol)}
                            className="font-semibold text-zinc-950 underline decoration-zinc-300 underline-offset-2 hover:decoration-zinc-950"
                          >
                            {row.symbol}
                          </button>
                        </td>
                        <td className="px-3 py-2 text-right text-zinc-700">{fmtNum(row.gse98320_abmr)}</td>
                        <td className="px-3 py-2 text-right font-semibold text-blue-800">
                          {fmtNum(row.ext_biopsy_abmr)}
                        </td>
                        <td className="px-3 py-2 text-right text-zinc-700">{fmtNum(row.ext_biopsy_any)}</td>
                        <td className="px-3 py-2 text-right text-rose-700">{fmtNum(row.ext_blood_abmr)}</td>
                        <td className="px-3 py-2 text-right text-zinc-800">
                          {row.tissue_blood_gap_abmr !== null
                            ? `${row.tissue_blood_gap_abmr >= 0 ? "+" : ""}${row.tissue_blood_gap_abmr.toFixed(3)}`
                            : "—"}
                        </td>
                        <td className="px-4 py-2 text-right">
                          <button
                            type="button"
                            onClick={() => toggleSaveGene(row.symbol)}
                            className={`border px-2 py-0.5 font-sans text-xs ${
                              isGeneSaved(row.symbol)
                                ? "border-zinc-900 bg-zinc-900 text-white"
                                : "border-zinc-200 bg-white text-zinc-600 hover:border-zinc-400"
                            }`}
                          >
                            {isGeneSaved(row.symbol) ? "★" : "☆"}
                          </button>
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </section>
          </div>
        </div>
      )}
    </div>
  );
}
