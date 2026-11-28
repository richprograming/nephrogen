"use client";

import { useEffect, useMemo, useState } from "react";
import { PlotlyChart } from "@/components/PlotlyChart";
import { fetchGeneTriplet } from "@/lib/api";
import { useI18n } from "@/lib/i18n";
import type { BiopsyAtlasResponse, BiopsyPoint, GeneTripletResponse } from "@/types/research";

type Lab3DMode = "terrain" | "nephron" | "genecube";
type ElevationField =
  | "nk_innate_fcgr3a"
  | "endothelial_activated"
  | "banff_mvi"
  | "t_cell_cd8_cytotoxic"
  | "fibroblast_myofibroblast"
  | "proximal_tubule";

const ELEVATION_OPTIONS: Array<{ id: ElevationField; label: string }> = [
  { id: "nk_innate_fcgr3a", label: "FcγRIII+ NK Rejection Ridge (z)" },
  { id: "endothelial_activated", label: "Activated Endothelium Ridge (z)" },
  { id: "banff_mvi", label: "Banff Microvascular Inflammation (g + ptc)" },
  { id: "t_cell_cd8_cytotoxic", label: "Cytotoxic CD8 T-Cell Infiltrate (z)" },
  { id: "fibroblast_myofibroblast", label: "Parenchymal Fibrosis / Stroma (z)" },
  { id: "proximal_tubule", label: "Proximal Tubule Preservation (z)" },
];

const TRIPLET_PRESETS: Array<{ x: string; y: string; z: string; label: string }> = [
  { x: "CXCL11", y: "ROBO4", z: "COL1A1", label: "CXCL11 × ROBO4 × COL1A1" },
  { x: "PLA1A", y: "GNLY", z: "CD3D", label: "PLA1A × GNLY × CD3D" },
  { x: "FKBP5", y: "CXCL11", z: "CD3D", label: "FKBP5 × CXCL11 × CD3D" },
  { x: "GBP5", y: "KLRD1", z: "FN1", label: "GBP5 × KLRD1 × FN1" },
];

function severityColor(score: number): string {
  // Maps normalized intensity [-1.5 .. +2.5] to calm scientific blue-slate -> amber -> crimson
  if (score >= 1.4) return "#be123c";
  if (score >= 0.7) return "#e11d48";
  if (score >= 0.2) return "#d97706";
  if (score <= -0.7) return "#1d4ed8";
  return "#64748b";
}

function getElevationValue(b: BiopsyPoint, field: ElevationField): number {
  if (field === "banff_mvi") {
    const g = b.banff_scores?.g ?? 0;
    const ptc = b.banff_scores?.ptc ?? 0;
    return g + ptc;
  }
  return b.programs[field] ?? 0;
}

/**
 * Compute a smooth 2D Gaussian-kernel-interpolated elevation surface Z(PC1, PC2)
 * directly from all 1,208 real GSE98320 biopsies.
 */
function buildTerrainSurface(biopsies: BiopsyPoint[], field: ElevationField) {
  const gridN = 26;
  const xs = biopsies.map((b) => b.pc1);
  const ys = biopsies.map((b) => b.pc2);
  const vs = biopsies.map((b) => getElevationValue(b, field));
  const minX = Math.min(...xs);
  const maxX = Math.max(...xs);
  const minY = Math.min(...ys);
  const maxY = Math.max(...ys);

  const gx = Array.from({ length: gridN }, (_, i) => minX + (i / (gridN - 1)) * (maxX - minX));
  const gy = Array.from({ length: gridN }, (_, j) => minY + (j / (gridN - 1)) * (maxY - minY));

  const bwX = Math.max(0.45, (maxX - minX) / 9);
  const bwY = Math.max(0.45, (maxY - minY) / 9);
  const inv2x = 1 / (2 * bwX * bwX);
  const inv2y = 1 / (2 * bwY * bwY);

  const zGrid: number[][] = [];
  for (let j = 0; j < gridN; j++) {
    const row: number[] = [];
    const y0 = gy[j];
    for (let i = 0; i < gridN; i++) {
      const x0 = gx[i];
      let wSum = 0;
      let vSum = 0;
      for (let k = 0; k < biopsies.length; k++) {
        const dx = xs[k] - x0;
        const dy = ys[k] - y0;
        const w = Math.exp(-(dx * dx * inv2x + dy * dy * inv2y));
        wSum += w;
        vSum += w * vs[k];
      }
      row.push(wSum > 1e-6 ? Number((vSum / wSum).toFixed(3)) : 0);
    }
    zGrid.push(row);
  }
  return { gx, gy, zGrid };
}

/**
 * Generate parametric 3D anatomical nephron micro-environment geometry driven by real
 * Banff lesion scores and GSE151671 cellular-program z-scores of the selected biopsy.
 */
function buildNephron3DTraces(biopsy: BiopsyPoint): Array<Record<string, unknown>> {
  const gScore = biopsy.banff_scores?.g ?? 0;
  const ptcScore = biopsy.banff_scores?.ptc ?? 0;
  const tScore = biopsy.banff_scores?.t ?? 0;
  const iScore = biopsy.banff_scores?.i ?? 0;
  const ciScore = biopsy.banff_scores?.ci ?? 0;

  const nkZ = biopsy.programs.nk_innate_fcgr3a ?? 0;
  const endoZ = biopsy.programs.endothelial_activated ?? 0;
  const tcd8Z = biopsy.programs.t_cell_cd8_cytotoxic ?? 0;
  const ptZ = biopsy.programs.proximal_tubule ?? 0;
  const injZ = biopsy.programs.injury_dedifferentiated_epithelium ?? 0;
  const fibZ = biopsy.programs.fibroblast_myofibroblast ?? 0;
  const macZ = biopsy.programs.macrophage_monocyte ?? 0;

  const glomIntensity = (gScore / 1.5) * 0.5 + endoZ * 0.5;
  const ptcIntensity = (ptcScore / 1.5) * 0.5 + nkZ * 0.5;
  const tubuleInjuryIntensity = (tScore / 1.5) * 0.4 + injZ * 0.4 - ptZ * 0.35;
  const stromaIntensity = ((ciScore + iScore) / 3) * 0.45 + fibZ * 0.55;

  // 1. Glomerular Capillary Tuft (3D parametric knot at top z = +2.1)
  const glomSteps = 160;
  const glomX: number[] = [];
  const glomY: number[] = [];
  const glomZ: number[] = [];
  for (let s = 0; s <= glomSteps; s++) {
    const t = (s / glomSteps) * Math.PI * 2;
    const x = (0.52 * Math.sin(t) + 0.34 * Math.sin(2 * t)) * 1.05;
    const y = (0.52 * Math.cos(t) - 0.34 * Math.cos(2 * t)) * 1.05;
    const z = 2.15 + 0.38 * Math.sin(3 * t);
    glomX.push(Number(x.toFixed(3)));
    glomY.push(Number(y.toFixed(3)));
    glomZ.push(Number(z.toFixed(3)));
  }

  // 2. Bowman's Capsule outer wireframe rings
  const bowX: (number | null)[] = [];
  const bowY: (number | null)[] = [];
  const bowZ: (number | null)[] = [];
  for (let ring = 0; ring < 3; ring++) {
    const phi = (ring / 3) * Math.PI;
    for (let s = 0; s <= 48; s++) {
      const th = (s / 48) * Math.PI * 2;
      const r = 1.15;
      const cx = r * Math.cos(th) * Math.cos(phi);
      const cy = r * Math.cos(th) * Math.sin(phi);
      const cz = 2.15 + r * Math.sin(th);
      bowX.push(Number(cx.toFixed(3)));
      bowY.push(Number(cy.toFixed(3)));
      bowZ.push(Number(cz.toFixed(3)));
    }
    bowX.push(null);
    bowY.push(null);
    bowZ.push(null);
  }

  // 3. Proximal & Distal Renal Tubule (3D double helix descending from z = 1.05 to -2.4)
  const tubSteps = 180;
  const tubX: number[] = [];
  const tubY: number[] = [];
  const tubZ: number[] = [];
  for (let s = 0; s <= tubSteps; s++) {
    const u = s / tubSteps;
    const ang = u * Math.PI * 5.2;
    const radius = 0.65 + 0.16 * Math.sin(u * Math.PI * 2);
    tubX.push(Number((radius * Math.cos(ang)).toFixed(3)));
    tubY.push(Number((radius * Math.sin(ang)).toFixed(3)));
    tubZ.push(Number((1.05 - u * 3.45).toFixed(3)));
  }

  // 4. Peritubular Capillary Network (outer vascular lattice wrapping tubule)
  const capX: (number | null)[] = [];
  const capY: (number | null)[] = [];
  const capZ: (number | null)[] = [];
  for (let strand = 0; strand < 2; strand++) {
    const offset = strand * Math.PI;
    for (let s = 0; s <= 110; s++) {
      const u = s / 110;
      const ang = offset - u * Math.PI * 3.8;
      const r = 1.28 + 0.12 * Math.cos(u * Math.PI * 4);
      capX.push(Number((r * Math.cos(ang)).toFixed(3)));
      capY.push(Number((r * Math.sin(ang)).toFixed(3)));
      capZ.push(Number((1.2 - u * 3.55).toFixed(3)));
    }
    capX.push(null);
    capY.push(null);
    capZ.push(null);
  }

  // 5. Data-driven Immune Infiltrate Cells (NK + CD8 T-cell + Macrophage droplets positioned along vessels/tubules)
  const nImmune = Math.max(8, Math.min(72, Math.round(24 + (nkZ + tcd8Z + macZ) * 9)));
  const immX: number[] = [];
  const immY: number[] = [];
  const immZ: number[] = [];
  const immText: string[] = [];
  for (let k = 0; k < nImmune; k++) {
    // Golden-angle deterministic biological distribution around capillaries & glomerulus
    const frac = (k + 0.5) / nImmune;
    const theta = k * 2.39996;
    const nearGlom = k % 3 === 0;
    const r = nearGlom ? 0.55 + (k % 5) * 0.11 : 1.05 + ((k * 7) % 10) * 0.06;
    const z = nearGlom ? 1.7 + ((k % 7) - 3) * 0.16 : 0.9 - frac * 3.1;
    immX.push(Number((r * Math.cos(theta)).toFixed(3)));
    immY.push(Number((r * Math.sin(theta)).toFixed(3)));
    immZ.push(Number(z.toFixed(3)));
    immText.push(
      nearGlom
        ? `Intravascular NK/Endothelial signal<br>NK z=${nkZ.toFixed(2)} | Endo z=${endoZ.toFixed(2)}`
        : `Peritubular / Interstitial infiltrate<br>CD8 z=${tcd8Z.toFixed(2)} | Mac z=${macZ.toFixed(2)}`
    );
  }

  // 6. Interstitial Fibrotic Matrix Nodes (scale with fibroblast_myofibroblast + Banff ci)
  const nFib = Math.max(6, Math.min(54, Math.round(16 + (fibZ + ciScore * 0.6) * 8)));
  const fibX: number[] = [];
  const fibY: number[] = [];
  const fibZPos: number[] = [];
  for (let k = 0; k < nFib; k++) {
    const frac = (k + 0.5) / nFib;
    const theta = k * 1.61803 * Math.PI + 0.5;
    const r = 1.68 + ((k * 3) % 5) * 0.1;
    fibX.push(Number((r * Math.cos(theta)).toFixed(3)));
    fibY.push(Number((r * Math.sin(theta)).toFixed(3)));
    fibZPos.push(Number((0.7 - frac * 2.9).toFixed(3)));
  }

  return [
    {
      type: "scatter3d",
      mode: "lines",
      name: "Bowman's Capsule",
      x: bowX,
      y: bowY,
      z: bowZ,
      hoverinfo: "skip",
      line: { color: "#d4d4d8", width: 1.5 },
    },
    {
      type: "scatter3d",
      mode: "lines",
      name: `Glomerulus (g=${biopsy.banff_scores?.g ?? "—"}, Endo z=${endoZ.toFixed(2)})`,
      x: glomX,
      y: glomY,
      z: glomZ,
      text: `Glomerulus · Banff g=${biopsy.banff_scores?.g ?? "—"} · Endothelial z=${endoZ.toFixed(2)}`,
      hoverinfo: "text",
      line: { color: severityColor(glomIntensity), width: 7 },
    },
    {
      type: "scatter3d",
      mode: "lines",
      name: `Renal Tubule (t=${biopsy.banff_scores?.t ?? "—"}, PT z=${ptZ.toFixed(2)})`,
      x: tubX,
      y: tubY,
      z: tubZ,
      text: `Renal Tubule · Banff t=${biopsy.banff_scores?.t ?? "—"} · PT z=${ptZ.toFixed(2)} · Injury z=${injZ.toFixed(2)}`,
      hoverinfo: "text",
      line: { color: tubuleInjuryIntensity > 0.35 ? "#d97706" : "#1d4ed8", width: 6 },
    },
    {
      type: "scatter3d",
      mode: "lines",
      name: `Peritubular Capillaries (ptc=${biopsy.banff_scores?.ptc ?? "—"}, NK z=${nkZ.toFixed(2)})`,
      x: capX,
      y: capY,
      z: capZ,
      text: `Peritubular Capillaries · Banff ptc=${biopsy.banff_scores?.ptc ?? "—"} · NK z=${nkZ.toFixed(2)}`,
      hoverinfo: "text",
      line: { color: severityColor(ptcIntensity), width: 4 },
    },
    {
      type: "scatter3d",
      mode: "markers",
      name: `Immune Infiltrate (${nImmune} nodes)`,
      x: immX,
      y: immY,
      z: immZ,
      text: immText,
      hoverinfo: "text",
      marker: {
        size: nkZ > 0.8 || tcd8Z > 0.8 ? 5.2 : 3.8,
        color: nkZ > 0.6 ? "#be123c" : "#1d4ed8",
        opacity: 0.88,
      },
    },
    {
      type: "scatter3d",
      mode: "markers",
      name: `Interstitial Stroma (ci=${biopsy.banff_scores?.ci ?? "—"}, Fib z=${fibZ.toFixed(2)})`,
      x: fibX,
      y: fibY,
      z: fibZPos,
      text: `Interstitial Stroma · Banff ci=${biopsy.banff_scores?.ci ?? "—"} · Fibroblast z=${fibZ.toFixed(2)}`,
      hoverinfo: "text",
      marker: {
        size: 3.6,
        symbol: "diamond",
        color: stromaIntensity > 0.5 ? "#b45309" : "#a1a1aa",
        opacity: 0.72,
      },
    },
  ];
}

export function Allograft3DLabTab({
  atlas,
  onInspectBiopsy,
}: {
  atlas: BiopsyAtlasResponse;
  onInspectBiopsy: (sampleId: string) => void;
}) {
  const { t } = useI18n();
  const [mode, setMode] = useState<Lab3DMode>("terrain");
  const [autoOrbit, setAutoOrbit] = useState<boolean>(false);
  const [elevationField, setElevationField] = useState<ElevationField>("nk_innate_fcgr3a");

  const [selectedId, setSelectedId] = useState<string>(
    () => atlas.biopsies.find((b) => b.d96 === "NOMOA" && b.archetype_cluster !== 1)?.sample_id ?? atlas.biopsies[0]?.sample_id ?? ""
  );

  // 3D Gene Cube state
  const [geneX, setGeneX] = useState("CXCL11");
  const [geneY, setGeneY] = useState("ROBO4");
  const [geneZ, setGeneZ] = useState("COL1A1");
  const [inX, setInX] = useState("CXCL11");
  const [inY, setInY] = useState("ROBO4");
  const [inZ, setInZ] = useState("COL1A1");
  const [triplet, setTriplet] = useState<GeneTripletResponse | null>(null);
  const [tripLoading, setTripLoading] = useState(false);
  const [tripError, setTripError] = useState<string | null>(null);

  useEffect(() => {
    if (mode !== "genecube") return;
    let active = true;
    setTripLoading(true);
    setTripError(null);
    void fetchGeneTriplet(geneX, geneY, geneZ)
      .then((res) => {
        if (!active) return;
        setTriplet(res);
        setTripLoading(false);
      })
      .catch((err: unknown) => {
        if (!active) return;
        setTripError(err instanceof Error ? err.message : "Gene triplet not found.");
        setTripLoading(false);
      });
    return () => {
      active = false;
    };
  }, [geneX, geneY, geneZ, mode]);

  const selectedBiopsy = useMemo(
    () => atlas.biopsies.find((b) => b.sample_id === selectedId) ?? atlas.biopsies[0] ?? null,
    [atlas.biopsies, selectedId]
  );

  const terrainTraces = useMemo(() => {
    const { gx, gy, zGrid } = buildTerrainSurface(atlas.biopsies, elevationField);
    const discordant = atlas.biopsies.filter((b) => b.discordance_abmr === "discordant");
    const concordant = atlas.biopsies.filter((b) => b.discordance_abmr !== "discordant");

    const traces: Array<Record<string, unknown>> = [
      {
        type: "surface",
        x: gx,
        y: gy,
        z: zGrid,
        colorscale: "RdBu",
        reversescale: true,
        opacity: 0.84,
        showscale: true,
        colorbar: { title: "Intensity", thickness: 11, len: 0.65 },
        contours: {
          z: { show: true, usecolormap: true, highlightcolor: "#09090b", project: { z: true } },
        },
        hoverinfo: "skip",
      },
      {
        type: "scatter3d",
        mode: "markers",
        name: `Concordant (${concordant.length})`,
        x: concordant.map((b) => b.pc1),
        y: concordant.map((b) => b.pc2),
        z: concordant.map((b) => getElevationValue(b, elevationField) + 0.08),
        customdata: concordant.map((b) => b.sample_id),
        text: concordant.map(
          (b) => `${b.sample_id}<br>${b.d96} · ${b.archetype_label}<br>${elevationField}: ${getElevationValue(b, elevationField).toFixed(2)}`
        ),
        hoverinfo: "text",
        marker: { size: 2.4, opacity: 0.48, color: "#1d4ed8" },
      },
      {
        type: "scatter3d",
        mode: "markers",
        name: `Discordant (${discordant.length})`,
        x: discordant.map((b) => b.pc1),
        y: discordant.map((b) => b.pc2),
        z: discordant.map((b) => getElevationValue(b, elevationField) + 0.12),
        customdata: discordant.map((b) => b.sample_id),
        text: discordant.map(
          (b) => `${b.sample_id}<br>${b.d96} · ${b.archetype_label}<br>${elevationField}: ${getElevationValue(b, elevationField).toFixed(2)}`
        ),
        hoverinfo: "text",
        marker: { size: 3.6, opacity: 0.9, color: "#be123c" },
      },
    ];

    if (selectedBiopsy) {
      const zVal = getElevationValue(selectedBiopsy, elevationField);
      traces.push({
        type: "scatter3d",
        mode: "lines+markers",
        name: `Beacon: ${selectedBiopsy.sample_id}`,
        x: [selectedBiopsy.pc1, selectedBiopsy.pc1],
        y: [selectedBiopsy.pc2, selectedBiopsy.pc2],
        z: [zVal - 0.5, zVal + 0.9],
        hoverinfo: "skip",
        line: { color: "#09090b", width: 4 },
        marker: { size: [3, 7], color: "#09090b", symbol: "diamond" },
      });
    }
    return traces;
  }, [atlas.biopsies, elevationField, selectedBiopsy]);

  const nephronTraces = useMemo(
    () => (selectedBiopsy ? buildNephron3DTraces(selectedBiopsy) : []),
    [selectedBiopsy]
  );

  const geneCubeTraces = useMemo(() => {
    if (!triplet) return [];
    const conc = triplet.points.filter((p) => p.discordance_abmr !== "discordant");
    const disc = triplet.points.filter((p) => p.discordance_abmr === "discordant");
    return [
      {
        type: "scatter3d",
        mode: "markers",
        name: `Concordant (${conc.length})`,
        x: conc.map((p) => p.x),
        y: conc.map((p) => p.y),
        z: conc.map((p) => p.z),
        customdata: conc.map((p) => p.sample_id),
        text: conc.map(
          (p) => `${p.sample_id} (click to inspect)<br>${p.d96} · ${p.archetype_label}<br>${triplet.symbol_x}=${p.x} | ${triplet.symbol_y}=${p.y} | ${triplet.symbol_z}=${p.z}`
        ),
        hoverinfo: "text",
        marker: { size: 2.8, opacity: 0.52, color: "#1d4ed8" },
      },
      {
        type: "scatter3d",
        mode: "markers",
        name: `Discordant (${disc.length})`,
        x: disc.map((p) => p.x),
        y: disc.map((p) => p.y),
        z: disc.map((p) => p.z),
        customdata: disc.map((p) => p.sample_id),
        text: disc.map(
          (p) => `${p.sample_id} (click to inspect)<br>${p.d96} · ${p.archetype_label}<br>${triplet.symbol_x}=${p.x} | ${triplet.symbol_y}=${p.y} | ${triplet.symbol_z}=${p.z}`
        ),
        hoverinfo: "text",
        marker: { size: 4.0, opacity: 0.9, color: "#be123c" },
      },
    ];
  }, [triplet]);

  const pickClinicalArchetype = (kind: "nomoa_nr" | "nomoa_pos" | "abmr_nr" | "abmr_conc" | "bk") => {
    let found: BiopsyPoint | undefined;
    if (kind === "nomoa_nr") found = atlas.biopsies.find((b) => b.d96 === "NOMOA" && b.archetype_cluster === 1);
    else if (kind === "nomoa_pos") found = atlas.biopsies.find((b) => b.d96 === "NOMOA" && b.archetype_cluster !== 1);
    else if (kind === "abmr_nr") found = atlas.biopsies.find((b) => b.d96 === "ABMR" && b.archetype_cluster === 1);
    else if (kind === "abmr_conc") found = atlas.biopsies.find((b) => b.d96 === "ABMR" && b.archetype_cluster !== 1);
    else found = atlas.biopsies.find((b) => b.is_bk);
    if (found) setSelectedId(found.sample_id);
  };

  return (
    <div className="divide-y divide-zinc-200">
      {/* Top 3D Lab Controls */}
      <div className="flex flex-wrap items-center justify-between gap-3 bg-[#FAFAFA] px-6 py-2.5">
        <div className="flex flex-wrap items-center gap-3">
          <div className="inline-flex border border-zinc-200 bg-white">
            {(
              [
                { id: "terrain", label: t.lab3d.modeTerrain },
                { id: "nephron", label: t.lab3d.modeNephron },
                { id: "genecube", label: t.lab3d.modeGeneCube },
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

          {mode === "terrain" && (
            <select
              value={elevationField}
              onChange={(e) => setElevationField(e.target.value as ElevationField)}
              className="border border-zinc-200 bg-white px-2.5 py-1 text-xs text-zinc-800 focus:border-zinc-900 focus:outline-none"
            >
              {ELEVATION_OPTIONS.map((opt) => (
                <option key={opt.id} value={opt.id}>
                  Z-Height: {opt.label}
                </option>
              ))}
            </select>
          )}

          {mode === "nephron" && (
            <div className="flex flex-wrap items-center gap-1.5 text-xs">
              <span className="text-zinc-400">{t.lab3d.archetypesLabel}</span>
              {(
                [
                  { id: "nomoa_nr", label: "NOMOA NR" },
                  { id: "nomoa_pos", label: "NOMOA+ Subclinical" },
                  { id: "abmr_nr", label: "Hist-ABMR / Mol-NR" },
                  { id: "abmr_conc", label: "Concordant ABMR" },
                  { id: "bk", label: "BKV" },
                ] as const
              ).map((p) => (
                <button
                  key={p.id}
                  type="button"
                  onClick={() => pickClinicalArchetype(p.id)}
                  className="border border-zinc-200 bg-white px-2 py-0.5 font-mono text-zinc-700 hover:border-zinc-900 hover:bg-zinc-900 hover:text-white"
                >
                  {p.label}
                </button>
              ))}
            </div>
          )}

          {mode === "genecube" && (
            <form
              onSubmit={(e) => {
                e.preventDefault();
                if (inX.trim() && inY.trim() && inZ.trim()) {
                  setGeneX(inX.trim().toUpperCase());
                  setGeneY(inY.trim().toUpperCase());
                  setGeneZ(inZ.trim().toUpperCase());
                }
              }}
              className="flex flex-wrap items-center gap-1.5"
            >
              <input
                type="text"
                value={inX}
                onChange={(e) => setInX(e.target.value)}
                className="w-24 border border-zinc-300 bg-white px-2 py-1 font-mono text-xs text-zinc-950"
                placeholder="Gene X"
              />
              <span className="text-xs text-zinc-400">×</span>
              <input
                type="text"
                value={inY}
                onChange={(e) => setInY(e.target.value)}
                className="w-24 border border-zinc-300 bg-white px-2 py-1 font-mono text-xs text-zinc-950"
                placeholder="Gene Y"
              />
              <span className="text-xs text-zinc-400">×</span>
              <input
                type="text"
                value={inZ}
                onChange={(e) => setInZ(e.target.value)}
                className="w-24 border border-zinc-300 bg-white px-2 py-1 font-mono text-xs text-zinc-950"
                placeholder="Gene Z"
              />
              <button
                type="submit"
                className="border border-zinc-900 bg-zinc-900 px-2.5 py-1 text-xs font-medium text-white hover:bg-zinc-800"
              >
                Plot 3D
              </button>
            </form>
          )}
        </div>

        <button
          type="button"
          onClick={() => setAutoOrbit((v) => !v)}
          className={`border px-3 py-1 font-mono text-xs transition ${
            autoOrbit
              ? "border-zinc-950 bg-zinc-950 font-semibold text-white"
              : "border-zinc-300 bg-white text-zinc-700 hover:border-zinc-500"
          }`}
        >
          {autoOrbit ? t.lab3d.stopOrbit : t.lab3d.autoOrbit}
        </button>
      </div>

      {/* MODE 1: 3D REJECTION TERRAIN */}
      {mode === "terrain" && (
        <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-12 xl:divide-x xl:divide-y-0">
          <section className="p-6 xl:col-span-8">
            <div className="mb-2 flex flex-wrap items-baseline justify-between gap-2">
              <div>
                <h2 className="text-sm font-semibold text-zinc-950">{t.lab3d.terrainTitle}</h2>
                <p className="mt-0.5 text-xs text-zinc-500">{t.lab3d.terrainSub}</p>
              </div>
              <span className="font-mono text-xs text-zinc-500">1,208 biopsies · Gaussian KDE surface</span>
            </div>
            <PlotlyChart
              height={540}
              data={terrainTraces}
              onPointClick={(id) => setSelectedId(id)}
              autoOrbit={autoOrbit}
              layout={{
                margin: { t: 8, r: 8, b: 8, l: 8 },
                scene: {
                  xaxis: { title: "Cellular PC1", gridcolor: "#e4e4e7", backgroundcolor: "#fafafa" },
                  yaxis: { title: "Cellular PC2", gridcolor: "#e4e4e7", backgroundcolor: "#fafafa" },
                  zaxis: { title: elevationField, gridcolor: "#e4e4e7", backgroundcolor: "#fafafa" },
                  camera: { eye: { x: 1.55, y: 1.45, z: 1.05 } },
                },
                legend: { orientation: "h", y: 0.02, font: { size: 10.5 } },
              }}
            />
          </section>

          <section className="flex flex-col justify-between p-6 xl:col-span-4">
            {selectedBiopsy && (
              <div className="space-y-4">
                <div className="border-b border-zinc-200 pb-3">
                  <p className="text-xs text-zinc-500">{t.lab3d.beaconLabel}</p>
                  <div className="mt-1 flex items-center justify-between gap-2">
                    <span className="font-mono text-lg font-semibold text-zinc-950">
                      {selectedBiopsy.sample_id}
                    </span>
                    <button
                      type="button"
                      onClick={() => onInspectBiopsy(selectedBiopsy.sample_id)}
                      className="border border-zinc-300 bg-white px-2.5 py-1 text-xs font-medium text-zinc-800 hover:bg-zinc-100"
                    >
                      {t.lab3d.openInAtlas}
                    </button>
                  </div>
                  <p className="mt-1 font-mono text-xs text-zinc-600">
                    {selectedBiopsy.d96} · {selectedBiopsy.archetype_label} · {selectedBiopsy.discordance_abmr}
                  </p>
                </div>

                <div className="space-y-2 text-xs">
                  <p className="font-medium text-zinc-700">{t.lab3d.elevationValues}</p>
                  {ELEVATION_OPTIONS.map((opt) => {
                    const val = getElevationValue(selectedBiopsy, opt.id);
                    const active = opt.id === elevationField;
                    return (
                      <button
                        key={opt.id}
                        type="button"
                        onClick={() => setElevationField(opt.id)}
                        className={`flex w-full items-center justify-between border px-3 py-2 text-left transition ${
                          active
                            ? "border-zinc-900 bg-zinc-900 text-white"
                            : "border-zinc-200 bg-white text-zinc-700 hover:bg-zinc-50"
                        }`}
                      >
                        <span className="truncate pr-2">{opt.label}</span>
                        <span className="font-mono font-semibold tabular-nums">
                          {val >= 0 ? "+" : ""}
                          {val.toFixed(2)}
                        </span>
                      </button>
                    );
                  })}
                </div>
              </div>
            )}
          </section>
        </div>
      )}

      {/* MODE 2: 3D NEPHRON MICRO-ANATOMY TWIN */}
      {mode === "nephron" && selectedBiopsy && (
        <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-12 xl:divide-x xl:divide-y-0">
          <section className="p-6 xl:col-span-7">
            <div className="mb-2 flex flex-wrap items-baseline justify-between gap-2">
              <div>
                <h2 className="text-sm font-semibold text-zinc-950">
                  {t.lab3d.nephronTitle} — {selectedBiopsy.sample_id}
                </h2>
                <p className="mt-0.5 text-xs text-zinc-500">{t.lab3d.nephronSub}</p>
              </div>
              <span className="font-mono text-xs text-zinc-500">
                {selectedBiopsy.d96} · {selectedBiopsy.archetype_label}
              </span>
            </div>
            <PlotlyChart
              height={540}
              data={nephronTraces}
              autoOrbit={autoOrbit}
              layout={{
                margin: { t: 8, r: 8, b: 8, l: 8 },
                scene: {
                  xaxis: { visible: false, range: [-2.4, 2.4] },
                  yaxis: { visible: false, range: [-2.4, 2.4] },
                  zaxis: { visible: false, range: [-2.8, 3.6] },
                  aspectmode: "data",
                  camera: { eye: { x: 1.6, y: 1.4, z: 0.7 } },
                },
                legend: { orientation: "h", y: 0.01, font: { size: 10 } },
              }}
            />
          </section>

          <section className="divide-y divide-zinc-200 xl:col-span-5">
            <div className="flex items-center justify-between px-6 py-4">
              <div>
                <h3 className="font-mono text-base font-semibold text-zinc-950">
                  {selectedBiopsy.sample_id}
                </h3>
                <p className="text-xs text-zinc-500">
                  {selectedBiopsy.d96} · {selectedBiopsy.archetype_label} · {selectedBiopsy.discordance_abmr}
                </p>
              </div>
              <button
                type="button"
                onClick={() => onInspectBiopsy(selectedBiopsy.sample_id)}
                className="border border-zinc-300 bg-white px-2.5 py-1 text-xs font-medium text-zinc-800 hover:bg-zinc-100"
              >
                {t.lab3d.openInAtlas}
              </button>
            </div>

            {/* 4 Real Banff + Cellular Compartments Readout */}
            {[
              {
                name: "1. Glomerulus (Microvascular Tuft)",
                banff: `Banff g = ${selectedBiopsy.banff_scores?.g ?? "—"} · cg = ${selectedBiopsy.banff_scores?.cg ?? "—"}`,
                cellular: `Activated Endothelium z = ${(selectedBiopsy.programs.endothelial_activated ?? 0).toFixed(2)}`,
                active: (selectedBiopsy.programs.endothelial_activated ?? 0) > 0.6 || (selectedBiopsy.banff_scores?.g ?? 0) >= 2,
              },
              {
                name: "2. Peritubular Capillaries (ADCC Interface)",
                banff: `Banff ptc = ${selectedBiopsy.banff_scores?.ptc ?? "—"} · C4d = ${selectedBiopsy.c4d_status ?? "—"}`,
                cellular: `FcγRIII+ NK z = ${(selectedBiopsy.programs.nk_innate_fcgr3a ?? 0).toFixed(2)}`,
                active: (selectedBiopsy.programs.nk_innate_fcgr3a ?? 0) > 0.6 || (selectedBiopsy.banff_scores?.ptc ?? 0) >= 2,
              },
              {
                name: "3. Proximal & Distal Renal Tubules",
                banff: `Banff t = ${selectedBiopsy.banff_scores?.t ?? "—"} · ct = ${selectedBiopsy.banff_scores?.ct ?? "—"}`,
                cellular: `Proximal Tubule z = ${(selectedBiopsy.programs.proximal_tubule ?? 0).toFixed(2)} · Injury z = ${(selectedBiopsy.programs.injury_dedifferentiated_epithelium ?? 0).toFixed(2)}`,
                active: (selectedBiopsy.programs.injury_dedifferentiated_epithelium ?? 0) > 0.6 || (selectedBiopsy.banff_scores?.t ?? 0) >= 2,
              },
              {
                name: "4. Interstitium & Fibrotic Matrix",
                banff: `Banff i = ${selectedBiopsy.banff_scores?.i ?? "—"} · ci = ${selectedBiopsy.banff_scores?.ci ?? "—"}`,
                cellular: `Fibroblast z = ${(selectedBiopsy.programs.fibroblast_myofibroblast ?? 0).toFixed(2)} · CD8 T z = ${(selectedBiopsy.programs.t_cell_cd8_cytotoxic ?? 0).toFixed(2)}`,
                active: (selectedBiopsy.programs.fibroblast_myofibroblast ?? 0) > 0.6 || (selectedBiopsy.banff_scores?.ci ?? 0) >= 2,
              },
            ].map((comp) => (
              <div key={comp.name} className="px-6 py-4">
                <div className="flex items-center justify-between gap-2">
                  <h4 className="text-sm font-medium text-zinc-950">{comp.name}</h4>
                  <span
                    className={`inline-flex items-center gap-1.5 text-xs font-medium ${
                      comp.active ? "text-rose-700" : "text-zinc-500"
                    }`}
                  >
                    <span
                      className={`h-1.5 w-1.5 rounded-full ${comp.active ? "bg-rose-600" : "bg-zinc-400"}`}
                    />
                    {comp.active ? "Elevated" : "Baseline"}
                  </span>
                </div>
                <p className="mt-1.5 font-mono text-xs text-zinc-700">{comp.banff}</p>
                <p className="mt-0.5 font-mono text-xs text-zinc-500">{comp.cellular}</p>
              </div>
            ))}
          </section>
        </div>
      )}

      {/* MODE 3: 3D GENE CUBE (X x Y x Z) */}
      {mode === "genecube" && (
        <div className="divide-y divide-zinc-200">
          {tripError && <div className="bg-rose-50/50 px-6 py-3 text-xs text-rose-800">{tripError}</div>}

          <div className="flex flex-wrap items-center justify-between gap-3 px-6 py-2.5 text-xs">
            <div className="flex flex-wrap items-center gap-1.5">
              <span className="text-zinc-400">Triplets:</span>
              {TRIPLET_PRESETS.map((tp) => (
                <button
                  key={tp.label}
                  type="button"
                  onClick={() => {
                    setGeneX(tp.x);
                    setGeneY(tp.y);
                    setGeneZ(tp.z);
                    setInX(tp.x);
                    setInY(tp.y);
                    setInZ(tp.z);
                  }}
                  className={`border px-2 py-0.5 font-mono transition ${
                    geneX === tp.x && geneY === tp.y && geneZ === tp.z
                      ? "border-zinc-900 bg-zinc-900 text-white"
                      : "border-zinc-200 bg-white text-zinc-700 hover:border-zinc-400"
                  }`}
                >
                  {tp.label}
                </button>
              ))}
            </div>

            {triplet && (
              <div className="flex flex-wrap items-center gap-4 font-mono text-zinc-600 tabular-nums">
                <span>
                  ρ({triplet.symbol_x},{triplet.symbol_y}) ={" "}
                  <strong className="text-zinc-950">{triplet.correlations.xy.toFixed(3)}</strong>
                </span>
                <span>
                  ρ({triplet.symbol_x},{triplet.symbol_z}) ={" "}
                  <strong className="text-zinc-950">{triplet.correlations.xz.toFixed(3)}</strong>
                </span>
                <span>
                  ρ({triplet.symbol_y},{triplet.symbol_z}) ={" "}
                  <strong className="text-zinc-950">{triplet.correlations.yz.toFixed(3)}</strong>
                </span>
              </div>
            )}
          </div>

          <section className="p-6">
            <div className="mb-2 flex items-baseline justify-between">
              <h2 className="text-sm font-semibold text-zinc-950">
                {t.lab3d.cubeTitle}: {triplet?.symbol_x ?? geneX} × {triplet?.symbol_y ?? geneY} ×{" "}
                {triplet?.symbol_z ?? geneZ}
                {tripLoading && <span className="ml-2 text-xs font-normal text-zinc-400">...</span>}
              </h2>
              <span className="font-mono text-xs text-zinc-500">Click any 3D point → Biopsy Inspector</span>
            </div>
            <PlotlyChart
              height={530}
              data={geneCubeTraces}
              onPointClick={onInspectBiopsy}
              autoOrbit={autoOrbit}
              layout={{
                margin: { t: 8, r: 8, b: 8, l: 8 },
                scene: {
                  xaxis: { title: triplet?.symbol_x ?? geneX, gridcolor: "#e4e4e7", backgroundcolor: "#fafafa" },
                  yaxis: { title: triplet?.symbol_y ?? geneY, gridcolor: "#e4e4e7", backgroundcolor: "#fafafa" },
                  zaxis: { title: triplet?.symbol_z ?? geneZ, gridcolor: "#e4e4e7", backgroundcolor: "#fafafa" },
                  camera: { eye: { x: 1.5, y: 1.45, z: 1.0 } },
                },
                legend: { orientation: "h", y: 0.02 },
              }}
            />
          </section>
        </div>
      )}
    </div>
  );
}
