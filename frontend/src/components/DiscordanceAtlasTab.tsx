"use client";

import { useCallback, useEffect, useMemo, useState } from "react";
import type { StratumFilter } from "@/components/CommandPalette";
import { PlotlyChart } from "@/components/PlotlyChart";
import { useI18n } from "@/lib/i18n";
import { useWorkspace } from "@/lib/workspace";
import type { BiopsyAtlasResponse, BiopsyPoint, Stage2Response } from "@/types/research";

type ColorMode = "discordance_abmr" | "archetype_label" | "d96" | "nk_innate_fcgr3a" | "endothelial_activated";
type LeftViewMode = "pca" | "manifold3d" | "table" | "banff" | "groupdiff";
type InspectorVizMode = "radar" | "bars" | "neighbors";
type TableSortKey = "sample_id" | "nk" | "endo" | "mvi";
type DiscordanceOnlyFilter = "all" | "abmr_disc" | "any_disc";
type C4dFilter = "all" | "pos" | "neg";

const BANFF_KEYS = ["g", "ptc", "i", "t", "v", "cg", "ci", "ct", "cv", "ah"] as const;

interface CohortGroupDef {
  id: string;
  label: string;
  match: (b: BiopsyPoint) => boolean;
}

const COHORT_GROUPS: CohortGroupDef[] = [
  { id: "nomoa_mol_pos", label: "NOMOA mol+ (Subclinical)", match: (b) => b.d96 === "NOMOA" && b.archetype_cluster !== 1 },
  { id: "nomoa_nr", label: "NOMOA NR (Normal)", match: (b) => b.d96 === "NOMOA" && b.archetype_cluster === 1 },
  {
    id: "abmr_disc",
    label: "Hist-ABMR / Mol-NR (Discordant)",
    match: (b) => b.d96 === "ABMR" && b.discordance_abmr === "discordant",
  },
  {
    id: "abmr_conc",
    label: "Concordant ABMR",
    match: (b) => b.d96 === "ABMR" && b.discordance_abmr === "concordant",
  },
  { id: "tcmr", label: "Histological TCMR", match: (b) => b.d96 === "TCMR" },
  { id: "borderline", label: "Borderline Changes", match: (b) => b.d96 === "Bord." },
  { id: "bk", label: "BK Polyomavirus (BKV)", match: (b) => b.d96 === "BK" },
  { id: "mixed", label: "Mixed Rejection", match: (b) => b.d96 === "Mixed" },
  {
    id: "c4d_pos",
    label: "C4d Positive (All)",
    match: (b) => {
      const raw = (b.c4d_status ?? "").toLowerCase();
      return raw.includes("pos") || raw === "1" || raw === "+";
    },
  },
  {
    id: "mvi_high",
    label: "High MVI (g+ptc ≥ 2)",
    match: (b) => {
      const mvi = getMviScore(b);
      return mvi !== null && mvi >= 2;
    },
  },
];

const GROUP_DIFF_PRESETS: Array<{ label: string; a: string; b: string }> = [
  { label: "NOMOA mol+ vs NR", a: "nomoa_mol_pos", b: "nomoa_nr" },
  { label: "Hist-ABMR/Mol-NR vs Conc. ABMR", a: "abmr_disc", b: "abmr_conc" },
  { label: "BKV vs TCMR", a: "bk", b: "tcmr" },
  { label: "Conc. ABMR vs TCMR", a: "abmr_conc", b: "tcmr" },
];

const STRATUM_OPTIONS: Array<{ id: StratumFilter; label: string }> = [
  { id: "all", label: "All (1,208)" },
  { id: "nomoa_subclinical", label: "NOMOA" },
  { id: "abmr_discordant", label: "ABMR" },
  { id: "borderline", label: "Borderline" },
  { id: "bk", label: "BK vs TCMR" },
];

const CONTRAST_LABELS: Record<string, string> = {
  subclinical_nomoa_mol_pos_vs_nomoa_nr: "Subclinical Rejection: NOMOA mol+ (n=34) vs NOMOA NR (n=240)",
  discordant_hist_abmr_mol_nr_vs_concordant_abmr:
    "Discordant ABMR: Hist-ABMR / Mol-NR (n=54) vs Concordant ABMR (n=156)",
  discordant_borderline_mol_pos_vs_borderline_nr: "Borderline: Bord. mol+ (n=30) vs Bord. NR (n=79)",
  bk_nephropathy_vs_hist_tcmr: "Confounder Audit: BK Nephropathy (n=37) vs Hist-TCMR (n=87) [All NS]",
};

function banffCellClass(val: number | null | undefined): string {
  if (val === null || val === undefined) return "bg-zinc-50 text-zinc-400";
  if (val === 0) return "bg-white text-zinc-700";
  if (val === 1) return "bg-amber-50 text-amber-900";
  if (val === 2) return "bg-orange-100/70 text-orange-950";
  return "bg-rose-100/80 text-rose-950";
}

function getMviScore(b: BiopsyPoint): number | null {
  const g = b.banff_scores?.g;
  const ptc = b.banff_scores?.ptc;
  if (g === null || g === undefined || ptc === null || ptc === undefined) return null;
  return g + ptc;
}

function getItScore(b: BiopsyPoint): number | null {
  const i = b.banff_scores?.i;
  const t = b.banff_scores?.t;
  if (i === null || i === undefined || t === null || t === undefined) return null;
  return i + t;
}

function spearmanPair(xs: number[], ys: number[]): number | null {
  const n = xs.length;
  if (n < 3) return null;
  const rank = (arr: number[]) => {
    const pairs = arr.map((v, idx) => ({ v, idx })).sort((a, b) => a.v - b.v);
    const out = new Array<number>(n);
    let i = 0;
    while (i < n) {
      let j = i;
      while (j + 1 < n && pairs[j + 1].v === pairs[i].v) j++;
      const avg = (i + j) / 2 + 1;
      for (let k = i; k <= j; k++) out[pairs[k].idx] = avg;
      i = j + 1;
    }
    return out;
  };
  const rx = rank(xs);
  const ry = rank(ys);
  const mx = rx.reduce((a, b) => a + b, 0) / n;
  const my = ry.reduce((a, b) => a + b, 0) / n;
  let num = 0;
  let dx = 0;
  let dy = 0;
  for (let i = 0; i < n; i++) {
    const ax = rx[i] - mx;
    const ay = ry[i] - my;
    num += ax * ay;
    dx += ax * ax;
    dy += ay * ay;
  }
  const denom = Math.sqrt(dx * dy);
  return denom > 1e-12 ? num / denom : 0;
}

export function DiscordanceAtlasTab({
  atlas,
  stage2,
  stratumFilter,
  onStratumChange,
  externalSelectedId,
  onExternalSelectedConsumed,
}: {
  atlas: BiopsyAtlasResponse;
  stage2: Stage2Response;
  stratumFilter: StratumFilter;
  onStratumChange: (s: StratumFilter) => void;
  externalSelectedId: string | null;
  onExternalSelectedConsumed: () => void;
}) {
  const { t } = useI18n();
  const { toggleSaveBiopsy, isBiopsySaved, recordRecentBiopsy, notify } = useWorkspace();
  const [colorMode, setColorMode] = useState<ColorMode>("discordance_abmr");
  const [leftView, setLeftView] = useState<LeftViewMode>("pca");
  const [groupAId, setGroupAId] = useState<string>("nomoa_mol_pos");
  const [groupBId, setGroupBId] = useState<string>("nomoa_nr");
  const [axis3dX, setAxis3dX] = useState<string>("nk_innate_fcgr3a");
  const [axis3dY, setAxis3dY] = useState<string>("endothelial_activated");
  const [axis3dZ, setAxis3dZ] = useState<string>("proximal_tubule");
  const [inspectorViz, setInspectorViz] = useState<InspectorVizMode>("radar");
  const [sortKey, setSortKey] = useState<TableSortKey>("nk");
  const [sortDesc, setSortDesc] = useState<boolean>(true);
  const [searchGsm, setSearchGsm] = useState<string>("");
  const [showQueryBuilder, setShowQueryBuilder] = useState<boolean>(false);
  const [minMvi, setMinMvi] = useState<number>(0);
  const [minIt, setMinIt] = useState<number>(0);
  const [c4dFilter, setC4dFilter] = useState<C4dFilter>("all");
  const [discOnly, setDiscOnly] = useState<DiscordanceOnlyFilter>("all");
  const [copied, setCopied] = useState<boolean>(false);

  const [selectedId, setSelectedId] = useState<string | null>(
    () => atlas.biopsies.find((b) => b.d96 === "NOMOA" && b.archetype_cluster !== 1)?.sample_id ?? null
  );
  const [pinnedId, setPinnedId] = useState<string | null>(null);
  const [selectedContrast, setSelectedContrast] = useState<string>(
    "subclinical_nomoa_mol_pos_vs_nomoa_nr"
  );

  useEffect(() => {
    if (externalSelectedId) {
      setSelectedId(externalSelectedId);
      setSearchGsm("");
      onExternalSelectedConsumed();
    }
  }, [externalSelectedId, onExternalSelectedConsumed]);

  const activeAdvancedCount =
    (minMvi > 0 ? 1 : 0) +
    (minIt > 0 ? 1 : 0) +
    (c4dFilter !== "all" ? 1 : 0) +
    (discOnly !== "all" ? 1 : 0);

  const resetAllFilters = useCallback(() => {
    setSearchGsm("");
    onStratumChange("all");
    setMinMvi(0);
    setMinIt(0);
    setC4dFilter("all");
    setDiscOnly("all");
  }, [onStratumChange]);

  const filteredBiopsies = useMemo(() => {
    const q = searchGsm.trim().toUpperCase();
    return atlas.biopsies.filter((b) => {
      if (q && !b.sample_id.toUpperCase().includes(q)) return false;
      if (stratumFilter === "nomoa_subclinical" && b.d96 !== "NOMOA") return false;
      if (stratumFilter === "abmr_discordant" && b.d96 !== "ABMR") return false;
      if (stratumFilter === "borderline" && b.d96 !== "Bord.") return false;
      if (stratumFilter === "bk" && b.d96 !== "BK" && b.d96 !== "TCMR") return false;
      if (minMvi > 0) {
        const mvi = getMviScore(b);
        if (mvi === null || mvi < minMvi) return false;
      }
      if (minIt > 0) {
        const it = getItScore(b);
        if (it === null || it < minIt) return false;
      }
      if (c4dFilter !== "all") {
        const raw = (b.c4d_status ?? "").toLowerCase();
        const isPos = raw.includes("pos") || raw === "1" || raw === "+";
        const isNeg = raw.includes("neg") || raw === "0" || raw === "-";
        if (c4dFilter === "pos" && !isPos) return false;
        if (c4dFilter === "neg" && !isNeg) return false;
      }
      if (discOnly === "abmr_disc" && b.discordance_abmr !== "discordant") return false;
      if (discOnly === "any_disc" && b.discordance_any_rejection !== "discordant") return false;
      return true;
    });
  }, [atlas.biopsies, stratumFilter, searchGsm, minMvi, minIt, c4dFilter, discOnly]);

  const sortedTableRows = useMemo(() => {
    const copy = [...filteredBiopsies];
    copy.sort((a, b) => {
      let diff = 0;
      if (sortKey === "sample_id") {
        diff = a.sample_id.localeCompare(b.sample_id);
      } else if (sortKey === "nk") {
        diff = (a.programs.nk_innate_fcgr3a ?? 0) - (b.programs.nk_innate_fcgr3a ?? 0);
      } else if (sortKey === "endo") {
        diff = (a.programs.endothelial_activated ?? 0) - (b.programs.endothelial_activated ?? 0);
      } else if (sortKey === "mvi") {
        diff = (getMviScore(a) ?? -1) - (getMviScore(b) ?? -1);
      }
      return sortDesc ? -diff : diff;
    });
    return copy;
  }, [filteredBiopsies, sortKey, sortDesc]);

  const selectedBiopsy: BiopsyPoint | null = useMemo(() => {
    if (!selectedId) return null;
    return atlas.biopsies.find((b) => b.sample_id === selectedId) ?? null;
  }, [atlas.biopsies, selectedId]);

  useEffect(() => {
    if (!selectedBiopsy) return;
    recordRecentBiopsy({
      sample_id: selectedBiopsy.sample_id,
      d96: selectedBiopsy.d96,
      archetype_label: selectedBiopsy.archetype_label,
      discordance_abmr: selectedBiopsy.discordance_abmr,
    });
  }, [selectedBiopsy, recordRecentBiopsy]);

  const groupDiffStats = useMemo(() => {
    const defA = COHORT_GROUPS.find((g) => g.id === groupAId) ?? COHORT_GROUPS[0];
    const defB = COHORT_GROUPS.find((g) => g.id === groupBId) ?? COHORT_GROUPS[1];
    const ptsA = atlas.biopsies.filter(defA.match);
    const ptsB = atlas.biopsies.filter(defB.match);

    const meanOf = (vals: number[]) =>
      vals.length > 0 ? vals.reduce((acc, v) => acc + v, 0) / vals.length : null;

    const programs = atlas.cellular_program_names
      .map((name) => {
        const mA = meanOf(ptsA.map((b) => b.programs[name]).filter((v): v is number => Number.isFinite(v)));
        const mB = meanOf(ptsB.map((b) => b.programs[name]).filter((v): v is number => Number.isFinite(v)));
        const delta = mA !== null && mB !== null ? mA - mB : 0;
        return { name, meanA: mA, meanB: mB, delta };
      })
      .sort((x, y) => Math.abs(y.delta) - Math.abs(x.delta));

    const banff = BANFF_KEYS.map((key) => {
      const mA = meanOf(
        ptsA
          .map((b) => b.banff_scores?.[key])
          .filter((v): v is number => v !== null && v !== undefined && Number.isFinite(v))
      );
      const mB = meanOf(
        ptsB
          .map((b) => b.banff_scores?.[key])
          .filter((v): v is number => v !== null && v !== undefined && Number.isFinite(v))
      );
      const delta = mA !== null && mB !== null ? mA - mB : 0;
      return { key, meanA: mA, meanB: mB, delta };
    }).sort((x, y) => Math.abs(y.delta) - Math.abs(x.delta));

    const maxProgAbs = Math.max(0.5, ...programs.map((p) => Math.abs(p.delta)));
    const maxBanffAbs = Math.max(0.5, ...banff.map((b) => Math.abs(b.delta)));
    return { defA, defB, nA: ptsA.length, nB: ptsB.length, programs, banff, maxProgAbs, maxBanffAbs };
  }, [atlas.biopsies, atlas.cellular_program_names, groupAId, groupBId]);

  const pinnedBiopsy: BiopsyPoint | null = useMemo(() => {
    if (!pinnedId || pinnedId === selectedId) return null;
    return atlas.biopsies.find((b) => b.sample_id === pinnedId) ?? null;
  }, [atlas.biopsies, pinnedId, selectedId]);

  // Top-5 nearest neighbors in 9D cellular-program space (exact Euclidean distance)
  const nearestNeighbors = useMemo(() => {
    if (!selectedBiopsy) return [];
    const axes = atlas.cellular_program_names;
    const baseVec = axes.map((a) => selectedBiopsy.programs[a] ?? 0);
    return atlas.biopsies
      .filter((b) => b.sample_id !== selectedBiopsy.sample_id)
      .map((b) => {
        let sumSq = 0;
        for (let i = 0; i < axes.length; i++) {
          const d = (b.programs[axes[i]] ?? 0) - baseVec[i];
          sumSq += d * d;
        }
        return { biopsy: b, distance: Math.sqrt(sumSq) };
      })
      .sort((a, b) => a.distance - b.distance)
      .slice(0, 6);
  }, [selectedBiopsy, atlas.biopsies, atlas.cellular_program_names]);

  const selectedIndexInFiltered = useMemo(() => {
    if (!selectedId) return -1;
    return filteredBiopsies.findIndex((b) => b.sample_id === selectedId);
  }, [filteredBiopsies, selectedId]);

  const stepBiopsy = useCallback(
    (delta: number) => {
      if (filteredBiopsies.length === 0) return;
      const cur = selectedIndexInFiltered >= 0 ? selectedIndexInFiltered : 0;
      const next = (cur + delta + filteredBiopsies.length) % filteredBiopsies.length;
      setSelectedId(filteredBiopsies[next].sample_id);
    },
    [filteredBiopsies, selectedIndexInFiltered]
  );

  useEffect(() => {
    const onKeyDown = (e: KeyboardEvent) => {
      const target = e.target as HTMLElement | null;
      if (target && (target.tagName === "INPUT" || target.tagName === "SELECT" || target.tagName === "TEXTAREA")) {
        return;
      }
      if (e.key === "ArrowRight") {
        e.preventDefault();
        stepBiopsy(1);
      } else if (e.key === "ArrowLeft") {
        e.preventDefault();
        stepBiopsy(-1);
      }
    };
    window.addEventListener("keydown", onKeyDown);
    return () => window.removeEventListener("keydown", onKeyDown);
  }, [stepBiopsy]);

  const handlePointClick = useCallback((sampleId: string) => {
    setSelectedId(sampleId);
  }, []);

  const handleCopySummary = useCallback(() => {
    if (!selectedBiopsy) return;
    const banffStr = BANFF_KEYS.map((k) => `${k}=${selectedBiopsy.banff_scores?.[k] ?? "NA"}`).join(" ");
    const topProgs = Object.entries(selectedBiopsy.programs)
      .sort((a, b) => Math.abs(b[1]) - Math.abs(a[1]))
      .slice(0, 4)
      .map(([k, v]) => `${k}:${v >= 0 ? "+" : ""}${v.toFixed(2)}`)
      .join(", ");
    const text = `${selectedBiopsy.sample_id} | d96=${selectedBiopsy.d96} | ${selectedBiopsy.archetype_label} | ABMR=${selectedBiopsy.discordance_abmr} | Banff(${banffStr}) | Top cellular z: ${topProgs}`;
    void navigator.clipboard?.writeText(text).then(() => {
      setCopied(true);
      notify(`Copied ${selectedBiopsy.sample_id}`);
      setTimeout(() => setCopied(false), 1600);
    });
  }, [selectedBiopsy, notify]);

  const handleExportBiopsyCard = useCallback(() => {
    if (!selectedBiopsy) return;
    const mvi = getMviScore(selectedBiopsy);
    const it = getItScore(selectedBiopsy);
    const progRows = atlas.cellular_program_names
      .map((name) => ({
        name,
        z: selectedBiopsy.programs[name] ?? 0,
        pinnedZ: pinnedBiopsy ? (pinnedBiopsy.programs[name] ?? 0) : null,
      }))
      .sort((a, b) => b.z - a.z);
    const lines = [
      `# NEPHROGEN Biopsy Dossier — ${selectedBiopsy.sample_id}`,
      "",
      "> Strictly retrospective research summary from audited public cohort GSE98320. Not for clinical diagnosis or patient management.",
      "",
      `- **Sample ID:** \`${selectedBiopsy.sample_id}\``,
      `- **Histological Diagnosis (d96):** ${selectedBiopsy.d96}`,
      `- **Molecular Archetype:** ${selectedBiopsy.archetype_label} (Cluster C${selectedBiopsy.archetype_cluster})`,
      `- **ABMR Concordance:** ${selectedBiopsy.discordance_abmr}`,
      `- **Any-Rejection Concordance:** ${selectedBiopsy.discordance_any_rejection}`,
      `- **C4d Status:** ${selectedBiopsy.c4d_status ?? "NA"}`,
      `- **MVI (g + ptc):** ${mvi ?? "NA"} · **Tubulointerstitial (i + t):** ${it ?? "NA"}`,
      "",
      "## Banff Lesion Subscores (0–3)",
      "",
      `| Lesion | ${BANFF_KEYS.join(" | ")} |`,
      `| :--- | ${BANFF_KEYS.map(() => ":---:").join(" | ")} |`,
      `| Score | ${BANFF_KEYS.map((k) => selectedBiopsy.banff_scores?.[k] ?? "NA").join(" | ")} |`,
      "",
      "## Intragraft Cellular Programs (GSE151671 Z-Scores)",
      "",
      pinnedBiopsy
        ? `| Program | ${selectedBiopsy.sample_id} (z) | ${pinnedBiopsy.sample_id} (z) | Δ (Selected − Pinned) |`
        : `| Program | ${selectedBiopsy.sample_id} (z) |`,
      pinnedBiopsy ? "| :--- | ---: | ---: | ---: |" : "| :--- | ---: |",
      ...progRows.map((p) =>
        pinnedBiopsy && p.pinnedZ !== null
          ? `| \`${p.name}\` | ${p.z >= 0 ? "+" : ""}${p.z.toFixed(3)} | ${p.pinnedZ >= 0 ? "+" : ""}${p.pinnedZ.toFixed(3)} | ${p.z - p.pinnedZ >= 0 ? "+" : ""}${(p.z - p.pinnedZ).toFixed(3)} |`
          : `| \`${p.name}\` | ${p.z >= 0 ? "+" : ""}${p.z.toFixed(3)} |`
      ),
      "",
      "## Nearest Transcriptomic Neighbors (9D Cellular Space)",
      "",
      ...nearestNeighbors.map(
        (n) =>
          `- \`${n.biopsy.sample_id}\` — ${n.biopsy.d96} · ${n.biopsy.archetype_label} · ABMR ${n.biopsy.discordance_abmr} (d = ${n.distance.toFixed(2)})`
      ),
      "",
    ];
    const filename = `nephrogen_biopsy_${selectedBiopsy.sample_id}.md`;
    const blob = new Blob([lines.join("\n")], { type: "text/markdown;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    a.click();
    URL.revokeObjectURL(url);
    notify(`Exported ${filename}`);
  }, [selectedBiopsy, pinnedBiopsy, atlas.cellular_program_names, nearestNeighbors, notify]);

  const handleDownloadCsv = useCallback(() => {
    const progNames = atlas.cellular_program_names;
    const headers = [
      "sample_id",
      "d96",
      "archetype_cluster",
      "discordance_abmr",
      "discordance_any_rejection",
      "c4d_status",
      ...BANFF_KEYS.map((k) => `banff_${k}`),
      ...progNames.map((p) => `prog_z_${p}`),
    ];
    const rows = filteredBiopsies.map((b) =>
      [
        b.sample_id,
        b.d96,
        b.archetype_cluster,
        b.discordance_abmr,
        b.discordance_any_rejection,
        b.c4d_status ?? "",
        ...BANFF_KEYS.map((k) => b.banff_scores?.[k] ?? ""),
        ...progNames.map((p) => b.programs[p] ?? ""),
      ].join(",")
    );
    const blob = new Blob([[headers.join(","), ...rows].join("\n")], { type: "text/csv;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = `nephrogen_gse98320_${stratumFilter}_n${filteredBiopsies.length}.csv`;
    a.click();
    URL.revokeObjectURL(url);
  }, [atlas.cellular_program_names, filteredBiopsies, stratumFilter]);

  const scatterTraces = useMemo(() => {
    const baseTraces: Array<Record<string, unknown>> = [];

    if (colorMode === "nk_innate_fcgr3a" || colorMode === "endothelial_activated") {
      baseTraces.push({
        type: "scattergl",
        mode: "markers",
        x: filteredBiopsies.map((b) => b.pc1),
        y: filteredBiopsies.map((b) => b.pc2),
        customdata: filteredBiopsies.map((b) => b.sample_id),
        text: filteredBiopsies.map(
          (b) =>
            `${b.sample_id}<br>Histology: ${b.d96} | ${b.archetype_label}<br>ABMR Status: ${b.discordance_abmr}<br>${colorMode}: ${b.programs[colorMode]?.toFixed(2)}`
        ),
        hoverinfo: "text",
        marker: {
          size: 6.5,
          opacity: 0.85,
          color: filteredBiopsies.map((b) => b.programs[colorMode] ?? 0),
          colorscale: "Blues",
          reversescale: false,
          colorbar: { title: "z-score", thickness: 11 },
        },
      });
    } else {
      const groups = new Map<string, typeof filteredBiopsies>();
      for (const b of filteredBiopsies) {
        const key =
          colorMode === "discordance_abmr"
            ? b.discordance_abmr
            : colorMode === "archetype_label"
              ? b.archetype_label
              : b.d96;
        const arr = groups.get(key) ?? [];
        arr.push(b);
        groups.set(key, arr);
      }

      const palette: Record<string, string> = {
        concordant: "#1d4ed8",
        discordant: "#be123c",
      };

      for (const [name, pts] of Array.from(groups.entries()).sort(([a], [b]) => a.localeCompare(b))) {
        baseTraces.push({
          type: "scattergl",
          mode: "markers",
          name: `${name} (${pts.length})`,
          x: pts.map((b) => b.pc1),
          y: pts.map((b) => b.pc2),
          customdata: pts.map((b) => b.sample_id),
          text: pts.map(
            (b) =>
              `${b.sample_id}<br>Histology: ${b.d96} | ${b.archetype_label}<br>ABMR Status: ${b.discordance_abmr}<br>NK FcγRIII+: ${b.programs.nk_innate_fcgr3a?.toFixed(2)}`
          ),
          hoverinfo: "text",
          marker: {
            size: name === "discordant" ? 7 : 5.5,
            opacity: name === "discordant" ? 0.9 : 0.62,
            color: palette[name],
          },
        });
      }
    }

    if (pinnedBiopsy && filteredBiopsies.some((b) => b.sample_id === pinnedBiopsy.sample_id)) {
      baseTraces.push({
        type: "scatter",
        mode: "markers",
        name: `Pinned: ${pinnedBiopsy.sample_id}`,
        x: [pinnedBiopsy.pc1],
        y: [pinnedBiopsy.pc2],
        hoverinfo: "skip",
        showlegend: false,
        marker: {
          size: 15,
          symbol: "diamond-open",
          color: "#b45309",
          line: { width: 2.4, color: "#b45309" },
        },
      });
    }

    if (selectedBiopsy && filteredBiopsies.some((b) => b.sample_id === selectedBiopsy.sample_id)) {
      baseTraces.push({
        type: "scatter",
        mode: "markers",
        name: `Selected: ${selectedBiopsy.sample_id}`,
        x: [selectedBiopsy.pc1],
        y: [selectedBiopsy.pc2],
        hoverinfo: "skip",
        showlegend: false,
        marker: {
          size: 15,
          symbol: "circle-open",
          color: "#09090b",
          line: { width: 2.5, color: "#09090b" },
        },
      });
    }

    return baseTraces;
  }, [filteredBiopsies, colorMode, selectedBiopsy, pinnedBiopsy]);

  const crosshairShapes = useMemo(() => {
    if (!selectedBiopsy || !filteredBiopsies.some((b) => b.sample_id === selectedBiopsy.sample_id)) {
      return [];
    }
    return [
      {
        type: "line",
        x0: selectedBiopsy.pc1,
        x1: selectedBiopsy.pc1,
        y0: 0,
        y1: 1,
        yref: "paper",
        line: { color: "rgba(9, 9, 11, 0.22)", width: 1, dash: "dot" },
      },
      {
        type: "line",
        y0: selectedBiopsy.pc2,
        y1: selectedBiopsy.pc2,
        x0: 0,
        x1: 1,
        xref: "paper",
        line: { color: "rgba(9, 9, 11, 0.22)", width: 1, dash: "dot" },
      },
    ];
  }, [selectedBiopsy, filteredBiopsies]);

  const radarTraces = useMemo(() => {
    if (!selectedBiopsy) return [];
    const axes = atlas.cellular_program_names;
    const shortLabels = axes.map((a) =>
      a
        .replace("_myofibroblast", "")
        .replace("_dedifferentiated_epithelium", "_inj")
        .replace("_collecting", "")
        .replace("_plasmablast", "")
    );
    const closedAxes = [...shortLabels, shortLabels[0]];
    const toVals = (rec: Record<string, number>) => [...axes.map((a) => rec[a] ?? 0), rec[axes[0]] ?? 0];

    const traces: Array<Record<string, unknown>> = [
      {
        type: "scatterpolar",
        r: toVals(selectedBiopsy.programs),
        theta: closedAxes,
        fill: "toself",
        name: selectedBiopsy.sample_id,
        line: { color: "#1d4ed8", width: 2.2 },
        fillcolor: "rgba(29, 78, 216, 0.14)",
      },
    ];

    if (pinnedBiopsy) {
      traces.push({
        type: "scatterpolar",
        r: toVals(pinnedBiopsy.programs),
        theta: closedAxes,
        fill: "toself",
        name: `Pinned: ${pinnedBiopsy.sample_id}`,
        line: { color: "#b45309", width: 2.0 },
        fillcolor: "rgba(180, 83, 9, 0.12)",
      });
    } else {
      const nomoaRef = atlas.reference_profiles?.NOMOA_NR_mean;
      const abmrRef = atlas.reference_profiles?.Concordant_ABMR_mean;
      if (nomoaRef) {
        traces.push({
          type: "scatterpolar",
          r: toVals(nomoaRef),
          theta: closedAxes,
          name: "NOMOA NR mean",
          line: { color: "#71717a", width: 1.4, dash: "dot" },
        });
      }
      if (abmrRef) {
        traces.push({
          type: "scatterpolar",
          r: toVals(abmrRef),
          theta: closedAxes,
          name: "Concordant ABMR mean",
          line: { color: "#be123c", width: 1.4, dash: "dash" },
        });
      }
    }
    return traces;
  }, [selectedBiopsy, pinnedBiopsy, atlas.cellular_program_names, atlas.reference_profiles]);

  const sortedPrograms = useMemo(() => {
    if (!selectedBiopsy) return [];
    return atlas.cellular_program_names
      .map((name) => ({
        name,
        z: selectedBiopsy.programs[name] ?? 0,
        pinnedZ: pinnedBiopsy ? (pinnedBiopsy.programs[name] ?? 0) : null,
      }))
      .sort((a, b) => b.z - a.z);
  }, [selectedBiopsy, pinnedBiopsy, atlas.cellular_program_names]);

  const contrastRows = useMemo(() => {
    const rows = stage2.mechanistic_contrasts_gse98320[selectedContrast] ?? [];
    return rows.slice(0, 12).reverse();
  }, [stage2, selectedContrast]);

  const barTrace = useMemo(
    () => [
      {
        type: "bar",
        orientation: "h",
        y: contrastRows.map((r) => r.feature),
        x: contrastRows.map((r) => r.rank_biserial_r),
        text: contrastRows.map((r) => `r=${r.rank_biserial_r.toFixed(2)} | q=${r.fdr_q_value.toFixed(4)}`),
        hoverinfo: "y+text",
        marker: {
          color: contrastRows.map((r) =>
            !r.significant_fdr_0_05 ? "#d4d4d8" : r.rank_biserial_r >= 0 ? "#1d4ed8" : "#be123c"
          ),
        },
      },
    ],
    [contrastRows]
  );

  // Dynamic 10x10 Banff lesion Spearman correlation matrix over the filtered cohort
  const banffHeatmapTraces = useMemo(() => {
    const keys = [...BANFF_KEYS];
    const z: Array<Array<number | null>> = keys.map((k1) =>
      keys.map((k2) => {
        if (k1 === k2) return 1.0;
        const xs: number[] = [];
        const ys: number[] = [];
        for (const b of filteredBiopsies) {
          const v1 = b.banff_scores?.[k1];
          const v2 = b.banff_scores?.[k2];
          if (v1 !== null && v1 !== undefined && v2 !== null && v2 !== undefined) {
            xs.push(v1);
            ys.push(v2);
          }
        }
        const r = spearmanPair(xs, ys);
        return r !== null ? Number(r.toFixed(2)) : null;
      })
    );
    return [
      {
        type: "heatmap",
        x: keys,
        y: keys,
        z,
        zmin: -1,
        zmax: 1,
        colorscale: "RdBu",
        reversescale: true,
        texttemplate: "%{z:.2f}",
        textfont: { size: 10 },
        colorbar: { title: "ρ", thickness: 11 },
      },
    ];
  }, [filteredBiopsies]);

  // Interactive 3D WebGL cellular manifold over any 3 of the 9 biological states
  const manifold3dTraces = useMemo(() => {
    const groups = new Map<string, typeof filteredBiopsies>();
    for (const b of filteredBiopsies) {
      const key =
        colorMode === "archetype_label"
          ? b.archetype_label
          : colorMode === "d96"
            ? b.d96
            : b.discordance_abmr;
      const arr = groups.get(key) ?? [];
      arr.push(b);
      groups.set(key, arr);
    }
    const palette: Record<string, string> = {
      concordant: "#1d4ed8",
      discordant: "#be123c",
    };
    const traces: Array<Record<string, unknown>> = Array.from(groups.entries())
      .sort(([a], [b]) => a.localeCompare(b))
      .map(([name, pts]) => ({
        type: "scatter3d",
        mode: "markers",
        name: `${name} (${pts.length})`,
        x: pts.map((b) => b.programs[axis3dX] ?? 0),
        y: pts.map((b) => b.programs[axis3dY] ?? 0),
        z: pts.map((b) => b.programs[axis3dZ] ?? 0),
        customdata: pts.map((b) => b.sample_id),
        text: pts.map(
          (b) => `${b.sample_id}<br>${b.d96} · ${b.archetype_label}<br>${axis3dX}: ${(b.programs[axis3dX] ?? 0).toFixed(2)}`
        ),
        hoverinfo: "text",
        marker: {
          size: name === "discordant" ? 4.2 : 3.0,
          opacity: name === "discordant" ? 0.92 : 0.62,
          color: palette[name],
        },
      }));

    if (selectedBiopsy && filteredBiopsies.some((b) => b.sample_id === selectedBiopsy.sample_id)) {
      traces.push({
        type: "scatter3d",
        mode: "markers",
        name: `Selected: ${selectedBiopsy.sample_id}`,
        x: [selectedBiopsy.programs[axis3dX] ?? 0],
        y: [selectedBiopsy.programs[axis3dY] ?? 0],
        z: [selectedBiopsy.programs[axis3dZ] ?? 0],
        hoverinfo: "skip",
        showlegend: false,
        marker: {
          size: 8.5,
          color: "#09090b",
          symbol: "diamond",
        },
      });
    }
    return traces;
  }, [filteredBiopsies, colorMode, axis3dX, axis3dY, axis3dZ, selectedBiopsy]);

  const toggleSort = (key: TableSortKey) => {
    if (sortKey === key) setSortDesc((d) => !d);
    else {
      setSortKey(key);
      setSortDesc(key !== "sample_id");
    }
  };

  return (
    <div className="divide-y divide-zinc-200">
      {/* Inline Filter Toolbar */}
      <div className="bg-[#FAFAFA] px-6 py-2.5">
        <div className="flex flex-wrap items-center justify-between gap-3">
          <div className="flex flex-wrap items-center gap-2.5">
            <div className="inline-flex border border-zinc-200 bg-white">
              {STRATUM_OPTIONS.map((opt) => (
                <button
                  key={opt.id}
                  type="button"
                  onClick={() => onStratumChange(opt.id)}
                  className={`border-r border-zinc-200 px-3 py-1 text-xs transition last:border-r-0 ${
                    stratumFilter === opt.id
                      ? "bg-zinc-900 font-medium text-white"
                      : "text-zinc-600 hover:bg-zinc-100 hover:text-zinc-950"
                  }`}
                >
                  {opt.id === "all" ? t.atlas.allStratum : opt.label}
                </button>
              ))}
            </div>

            <select
              value={colorMode}
              onChange={(e) => setColorMode(e.target.value as ColorMode)}
              className="border border-zinc-200 bg-white px-2.5 py-1 text-xs text-zinc-700 focus:border-zinc-900 focus:outline-none"
            >
              <option value="discordance_abmr">Color: ABMR Concordant vs Discordant</option>
              <option value="archetype_label">Color: Molecular Archetype (C1–C6)</option>
              <option value="d96">Color: Histological Diagnosis (d96)</option>
              <option value="nk_innate_fcgr3a">Color: NK FcγRIII+ Program (z)</option>
              <option value="endothelial_activated">Color: Activated Endothelium (z)</option>
            </select>

            <input
              type="text"
              value={searchGsm}
              onChange={(e) => setSearchGsm(e.target.value)}
              placeholder={t.atlas.filterGsm}
              className="w-36 border border-zinc-200 bg-white px-2.5 py-1 font-mono text-xs text-zinc-900 placeholder:text-zinc-400 focus:border-zinc-900 focus:outline-none"
            />

            <button
              type="button"
              onClick={() => setShowQueryBuilder((v) => !v)}
              className={`border px-2.5 py-1 text-xs font-medium transition ${
                showQueryBuilder || activeAdvancedCount > 0
                  ? "border-zinc-900 bg-zinc-900 text-white"
                  : "border-zinc-200 bg-white text-zinc-700 hover:border-zinc-400"
              }`}
            >
              {t.atlas.banffQuery}{activeAdvancedCount > 0 ? ` (${activeAdvancedCount})` : ""}
            </button>
          </div>

          <button
            type="button"
            onClick={handleDownloadCsv}
            disabled={filteredBiopsies.length === 0}
            className="border border-zinc-300 bg-white px-3 py-1 text-xs font-medium text-zinc-800 transition hover:bg-zinc-100 disabled:cursor-not-allowed disabled:opacity-40"
          >
            {t.atlas.exportCsv} ({filteredBiopsies.length})
          </button>
        </div>

        {/* Expandable Real-Time Banff & Discordance Query Builder */}
        {showQueryBuilder && (
          <div className="mt-3 flex flex-wrap items-center justify-between gap-4 border-t border-zinc-200 pt-3 text-xs">
            <div className="flex flex-wrap items-center gap-5">
              <label className="flex items-center gap-2 text-zinc-700">
                <span>{t.atlas.minMvi}</span>
                <input
                  type="range"
                  min={0}
                  max={6}
                  step={1}
                  value={minMvi}
                  onChange={(e) => setMinMvi(Number(e.target.value))}
                  className="w-24 accent-zinc-900"
                />
                <span className="w-5 font-mono font-semibold text-zinc-950">≥{minMvi}</span>
              </label>

              <label className="flex items-center gap-2 text-zinc-700">
                <span>{t.atlas.minTubulitis}</span>
                <input
                  type="range"
                  min={0}
                  max={6}
                  step={1}
                  value={minIt}
                  onChange={(e) => setMinIt(Number(e.target.value))}
                  className="w-24 accent-zinc-900"
                />
                <span className="w-5 font-mono font-semibold text-zinc-950">≥{minIt}</span>
              </label>

              <label className="flex items-center gap-2 text-zinc-700">
                <span>C4d:</span>
                <select
                  value={c4dFilter}
                  onChange={(e) => setC4dFilter(e.target.value as C4dFilter)}
                  className="border border-zinc-200 bg-white px-2 py-0.5 text-xs text-zinc-800"
                >
                  <option value="all">Any</option>
                  <option value="pos">C4d+</option>
                  <option value="neg">C4d−</option>
                </select>
              </label>

              <label className="flex items-center gap-2 text-zinc-700">
                <span>{t.atlas.discordanceLabel}</span>
                <select
                  value={discOnly}
                  onChange={(e) => setDiscOnly(e.target.value as DiscordanceOnlyFilter)}
                  className="border border-zinc-200 bg-white px-2 py-0.5 text-xs text-zinc-800"
                >
                  <option value="all">All</option>
                  <option value="abmr_disc">ABMR Discordant</option>
                  <option value="any_disc">Any-Rej Discordant</option>
                </select>
              </label>
            </div>

            {activeAdvancedCount > 0 && (
              <button
                type="button"
                onClick={resetAllFilters}
                className="font-mono text-zinc-600 underline decoration-zinc-300 underline-offset-2 hover:text-zinc-950"
              >
                {t.atlas.clearQuery}
              </button>
            )}
          </div>
        )}
      </div>

      {/* Seamless Split Pane: PCA / Table (7 cols) | Live Inspector (5 cols) */}
      <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-12 xl:divide-x xl:divide-y-0">
        <section className="p-6 xl:col-span-7">
          <div className="mb-3 flex flex-wrap items-center justify-between gap-2">
            <div className="flex items-center gap-3">
              <h2 className="text-sm font-semibold text-zinc-950">
                GSE98320 Cohort (n = {filteredBiopsies.length.toLocaleString()})
              </h2>
              <div className="inline-flex border border-zinc-200 bg-white text-xs">
                <button
                  type="button"
                  onClick={() => setLeftView("pca")}
                  className={`border-r border-zinc-200 px-2.5 py-0.5 transition ${
                    leftView === "pca"
                      ? "bg-zinc-900 font-medium text-white"
                      : "text-zinc-600 hover:bg-zinc-100"
                  }`}
                >
                  {t.atlas.pcaMap}
                </button>
                <button
                  type="button"
                  onClick={() => setLeftView("manifold3d")}
                  className={`border-r border-zinc-200 px-2.5 py-0.5 transition ${
                    leftView === "manifold3d"
                      ? "bg-zinc-900 font-medium text-white"
                      : "text-zinc-600 hover:bg-zinc-100"
                  }`}
                >
                  {t.atlas.manifold3d}
                </button>
                <button
                  type="button"
                  onClick={() => setLeftView("table")}
                  className={`border-r border-zinc-200 px-2.5 py-0.5 transition ${
                    leftView === "table"
                      ? "bg-zinc-900 font-medium text-white"
                      : "text-zinc-600 hover:bg-zinc-100"
                  }`}
                >
                  {t.atlas.cohortTable}
                </button>
                <button
                  type="button"
                  onClick={() => setLeftView("banff")}
                  className={`border-r border-zinc-200 px-2.5 py-0.5 transition ${
                    leftView === "banff"
                      ? "bg-zinc-900 font-medium text-white"
                      : "text-zinc-600 hover:bg-zinc-100"
                  }`}
                >
                  {t.atlas.banffMatrix}
                </button>
                <button
                  type="button"
                  onClick={() => setLeftView("groupdiff")}
                  className={`px-2.5 py-0.5 transition ${
                    leftView === "groupdiff"
                      ? "bg-zinc-900 font-medium text-white"
                      : "text-zinc-600 hover:bg-zinc-100"
                  }`}
                >
                  {t.atlas.groupDiff}
                </button>
              </div>
            </div>
            <span className="font-mono text-xs text-zinc-500">
              PC1+PC2: {((atlas.pca_explained_variance_ratio[0] + atlas.pca_explained_variance_ratio[1]) * 100).toFixed(1)}% var
            </span>
          </div>

          {filteredBiopsies.length === 0 ? (
            <div className="flex h-[510px] flex-col items-center justify-center border border-dashed border-zinc-300 bg-zinc-50/50 p-6 text-center">
              <p className="text-sm font-medium text-zinc-900">{t.atlas.emptyTitle}</p>
              <p className="mt-1 text-xs text-zinc-500">{t.atlas.emptySub}</p>
              <button
                type="button"
                onClick={resetAllFilters}
                className="mt-4 bg-zinc-900 px-3 py-1.5 text-xs font-medium text-white hover:bg-zinc-800"
              >
                {t.atlas.resetFilters}
              </button>
            </div>
          ) : leftView === "pca" ? (
            <PlotlyChart
              height={510}
              data={scatterTraces}
              onPointClick={handlePointClick}
              layout={{
                shapes: crosshairShapes,
                xaxis: {
                  title: `PC1 (${(atlas.pca_explained_variance_ratio[0] * 100).toFixed(1)}%)`,
                  gridcolor: "#f4f4f5",
                  zerolinecolor: "#d4d4d8",
                },
                yaxis: {
                  title: `PC2 (${(atlas.pca_explained_variance_ratio[1] * 100).toFixed(1)}%)`,
                  gridcolor: "#f4f4f5",
                  zerolinecolor: "#d4d4d8",
                },
                legend: { orientation: "h", y: -0.16, font: { size: 11 } },
              }}
            />
          ) : leftView === "manifold3d" ? (
            <div>
              <div className="mb-2 flex flex-wrap items-center justify-between gap-2 text-xs">
                <span className="text-zinc-500">{t.atlas.manifold3dSub}</span>
                <div className="flex flex-wrap items-center gap-1.5 font-mono">
                  <select
                    value={axis3dX}
                    onChange={(e) => setAxis3dX(e.target.value)}
                    className="border border-zinc-200 bg-white px-1.5 py-0.5 text-xs text-zinc-700"
                    title="X axis"
                  >
                    {atlas.cellular_program_names.map((p) => (
                      <option key={p} value={p}>
                        X: {p}
                      </option>
                    ))}
                  </select>
                  <select
                    value={axis3dY}
                    onChange={(e) => setAxis3dY(e.target.value)}
                    className="border border-zinc-200 bg-white px-1.5 py-0.5 text-xs text-zinc-700"
                    title="Y axis"
                  >
                    {atlas.cellular_program_names.map((p) => (
                      <option key={p} value={p}>
                        Y: {p}
                      </option>
                    ))}
                  </select>
                  <select
                    value={axis3dZ}
                    onChange={(e) => setAxis3dZ(e.target.value)}
                    className="border border-zinc-200 bg-white px-1.5 py-0.5 text-xs text-zinc-700"
                    title="Z axis"
                  >
                    {atlas.cellular_program_names.map((p) => (
                      <option key={p} value={p}>
                        Z: {p}
                      </option>
                    ))}
                  </select>
                </div>
              </div>
              <PlotlyChart
                height={475}
                data={manifold3dTraces}
                onPointClick={handlePointClick}
                layout={{
                  margin: { t: 8, r: 8, b: 8, l: 8 },
                  scene: {
                    xaxis: { title: axis3dX, gridcolor: "#e4e4e7", backgroundcolor: "#fafafa" },
                    yaxis: { title: axis3dY, gridcolor: "#e4e4e7", backgroundcolor: "#fafafa" },
                    zaxis: { title: axis3dZ, gridcolor: "#e4e4e7", backgroundcolor: "#fafafa" },
                  },
                  legend: { orientation: "h", y: 0.02, font: { size: 10.5 } },
                }}
              />
            </div>
          ) : leftView === "banff" ? (
            <div>
              <p className="mb-2 text-xs text-zinc-500">{t.atlas.banffMatrixSub}</p>
              <PlotlyChart
                height={480}
                data={banffHeatmapTraces}
                layout={{
                  margin: { t: 16, r: 24, b: 44, l: 44 },
                  yaxis: { autorange: "reversed" },
                }}
              />
            </div>
          ) : leftView === "groupdiff" ? (
            <div className="space-y-4">
              <p className="text-xs text-zinc-500">{t.atlas.groupDiffSub}</p>

              {/* Group A vs Group B Selector Bar */}
              <div className="flex flex-wrap items-center gap-2 border border-zinc-200 bg-[#FAFAFA] p-2.5 text-xs">
                <div className="flex items-center gap-1.5">
                  <span className="h-2 w-2 bg-blue-700" />
                  <select
                    value={groupAId}
                    onChange={(e) => setGroupAId(e.target.value)}
                    className="border border-zinc-300 bg-white px-2 py-1 text-xs text-zinc-900 focus:border-zinc-900 focus:outline-none"
                  >
                    {COHORT_GROUPS.map((g) => (
                      <option key={g.id} value={g.id}>
                        A: {g.label}
                      </option>
                    ))}
                  </select>
                </div>

                <button
                  type="button"
                  onClick={() => {
                    setGroupAId(groupBId);
                    setGroupBId(groupAId);
                  }}
                  title="Swap Group A and Group B"
                  className="border border-zinc-300 bg-white px-2 py-1 font-mono text-zinc-700 hover:bg-zinc-100"
                >
                  ⇄
                </button>

                <div className="flex items-center gap-1.5">
                  <span className="h-2 w-2 bg-rose-700" />
                  <select
                    value={groupBId}
                    onChange={(e) => setGroupBId(e.target.value)}
                    className="border border-zinc-300 bg-white px-2 py-1 text-xs text-zinc-900 focus:border-zinc-900 focus:outline-none"
                  >
                    {COHORT_GROUPS.map((g) => (
                      <option key={g.id} value={g.id}>
                        B: {g.label}
                      </option>
                    ))}
                  </select>
                </div>

                <span className="ml-auto font-mono text-zinc-500 tabular-nums">
                  n_A={groupDiffStats.nA} vs n_B={groupDiffStats.nB}
                </span>
              </div>

              {/* Quick Clinical Presets */}
              <div className="flex flex-wrap items-center gap-1.5 text-xs">
                {GROUP_DIFF_PRESETS.map((p) => (
                  <button
                    key={p.label}
                    type="button"
                    onClick={() => {
                      setGroupAId(p.a);
                      setGroupBId(p.b);
                    }}
                    className={`border px-2 py-0.5 transition ${
                      groupAId === p.a && groupBId === p.b
                        ? "border-zinc-900 bg-zinc-900 text-white"
                        : "border-zinc-200 bg-white text-zinc-700 hover:border-zinc-400"
                    }`}
                  >
                    {p.label}
                  </button>
                ))}
              </div>

              {/* Dual Diverging Ledgers: 9 Cellular Programs | 10 Banff Subscores */}
              <div className="grid grid-cols-1 gap-4 md:grid-cols-2">
                <div className="border border-zinc-200">
                  <div className="flex items-center justify-between border-b border-zinc-200 bg-[#FAFAFA] px-3 py-2 text-xs">
                    <span className="font-semibold text-zinc-900">9 Cellular Programs (Δz = A − B)</span>
                    <span className="font-mono text-zinc-500">GSE151671</span>
                  </div>
                  <div className="divide-y divide-zinc-100 px-3 py-1">
                    {groupDiffStats.programs.map((row) => {
                      const pct = Math.min(100, (Math.abs(row.delta) / groupDiffStats.maxProgAbs) * 100);
                      const pos = row.delta >= 0;
                      return (
                        <div key={row.name} className="py-1.5">
                          <div className="flex items-baseline justify-between gap-2 text-xs">
                            <span className="truncate font-mono text-zinc-800">{row.name}</span>
                            <span
                              className={`shrink-0 font-mono font-semibold tabular-nums ${
                                pos ? "text-blue-700" : "text-rose-700"
                              }`}
                            >
                              {pos ? "+" : ""}
                              {row.delta.toFixed(2)}
                            </span>
                          </div>
                          <div className="mt-1 grid grid-cols-2 items-center gap-0.5">
                            <div className="flex justify-end bg-zinc-100">
                              <div
                                className="h-1.5 bg-rose-700"
                                style={{ width: pos ? "0%" : `${pct}%` }}
                              />
                            </div>
                            <div className="flex justify-start bg-zinc-100">
                              <div
                                className="h-1.5 bg-blue-700"
                                style={{ width: pos ? `${pct}%` : "0%" }}
                              />
                            </div>
                          </div>
                        </div>
                      );
                    })}
                  </div>
                </div>

                <div className="border border-zinc-200">
                  <div className="flex items-center justify-between border-b border-zinc-200 bg-[#FAFAFA] px-3 py-2 text-xs">
                    <span className="font-semibold text-zinc-900">10 Banff Lesions (Δscore = A − B)</span>
                    <span className="font-mono text-zinc-500">0–3 scale</span>
                  </div>
                  <div className="divide-y divide-zinc-100 px-3 py-1">
                    {groupDiffStats.banff.map((row) => {
                      const pct = Math.min(100, (Math.abs(row.delta) / groupDiffStats.maxBanffAbs) * 100);
                      const pos = row.delta >= 0;
                      return (
                        <div key={row.key} className="py-1.5">
                          <div className="flex items-baseline justify-between gap-2 text-xs">
                            <span className="font-mono text-zinc-800">
                              banff_{row.key}{" "}
                              <span className="text-zinc-400">
                                ({row.meanA !== null ? row.meanA.toFixed(2) : "—"} vs{" "}
                                {row.meanB !== null ? row.meanB.toFixed(2) : "—"})
                              </span>
                            </span>
                            <span
                              className={`shrink-0 font-mono font-semibold tabular-nums ${
                                pos ? "text-blue-700" : "text-rose-700"
                              }`}
                            >
                              {pos ? "+" : ""}
                              {row.delta.toFixed(2)}
                            </span>
                          </div>
                          <div className="mt-1 grid grid-cols-2 items-center gap-0.5">
                            <div className="flex justify-end bg-zinc-100">
                              <div
                                className="h-1.5 bg-rose-700"
                                style={{ width: pos ? "0%" : `${pct}%` }}
                              />
                            </div>
                            <div className="flex justify-start bg-zinc-100">
                              <div
                                className="h-1.5 bg-blue-700"
                                style={{ width: pos ? `${pct}%` : "0%" }}
                              />
                            </div>
                          </div>
                        </div>
                      );
                    })}
                  </div>
                </div>
              </div>
            </div>
          ) : (
            <div className="h-[510px] overflow-auto border border-zinc-200">
              <table className="w-full text-left text-xs">
                <thead className="sticky top-0 border-b border-zinc-200 bg-[#FAFAFA] font-medium text-zinc-500">
                  <tr>
                    <th className="px-3 py-2">
                      <button type="button" onClick={() => toggleSort("sample_id")} className="hover:text-zinc-950">
                        Sample {sortKey === "sample_id" ? (sortDesc ? "↓" : "↑") : ""}
                      </button>
                    </th>
                    <th className="px-3 py-2">Histology</th>
                    <th className="px-3 py-2">Archetype</th>
                    <th className="px-3 py-2">ABMR Status</th>
                    <th className="px-3 py-2 text-right">
                      <button type="button" onClick={() => toggleSort("mvi")} className="hover:text-zinc-950">
                        g+ptc {sortKey === "mvi" ? (sortDesc ? "↓" : "↑") : ""}
                      </button>
                    </th>
                    <th className="px-3 py-2 text-right">
                      <button type="button" onClick={() => toggleSort("nk")} className="hover:text-zinc-950">
                        NK z {sortKey === "nk" ? (sortDesc ? "↓" : "↑") : ""}
                      </button>
                    </th>
                    <th className="px-3 py-2 text-right">
                      <button type="button" onClick={() => toggleSort("endo")} className="hover:text-zinc-950">
                        Endo z {sortKey === "endo" ? (sortDesc ? "↓" : "↑") : ""}
                      </button>
                    </th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-zinc-200 font-mono tabular-nums">
                  {sortedTableRows.slice(0, 150).map((b) => {
                    const active = b.sample_id === selectedId;
                    const pinned = b.sample_id === pinnedId;
                    const mvi = getMviScore(b);
                    const nk = b.programs.nk_innate_fcgr3a ?? 0;
                    const endo = b.programs.endothelial_activated ?? 0;
                    return (
                      <tr
                        key={b.sample_id}
                        onClick={() => setSelectedId(b.sample_id)}
                        className={`cursor-pointer transition-colors ${
                          active
                            ? "bg-zinc-900 text-white"
                            : pinned
                              ? "bg-amber-50 text-zinc-950"
                              : "text-zinc-700 hover:bg-zinc-50"
                        }`}
                      >
                        <td className="px-3 py-2 font-semibold">
                          {b.sample_id}
                          {pinned && !active && <span className="ml-1.5 text-amber-700">[A]</span>}
                        </td>
                        <td className="px-3 py-2 font-sans">{b.d96}</td>
                        <td className="px-3 py-2 font-sans">{b.archetype_label}</td>
                        <td className="px-3 py-2 font-sans">
                          <span
                            className={`inline-flex items-center gap-1.5 ${
                              active
                                ? "text-white"
                                : b.discordance_abmr === "discordant"
                                  ? "text-rose-700"
                                  : "text-zinc-600"
                            }`}
                          >
                            <span
                              className={`h-1.5 w-1.5 rounded-full ${
                                b.discordance_abmr === "discordant" ? "bg-rose-600" : "bg-emerald-600"
                              }`}
                            />
                            {b.discordance_abmr}
                          </span>
                        </td>
                        <td className="px-3 py-2 text-right">{mvi ?? "—"}</td>
                        <td className="px-3 py-2 text-right">
                          {nk >= 0 ? "+" : ""}
                          {nk.toFixed(2)}
                        </td>
                        <td className="px-3 py-2 text-right">
                          {endo >= 0 ? "+" : ""}
                          {endo.toFixed(2)}
                        </td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
              {sortedTableRows.length > 150 && (
                <div className="border-t border-zinc-200 bg-[#FAFAFA] px-3 py-2 text-center font-sans text-xs text-zinc-500">
                  Showing top 150 of {sortedTableRows.length.toLocaleString()} sorted biopsies. Use GSM filter or Export CSV for all rows.
                </div>
              )}
            </div>
          )}
        </section>

        {/* Live Biopsy Inspector: Stepper + Pin A/B Compare + Radar / Z-Scores / Nearest Neighbors */}
        <section className="flex flex-col p-6 xl:col-span-5">
          <div className="flex flex-wrap items-center justify-between gap-2 border-b border-zinc-200 pb-3">
            <div className="flex items-center gap-2">
              <h2 className="text-sm font-semibold text-zinc-950">{t.atlas.inspectorTitle}</h2>
              {filteredBiopsies.length > 0 && (
                <div className="inline-flex items-center border border-zinc-200 bg-white text-xs">
                  <button
                    type="button"
                    onClick={() => stepBiopsy(-1)}
                    title="Previous biopsy (Left Arrow)"
                    className="border-r border-zinc-200 px-1.5 py-0.5 text-zinc-600 hover:bg-zinc-100 hover:text-zinc-950"
                  >
                    ←
                  </button>
                  <span className="px-2 font-mono text-zinc-500 tabular-nums">
                    {selectedIndexInFiltered >= 0 ? selectedIndexInFiltered + 1 : "—"} / {filteredBiopsies.length}
                  </span>
                  <button
                    type="button"
                    onClick={() => stepBiopsy(1)}
                    title="Next biopsy (Right Arrow)"
                    className="border-l border-zinc-200 px-1.5 py-0.5 text-zinc-600 hover:bg-zinc-100 hover:text-zinc-950"
                  >
                    →
                  </button>
                </div>
              )}
            </div>

            <div className="flex items-center gap-3 text-xs">
              <button
                type="button"
                onClick={() => {
                  const s = atlas.biopsies.find((b) => b.d96 === "NOMOA" && b.archetype_cluster !== 1);
                  if (s) setSelectedId(s.sample_id);
                }}
                className="font-mono text-zinc-700 underline decoration-zinc-300 underline-offset-2 hover:text-zinc-950"
              >
                NOMOA+
              </button>
              <button
                type="button"
                onClick={() => {
                  const s = atlas.biopsies.find((b) => b.d96 === "ABMR" && b.archetype_cluster === 1);
                  if (s) setSelectedId(s.sample_id);
                }}
                className="font-mono text-zinc-700 underline decoration-zinc-300 underline-offset-2 hover:text-zinc-950"
              >
                ABMR/NR
              </button>
              <button
                type="button"
                onClick={() => {
                  const s = atlas.biopsies.find((b) => b.is_bk);
                  if (s) setSelectedId(s.sample_id);
                }}
                className="font-mono text-zinc-700 underline decoration-zinc-300 underline-offset-2 hover:text-zinc-950"
              >
                BK
              </button>
            </div>
          </div>

          {selectedBiopsy ? (
            <div className="mt-4 flex-1 space-y-4">
              <div className="flex flex-wrap items-center justify-between gap-2">
                <div className="flex items-center gap-3">
                  <span className="font-mono text-lg font-semibold text-zinc-950">
                    {selectedBiopsy.sample_id}
                  </span>
                  <span
                    className={`inline-flex items-center gap-1.5 text-xs font-medium ${
                      selectedBiopsy.discordance_abmr === "discordant" ? "text-rose-700" : "text-emerald-700"
                    }`}
                  >
                    <span
                      className={`h-1.5 w-1.5 rounded-full ${
                        selectedBiopsy.discordance_abmr === "discordant" ? "bg-rose-600" : "bg-emerald-600"
                      }`}
                    />
                    {selectedBiopsy.discordance_abmr}
                  </span>
                </div>

                <div className="flex items-center gap-1.5">
                  <button
                    type="button"
                    onClick={() =>
                      toggleSaveBiopsy({
                        sample_id: selectedBiopsy.sample_id,
                        d96: selectedBiopsy.d96,
                        archetype_label: selectedBiopsy.archetype_label,
                        discordance_abmr: selectedBiopsy.discordance_abmr,
                      })
                    }
                    className={`border px-2.5 py-1 text-xs transition ${
                      isBiopsySaved(selectedBiopsy.sample_id)
                        ? "border-zinc-900 bg-zinc-900 font-medium text-white"
                        : "border-zinc-200 bg-white text-zinc-700 hover:border-zinc-400"
                    }`}
                  >
                    {isBiopsySaved(selectedBiopsy.sample_id) ? `★ ${t.workspace.savedItem}` : `☆ ${t.workspace.saveItem}`}
                  </button>
                  <button
                    type="button"
                    onClick={() => setPinnedId((cur) => (cur === selectedBiopsy.sample_id ? null : selectedBiopsy.sample_id))}
                    className={`border px-2.5 py-1 text-xs transition ${
                      pinnedId === selectedBiopsy.sample_id
                        ? "border-amber-700 bg-amber-50 font-medium text-amber-900"
                        : "border-zinc-200 bg-white text-zinc-700 hover:border-zinc-400"
                    }`}
                  >
                    {pinnedId === selectedBiopsy.sample_id ? t.atlas.pinnedA : t.atlas.pinCompare}
                  </button>
                  <button
                    type="button"
                    onClick={handleCopySummary}
                    className="border border-zinc-200 bg-white px-2.5 py-1 text-xs text-zinc-600 transition hover:border-zinc-400 hover:text-zinc-950"
                  >
                    {copied ? t.atlas.copied : t.atlas.copy}
                  </button>
                  <button
                    type="button"
                    onClick={handleExportBiopsyCard}
                    className="border border-zinc-200 bg-white px-2.5 py-1 text-xs text-zinc-600 transition hover:border-zinc-400 hover:text-zinc-950"
                    title="Download Markdown dossier for this biopsy"
                  >
                    {t.atlas.exportCard}
                  </button>
                </div>
              </div>

              {pinnedBiopsy && (
                <div className="flex items-center justify-between border border-amber-200 bg-amber-50/70 px-3 py-1.5 text-xs text-amber-950">
                  <span>
                    {t.atlas.comparingVs} <strong className="font-mono">{pinnedBiopsy.sample_id}</strong> ({pinnedBiopsy.d96} · {pinnedBiopsy.archetype_label})
                  </span>
                  <button
                    type="button"
                    onClick={() => setPinnedId(null)}
                    className="font-mono text-amber-800 underline hover:text-amber-950"
                  >
                    {t.atlas.unpin}
                  </button>
                </div>
              )}

              <dl className="grid grid-cols-3 divide-x divide-zinc-200 border border-zinc-200 text-xs">
                <div className="px-3 py-2">
                  <dt className="text-zinc-500">{t.atlas.histology}</dt>
                  <dd className="mt-0.5 font-mono font-semibold text-zinc-950">
                    {selectedBiopsy.d96}
                    {pinnedBiopsy && <span className="ml-1 text-amber-800">/ {pinnedBiopsy.d96}</span>}
                  </dd>
                </div>
                <div className="px-3 py-2">
                  <dt className="text-zinc-500">{t.atlas.archetype}</dt>
                  <dd className="mt-0.5 font-mono font-semibold text-zinc-950">
                    {selectedBiopsy.archetype_label}
                    {pinnedBiopsy && <span className="ml-1 text-amber-800">/ {pinnedBiopsy.archetype_label}</span>}
                  </dd>
                </div>
                <div className="px-3 py-2">
                  <dt className="text-zinc-500">C4d / MMDx</dt>
                  <dd className="mt-0.5 font-mono font-semibold text-zinc-800">
                    {selectedBiopsy.c4d_status ?? "—"}{" "}
                    {selectedBiopsy.mmdx_subset ? `/ ${selectedBiopsy.mmdx_subset}` : ""}
                  </dd>
                </div>
              </dl>

              <div>
                <p className="mb-1.5 text-xs font-medium text-zinc-600">
                  {t.atlas.banffHeading}
                </p>
                <div className="grid grid-cols-5 gap-px border border-zinc-200 bg-zinc-200">
                  {BANFF_KEYS.map((k) => {
                    const val = selectedBiopsy.banff_scores?.[k];
                    const pinVal = pinnedBiopsy?.banff_scores?.[k];
                    return (
                      <div key={k} className={`px-1.5 py-1.5 text-center ${banffCellClass(val)}`}>
                        <div className="font-mono text-xs text-zinc-500">{k}</div>
                        <div className="font-mono text-sm font-semibold tabular-nums">
                          {val === null || val === undefined ? "—" : val}
                          {pinnedBiopsy && (
                            <span className="ml-1 text-xs font-normal text-amber-800">
                              ({pinVal === null || pinVal === undefined ? "—" : pinVal})
                            </span>
                          )}
                        </div>
                      </div>
                    );
                  })}
                </div>
              </div>

              <div>
                <div className="mb-2 flex items-center justify-between gap-2">
                  <p className="text-xs font-medium text-zinc-600">{t.atlas.cellularHeading}</p>
                  <div className="inline-flex border border-zinc-200 bg-white text-xs">
                    {(
                      [
                        { id: "radar", label: t.atlas.tabRadar },
                        { id: "bars", label: t.atlas.tabZScores },
                        { id: "neighbors", label: t.atlas.tabNeighbors },
                      ] as const
                    ).map((m, idx) => (
                      <button
                        key={m.id}
                        type="button"
                        onClick={() => setInspectorViz(m.id)}
                        className={`px-2 py-0.5 transition ${idx > 0 ? "border-l border-zinc-200" : ""} ${
                          inspectorViz === m.id
                            ? "bg-zinc-900 font-medium text-white"
                            : "text-zinc-600 hover:bg-zinc-100"
                        }`}
                      >
                        {m.label}
                      </button>
                    ))}
                  </div>
                </div>

                {inspectorViz === "radar" && (
                  <PlotlyChart
                    height={235}
                    data={radarTraces}
                    layout={{
                      margin: { t: 14, r: 34, b: 26, l: 34 },
                      polar: {
                        bgcolor: "#fafafa",
                        radialaxis: { visible: true, range: [-2.5, 3.0], gridcolor: "#e4e4e7", tickfont: { size: 9 } },
                        angularaxis: { gridcolor: "#e4e4e7", tickfont: { size: 10 } },
                      },
                      legend: { orientation: "h", y: -0.22, font: { size: 10 } },
                    }}
                  />
                )}

                {inspectorViz === "bars" && (
                  <div className="space-y-1.5 border border-zinc-200 p-3">
                    {sortedPrograms.map((p) => {
                      const clamped = Math.max(-3, Math.min(3, p.z));
                      const pct = (Math.abs(clamped) / 3) * 50;
                      const pos = clamped >= 0;
                      const delta = p.pinnedZ !== null ? p.z - p.pinnedZ : null;
                      return (
                        <div key={p.name} className="grid grid-cols-12 items-center gap-2 text-xs">
                          <span className="col-span-5 truncate font-mono text-zinc-700" title={p.name}>
                            {p.name}
                          </span>
                          <div className="relative col-span-4 h-2 bg-zinc-100">
                            <div className="absolute inset-y-0 left-1/2 w-px bg-zinc-300" />
                            <div
                              className={`absolute inset-y-0 ${pos ? "bg-blue-700" : "bg-rose-700"}`}
                              style={
                                pos
                                  ? { left: "50%", width: `${pct}%` }
                                  : { left: `${50 - pct}%`, width: `${pct}%` }
                              }
                            />
                          </div>
                          <span className="col-span-3 text-right font-mono tabular-nums text-zinc-800">
                            {p.z >= 0 ? "+" : ""}
                            {p.z.toFixed(2)}
                            {delta !== null && (
                              <span className="ml-1 text-amber-800">
                                ({delta >= 0 ? "+" : ""}
                                {delta.toFixed(1)})
                              </span>
                            )}
                          </span>
                        </div>
                      );
                    })}
                  </div>
                )}

                {inspectorViz === "neighbors" && (
                  <div className="divide-y divide-zinc-200 border border-zinc-200 text-xs">
                    {nearestNeighbors.map(({ biopsy: nb, distance }) => (
                      <div
                        key={nb.sample_id}
                        className="flex items-center justify-between gap-2 px-3 py-2 hover:bg-zinc-50"
                      >
                        <button
                          type="button"
                          onClick={() => setSelectedId(nb.sample_id)}
                          className="min-w-0 text-left"
                        >
                          <div className="font-mono font-semibold text-zinc-950 hover:underline">
                            {nb.sample_id}
                          </div>
                          <div className="text-zinc-500">
                            {nb.d96} · {nb.archetype_label} · {nb.discordance_abmr}
                          </div>
                        </button>
                        <div className="flex shrink-0 items-center gap-3">
                          <span className="font-mono text-zinc-500 tabular-nums">d={distance.toFixed(2)}</span>
                          <button
                            type="button"
                            onClick={() => setPinnedId(nb.sample_id)}
                            className="border border-zinc-200 bg-white px-2 py-0.5 text-zinc-700 hover:border-amber-600 hover:text-amber-900"
                          >
                            {t.atlas.compareBtn}
                          </button>
                        </div>
                      </div>
                    ))}
                  </div>
                )}
              </div>
            </div>
          ) : (
            <div className="my-auto p-8 text-center text-sm text-zinc-500">
              Click any point in the PCA scatter plot to inspect a biopsy.
            </div>
          )}
        </section>
      </div>

      {/* Mechanistic FDR Bar Chart */}
      <section className="p-6">
        <div className="mb-4 flex flex-wrap items-center justify-between gap-3">
          <h2 className="text-sm font-semibold text-zinc-950">{t.atlas.mechanisticTitle}</h2>
          <select
            value={selectedContrast}
            onChange={(e) => setSelectedContrast(e.target.value)}
            className="border border-zinc-200 bg-white px-3 py-1.5 text-xs text-zinc-700 focus:border-zinc-900 focus:outline-none"
          >
            {Object.entries(CONTRAST_LABELS).map(([k, label]) => (
              <option key={k} value={k}>
                {label}
              </option>
            ))}
          </select>
        </div>
        <PlotlyChart
          height={365}
          data={barTrace}
          layout={{
            margin: { t: 12, r: 24, b: 46, l: 235 },
            xaxis: {
              title: "Rank-Biserial Effect Size (r)",
              range: [-1, 1],
              gridcolor: "#f4f4f5",
              zerolinecolor: "#71717a",
            },
            yaxis: { gridcolor: "#f4f4f5" },
          }}
        />
      </section>
    </div>
  );
}
