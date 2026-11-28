"use client";

import { useEffect, useMemo, useRef, useState } from "react";
import { useI18n } from "@/lib/i18n";
import type { BiopsyPoint } from "@/types/research";

export type TabId = "overview" | "atlas" | "lab3d" | "genes" | "ablations" | "h3" | "figures";
export type StratumFilter = "all" | "nomoa_subclinical" | "abmr_discordant" | "borderline" | "bk";

interface CommandAction {
  id: string;
  group: "views" | "genes" | "presets" | "biopsies";
  label: string;
  meta: string;
  shortcut?: string;
  onSelect: () => void;
}

const QUICK_GENES: Array<{ symbol: string; desc: string }> = [
  { symbol: "CXCL11", desc: "IFN-γ chemokine elevated in ABMR & subclinical NOMOA+" },
  { symbol: "ROBO4", desc: "Activated microvascular endothelium" },
  { symbol: "GNLY", desc: "Cytotoxic NK / CD8 effector axis" },
  { symbol: "PLA1A", desc: "Microvascular endothelial ABMR biomarker" },
  { symbol: "FKBP5", desc: "Glucocorticoid confounder in GSE298312 PBMC blood" },
  { symbol: "CD3D", desc: "T-cell marker inverted between blood lymphopenia & graft" },
  { symbol: "COL1A1", desc: "Parenchymal fibrosis axis (null PBMC concordance)" },
];

export function CommandPalette({
  open,
  onClose,
  biopsies,
  onNavigateTab,
  onInspectBiopsy,
  onQueryGene,
}: {
  open: boolean;
  onClose: () => void;
  biopsies: BiopsyPoint[];
  onNavigateTab: (tab: TabId, stratum?: StratumFilter) => void;
  onInspectBiopsy: (sampleId: string, stratum?: StratumFilter) => void;
  onQueryGene: (symbol: string) => void;
}) {
  const { t } = useI18n();
  const [query, setQuery] = useState("");
  const [activeIndex, setActiveIndex] = useState(0);
  const inputRef = useRef<HTMLInputElement | null>(null);

  useEffect(() => {
    if (open) {
      setQuery("");
      setActiveIndex(0);
      setTimeout(() => inputRef.current?.focus(), 10);
    }
  }, [open]);

  const actions = useMemo<CommandAction[]>(() => {
    const q = query.trim().toLowerCase();
    const qUpper = query.trim().toUpperCase();

    const views: CommandAction[] = [
      {
        id: "nav-overview",
        group: "views",
        label: t.nav.overviewTitle,
        meta: "H0–H3 · GSE98320 · GSE129166 · GSE151671 · GSE298312 · GSE224445",
        shortcut: "1",
        onSelect: () => onNavigateTab("overview"),
      },
      {
        id: "nav-atlas",
        group: "views",
        label: t.nav.atlasTitle,
        meta: "1,208 biopsies WebGL PCA, Banff query builder, A/B compare & inspector",
        shortcut: "2",
        onSelect: () => onNavigateTab("atlas"),
      },
      {
        id: "nav-genes",
        group: "views",
        label: t.nav.genesTitle,
        meta: "Single gene + Co-Expression A×B, Tissue vs Blood AUROC & cellular correlations",
        shortcut: "3",
        onSelect: () => onNavigateTab("genes"),
      },
      {
        id: "nav-ablations",
        group: "views",
        label: t.nav.ablationsTitle,
        meta: "GPL15207 → GPL570 calibration trap, BK confounder & 4-arm controls",
        shortcut: "4",
        onSelect: () => onNavigateTab("ablations"),
      },
      {
        id: "nav-h3",
        group: "views",
        label: t.nav.h3Title,
        meta: "PBMC (GSE298312 / GSE224445) vs. kidney graft concordance",
        shortcut: "5",
        onSelect: () => onNavigateTab("h3"),
      },
      {
        id: "nav-figures",
        group: "views",
        label: t.nav.figuresTitle,
        meta: "300 DPI PNG, vector SVG, BibTeX & raw JSON provenance",
        shortcut: "6",
        onSelect: () => onNavigateTab("figures"),
      },
      {
        id: "nav-lab3d",
        group: "views",
        label: t.nav.lab3dTitle,
        meta: "3D Rejection Terrain, 3D Nephron Micro-Anatomy Twin & 3D Gene Cube",
        shortcut: "7",
        onSelect: () => onNavigateTab("lab3d"),
      },
    ];

    const matchedGenes: CommandAction[] = QUICK_GENES.filter(
      (g) => !q || g.symbol.toLowerCase().includes(q) || g.desc.toLowerCase().includes(q)
    ).map((g) => ({
      id: `gene-${g.symbol}`,
      group: "genes",
      label: `Gene: ${g.symbol}`,
      meta: g.desc,
      onSelect: () => onQueryGene(g.symbol),
    }));

    if (
      qUpper.length >= 2 &&
      /^[A-Z0-9-]+$/.test(qUpper) &&
      !qUpper.startsWith("GSM") &&
      !QUICK_GENES.some((g) => g.symbol === qUpper)
    ) {
      matchedGenes.unshift({
        id: `gene-direct-${qUpper}`,
        group: "genes",
        label: `HGNC: ${qUpper}`,
        meta: "Live expression & tissue-vs-blood lookup across 1,420 samples",
        onSelect: () => onQueryGene(qUpper),
      });
    }

    const presets: CommandAction[] = [
      {
        id: "preset-nomoa",
        group: "presets",
        label: "NOMOA Subclinical Stratum (n=274)",
        meta: "Normal histology with molecular rejection discordance",
        onSelect: () => {
          const sample = biopsies.find((b) => b.d96 === "NOMOA" && b.archetype_cluster !== 1);
          if (sample) onInspectBiopsy(sample.sample_id, "nomoa_subclinical");
          else onNavigateTab("atlas", "nomoa_subclinical");
        },
      },
      {
        id: "preset-abmr",
        group: "presets",
        label: "Hist-ABMR / Mol-NR Stratum (n=215)",
        meta: "Histological ABMR lacking molecular NK/endothelial activation",
        onSelect: () => {
          const sample = biopsies.find((b) => b.d96 === "ABMR" && b.archetype_cluster === 1);
          if (sample) onInspectBiopsy(sample.sample_id, "abmr_discordant");
          else onNavigateTab("atlas", "abmr_discordant");
        },
      },
      {
        id: "preset-bk",
        group: "presets",
        label: "BK Polyomavirus vs. Hist-TCMR (n=124)",
        meta: "Confounder audit — non-significant after BH-FDR (q=0.288)",
        onSelect: () => {
          const sample = biopsies.find((b) => b.is_bk);
          if (sample) onInspectBiopsy(sample.sample_id, "bk");
          else onNavigateTab("atlas", "bk");
        },
      },
    ];

    const matchedViews = q
      ? views.filter((v) => v.label.toLowerCase().includes(q) || v.meta.toLowerCase().includes(q))
      : views;

    const matchedPresets = q
      ? presets.filter((p) => p.label.toLowerCase().includes(q) || p.meta.toLowerCase().includes(q))
      : presets;

    const matchedBiopsies: CommandAction[] = (
      q
        ? biopsies
            .filter(
              (b) =>
                b.sample_id.toLowerCase().includes(q) ||
                b.d96.toLowerCase().includes(q) ||
                b.archetype_label.toLowerCase().includes(q) ||
                b.discordance_abmr.toLowerCase().includes(q)
            )
            .slice(0, 10)
        : biopsies.filter((b) => b.discordance_abmr === "discordant").slice(0, 3)
    ).map((b) => ({
      id: `biopsy-${b.sample_id}`,
      group: "biopsies",
      label: b.sample_id,
      meta: `${b.d96} · ${b.archetype_label} · ${b.discordance_abmr} · NK z=${(b.programs.nk_innate_fcgr3a ?? 0).toFixed(2)}`,
      onSelect: () => onInspectBiopsy(b.sample_id, "all"),
    }));

    return [...matchedViews, ...matchedGenes, ...matchedPresets, ...matchedBiopsies];
  }, [query, biopsies, onNavigateTab, onInspectBiopsy, onQueryGene, t]);

  useEffect(() => {
    setActiveIndex(0);
  }, [query]);

  useEffect(() => {
    if (!open) return;
    const onKeyDown = (e: KeyboardEvent) => {
      if (e.key === "Escape") {
        e.preventDefault();
        onClose();
      } else if (e.key === "ArrowDown") {
        e.preventDefault();
        setActiveIndex((prev) => (actions.length === 0 ? 0 : (prev + 1) % actions.length));
      } else if (e.key === "ArrowUp") {
        e.preventDefault();
        setActiveIndex((prev) =>
          actions.length === 0 ? 0 : (prev - 1 + actions.length) % actions.length
        );
      } else if (e.key === "Enter" && actions[activeIndex]) {
        e.preventDefault();
        actions[activeIndex].onSelect();
        onClose();
      }
    };
    window.addEventListener("keydown", onKeyDown);
    return () => window.removeEventListener("keydown", onKeyDown);
  }, [open, actions, activeIndex, onClose]);

  if (!open) return null;

  const groupLabels: Record<CommandAction["group"], string> = {
    views: t.palette.groupViews,
    genes: t.palette.groupGenes,
    presets: t.palette.groupPresets,
    biopsies: t.palette.groupBiopsies,
  };
  const groupOrder: Array<CommandAction["group"]> = ["views", "genes", "presets", "biopsies"];

  return (
    <div
      className="fixed inset-0 z-50 flex items-start justify-center bg-zinc-950/35 px-4 pt-[10vh]"
      onClick={onClose}
      role="dialog"
      aria-modal="true"
      aria-label="Quick command palette"
    >
      <div
        className="w-full max-w-xl overflow-hidden border border-zinc-300 bg-white"
        onClick={(e) => e.stopPropagation()}
      >
        <div className="flex items-center border-b border-zinc-200 px-4">
          <svg
            className="h-4 w-4 shrink-0 text-zinc-400"
            viewBox="0 0 24 24"
            fill="none"
            stroke="currentColor"
            strokeWidth="1.8"
          >
            <circle cx="11" cy="11" r="7" />
            <path d="m20 20-3.5-3.5" strokeLinecap="round" />
          </svg>
          <input
            ref={inputRef}
            type="text"
            value={query}
            onChange={(e) => setQuery(e.target.value)}
            placeholder={t.palette.placeholder}
            className="w-full bg-transparent px-3 py-3 text-sm text-zinc-950 placeholder:text-zinc-400 focus:outline-none"
          />
          <kbd className="border border-zinc-200 bg-zinc-50 px-1.5 py-0.5 font-mono text-xs text-zinc-500">
            ESC
          </kbd>
        </div>

        <div className="max-h-[58vh] overflow-y-auto divide-y divide-zinc-100">
          {actions.length === 0 ? (
            <div className="px-4 py-8 text-center text-xs text-zinc-500">{t.palette.noMatches}</div>
          ) : (
            groupOrder.map((grp) => {
              const items = actions.filter((a) => a.group === grp);
              if (items.length === 0) return null;
              return (
                <div key={grp} className="py-1.5">
                  <div className="px-4 py-1 text-xs font-medium text-zinc-400">{groupLabels[grp]}</div>
                  {items.map((item) => {
                    const globalIdx = actions.indexOf(item);
                    const selected = globalIdx === activeIndex;
                    return (
                      <button
                        key={item.id}
                        type="button"
                        onMouseEnter={() => setActiveIndex(globalIdx)}
                        onClick={() => {
                          item.onSelect();
                          onClose();
                        }}
                        className={`flex w-full items-center justify-between gap-3 px-4 py-2 text-left text-xs transition-colors ${
                          selected ? "bg-zinc-100 text-zinc-950" : "text-zinc-700 hover:bg-zinc-50"
                        }`}
                      >
                        <div className="min-w-0">
                          <div
                            className={`truncate font-medium ${
                              item.group === "biopsies" || item.group === "genes"
                                ? "font-mono text-zinc-950"
                                : "text-zinc-900"
                            }`}
                          >
                            {item.label}
                          </div>
                          <div className="truncate text-zinc-500">{item.meta}</div>
                        </div>
                        {item.shortcut && (
                          <kbd className="shrink-0 border border-zinc-200 bg-white px-1.5 py-0.5 font-mono text-xs text-zinc-500">
                            {item.shortcut}
                          </kbd>
                        )}
                      </button>
                    );
                  })}
                </div>
              );
            })
          )}
        </div>

        <div className="flex items-center justify-between border-t border-zinc-200 bg-[#FAFAFA] px-4 py-2 text-xs text-zinc-500">
          <span>{t.palette.footerHint}</span>
          <span className="font-mono">17,115 · {biopsies.length.toLocaleString()}</span>
        </div>
      </div>
    </div>
  );
}
