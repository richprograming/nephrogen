"use client";

import { useCallback, useEffect, useState } from "react";
import { AblationsTab } from "@/components/AblationsTab";
import { Allograft3DLabTab } from "@/components/Allograft3DLabTab";
import { CommandPalette, type StratumFilter, type TabId } from "@/components/CommandPalette";
import { CrossCompartmentTab } from "@/components/CrossCompartmentTab";
import { DiscordanceAtlasTab } from "@/components/DiscordanceAtlasTab";
import { FiguresTab } from "@/components/FiguresTab";
import { GeneExplorerTab, type GeneMode } from "@/components/GeneExplorerTab";
import { OverviewTab } from "@/components/OverviewTab";
import { PresentationStoryBar } from "@/components/PresentationStoryBar";
import { ResearchNotebookDrawer } from "@/components/ResearchNotebookDrawer";
import { ShortcutsModal } from "@/components/ShortcutsModal";
import { API_BASE, type AllResearchData, loadAllResearchArtifacts } from "@/lib/api";
import { type Locale, useI18n } from "@/lib/i18n";
import { useWorkspace } from "@/lib/workspace";

function NavIcon({ id, active }: { id: TabId; active: boolean }) {
  const cls = `h-4 w-4 shrink-0 ${active ? "text-zinc-950" : "text-zinc-400 group-hover:text-zinc-700"}`;
  if (id === "overview") {
    return (
      <svg className={cls} viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.75">
        <path d="M4 5h16M4 12h16M4 19h10" strokeLinecap="round" />
      </svg>
    );
  }
  if (id === "atlas") {
    return (
      <svg className={cls} viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.75">
        <circle cx="8" cy="8" r="2.2" />
        <circle cx="17" cy="7.5" r="1.8" />
        <circle cx="15" cy="16" r="2.6" />
        <circle cx="6.5" cy="16.5" r="1.8" />
      </svg>
    );
  }
  if (id === "genes") {
    return (
      <svg className={cls} viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.75">
        <path d="M6 4c4 3 8 3 12 0M6 20c4-3 8-3 12 0M7 8h10M7 16h10M9 12h6" strokeLinecap="round" />
      </svg>
    );
  }
  if (id === "ablations") {
    return (
      <svg className={cls} viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.75">
        <path d="M5 20V11M11 20V5M17 20v-7M3 20h18" strokeLinecap="round" />
      </svg>
    );
  }
  if (id === "h3") {
    return (
      <svg className={cls} viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.75">
        <path d="M4 12c3-5 6-5 8 0s5 5 8 0" strokeLinecap="round" />
        <path d="M4 7.5c3 3.5 6 3.5 8 0s5-3.5 8 0" strokeLinecap="round" opacity="0.45" />
      </svg>
    );
  }
  if (id === "lab3d") {
    return (
      <svg className={cls} viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.75">
        <path d="M12 3 4 7.5v9L12 21l8-4.5v-9L12 3Z" strokeLinejoin="round" />
        <path d="M12 12 4 7.5M12 12l8-4.5M12 12v9" strokeLinecap="round" />
      </svg>
    );
  }
  return (
    <svg className={cls} viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.75">
      <rect x="3" y="4" width="18" height="16" rx="1.5" />
      <path d="M7 15l3-3 3 3 4-5" strokeLinecap="round" strokeLinejoin="round" />
    </svg>
  );
}

function WorkbenchSkeleton() {
  return (
    <div className="divide-y divide-zinc-200">
      <div className="grid grid-cols-2 divide-x divide-zinc-200 lg:grid-cols-4">
        {[0, 1, 2, 3].map((k) => (
          <div key={k} className="space-y-2.5 p-6">
            <div className="h-3 w-24 bg-zinc-100" />
            <div className="h-7 w-28 bg-zinc-200/80" />
            <div className="h-3 w-40 bg-zinc-100" />
          </div>
        ))}
      </div>
      <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-12 xl:divide-x xl:divide-y-0">
        <div className="space-y-4 p-6 xl:col-span-5">
          <div className="h-4 w-44 bg-zinc-200/80" />
          {[0, 1, 2, 3].map((k) => (
            <div key={k} className="space-y-2 border-t border-zinc-100 pt-4">
              <div className="h-3.5 w-3/4 bg-zinc-200/70" />
              <div className="h-3 w-full bg-zinc-100" />
              <div className="h-3 w-5/6 bg-zinc-100" />
            </div>
          ))}
        </div>
        <div className="space-y-3 p-6 xl:col-span-7">
          <div className="h-4 w-52 bg-zinc-200/80" />
          {[0, 1, 2, 3, 4, 5].map((k) => (
            <div key={k} className="h-9 w-full border-t border-zinc-100 bg-zinc-50" />
          ))}
        </div>
      </div>
    </div>
  );
}

const VALID_TABS: readonly TabId[] = ["overview", "atlas", "genes", "ablations", "h3", "figures", "lab3d"];
const VALID_STRATA: readonly StratumFilter[] = ["all", "nomoa_subclinical", "abmr_discordant", "borderline", "bk"];
const LOCALES: readonly Locale[] = ["en", "pt", "es"];

export default function HomePage() {
  const { locale, setLocale, t } = useI18n();
  const { savedBiopsies, savedGenes, notify } = useWorkspace();
  const [activeTab, setActiveTab] = useState<TabId>("overview");
  const [atlasStratum, setAtlasStratum] = useState<StratumFilter>("all");
  const [atlasSampleId, setAtlasSampleId] = useState<string | null>(null);
  const [geneQuerySymbol, setGeneQuerySymbol] = useState<string | null>(null);
  const [geneExternalMode, setGeneExternalMode] = useState<GeneMode | null>(null);
  const [storyStep, setStoryStep] = useState<number | null>(null);
  const [sidebarCollapsed, setSidebarCollapsed] = useState(false);
  const [notebookOpen, setNotebookOpen] = useState(false);
  const [shortcutsOpen, setShortcutsOpen] = useState(false);
  const [statusOpen, setStatusOpen] = useState(false);
  const [paletteOpen, setPaletteOpen] = useState(false);
  const [linkCopied, setLinkCopied] = useState(false);
  const [data, setData] = useState<AllResearchData | null>(null);
  const [error, setError] = useState<string | null>(null);

  // Read initial deep-link state from URL query params
  useEffect(() => {
    try {
      const params = new URLSearchParams(window.location.search);
      const urlTab = params.get("tab") as TabId | null;
      const urlStratum = params.get("stratum") as StratumFilter | null;
      const urlGsm = params.get("gsm");
      const urlGene = params.get("gene");
      if (urlTab && VALID_TABS.includes(urlTab)) setActiveTab(urlTab);
      if (urlStratum && VALID_STRATA.includes(urlStratum)) setAtlasStratum(urlStratum);
      if (urlGsm) setAtlasSampleId(urlGsm.toUpperCase());
      if (urlGene) setGeneQuerySymbol(urlGene.toUpperCase());
    } catch {
      // Ignore URL parse errors
    }
  }, []);

  // Sync current view, stratum, and language to URL for shareable deep-links
  useEffect(() => {
    try {
      const url = new URL(window.location.href);
      url.searchParams.set("tab", activeTab);
      url.searchParams.set("lang", locale);
      if (activeTab === "atlas" && atlasStratum !== "all") {
        url.searchParams.set("stratum", atlasStratum);
      } else {
        url.searchParams.delete("stratum");
      }
      window.history.replaceState({}, "", url.toString());
    } catch {
      // Ignore history API errors
    }
  }, [activeTab, atlasStratum, locale]);

  useEffect(() => {
    void loadAllResearchArtifacts()
      .then((res) => setData(res))
      .catch((err: unknown) => {
        setError(err instanceof Error ? err.message : "Failed to connect to NEPHROGEN API.");
      });
  }, []);

  const applyStoryStep = useCallback(
    (stepIdx: number) => {
      setStoryStep(stepIdx);
      if (stepIdx === 0) {
        setActiveTab("overview");
      } else if (stepIdx === 1) {
        setAtlasStratum("nomoa_subclinical");
        const nomoaPos = data?.atlas.biopsies.find(
          (b) => b.d96 === "NOMOA" && b.archetype_cluster !== 1
        );
        if (nomoaPos) setAtlasSampleId(nomoaPos.sample_id);
        setActiveTab("atlas");
      } else if (stepIdx === 2) {
        setGeneExternalMode("heatmap");
        setActiveTab("genes");
      } else if (stepIdx === 3) {
        setActiveTab("ablations");
      } else if (stepIdx === 4) {
        setActiveTab("h3");
      }
    },
    [data]
  );

  // Global keyboard shortcuts: Ctrl+K / Cmd+K for palette, P for Guided Story, 1-6 for views
  useEffect(() => {
    const onKeyDown = (e: KeyboardEvent) => {
      if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === "k") {
        e.preventDefault();
        setPaletteOpen((prev) => !prev);
        return;
      }
      if (paletteOpen) return;
      const target = e.target as HTMLElement | null;
      if (target && (target.tagName === "INPUT" || target.tagName === "SELECT" || target.tagName === "TEXTAREA")) {
        return;
      }
      if (e.key === "1") setActiveTab("overview");
      else if (e.key === "2") setActiveTab("atlas");
      else if (e.key === "3") setActiveTab("genes");
      else if (e.key === "4") setActiveTab("ablations");
      else if (e.key === "5") setActiveTab("h3");
      else if (e.key === "6") setActiveTab("figures");
      else if (e.key === "7") setActiveTab("lab3d");
      else if (e.key === "[") setSidebarCollapsed((c) => !c);
      else if (e.key.toLowerCase() === "b") setNotebookOpen((o) => !o);
      else if (e.key === "?") setShortcutsOpen((o) => !o);
      else if (e.key.toLowerCase() === "p") {
        if (storyStep === null) applyStoryStep(0);
        else setStoryStep(null);
      }
    };
    window.addEventListener("keydown", onKeyDown);
    return () => window.removeEventListener("keydown", onKeyDown);
  }, [paletteOpen, storyStep, applyStoryStep]);

  const handleNavigateTab = useCallback((tab: TabId, stratum?: StratumFilter) => {
    if (stratum) setAtlasStratum(stratum);
    setActiveTab(tab);
  }, []);

  const handleInspectBiopsy = useCallback((sampleId: string, stratum?: StratumFilter) => {
    if (stratum) setAtlasStratum(stratum);
    setAtlasSampleId(sampleId);
    setActiveTab("atlas");
  }, []);

  const handleQueryGene = useCallback((symbol: string) => {
    setGeneQuerySymbol(symbol.trim().toUpperCase());
    setActiveTab("genes");
  }, []);

  const handleCopyDeepLink = useCallback(() => {
    void navigator.clipboard?.writeText(window.location.href).then(() => {
      setLinkCopied(true);
      notify(t.shell.linkCopied);
      setTimeout(() => setLinkCopied(false), 1600);
    });
  }, [notify, t.shell.linkCopied]);

  const handleExportMarkdownReport = useCallback(() => {
    if (!data) return;
    const lines = [
      `# NEPHROGEN — ${t.nav.overviewTitle}`,
      "",
      `> ${t.shell.sidebarNotice}`,
      "",
      `- **Generated:** ${new Date().toISOString().slice(0, 10)}`,
      `- **Language:** ${locale.toUpperCase()}`,
      `- **Audited GEO Cohorts:** GSE98320 (n=1,208 biopsies), GSE129166 (n=95 biopsies, n=117 blood), GSE151671 (7,423 kidney cells), GSE298312 & GSE224445 (47,844 PBMCs)`,
      `- **Shared HGNC Genes:** ${data.stage1.cohort_summary.n_common_genes.toLocaleString()}`,
      "",
      `## ${t.overview.hypothesesTitle}`,
      "",
      `- **H0 — ${t.overview.h0Title} (${t.overview.h0Status}):** ${t.overview.h0Evidence}`,
      `- **H1 — ${t.overview.h1Title} (${t.overview.h1Status}):** ${t.overview.h1Evidence}`,
      `- **H2 — ${t.overview.h2Title} (${t.overview.h2Status}):** ${t.overview.h2Evidence}`,
      `- **H3 — ${t.overview.h3Title} (${t.overview.h3Status}):** ${t.overview.h3Evidence}`,
      "",
      "## Verified DOIs",
      "",
      "- GSE98320: `10.1172/jci.insight.94197`",
      "- GSE129166: `10.1016/j.ebiom.2019.07.028`",
      "- GSE151671: `10.1681/ASN.2019121284`",
      "",
    ];
    const blob = new Blob([lines.join("\n")], { type: "text/markdown;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = `nephrogen_research_summary_${locale}.md`;
    a.click();
    URL.revokeObjectURL(url);
    notify(`Exported nephrogen_research_summary_${locale}.md`);
  }, [data, locale, t, notify]);

  const navItems: Array<{ id: TabId; label: string; title: string; keyHint: string }> = [
    { id: "overview", label: t.nav.overview, title: t.nav.overviewTitle, keyHint: "1" },
    { id: "atlas", label: t.nav.atlas, title: t.nav.atlasTitle, keyHint: "2" },
    { id: "genes", label: t.nav.genes, title: t.nav.genesTitle, keyHint: "3" },
    { id: "ablations", label: t.nav.ablations, title: t.nav.ablationsTitle, keyHint: "4" },
    { id: "h3", label: t.nav.h3, title: t.nav.h3Title, keyHint: "5" },
    { id: "figures", label: t.nav.figures, title: t.nav.figuresTitle, keyHint: "6" },
    { id: "lab3d", label: t.nav.lab3d, title: t.nav.lab3dTitle, keyHint: "7" },
  ];

  const currentNav = navItems.find((n) => n.id === activeTab) ?? navItems[0];

  return (
    <div className="flex min-h-screen flex-col bg-white text-zinc-950 lg:flex-row">
      {/* Quiet Monochrome Left Rail (Collapsible via [) */}
      <aside
        className={`flex shrink-0 flex-col border-b border-zinc-200 bg-[#FAFAFA] transition-all lg:sticky lg:top-0 lg:h-screen lg:border-b-0 lg:border-r ${
          sidebarCollapsed ? "lg:hidden" : "lg:w-56"
        }`}
      >
        <div className="flex h-12 items-center gap-2.5 border-b border-zinc-200 px-4">
          {/* eslint-disable-next-line @next/next/no-img-element */}
          <img
            src="/nephrogen-logo.svg"
            alt="NEPHROGEN"
            className="h-6 w-6 rounded"
          />
          <span className="text-sm font-semibold tracking-tight text-zinc-950">NEPHROGEN</span>
        </div>

        <nav
          className="flex gap-0.5 overflow-x-auto p-2 lg:flex-1 lg:flex-col lg:overflow-visible"
          aria-label="Primary"
        >
          {navItems.map((item) => {
            const active = item.id === activeTab;
            return (
              <button
                key={item.id}
                type="button"
                onClick={() => setActiveTab(item.id)}
                className={`group flex shrink-0 items-center justify-between gap-2 rounded px-2.5 py-1.5 text-left text-sm transition-colors lg:w-full ${
                  active
                    ? "bg-zinc-200/80 font-medium text-zinc-950"
                    : "text-zinc-600 hover:bg-zinc-200/45 hover:text-zinc-950"
                }`}
              >
                <span className="flex items-center gap-2.5">
                  <NavIcon id={item.id} active={active} />
                  <span className="whitespace-nowrap">{item.label}</span>
                </span>
                <span className="hidden font-mono text-xs text-zinc-400 lg:inline">{item.keyHint}</span>
              </button>
            );
          })}
        </nav>

        <div className="relative hidden border-t border-zinc-200 px-4 py-3 text-xs leading-relaxed text-zinc-500 lg:block">
          <p>{t.shell.sidebarNotice}</p>
          <button
            type="button"
            onClick={() => setStatusOpen((o) => !o)}
            className="mt-2.5 flex w-full items-center justify-between border border-zinc-200 bg-white px-2.5 py-1.5 font-mono text-xs text-zinc-700 hover:border-zinc-400"
          >
            <span className="flex items-center gap-1.5">
              <span
                className={`h-1.5 w-1.5 rounded-full ${
                  data ? "bg-emerald-600" : error ? "bg-rose-600" : "bg-amber-500"
                }`}
              />
              {t.workspace.systemStatus}
            </span>
            <span className="text-zinc-400">{data ? `v${data.health.version}` : "..."}</span>
          </button>

          {statusOpen && data && (
            <div className="absolute bottom-full left-3 right-3 mb-2 border border-zinc-300 bg-white p-3 text-xs">
              <div className="mb-2 flex items-center justify-between border-b border-zinc-100 pb-1.5">
                <span className="font-semibold text-zinc-900">FastAPI Read-Only</span>
                <a
                  href={`${API_BASE}/docs`}
                  target="_blank"
                  rel="noreferrer"
                  className="font-mono text-zinc-600 underline hover:text-zinc-950"
                >
                  /docs ↗
                </a>
              </div>
              <div className="space-y-1 font-mono">
                {Object.entries(data.health.artifacts_available).map(([k, ok]) => (
                  <div key={k} className="flex items-center justify-between">
                    <span className="truncate text-zinc-600">{k}</span>
                    <span className={ok ? "text-emerald-700" : "text-rose-700"}>
                      {ok ? "OK" : "MISSING"}
                    </span>
                  </div>
                ))}
              </div>
            </div>
          )}
        </div>
      </aside>

      {/* Full-Bleed Hairline Workbench */}
      <div className="flex min-w-0 flex-1 flex-col bg-white">
        <header className="sticky top-0 z-20 flex h-12 items-center justify-between gap-3 border-b border-zinc-200 bg-white/95 px-5 backdrop-blur-sm">
          <div className="flex min-w-0 items-center gap-2.5">
            <button
              type="button"
              onClick={() => setSidebarCollapsed((c) => !c)}
              title="Toggle sidebar ([)"
              className="hidden border border-zinc-200 bg-white p-1 text-zinc-600 transition hover:border-zinc-400 hover:text-zinc-950 lg:inline-flex"
            >
              <svg className="h-3.5 w-3.5" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.8">
                <rect x="3" y="4" width="18" height="16" rx="1.5" />
                <path d="M9 4v16" />
              </svg>
            </button>
            <h1 className="truncate text-sm font-semibold text-zinc-950">{currentNav.title}</h1>
          </div>

          <div className="flex shrink-0 items-center gap-2">
            <button
              type="button"
              onClick={() => setPaletteOpen(true)}
              className="flex items-center gap-2 border border-zinc-200 bg-[#FAFAFA] px-2.5 py-1 text-xs text-zinc-500 transition hover:border-zinc-300 hover:text-zinc-900"
            >
              <svg
                className="h-3.5 w-3.5 text-zinc-400"
                viewBox="0 0 24 24"
                fill="none"
                stroke="currentColor"
                strokeWidth="1.8"
              >
                <circle cx="11" cy="11" r="7" />
                <path d="m20 20-3.5-3.5" strokeLinecap="round" />
              </svg>
              <span className="hidden md:inline">{t.shell.searchPlaceholder}</span>
              <kbd className="font-mono text-xs text-zinc-400">Ctrl+K</kbd>
            </button>

            <button
              type="button"
              onClick={() => (storyStep === null ? applyStoryStep(0) : setStoryStep(null))}
              disabled={!data}
              className={`border px-2.5 py-1 text-xs font-medium transition disabled:opacity-40 ${
                storyStep !== null
                  ? "border-zinc-950 bg-zinc-950 text-white"
                  : "border-zinc-900 bg-white text-zinc-950 hover:bg-zinc-900 hover:text-white"
              }`}
            >
              {storyStep !== null ? t.shell.exitStory : t.shell.guidedStory}
            </button>

            <button
              type="button"
              onClick={() => setNotebookOpen(true)}
              className="border border-zinc-200 bg-white px-2.5 py-1 text-xs text-zinc-700 transition hover:border-zinc-400 hover:text-zinc-950"
              title="Research Notebook (B)"
            >
              {t.workspace.savedBtn}
              {savedBiopsies.length + savedGenes.length > 0 && (
                <span className="ml-1.5 font-mono font-semibold text-zinc-950">
                  ({savedBiopsies.length + savedGenes.length})
                </span>
              )}
            </button>

            <button
              type="button"
              onClick={handleCopyDeepLink}
              className="hidden border border-zinc-200 bg-white px-2.5 py-1 text-xs text-zinc-600 transition hover:border-zinc-400 hover:text-zinc-950 sm:inline-block"
            >
              {linkCopied ? t.shell.linkCopied : t.shell.copyLink}
            </button>

            <button
              type="button"
              onClick={handleExportMarkdownReport}
              disabled={!data}
              className="hidden border border-zinc-200 bg-white px-2.5 py-1 text-xs text-zinc-600 transition hover:border-zinc-400 hover:text-zinc-950 disabled:opacity-40 xl:inline-block"
            >
              {t.shell.exportReport}
            </button>

            {/* Compact EN | PT | ES Language Switcher */}
            <div className="inline-flex border border-zinc-200 bg-white" role="group" aria-label="Language">
              {LOCALES.map((loc, idx) => (
                <button
                  key={loc}
                  type="button"
                  onClick={() => setLocale(loc)}
                  className={`px-2 py-1 font-mono text-xs uppercase transition ${
                    idx > 0 ? "border-l border-zinc-200" : ""
                  } ${
                    locale === loc
                      ? "bg-zinc-900 font-semibold text-white"
                      : "text-zinc-600 hover:bg-zinc-100 hover:text-zinc-950"
                  }`}
                >
                  {loc}
                </button>
              ))}
            </div>

            <button
              type="button"
              onClick={() => setShortcutsOpen(true)}
              title="Keyboard shortcuts (?)"
              className="hidden border border-zinc-200 bg-white px-2 py-1 font-mono text-xs text-zinc-600 transition hover:border-zinc-400 hover:text-zinc-950 sm:inline-block"
            >
              ?
            </button>
          </div>
        </header>

        <main className="flex-1">
          {error && (
            <div className="border-b border-rose-200 bg-rose-50/50 px-6 py-5">
              <p className="text-sm font-semibold text-zinc-950">{t.shell.apiErrorTitle}</p>
              <p className="mt-1 font-mono text-xs text-rose-700">{error}</p>
              <p className="mt-3 text-xs text-zinc-600">
                {t.shell.apiErrorRun}{" "}
                <code className="bg-zinc-100 px-1.5 py-0.5 font-mono text-zinc-900">
                  powershell -ExecutionPolicy Bypass -File scripts/start_local_platform.ps1
                </code>
              </p>
            </div>
          )}

          {!data && !error && <WorkbenchSkeleton />}

          {data && activeTab === "overview" && (
            <OverviewTab
              data={data}
              onJumpToStratum={(stratum) => handleNavigateTab("atlas", stratum)}
            />
          )}
          {data && activeTab === "atlas" && (
            <DiscordanceAtlasTab
              atlas={data.atlas}
              stage2={data.stage2}
              stratumFilter={atlasStratum}
              onStratumChange={setAtlasStratum}
              externalSelectedId={atlasSampleId}
              onExternalSelectedConsumed={() => setAtlasSampleId(null)}
            />
          )}
          {data && activeTab === "genes" && (
            <GeneExplorerTab
              initialSymbol={geneQuerySymbol}
              onInitialSymbolConsumed={() => setGeneQuerySymbol(null)}
              externalMode={geneExternalMode}
              onExternalModeConsumed={() => setGeneExternalMode(null)}
              onInspectBiopsy={(sampleId) => handleInspectBiopsy(sampleId, "all")}
            />
          )}
          {data && activeTab === "ablations" && (
            <AblationsTab stage1={data.stage1} stage2={data.stage2} atlas={data.atlas} />
          )}
          {data && activeTab === "h3" && <CrossCompartmentTab stage3={data.stage3} />}
          {data && activeTab === "figures" && <FiguresTab figures={data.figures} />}
          {data && activeTab === "lab3d" && (
            <Allograft3DLabTab
              atlas={data.atlas}
              onInspectBiopsy={(sampleId) => handleInspectBiopsy(sampleId, "all")}
            />
          )}
        </main>

        {storyStep !== null && (
          <PresentationStoryBar
            step={storyStep}
            onStepChange={applyStoryStep}
            onClose={() => setStoryStep(null)}
          />
        )}
      </div>

      <CommandPalette
        open={paletteOpen}
        onClose={() => setPaletteOpen(false)}
        biopsies={data?.atlas.biopsies ?? []}
        onNavigateTab={handleNavigateTab}
        onInspectBiopsy={handleInspectBiopsy}
        onQueryGene={handleQueryGene}
      />

      <ResearchNotebookDrawer
        open={notebookOpen}
        onClose={() => setNotebookOpen(false)}
        onInspectBiopsy={(sampleId) => handleInspectBiopsy(sampleId, "all")}
        onQueryGene={handleQueryGene}
      />

      <ShortcutsModal open={shortcutsOpen} onClose={() => setShortcutsOpen(false)} />
    </div>
  );
}
