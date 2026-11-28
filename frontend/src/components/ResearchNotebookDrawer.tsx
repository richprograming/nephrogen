"use client";

import { useCallback, useEffect } from "react";
import { useI18n } from "@/lib/i18n";
import { useWorkspace } from "@/lib/workspace";

export function ResearchNotebookDrawer({
  open,
  onClose,
  onInspectBiopsy,
  onQueryGene,
}: {
  open: boolean;
  onClose: () => void;
  onInspectBiopsy: (sampleId: string) => void;
  onQueryGene: (symbol: string) => void;
}) {
  const { t } = useI18n();
  const {
    savedBiopsies,
    savedGenes,
    recentBiopsies,
    recentGenes,
    notes,
    setNotes,
    toggleSaveBiopsy,
    toggleSaveGene,
    clearSaved,
    notify,
  } = useWorkspace();

  useEffect(() => {
    if (!open) return;
    const onKeyDown = (e: KeyboardEvent) => {
      if (e.key === "Escape") onClose();
    };
    window.addEventListener("keydown", onKeyDown);
    return () => window.removeEventListener("keydown", onKeyDown);
  }, [open, onClose]);

  const handleExportNotebook = useCallback(() => {
    const lines = [
      "# NEPHROGEN — Research Session Notebook",
      "",
      `- **Exported:** ${new Date().toISOString()}`,
      `- **Notice:** Retrospective research on public GEO cohorts. Not for clinical diagnosis.`,
      "",
      `## Bookmarked Biopsies (${savedBiopsies.length})`,
      "",
      ...(savedBiopsies.length > 0
        ? savedBiopsies.map(
            (b) =>
              `- \`${b.sample_id}\` — ${b.d96} · ${b.archetype_label} · ${b.discordance_abmr}`
          )
        : ["_None saved yet._"]),
      "",
      `## Bookmarked Genes (${savedGenes.length})`,
      "",
      ...(savedGenes.length > 0
        ? [savedGenes.map((g) => `\`${g.symbol}\``).join(", ")]
        : ["_None saved yet._"]),
      "",
      "## Session Notes",
      "",
      notes.trim() || "_No notes recorded._",
      "",
    ];
    const blob = new Blob([lines.join("\n")], { type: "text/markdown;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = `nephrogen_notebook_${new Date().toISOString().slice(0, 10)}.md`;
    a.click();
    URL.revokeObjectURL(url);
    notify("Exported lab notebook (.md)");
  }, [savedBiopsies, savedGenes, notes, notify]);

  if (!open) return null;

  return (
    <div
      className="no-print fixed inset-0 z-50 flex justify-end bg-zinc-950/30"
      onClick={onClose}
      role="dialog"
      aria-modal="true"
      aria-label={t.workspace.drawerTitle}
    >
      <div
        className="flex h-full w-full max-w-md flex-col border-l border-zinc-300 bg-white"
        onClick={(e) => e.stopPropagation()}
      >
        <div className="flex h-12 items-center justify-between border-b border-zinc-200 bg-[#FAFAFA] px-5">
          <h2 className="text-sm font-semibold text-zinc-950">{t.workspace.drawerTitle}</h2>
          <div className="flex items-center gap-2">
            <button
              type="button"
              onClick={handleExportNotebook}
              className="border border-zinc-300 bg-white px-2.5 py-1 text-xs font-medium text-zinc-800 hover:bg-zinc-100"
            >
              {t.workspace.exportBtn}
            </button>
            <button
              type="button"
              onClick={onClose}
              className="border border-zinc-200 bg-white px-2 py-1 font-mono text-xs text-zinc-600 hover:text-zinc-950"
            >
              ESC
            </button>
          </div>
        </div>

        <div className="flex-1 divide-y divide-zinc-200 overflow-y-auto">
          {/* Saved Biopsies */}
          <section className="p-5">
            <div className="mb-2.5 flex items-baseline justify-between">
              <h3 className="text-xs font-semibold text-zinc-900">
                {t.workspace.savedBiopsies} ({savedBiopsies.length})
              </h3>
            </div>
            {savedBiopsies.length === 0 ? (
              <p className="text-xs text-zinc-500">{t.workspace.emptyBiopsies}</p>
            ) : (
              <div className="divide-y divide-zinc-200 border border-zinc-200 text-xs">
                {savedBiopsies.map((b) => (
                  <div key={b.sample_id} className="flex items-center justify-between gap-2 px-3 py-2 hover:bg-zinc-50">
                    <button
                      type="button"
                      onClick={() => {
                        onInspectBiopsy(b.sample_id);
                        onClose();
                      }}
                      className="min-w-0 text-left"
                    >
                      <div className="font-mono font-semibold text-zinc-950 hover:underline">
                        {b.sample_id}
                      </div>
                      <div className="text-zinc-500">
                        {b.d96} · {b.archetype_label} · {b.discordance_abmr}
                      </div>
                    </button>
                    <button
                      type="button"
                      onClick={() => toggleSaveBiopsy(b)}
                      className="font-mono text-zinc-400 hover:text-rose-700"
                      title="Remove"
                    >
                      ×
                    </button>
                  </div>
                ))}
              </div>
            )}
          </section>

          {/* Saved Genes */}
          <section className="p-5">
            <h3 className="mb-2.5 text-xs font-semibold text-zinc-900">
              {t.workspace.savedGenes} ({savedGenes.length})
            </h3>
            {savedGenes.length === 0 ? (
              <p className="text-xs text-zinc-500">{t.workspace.emptyGenes}</p>
            ) : (
              <div className="flex flex-wrap gap-1.5">
                {savedGenes.map((g) => (
                  <span
                    key={g.symbol}
                    className="inline-flex items-center border border-zinc-200 bg-[#FAFAFA] font-mono text-xs"
                  >
                    <button
                      type="button"
                      onClick={() => {
                        onQueryGene(g.symbol);
                        onClose();
                      }}
                      className="px-2 py-1 text-zinc-900 hover:bg-zinc-900 hover:text-white"
                    >
                      {g.symbol}
                    </button>
                    <button
                      type="button"
                      onClick={() => toggleSaveGene(g.symbol)}
                      className="border-l border-zinc-200 px-1.5 py-1 text-zinc-400 hover:text-rose-700"
                      title="Remove"
                    >
                      ×
                    </button>
                  </span>
                ))}
              </div>
            )}
          </section>

          {/* Persistent Lab Notes */}
          <section className="p-5">
            <div className="mb-2 flex items-baseline justify-between">
              <h3 className="text-xs font-semibold text-zinc-900">{t.workspace.notesTitle}</h3>
              <span className="text-xs text-zinc-400">{t.workspace.autoSaved}</span>
            </div>
            <textarea
              value={notes}
              onChange={(e) => setNotes(e.target.value)}
              rows={6}
              placeholder={t.workspace.notesPlaceholder}
              className="w-full resize-y border border-zinc-200 bg-[#FAFAFA] p-3 font-mono text-xs leading-relaxed text-zinc-900 placeholder:text-zinc-400 focus:border-zinc-900 focus:bg-white focus:outline-none"
            />
          </section>

          {/* Recently Viewed History */}
          {(recentBiopsies.length > 0 || recentGenes.length > 0) && (
            <section className="p-5">
              <h3 className="mb-2.5 text-xs font-semibold text-zinc-900">
                {t.workspace.recentTitle}
              </h3>
              {recentGenes.length > 0 && (
                <div className="mb-3 flex flex-wrap gap-1.5">
                  {recentGenes.map((sym) => (
                    <button
                      key={sym}
                      type="button"
                      onClick={() => {
                        onQueryGene(sym);
                        onClose();
                      }}
                      className="border border-zinc-200 bg-white px-2 py-0.5 font-mono text-xs text-zinc-700 hover:border-zinc-900 hover:bg-zinc-900 hover:text-white"
                    >
                      {sym}
                    </button>
                  ))}
                </div>
              )}
              {recentBiopsies.length > 0 && (
                <div className="divide-y divide-zinc-100 border border-zinc-200 text-xs">
                  {recentBiopsies.slice(0, 5).map((b) => (
                    <button
                      key={b.sample_id}
                      type="button"
                      onClick={() => {
                        onInspectBiopsy(b.sample_id);
                        onClose();
                      }}
                      className="flex w-full items-center justify-between px-3 py-1.5 text-left hover:bg-zinc-50"
                    >
                      <span className="font-mono font-medium text-zinc-900">{b.sample_id}</span>
                      <span className="text-zinc-500">
                        {b.d96} · {b.archetype_label}
                      </span>
                    </button>
                  ))}
                </div>
              )}
            </section>
          )}
        </div>

        {(savedBiopsies.length > 0 || savedGenes.length > 0 || notes.trim().length > 0) && (
          <div className="flex items-center justify-between border-t border-zinc-200 bg-[#FAFAFA] px-5 py-2.5 text-xs">
            <span className="text-zinc-500">Stored locally in browser</span>
            <button
              type="button"
              onClick={clearSaved}
              className="text-rose-700 underline decoration-rose-300 underline-offset-2 hover:text-rose-900"
            >
              {t.workspace.clearAll}
            </button>
          </div>
        )}
      </div>
    </div>
  );
}
