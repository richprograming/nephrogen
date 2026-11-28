"use client";

import { useCallback, useEffect, useMemo, useState } from "react";
import { API_BASE, fetchManuscript } from "@/lib/api";
import { useI18n } from "@/lib/i18n";
import { useWorkspace } from "@/lib/workspace";
import type { FigureItem, FiguresResponse } from "@/types/research";

const FIGURE_CAPTIONS: Record<string, { label: string; title: string; caption: string }> = {
  fig1_platform_shift_calibration: {
    label: "Fig. 1",
    title: "Platform-Shift Calibration Trap (GPL15207 → GPL570)",
    caption:
      "Linear probability calibration collapse (Brier 0.279–0.685) despite high external AUROC (0.983–0.986), contrasted against HistGradientBoosting calibration stability (Brier 0.084 ABMR / 0.137 Any Rejection).",
  },
  fig2_discordance_cellular_atlas: {
    label: "Fig. 2",
    title: "GSE98320 Cellular-Program PCA & Mirror-Image Discordance Axis",
    caption:
      "2D PCA of 1,208 biopsies over 9 GSE151671 cellular programs alongside BH-FDR rank-biserial effect sizes for subclinical NOMOA rejection (r = +0.859) and Hist-ABMR / Mol-NR discordance (r = −0.780).",
  },
  fig3_four_arm_ablations: {
    label: "Fig. 3",
    title: "Four-Arm Ablations vs. Matched-Size Random Signature Controls",
    caption:
      "Bulk-only, 18-feature Cellular-only, Integrated, and 5-seed matched Random Controls across internal CV (GSE98320) and external biopsies (GSE129166).",
  },
  fig4_cross_compartment_h3: {
    label: "Fig. 4",
    title: "Cross-Compartment Validation of Hypothesis H3 (PBMC vs. Kidney Tissue)",
    caption:
      "Spearman concordance heatmap across PBMC programs and intragraft axes (left) paired with direct Biopsy vs. Peripheral Blood discrimination in GSE129166 (right).",
  },
};

const VERIFIED_BIBTEX = `@misc{nephrogen_cohorts_geo,
  title  = {NEPHROGEN Audited Public NCBI GEO Kidney Allograft Cohorts},
  note   = {Primary discovery: GSE98320 (DOI: 10.1172/jci.insight.94197);
            External biopsy & blood: GSE129166 (DOI: 10.1016/j.ebiom.2019.07.028);
            Kidney scRNA-seq reference: GSE151671 (DOI: 10.1681/ASN.2019121284);
            PBMC scRNA-seq validation: GSE298312 & GSE224445 (NCBI GEO)},
  howpublished = {https://www.ncbi.nlm.nih.gov/geo/}
}`;

type FiguresViewMode = "figures" | "manuscript";

function slugifyHeading(text: string): string {
  return text
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, "-")
    .replace(/^-+|-+$/g, "");
}

function cleanInlineMath(raw: string): string {
  return raw
    .replace(/\\text\{([^}]+)\}/g, "$1")
    .replace(/\\Delta/g, "Δ")
    .replace(/\\alpha/g, "α")
    .replace(/\\rho/g, "ρ")
    .replace(/\\times/g, "×")
    .replace(/\\le/g, "≤")
    .replace(/\\ge/g, "≥")
    .replace(/\\pm/g, "±")
    .replace(/\^\{([^}]+)\}/g, "^$1");
}

function renderInlineMarkdown(text: string): React.ReactNode[] {
  const tokens: React.ReactNode[] = [];
  const pattern = /(\*\*[^*]+\*\*|`[^`]+`|\$[^$]+\$|\*[^*\n]+\*)/g;
  let lastIndex = 0;
  let match: RegExpExecArray | null;
  let keyIdx = 0;

  while ((match = pattern.exec(text)) !== null) {
    if (match.index > lastIndex) {
      tokens.push(text.slice(lastIndex, match.index));
    }
    const seg = match[0];
    if (seg.startsWith("**") && seg.endsWith("**")) {
      tokens.push(
        <strong key={keyIdx++} className="font-semibold text-zinc-950">
          {renderInlineMarkdown(seg.slice(2, -2))}
        </strong>
      );
    } else if (seg.startsWith("`") && seg.endsWith("`")) {
      tokens.push(
        <code key={keyIdx++} className="bg-zinc-100 px-1 py-0.5 font-mono text-xs text-zinc-900">
          {seg.slice(1, -1)}
        </code>
      );
    } else if (seg.startsWith("$") && seg.endsWith("$")) {
      tokens.push(
        <span key={keyIdx++} className="font-mono text-xs text-zinc-900">
          {cleanInlineMath(seg.slice(1, -1))}
        </span>
      );
    } else if (seg.startsWith("*") && seg.endsWith("*")) {
      tokens.push(
        <em key={keyIdx++} className="italic text-zinc-800">
          {seg.slice(1, -1)}
        </em>
      );
    }
    lastIndex = pattern.lastIndex;
  }
  if (lastIndex < text.length) {
    tokens.push(text.slice(lastIndex));
  }
  return tokens;
}

type MarkdownBlock =
  | { type: "h1"; text: string }
  | { type: "h2"; text: string; id: string }
  | { type: "h3"; text: string }
  | { type: "hr" }
  | { type: "p"; text: string }
  | { type: "ul"; items: string[] }
  | { type: "ol"; items: string[] }
  | { type: "quote"; text: string }
  | { type: "table"; headers: string[]; rows: string[][] };

function parseMarkdown(md: string): MarkdownBlock[] {
  const lines = md.replace(/\r\n/g, "\n").split("\n");
  const blocks: MarkdownBlock[] = [];
  let i = 0;

  while (i < lines.length) {
    const raw = lines[i];
    const line = raw.trim();

    if (!line) {
      i++;
      continue;
    }
    if (/^---+$/.test(line)) {
      blocks.push({ type: "hr" });
      i++;
      continue;
    }
    if (line.startsWith("# ")) {
      blocks.push({ type: "h1", text: line.slice(2).trim() });
      i++;
      continue;
    }
    if (line.startsWith("## ")) {
      const text = line.slice(3).trim();
      blocks.push({ type: "h2", text, id: slugifyHeading(text) });
      i++;
      continue;
    }
    if (line.startsWith("### ")) {
      blocks.push({ type: "h3", text: line.slice(4).trim() });
      i++;
      continue;
    }
    if (line.startsWith("> ")) {
      const qLines: string[] = [];
      while (i < lines.length && lines[i].trim().startsWith("> ")) {
        qLines.push(lines[i].trim().slice(2));
        i++;
      }
      blocks.push({ type: "quote", text: qLines.join(" ") });
      continue;
    }
    if (line.startsWith("|") && i + 1 < lines.length && /^\|[\s:|-]+\|?$/.test(lines[i + 1].trim())) {
      const splitRow = (r: string) =>
        r
          .trim()
          .replace(/^\|/, "")
          .replace(/\|$/, "")
          .split("|")
          .map((c) => c.trim());
      const headers = splitRow(line);
      i += 2;
      const rows: string[][] = [];
      while (i < lines.length && lines[i].trim().startsWith("|")) {
        rows.push(splitRow(lines[i]));
        i++;
      }
      blocks.push({ type: "table", headers, rows });
      continue;
    }
    if (/^[-*]\s+/.test(line)) {
      const items: string[] = [];
      while (i < lines.length && /^[-*]\s+/.test(lines[i].trim())) {
        items.push(lines[i].trim().replace(/^[-*]\s+/, ""));
        i++;
      }
      blocks.push({ type: "ul", items });
      continue;
    }
    if (/^\d+\.\s+/.test(line)) {
      const items: string[] = [];
      while (i < lines.length && /^\d+\.\s+/.test(lines[i].trim())) {
        items.push(lines[i].trim().replace(/^\d+\.\s+/, ""));
        i++;
      }
      blocks.push({ type: "ol", items });
      continue;
    }

    const pLines: string[] = [];
    while (
      i < lines.length &&
      lines[i].trim() &&
      !lines[i].trim().startsWith("#") &&
      !lines[i].trim().startsWith("> ") &&
      !lines[i].trim().startsWith("|") &&
      !/^---+$/.test(lines[i].trim()) &&
      !/^[-*]\s+/.test(lines[i].trim()) &&
      !/^\d+\.\s+/.test(lines[i].trim())
    ) {
      pLines.push(lines[i].trim());
      i++;
    }
    if (pLines.length > 0) {
      blocks.push({ type: "p", text: pLines.join(" ") });
    }
  }

  return blocks;
}

export function FiguresTab({ figures }: { figures: FiguresResponse }) {
  const { t } = useI18n();
  const { notify } = useWorkspace();
  const [viewMode, setViewMode] = useState<FiguresViewMode>("figures");
  const [lightboxFig, setLightboxFig] = useState<FigureItem | null>(null);
  const [zoomed, setZoomed] = useState(false);
  const [copiedBib, setCopiedBib] = useState(false);

  const [manuscriptMd, setManuscriptMd] = useState<string | null>(null);
  const [manuscriptFile, setManuscriptFile] = useState<string>("MANUSCRIPT_DRAFT.md");
  const [manuscriptLoading, setManuscriptLoading] = useState<boolean>(false);
  const [manuscriptError, setManuscriptError] = useState<string | null>(null);

  useEffect(() => {
    if (viewMode !== "manuscript" || manuscriptMd !== null) return;
    let active = true;
    setManuscriptLoading(true);
    setManuscriptError(null);
    void fetchManuscript()
      .then((res) => {
        if (!active) return;
        setManuscriptMd(res.markdown);
        setManuscriptFile(res.filename);
        setManuscriptLoading(false);
      })
      .catch((err: unknown) => {
        if (!active) return;
        setManuscriptError(err instanceof Error ? err.message : "Unable to load manuscript draft.");
        setManuscriptLoading(false);
      });
    return () => {
      active = false;
    };
  }, [viewMode, manuscriptMd]);

  const parsedBlocks = useMemo(() => (manuscriptMd ? parseMarkdown(manuscriptMd) : []), [manuscriptMd]);
  const tocSections = useMemo(
    () => parsedBlocks.filter((b): b is { type: "h2"; text: string; id: string } => b.type === "h2"),
    [parsedBlocks]
  );

  useEffect(() => {
    if (!lightboxFig) return;
    const onKeyDown = (e: KeyboardEvent) => {
      if (e.key === "Escape") {
        setLightboxFig(null);
        setZoomed(false);
      }
    };
    window.addEventListener("keydown", onKeyDown);
    return () => window.removeEventListener("keydown", onKeyDown);
  }, [lightboxFig]);

  const handleCopyBibtex = useCallback(() => {
    void navigator.clipboard?.writeText(VERIFIED_BIBTEX).then(() => {
      setCopiedBib(true);
      notify(t.figures.bibtexCopied);
      setTimeout(() => setCopiedBib(false), 1800);
    });
  }, [notify, t.figures.bibtexCopied]);

  const handleDownloadManuscript = useCallback(() => {
    if (!manuscriptMd) return;
    const blob = new Blob([manuscriptMd], { type: "text/markdown;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = manuscriptFile;
    a.click();
    URL.revokeObjectURL(url);
    notify(`Downloaded ${manuscriptFile}`);
  }, [manuscriptMd, manuscriptFile, notify]);

  const lightboxMeta = lightboxFig
    ? (FIGURE_CAPTIONS[lightboxFig.stem] ?? {
        label: "Figure",
        title: lightboxFig.stem,
        caption: "Reproducible figure generated from verified NEPHROGEN artifacts.",
      })
    : null;

  return (
    <div className="divide-y divide-zinc-200">
      {/* Inline Mode Switcher & Provenance Bar */}
      <div className="flex flex-wrap items-center justify-between gap-3 bg-[#FAFAFA] px-6 py-2.5">
        <div className="flex flex-wrap items-center gap-3">
          <div className="inline-flex border border-zinc-200 bg-white text-xs">
            <button
              type="button"
              onClick={() => setViewMode("figures")}
              className={`border-r border-zinc-200 px-3 py-1 transition ${
                viewMode === "figures"
                  ? "bg-zinc-900 font-medium text-white"
                  : "text-zinc-600 hover:bg-zinc-100 hover:text-zinc-950"
              }`}
            >
              {t.figures.tabFigures}
            </button>
            <button
              type="button"
              onClick={() => setViewMode("manuscript")}
              className={`px-3 py-1 transition ${
                viewMode === "manuscript"
                  ? "bg-zinc-900 font-medium text-white"
                  : "text-zinc-600 hover:bg-zinc-100 hover:text-zinc-950"
              }`}
            >
              {t.figures.tabManuscript}
            </button>
          </div>
          {viewMode === "figures" && <p className="text-xs text-zinc-600">{t.figures.barIntro}</p>}
        </div>

        {viewMode === "figures" ? (
          <div className="flex flex-wrap items-center gap-4 text-xs">
            {[
              { label: "stage1.json", path: "/api/v1/stage1" },
              { label: "stage2.json", path: "/api/v1/stage2" },
              { label: "stage3.json", path: "/api/v1/stage3" },
            ].map((item) => (
              <a
                key={item.path}
                href={`${API_BASE}${item.path}`}
                target="_blank"
                rel="noreferrer"
                className="font-mono text-zinc-700 underline decoration-zinc-300 underline-offset-2 hover:text-zinc-950"
              >
                {item.label} ↗
              </a>
            ))}
          </div>
        ) : (
          <div className="flex flex-wrap items-center gap-2 text-xs">
            <button
              type="button"
              onClick={handleDownloadManuscript}
              disabled={!manuscriptMd}
              className="border border-zinc-300 bg-white px-3 py-1 font-medium text-zinc-800 transition hover:bg-zinc-100 disabled:opacity-40"
            >
              {t.figures.downloadMd}
            </button>
            <button
              type="button"
              onClick={() => window.print()}
              disabled={!manuscriptMd}
              className="border border-zinc-900 bg-zinc-900 px-3 py-1 font-medium text-white transition hover:bg-zinc-800 disabled:opacity-40"
            >
              {t.figures.printManuscript}
            </button>
          </div>
        )}
      </div>

      {viewMode === "manuscript" ? (
        manuscriptLoading ? (
          <div className="p-12 text-center font-mono text-xs text-zinc-500">
            Loading {manuscriptFile}…
          </div>
        ) : manuscriptError ? (
          <div className="p-12 text-center text-xs text-rose-700">{manuscriptError}</div>
        ) : (
          <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-12 xl:divide-x xl:divide-y-0">
            {/* Sticky Section Outline */}
            <aside className="bg-[#FAFAFA] p-6 xl:col-span-3">
              <div className="xl:sticky xl:top-16">
                <p className="font-mono text-xs font-medium text-zinc-500">IMRaD Outline</p>
                <nav className="mt-3 space-y-1">
                  {tocSections.map((sec) => (
                    <a
                      key={sec.id}
                      href={`#${sec.id}`}
                      className="block border-l-2 border-transparent py-1 pl-3 text-xs text-zinc-600 transition hover:border-zinc-900 hover:text-zinc-950"
                    >
                      {sec.text}
                    </a>
                  ))}
                </nav>
                <div className="mt-6 border-t border-zinc-200 pt-4 font-mono text-xs text-zinc-500">
                  <p>{manuscriptFile}</p>
                  <p className="mt-1 tabular-nums">
                    {(manuscriptMd?.split(/\s+/).filter(Boolean).length ?? 0).toLocaleString()} words
                  </p>
                </div>
              </div>
            </aside>

            {/* Clean Pure-React Manuscript Body */}
            <article className="max-w-4xl space-y-4 px-6 py-8 sm:px-10 xl:col-span-9">
              {parsedBlocks.map((block, idx) => {
                if (block.type === "h1") {
                  return (
                    <h1 key={idx} className="text-xl font-semibold leading-snug tracking-tight text-zinc-950">
                      {renderInlineMarkdown(block.text)}
                    </h1>
                  );
                }
                if (block.type === "h2") {
                  return (
                    <h2
                      key={idx}
                      id={block.id}
                      className="scroll-mt-16 border-b border-zinc-200 pb-1.5 pt-4 text-base font-semibold text-zinc-950"
                    >
                      {renderInlineMarkdown(block.text)}
                    </h2>
                  );
                }
                if (block.type === "h3") {
                  return (
                    <h3 key={idx} className="pt-2 text-sm font-semibold text-zinc-900">
                      {renderInlineMarkdown(block.text)}
                    </h3>
                  );
                }
                if (block.type === "hr") {
                  return <hr key={idx} className="my-4 border-zinc-200" />;
                }
                if (block.type === "quote") {
                  return (
                    <blockquote
                      key={idx}
                      className="border-l-2 border-zinc-400 bg-[#FAFAFA] px-4 py-2.5 text-xs leading-relaxed text-zinc-700"
                    >
                      {renderInlineMarkdown(block.text)}
                    </blockquote>
                  );
                }
                if (block.type === "ul") {
                  return (
                    <ul key={idx} className="list-disc space-y-1.5 pl-5 text-sm leading-relaxed text-zinc-700">
                      {block.items.map((item, li) => (
                        <li key={li}>{renderInlineMarkdown(item)}</li>
                      ))}
                    </ul>
                  );
                }
                if (block.type === "ol") {
                  return (
                    <ol key={idx} className="list-decimal space-y-1.5 pl-5 text-sm leading-relaxed text-zinc-700">
                      {block.items.map((item, li) => (
                        <li key={li}>{renderInlineMarkdown(item)}</li>
                      ))}
                    </ol>
                  );
                }
                if (block.type === "table") {
                  return (
                    <div key={idx} className="my-4 overflow-x-auto border border-zinc-200">
                      <table className="w-full text-left text-xs">
                        <thead className="border-b border-zinc-200 bg-[#FAFAFA] font-medium text-zinc-600">
                          <tr>
                            {block.headers.map((h, hi) => (
                              <th key={hi} className="whitespace-nowrap px-3 py-2">
                                {renderInlineMarkdown(h)}
                              </th>
                            ))}
                          </tr>
                        </thead>
                        <tbody className="divide-y divide-zinc-200 text-zinc-700 tabular-nums">
                          {block.rows.map((row, ri) => (
                            <tr key={ri} className="hover:bg-zinc-50">
                              {row.map((cell, ci) => (
                                <td key={ci} className="px-3 py-2 align-top">
                                  {renderInlineMarkdown(cell)}
                                </td>
                              ))}
                            </tr>
                          ))}
                        </tbody>
                      </table>
                    </div>
                  );
                }
                return (
                  <p key={idx} className="text-sm leading-relaxed text-zinc-700">
                    {renderInlineMarkdown(block.text)}
                  </p>
                );
              })}
            </article>
          </div>
        )
      ) : (
        <>
          {/* Hairline-Divided 2-Column Publication Grid */}
          {figures.figures.length === 0 ? (
            <div className="p-12 text-center text-sm text-zinc-500">
              No generated figures found yet. Run{" "}
              <code className="font-mono text-zinc-800">python scripts/generate_publication_figures.py</code>.
            </div>
          ) : (
            <div className="grid grid-cols-1 divide-y divide-zinc-200 2xl:grid-cols-2 2xl:divide-x 2xl:divide-y-0">
              {figures.figures.map((fig, idx) => {
                const meta = FIGURE_CAPTIONS[fig.stem] ?? {
                  label: "Figure",
                  title: fig.stem,
                  caption: "Reproducible figure generated from verified NEPHROGEN artifacts.",
                };
                return (
                  <article
                    key={fig.stem}
                    className={`flex flex-col justify-between p-6 ${idx >= 2 ? "2xl:border-t 2xl:border-zinc-200" : ""}`}
                  >
                    <div>
                      <div className="flex flex-wrap items-baseline justify-between gap-3">
                        <h2 className="text-sm font-semibold text-zinc-950">
                          <span className="mr-2 font-mono text-zinc-500">{meta.label}</span>
                          {meta.title}
                        </h2>
                        <div className="flex shrink-0 items-center gap-3 text-xs">
                          {fig.png_url && (
                            <a
                              href={`${API_BASE}${fig.png_url}`}
                              download={`${fig.stem}.png`}
                              className="font-mono text-zinc-700 underline decoration-zinc-300 underline-offset-2 hover:text-zinc-950"
                            >
                              PNG
                            </a>
                          )}
                          {fig.svg_url && (
                            <a
                              href={`${API_BASE}${fig.svg_url}`}
                              download={`${fig.stem}.svg`}
                              className="font-mono text-zinc-700 underline decoration-zinc-300 underline-offset-2 hover:text-zinc-950"
                            >
                              SVG
                            </a>
                          )}
                        </div>
                      </div>
                      <p className="mt-1.5 text-xs leading-relaxed text-zinc-600">{meta.caption}</p>
                    </div>

                    {fig.png_url && (
                      <button
                        type="button"
                        onClick={() => {
                          setLightboxFig(fig);
                          setZoomed(false);
                        }}
                        className="mt-4 block w-full cursor-zoom-in border border-zinc-200 bg-white p-3 text-left transition hover:border-zinc-400"
                        title="Inspect 300 DPI figure in full screen"
                      >
                        {/* eslint-disable-next-line @next/next/no-img-element */}
                        <img
                          src={`${API_BASE}${fig.png_url}`}
                          alt={`${meta.label}: ${meta.title}`}
                          className="mx-auto max-h-[420px] w-full object-contain"
                        />
                      </button>
                    )}
                  </article>
                );
              })}
            </div>
          )}

          {/* Verified BibTeX & Provenance Citation Panel */}
          <section className="p-6">
            <div className="mb-3 flex flex-wrap items-center justify-between gap-3">
              <div>
                <h2 className="text-sm font-semibold text-zinc-950">{t.figures.citationsTitle}</h2>
                <p className="mt-0.5 text-xs text-zinc-500">{t.figures.citationsSub}</p>
              </div>
              <button
                type="button"
                onClick={handleCopyBibtex}
                className="border border-zinc-300 bg-white px-3 py-1 text-xs font-medium text-zinc-800 transition hover:bg-zinc-100"
              >
                {copiedBib ? t.figures.bibtexCopied : t.figures.copyBibtex}
              </button>
            </div>
            <pre className="overflow-x-auto border border-zinc-200 bg-[#FAFAFA] p-4 font-mono text-xs leading-relaxed text-zinc-800">
              {VERIFIED_BIBTEX}
            </pre>
          </section>
        </>
      )}

      {/* Full-Screen Publication Lightbox Modal */}
      {lightboxFig && lightboxMeta && lightboxFig.png_url && (
        <div
          className="fixed inset-0 z-50 flex flex-col bg-zinc-950/80 p-4 sm:p-8"
          onClick={() => {
            setLightboxFig(null);
            setZoomed(false);
          }}
          role="dialog"
          aria-modal="true"
          aria-label={lightboxMeta.title}
        >
          <div
            className="mx-auto flex max-h-full w-full max-w-6xl flex-col overflow-hidden border border-zinc-300 bg-white"
            onClick={(e) => e.stopPropagation()}
          >
            <div className="flex flex-wrap items-center justify-between gap-3 border-b border-zinc-200 bg-[#FAFAFA] px-5 py-3">
              <div className="min-w-0">
                <h3 className="truncate text-sm font-semibold text-zinc-950">
                  <span className="mr-2 font-mono text-zinc-500">{lightboxMeta.label}</span>
                  {lightboxMeta.title}
                </h3>
              </div>
              <div className="flex shrink-0 items-center gap-3 text-xs">
                <button
                  type="button"
                  onClick={() => setZoomed((z) => !z)}
                  className="border border-zinc-300 bg-white px-2.5 py-1 font-mono text-zinc-700 hover:bg-zinc-100"
                >
                  {zoomed ? t.figures.fitView : t.figures.zoom100}
                </button>
                <a
                  href={`${API_BASE}${lightboxFig.png_url}`}
                  download={`${lightboxFig.stem}.png`}
                  className="font-mono text-zinc-700 underline decoration-zinc-300 underline-offset-2 hover:text-zinc-950"
                >
                  PNG
                </a>
                {lightboxFig.svg_url && (
                  <a
                    href={`${API_BASE}${lightboxFig.svg_url}`}
                    download={`${lightboxFig.stem}.svg`}
                    className="font-mono text-zinc-700 underline decoration-zinc-300 underline-offset-2 hover:text-zinc-950"
                  >
                    SVG
                  </a>
                )}
                <button
                  type="button"
                  onClick={() => {
                    setLightboxFig(null);
                    setZoomed(false);
                  }}
                  className="border border-zinc-300 bg-white px-2 py-1 font-mono text-zinc-600 hover:bg-zinc-100 hover:text-zinc-950"
                >
                  ESC
                </button>
              </div>
            </div>

            <div className="flex-1 overflow-auto bg-white p-6">
              {/* eslint-disable-next-line @next/next/no-img-element */}
              <img
                src={`${API_BASE}${lightboxFig.png_url}`}
                alt={lightboxMeta.title}
                onClick={() => setZoomed((z) => !z)}
                className={
                  zoomed
                    ? "mx-auto w-auto max-w-none cursor-zoom-out"
                    : "mx-auto max-h-[70vh] w-auto max-w-full cursor-zoom-in object-contain"
                }
              />
            </div>

            <div className="border-t border-zinc-200 bg-[#FAFAFA] px-5 py-3 text-xs leading-relaxed text-zinc-600">
              {lightboxMeta.caption}
            </div>
          </div>
        </div>
      )}
    </div>
  );
}
