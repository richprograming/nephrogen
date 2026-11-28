"use client";

import { useCallback, useMemo } from "react";
import type { StratumFilter } from "@/components/CommandPalette";
import type { AllResearchData } from "@/lib/api";
import { useI18n } from "@/lib/i18n";
import { useWorkspace } from "@/lib/workspace";

const STRATUM_MAP: Array<{ d96: string; label: string; filter: StratumFilter }> = [
  { d96: "NOMOA", label: "NOMOA (Normal Histology)", filter: "nomoa_subclinical" },
  { d96: "ABMR", label: "Histological ABMR", filter: "abmr_discordant" },
  { d96: "Bord.", label: "Borderline Changes", filter: "borderline" },
  { d96: "TCMR", label: "Histological TCMR", filter: "bk" },
  { d96: "BK", label: "BK Polyomavirus", filter: "bk" },
  { d96: "Mixed", label: "Mixed Rejection", filter: "all" },
];

export function OverviewTab({
  data,
  onJumpToStratum,
}: {
  data: AllResearchData;
  onJumpToStratum: (stratum: StratumFilter) => void;
}) {
  const { t } = useI18n();
  const { notify } = useWorkspace();
  const { registry, stage1, stage2, stage3, atlas } = data;

  const handleExportRegistryCsv = useCallback(() => {
    const esc = (v: string | number | null | undefined) => {
      const s = String(v ?? "");
      return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
    };
    const headers = [
      "dataset_id",
      "compartment",
      "modality",
      "platform_id",
      "geo_sample_count",
      "ingestion_status",
      "primary_doi",
      "source_url",
      "audit_notes",
    ];
    const rows = registry.datasets.map((ds) =>
      [
        ds.dataset_id,
        ds.compartment,
        ds.modality,
        ds.platform_id,
        ds.geo_sample_count,
        ds.ingestion_status,
        ds.primary_doi ?? "",
        ds.source_url,
        ds.audit_notes,
      ]
        .map(esc)
        .join(",")
    );
    const blob = new Blob([[headers.join(","), ...rows].join("\n")], { type: "text/csv;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = "nephrogen_dataset_registry.csv";
    a.click();
    URL.revokeObjectURL(url);
    notify("Exported nephrogen_dataset_registry.csv");
  }, [registry.datasets, notify]);
  const overlap = registry.stage0_audit?.platform_gene_overlaps?.[0];
  const totalBulk =
    stage1.cohort_summary.gse98320_biopsies +
    stage1.cohort_summary.gse129166_biopsies +
    stage1.cohort_summary.gse129166_blood;
  const totalScCells =
    (stage2.scrna_reference_audit.qc_summary.n_cells_after_qc ?? 0) +
    (stage3.pbmc_cohorts_audit.GSE298312.qc_summary.n_cells_after_qc ?? 0) +
    (stage3.pbmc_cohorts_audit.GSE224445.qc_summary.n_cells_demux_qc ?? 0);

  const hypotheses = [
    {
      id: "H0",
      title: t.overview.h0Title,
      status: t.overview.h0Status,
      dotClass: "bg-amber-600",
      statusTextClass: "text-amber-800",
      evidence: t.overview.h0Evidence,
    },
    {
      id: "H1",
      title: t.overview.h1Title,
      status: t.overview.h1Status,
      dotClass: "bg-blue-700",
      statusTextClass: "text-blue-800",
      evidence: t.overview.h1Evidence,
    },
    {
      id: "H2",
      title: t.overview.h2Title,
      status: t.overview.h2Status,
      dotClass: "bg-emerald-700",
      statusTextClass: "text-emerald-800",
      evidence: t.overview.h2Evidence,
    },
    {
      id: "H3",
      title: t.overview.h3Title,
      status: t.overview.h3Status,
      dotClass: "bg-emerald-700",
      statusTextClass: "text-emerald-800",
      evidence: t.overview.h3Evidence,
    },
  ];

  const stratumBreakdown = useMemo(() => {
    return STRATUM_MAP.map((s) => {
      const pts = atlas.biopsies.filter((b) => b.d96 === s.d96);
      const total = pts.length;
      const discordantAny = pts.filter((b) => b.discordance_any_rejection === "discordant").length;
      const discordantAbmr = pts.filter((b) => b.discordance_abmr === "discordant").length;
      const discCount = s.d96 === "ABMR" ? discordantAbmr : discordantAny;
      const discPct = total > 0 ? (discCount / total) * 100 : 0;
      return { ...s, total, discCount, discPct };
    }).filter((row) => row.total > 0);
  }, [atlas.biopsies]);

  return (
    <div className="divide-y divide-zinc-200">
      {/* Flat Hairline Stat Ledger */}
      <section
        aria-label="Study summary"
        className="grid grid-cols-1 divide-y divide-zinc-200 sm:grid-cols-2 sm:divide-y-0 lg:grid-cols-4 lg:divide-x"
      >
        <div className="px-6 py-5">
          <p className="text-xs text-zinc-500">{t.overview.statCohorts}</p>
          <p className="mt-1.5 font-mono text-2xl font-semibold tracking-tight text-zinc-950 tabular-nums">
            5 <span className="text-sm font-normal text-zinc-400">/ 7</span>
          </p>
          <p className="mt-1 text-xs text-zinc-500">{t.overview.statCohortsSub}</p>
        </div>

        <div className="px-6 py-5">
          <p className="text-xs text-zinc-500">{t.overview.statBulk}</p>
          <p className="mt-1.5 font-mono text-2xl font-semibold tracking-tight text-zinc-950 tabular-nums">
            {totalBulk.toLocaleString()}
          </p>
          <p className="mt-1 text-xs text-zinc-500">
            1,303 + 117 · {stage1.cohort_summary.n_common_genes.toLocaleString()} HGNC
          </p>
        </div>

        <div className="px-6 py-5">
          <p className="text-xs text-zinc-500">{t.overview.statCells}</p>
          <p className="mt-1.5 font-mono text-2xl font-semibold tracking-tight text-zinc-950 tabular-nums">
            {totalScCells.toLocaleString()}
          </p>
          <p className="mt-1 text-xs text-zinc-500">7,423 kidney (9) · 47,844 PBMCs</p>
        </div>

        <div className="px-6 py-5">
          <p className="text-xs text-zinc-500">{t.overview.statExtAuc}</p>
          <p className="mt-1.5 font-mono text-2xl font-semibold tracking-tight text-zinc-950 tabular-nums">
            0.969 <span className="text-zinc-300">/</span> 0.921
          </p>
          <p className="mt-1 text-xs text-zinc-500">
            ABMR / Any Rej. · {overlap ? `${(overlap.coverage_of_left * 100).toFixed(1)}%` : "90.9%"}
          </p>
        </div>
      </section>

      {/* Interactive Histology-Molecular Discordance Matrix */}
      <section className="px-6 py-5">
        <div className="mb-3 flex flex-wrap items-baseline justify-between gap-2">
          <div>
            <h2 className="text-sm font-semibold text-zinc-950">
              {t.overview.discordanceTitle} (n = {atlas.biopsies.length.toLocaleString()})
            </h2>
            <p className="mt-0.5 text-xs text-zinc-500">{t.overview.discordanceSub}</p>
          </div>
          <div className="flex items-center gap-4 text-xs text-zinc-500">
            <span className="inline-flex items-center gap-1.5">
              <span className="h-2 w-2 bg-zinc-300" />
              {t.overview.concordant}
            </span>
            <span className="inline-flex items-center gap-1.5">
              <span className="h-2 w-2 bg-rose-700" />
              {t.overview.discordant}
            </span>
          </div>
        </div>

        <div className="grid grid-cols-1 gap-x-8 gap-y-2.5 md:grid-cols-2 lg:grid-cols-3">
          {stratumBreakdown.map((row) => (
            <button
              key={row.d96}
              type="button"
              onClick={() => onJumpToStratum(row.filter)}
              className="group border border-zinc-200 px-3.5 py-2.5 text-left transition hover:border-zinc-400 hover:bg-[#FAFAFA]"
            >
              <div className="flex items-baseline justify-between gap-2 text-xs">
                <span className="font-medium text-zinc-900 group-hover:text-zinc-950">{row.label}</span>
                <span className="font-mono text-zinc-500 tabular-nums">
                  {row.discCount}/{row.total} ({row.discPct.toFixed(1)}%)
                </span>
              </div>
              <div className="mt-2 flex h-1.5 w-full overflow-hidden bg-zinc-200">
                <div
                  className="bg-rose-700 transition-all"
                  style={{ width: `${Math.min(100, row.discPct)}%` }}
                />
              </div>
            </button>
          ))}
        </div>
      </section>

      {/* Asymmetric Split Workbench: Hypotheses Ledger (5 cols) | Provenance Table (7 cols) */}
      <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-12 xl:divide-x xl:divide-y-0">
        <section className="xl:col-span-5">
          <div className="flex items-baseline justify-between border-b border-zinc-200 px-6 py-3.5">
            <h2 className="text-sm font-semibold text-zinc-950">{t.overview.hypothesesTitle}</h2>
            <span className="text-xs text-zinc-500">Stages 1–3</span>
          </div>
          <div className="divide-y divide-zinc-200">
            {hypotheses.map((h) => (
              <div key={h.id} className="px-6 py-4">
                <div className="flex flex-wrap items-center justify-between gap-2">
                  <h3 className="text-sm font-medium text-zinc-950">
                    <span className="mr-2 font-mono text-xs font-semibold text-zinc-500">{h.id}</span>
                    {h.title}
                  </h3>
                  <span className={`inline-flex items-center gap-1.5 text-xs font-medium ${h.statusTextClass}`}>
                    <span className={`h-1.5 w-1.5 rounded-full ${h.dotClass}`} />
                    {h.status}
                  </span>
                </div>
                <p className="mt-2 text-xs leading-relaxed text-zinc-600">{h.evidence}</p>
              </div>
            ))}
          </div>
        </section>

        <section className="min-w-0 xl:col-span-7">
          <div className="flex flex-wrap items-center justify-between gap-2 border-b border-zinc-200 px-6 py-3">
            <h2 className="text-sm font-semibold text-zinc-950">{t.overview.provenanceTitle}</h2>
            <div className="flex items-center gap-3">
              <span className="font-mono text-xs text-zinc-500">
                v{registry.registry_version} · {registry.last_audited_utc.slice(0, 10)}
              </span>
              <button
                type="button"
                onClick={handleExportRegistryCsv}
                className="border border-zinc-300 bg-white px-2.5 py-0.5 text-xs font-medium text-zinc-800 transition hover:bg-zinc-100"
              >
                {t.atlas.exportCsv}
              </button>
            </div>
          </div>
          <div className="overflow-x-auto">
            <table className="w-full text-left text-xs">
              <thead className="border-b border-zinc-200 bg-[#FAFAFA] font-medium text-zinc-500">
                <tr>
                  <th className="px-6 py-2.5">{t.overview.colAccession}</th>
                  <th className="px-3 py-2.5">{t.overview.colPlatform}</th>
                  <th className="px-3 py-2.5 text-right">GSMs</th>
                  <th className="px-3 py-2.5">{t.overview.colState}</th>
                  <th className="px-6 py-2.5">{t.overview.colAudit}</th>
                </tr>
              </thead>
              <tbody className="divide-y divide-zinc-200 text-zinc-700">
                {registry.datasets.map((ds) => {
                  const active =
                    ds.ingestion_status === "PREPROCESSED" || ds.ingestion_status === "DOWNLOADED_RAW";
                  return (
                    <tr key={ds.dataset_id} className="align-top transition-colors hover:bg-zinc-50">
                      <td className="whitespace-nowrap px-6 py-3 font-mono font-semibold text-zinc-950">
                        <a
                          href={ds.source_url}
                          target="_blank"
                          rel="noreferrer"
                          className="underline decoration-zinc-300 underline-offset-2 hover:decoration-zinc-900"
                        >
                          {ds.dataset_id}
                        </a>
                        <div className="mt-0.5 font-sans font-normal text-zinc-500">{ds.compartment}</div>
                      </td>
                      <td className="px-3 py-3">
                        <div className="font-medium text-zinc-800">{ds.modality}</div>
                        <div className="mt-0.5 font-mono text-zinc-500">{ds.platform_id}</div>
                      </td>
                      <td className="whitespace-nowrap px-3 py-3 text-right font-mono text-zinc-900 tabular-nums">
                        {ds.geo_sample_count.toLocaleString()}
                      </td>
                      <td className="whitespace-nowrap px-3 py-3">
                        <span className="inline-flex items-center gap-1.5 text-zinc-700">
                          <span
                            className={`h-1.5 w-1.5 rounded-full ${active ? "bg-emerald-600" : "bg-zinc-400"}`}
                          />
                          {active ? t.overview.stateActive : t.overview.stateAudited}
                        </span>
                      </td>
                      <td className="px-6 py-3 leading-relaxed text-zinc-600">
                        <p>{ds.audit_notes}</p>
                        {ds.primary_doi && (
                          <p className="mt-1 font-mono text-zinc-400">DOI: {ds.primary_doi}</p>
                        )}
                      </td>
                    </tr>
                  );
                })}
              </tbody>
            </table>
          </div>
        </section>
      </div>
    </div>
  );
}
