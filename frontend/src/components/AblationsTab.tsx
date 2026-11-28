"use client";

import { useCallback, useMemo, useState } from "react";
import { PlotlyChart } from "@/components/PlotlyChart";
import { useI18n } from "@/lib/i18n";
import { useWorkspace } from "@/lib/workspace";
import type { BiopsyAtlasResponse, Stage1Response, Stage2Response } from "@/types/research";

export function AblationsTab({
  stage1,
  stage2,
  atlas,
}: {
  stage1: Stage1Response;
  stage2: Stage2Response;
  atlas: BiopsyAtlasResponse;
}) {
  const { t } = useI18n();
  const { notify } = useWorkspace();
  const [endpoint, setEndpoint] = useState<"abmr_vs_rest" | "any_rejection_vs_no_rejection">("abmr_vs_rest");
  const [modelKind, setModelKind] = useState<"l2_logistic" | "hgb">("l2_logistic");
  const [simProgram, setSimProgram] = useState<string>("nk_innate_fcgr3a");
  const [simCutoff, setSimCutoff] = useState<number>(0.5);

  const s1Runs = stage1.endpoints[endpoint] ?? [];
  const s2Block = stage2.ablation_benchmarks[endpoint]?.[modelKind];

  const handleExportBootstrapCsv = useCallback(() => {
    if (!s2Block) return;
    const headers = [
      "endpoint",
      "model",
      "comparison",
      "delta_auroc",
      "delta_auroc_ci95_low",
      "delta_auroc_ci95_high",
      "delta_auroc_p_value",
      "delta_brier",
      "delta_brier_ci95_low",
      "delta_brier_ci95_high",
      "delta_brier_p_value",
    ];
    const rows = Object.entries(s2Block.paired_bootstrap_tests).map(([name, test]) =>
      [
        endpoint,
        modelKind,
        `"${name.replace(/"/g, '""')}"`,
        test.delta_auroc.toFixed(6),
        test.delta_auroc_ci95[0].toFixed(6),
        test.delta_auroc_ci95[1].toFixed(6),
        test.delta_auroc_p_value.toFixed(6),
        test.delta_brier.toFixed(6),
        test.delta_brier_ci95[0].toFixed(6),
        test.delta_brier_ci95[1].toFixed(6),
        test.delta_brier_p_value.toFixed(6),
      ].join(",")
    );
    const filename = `nephrogen_bootstrap_${endpoint}_${modelKind}.csv`;
    const blob = new Blob([[headers.join(","), ...rows].join("\n")], { type: "text/csv;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    a.click();
    URL.revokeObjectURL(url);
    notify(`Exported ${filename}`);
  }, [s2Block, endpoint, modelKind, notify]);

  const shiftScatter = useMemo(() => {
    return [
      {
        type: "scatter",
        mode: "markers+text",
        textposition: "top center",
        textfont: { size: 11, color: "#27272a" },
        x: s1Runs.map((r) => r.external_cohorts.GSE129166_BIOPSY?.auroc.estimate ?? 0),
        y: s1Runs.map((r) => r.external_cohorts.GSE129166_BIOPSY?.brier_score ?? 0),
        text: s1Runs.map(
          (r) => `${r.model_family} (${r.normalization_mode === "train_gene_zscore" ? "raw-z" : "sample-z"})`
        ),
        marker: {
          size: 13,
          line: { width: 1.5, color: "#ffffff" },
          color: s1Runs.map((r) =>
            (r.external_cohorts.GSE129166_BIOPSY?.brier_score ?? 1) < 0.16 ? "#047857" : "#be123c"
          ),
        },
      },
    ];
  }, [s1Runs]);

  const ablationBar = useMemo(() => {
    if (!s2Block) return [];
    const labels = [
      "A: Bulk-Only",
      "B: Cellular-Only (18)",
      "C: Integrated (Bulk+18)",
      "D: Random Ctrl (5 seeds)",
    ];
    const oofAuc = [
      s2Block.A_bulk_only.internal_cv_biopsy_level.auroc.estimate,
      s2Block.B_cellular_prior_only_GSE151671.internal_cv_biopsy_level.auroc.estimate,
      s2Block.C_integrated_bulk_plus_cellular.internal_cv_biopsy_level.auroc.estimate,
      s2Block.D_random_control_5seeds_summary.oof_auroc_mean,
    ];
    const extAuc = [
      s2Block.A_bulk_only.external_cohorts.GSE129166_BIOPSY?.auroc.estimate ?? 0,
      s2Block.B_cellular_prior_only_GSE151671.external_cohorts.GSE129166_BIOPSY?.auroc.estimate ?? 0,
      s2Block.C_integrated_bulk_plus_cellular.external_cohorts.GSE129166_BIOPSY?.auroc.estimate ?? 0,
      s2Block.D_random_control_5seeds_summary.ext_biopsy_auroc_mean,
    ];
    return [
      { type: "bar", name: "Internal CV (GSE98320, n=1,208)", x: labels, y: oofAuc, marker: { color: "#a1a1aa" } },
      { type: "bar", name: "External Biopsy (GSE129166, n=95)", x: labels, y: extAuc, marker: { color: "#1d4ed8" } },
    ];
  }, [s2Block]);

  // Extract real BK confounder & conformal ambiguity metrics for the selected endpoint & model arm
  const stressAudit = useMemo(() => {
    const bulk = s2Block?.A_bulk_only;
    const cellular = s2Block?.B_cellular_prior_only_GSE151671;
    const integrated = s2Block?.C_integrated_bulk_plus_cellular;
    const matchingS1 = s1Runs.find(
      (r) =>
        (modelKind === "hgb" && r.model_family.toLowerCase().includes("hist")) ||
        (modelKind === "l2_logistic" && r.model_family.toLowerCase().includes("l2"))
    );
    return {
      bkS1Fpr: matchingS1?.bk_confounder_oof?.false_positive_rate_at_0_5 ?? null,
      bkS1Count: matchingS1?.bk_confounder_oof?.n_bk_samples ?? 37,
      bkCellFpr: cellular?.bk_false_positive_rate ?? null,
      concordantAmb: bulk?.discordance_stratified_oof?.concordant?.conformal_ambiguous_rate ?? null,
      discordantAmb: bulk?.discordance_stratified_oof?.discordant?.conformal_ambiguous_rate ?? null,
      extCellBrier: cellular?.external_cohorts.GSE129166_BIOPSY?.brier_score ?? null,
      extBulkBrier: bulk?.external_cohorts.GSE129166_BIOPSY?.brier_score ?? null,
      extIntBrier: integrated?.external_cohorts.GSE129166_BIOPSY?.brier_score ?? null,
    };
  }, [s1Runs, s2Block, modelKind]);

  // Live Operating-Point & BKV Confounder Threshold Simulator over all 1,208 real GSE98320 biopsies
  const cutoffEval = useMemo(() => {
    const evalAt = (thr: number) => {
      let tp = 0;
      let fp = 0;
      let tn = 0;
      let fn = 0;
      let nomoaPosTotal = 0;
      let nomoaPosHit = 0;
      let bkTotal = 0;
      let bkFp = 0;

      for (const b of atlas.biopsies) {
        const val = b.programs[simProgram] ?? 0;
        const predPos = val >= thr;
        const isPos =
          endpoint === "abmr_vs_rest"
            ? b.d96 === "ABMR" || b.d96 === "Mixed"
            : b.d96 === "ABMR" ||
              b.d96 === "TCMR" ||
              b.d96 === "Mixed" ||
              b.d96 === "Bord." ||
              b.d96 === "ABMRsusp";

        if (isPos && predPos) tp++;
        else if (!isPos && predPos) fp++;
        else if (!isPos && !predPos) tn++;
        else fn++;

        if (b.d96 === "NOMOA" && b.archetype_cluster !== 1) {
          nomoaPosTotal++;
          if (predPos) nomoaPosHit++;
        }
        if (b.is_bk || b.d96 === "BK") {
          bkTotal++;
          if (predPos) bkFp++;
        }
      }

      const sens = tp + fn > 0 ? tp / (tp + fn) : 0;
      const spec = tn + fp > 0 ? tn / (tn + fp) : 0;
      const ppv = tp + fp > 0 ? tp / (tp + fp) : 0;
      const balAcc = 0.5 * (sens + spec);
      const nomoaCapture = nomoaPosTotal > 0 ? nomoaPosHit / nomoaPosTotal : 0;
      const bkFpr = bkTotal > 0 ? bkFp / bkTotal : 0;
      return { tp, fp, tn, fn, sens, spec, ppv, balAcc, nomoaPosHit, nomoaPosTotal, nomoaCapture, bkFp, bkTotal, bkFpr };
    };

    const grid: number[] = [];
    for (let v = -2.0; v <= 3.001; v += 0.2) grid.push(Number(v.toFixed(1)));
    const curve = grid.map((thr) => ({ thr, ...evalAt(thr) }));
    const active = evalAt(simCutoff);
    return { active, curve };
  }, [atlas.biopsies, simProgram, simCutoff, endpoint]);

  const cutoffTraces = useMemo(
    () => [
      {
        type: "scatter",
        mode: "lines",
        name: "Sensitivity",
        x: cutoffEval.curve.map((c) => c.thr),
        y: cutoffEval.curve.map((c) => c.sens * 100),
        line: { color: "#1d4ed8", width: 2.2 },
      },
      {
        type: "scatter",
        mode: "lines",
        name: "Specificity",
        x: cutoffEval.curve.map((c) => c.thr),
        y: cutoffEval.curve.map((c) => c.spec * 100),
        line: { color: "#09090b", width: 2.0 },
      },
      {
        type: "scatter",
        mode: "lines",
        name: "NOMOA mol+ Capture",
        x: cutoffEval.curve.map((c) => c.thr),
        y: cutoffEval.curve.map((c) => c.nomoaCapture * 100),
        line: { color: "#047857", width: 1.8, dash: "dot" },
      },
      {
        type: "scatter",
        mode: "lines",
        name: "BKV False-Positive Rate",
        x: cutoffEval.curve.map((c) => c.thr),
        y: cutoffEval.curve.map((c) => c.bkFpr * 100),
        line: { color: "#be123c", width: 2.2, dash: "dash" },
      },
    ],
    [cutoffEval.curve]
  );

  return (
    <div className="divide-y divide-zinc-200">
      {/* Inline Segmented Toolbar */}
      <div className="flex flex-wrap items-center justify-between gap-3 bg-[#FAFAFA] px-6 py-2.5">
        <div className="flex flex-wrap items-center gap-3">
          <div className="inline-flex border border-zinc-200 bg-white">
            <button
              type="button"
              onClick={() => setEndpoint("abmr_vs_rest")}
              className={`border-r border-zinc-200 px-3 py-1 text-xs transition ${
                endpoint === "abmr_vs_rest"
                  ? "bg-zinc-900 font-medium text-white"
                  : "text-zinc-600 hover:bg-zinc-100 hover:text-zinc-950"
              }`}
            >
              {t.ablations.endpointA}
            </button>
            <button
              type="button"
              onClick={() => setEndpoint("any_rejection_vs_no_rejection")}
              className={`px-3 py-1 text-xs transition ${
                endpoint === "any_rejection_vs_no_rejection"
                  ? "bg-zinc-900 font-medium text-white"
                  : "text-zinc-600 hover:bg-zinc-100 hover:text-zinc-950"
              }`}
            >
              {t.ablations.endpointB}
            </button>
          </div>

          <div className="inline-flex border border-zinc-200 bg-white">
            <button
              type="button"
              onClick={() => setModelKind("l2_logistic")}
              className={`border-r border-zinc-200 px-3 py-1 text-xs transition ${
                modelKind === "l2_logistic"
                  ? "bg-zinc-900 font-medium text-white"
                  : "text-zinc-600 hover:bg-zinc-100 hover:text-zinc-950"
              }`}
            >
              L2 Logistic
            </button>
            <button
              type="button"
              onClick={() => setModelKind("hgb")}
              className={`px-3 py-1 text-xs transition ${
                modelKind === "hgb"
                  ? "bg-zinc-900 font-medium text-white"
                  : "text-zinc-600 hover:bg-zinc-100 hover:text-zinc-950"
              }`}
            >
              HistGradientBoosting
            </button>
          </div>
        </div>

        <span className="font-mono text-xs text-zinc-500">
          Adversarial shift GPL15207 → GPL570: AUROC 1.0000
        </span>
      </div>

      {/* Real Stress-Test Ledger: BK Confounder & Conformal Ambiguity */}
      <div className="grid grid-cols-1 divide-y divide-zinc-200 md:grid-cols-3 md:divide-x md:divide-y-0">
        <div className="px-6 py-4">
          <p className="text-xs text-zinc-500">{t.ablations.bkFprTitle} (n={stressAudit.bkS1Count})</p>
          <p className="mt-1 font-mono text-lg font-semibold text-zinc-950 tabular-nums">
            {stressAudit.bkS1Fpr !== null ? `${(stressAudit.bkS1Fpr * 100).toFixed(1)}%` : "—"}
            <span className="ml-2 text-xs font-normal text-zinc-500">
              (18-prior: {stressAudit.bkCellFpr !== null ? `${(stressAudit.bkCellFpr * 100).toFixed(1)}%` : "—"})
            </span>
          </p>
          <p className="mt-0.5 text-xs text-zinc-500">{t.ablations.bkFprSub}</p>
        </div>

        <div className="px-6 py-4">
          <p className="text-xs text-zinc-500">{t.ablations.conformalTitle}</p>
          <p className="mt-1 font-mono text-lg font-semibold text-zinc-950 tabular-nums">
            {stressAudit.concordantAmb !== null ? `${(stressAudit.concordantAmb * 100).toFixed(1)}%` : "—"}
            <span className="mx-1.5 text-zinc-300">vs</span>
            <span className="text-rose-700">
              {stressAudit.discordantAmb !== null ? `${(stressAudit.discordantAmb * 100).toFixed(1)}%` : "—"}
            </span>
          </p>
          <p className="mt-0.5 text-xs text-zinc-500">{t.ablations.conformalSub}</p>
        </div>

        <div className="px-6 py-4">
          <p className="text-xs text-zinc-500">{t.ablations.extBrierTitle}</p>
          <p className="mt-1 font-mono text-lg font-semibold text-zinc-950 tabular-nums">
            {stressAudit.extBulkBrier !== null ? stressAudit.extBulkBrier.toFixed(3) : "—"}
            <span className="mx-1.5 text-zinc-400">→</span>
            <span className="text-emerald-700">
              {stressAudit.extCellBrier !== null ? stressAudit.extCellBrier.toFixed(3) : "—"}
            </span>
          </p>
          <p className="mt-0.5 text-xs text-zinc-500">
            {t.ablations.extBrierSub} (Int.: {stressAudit.extIntBrier !== null ? stressAudit.extIntBrier.toFixed(3) : "—"})
          </p>
        </div>
      </div>

      {/* Hairline-Divided Chart Panes */}
      <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-2 xl:divide-x xl:divide-y-0">
        <section className="p-6">
          <h2 className="text-sm font-semibold text-zinc-950">{t.ablations.trapTitle}</h2>
          <p className="mb-3 mt-1 text-xs text-zinc-500">{t.ablations.trapSub}</p>
          <PlotlyChart
            height={355}
            data={shiftScatter}
            layout={{
              xaxis: {
                title: "External Biopsy AUROC (higher is better)",
                range: [0.75, 1.04],
                gridcolor: "#f4f4f5",
              },
              yaxis: {
                title: "External Biopsy Brier Score (lower is better)",
                range: [0, 0.78],
                gridcolor: "#f4f4f5",
              },
            }}
          />
        </section>

        <section className="p-6">
          <h2 className="text-sm font-semibold text-zinc-950">
            {t.ablations.fourArmTitle} ({modelKind})
          </h2>
          <p className="mb-3 mt-1 text-xs text-zinc-500">{t.ablations.fourArmSub}</p>
          <PlotlyChart
            height={355}
            data={ablationBar}
            layout={{
              barmode: "group",
              yaxis: { title: "AUROC", range: [0.45, 1.02], gridcolor: "#f4f4f5" },
              xaxis: { gridcolor: "#f4f4f5" },
              legend: { orientation: "h", y: -0.22 },
            }}
          />
        </section>
      </div>

      {/* Full-Bleed Bootstrap Table */}
      {s2Block && (
        <section>
          <div className="flex flex-wrap items-center justify-between gap-2 border-b border-zinc-200 px-6 py-3">
            <h3 className="text-sm font-semibold text-zinc-950">{t.ablations.bootstrapTitle}</h3>
            <div className="flex items-center gap-3">
              <span className="font-mono text-xs text-zinc-500">
                {endpoint} · {modelKind}
              </span>
              <button
                type="button"
                onClick={handleExportBootstrapCsv}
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
                  <th className="px-6 py-2.5">{t.ablations.colComparison}</th>
                  <th className="px-4 py-2.5 text-right">ΔAUROC (95% CI)</th>
                  <th className="px-4 py-2.5 text-right">p (AUROC)</th>
                  <th className="px-4 py-2.5 text-right">ΔBrier (95% CI)</th>
                  <th className="px-6 py-2.5 text-right">p (Brier)</th>
                </tr>
              </thead>
              <tbody className="divide-y divide-zinc-200 font-mono text-zinc-700 tabular-nums">
                {Object.entries(s2Block.paired_bootstrap_tests).map(([name, t]) => (
                  <tr key={name} className="transition-colors hover:bg-zinc-50">
                    <td className="px-6 py-3 font-sans text-sm font-medium text-zinc-900">{name}</td>
                    <td className="px-4 py-3 text-right">
                      {t.delta_auroc >= 0 ? "+" : ""}
                      {t.delta_auroc.toFixed(4)}{" "}
                      <span className="text-zinc-400">
                        [{t.delta_auroc_ci95[0].toFixed(3)}, {t.delta_auroc_ci95[1].toFixed(3)}]
                      </span>
                    </td>
                    <td
                      className={`px-4 py-3 text-right ${
                        t.delta_auroc_p_value < 0.05 ? "font-semibold text-emerald-700" : "text-zinc-500"
                      }`}
                    >
                      {t.delta_auroc_p_value.toFixed(4)}
                    </td>
                    <td className="px-4 py-3 text-right">
                      {t.delta_brier >= 0 ? "+" : ""}
                      {t.delta_brier.toFixed(4)}{" "}
                      <span className="text-zinc-400">
                        [{t.delta_brier_ci95[0].toFixed(3)}, {t.delta_brier_ci95[1].toFixed(3)}]
                      </span>
                    </td>
                    <td
                      className={`px-6 py-3 text-right ${
                        t.delta_brier_p_value < 0.05 ? "font-semibold text-blue-700" : "text-zinc-500"
                      }`}
                    >
                      {t.delta_brier_p_value.toFixed(4)}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </section>
      )}

      {/* Live Operating-Point & BKV Confounder Threshold Simulator */}
      <section className="p-6">
        <div className="mb-4 flex flex-wrap items-start justify-between gap-4">
          <div>
            <h3 className="text-sm font-semibold text-zinc-950">{t.ablations.cutoffTitle}</h3>
            <p className="mt-0.5 text-xs text-zinc-500">{t.ablations.cutoffSub}</p>
          </div>
          <div className="flex flex-wrap items-center gap-3 text-xs">
            <select
              value={simProgram}
              onChange={(e) => setSimProgram(e.target.value)}
              className="border border-zinc-300 bg-white px-2.5 py-1 font-mono text-xs text-zinc-900 focus:border-zinc-900 focus:outline-none"
            >
              {atlas.cellular_program_names.map((p) => (
                <option key={p} value={p}>
                  {p}
                </option>
              ))}
            </select>
            <label className="flex items-center gap-2 border border-zinc-200 bg-[#FAFAFA] px-3 py-1">
              <span className="text-zinc-600">z ≥</span>
              <input
                type="range"
                min={-2}
                max={3}
                step={0.1}
                value={simCutoff}
                onChange={(e) => setSimCutoff(Number(e.target.value))}
                className="w-28 accent-zinc-900"
              />
              <span className="w-10 text-right font-mono font-semibold text-zinc-950 tabular-nums">
                {simCutoff >= 0 ? "+" : ""}
                {simCutoff.toFixed(1)}
              </span>
            </label>
          </div>
        </div>

        <div className="grid grid-cols-1 gap-6 xl:grid-cols-12">
          <div className="xl:col-span-8">
            <PlotlyChart
              height={310}
              data={cutoffTraces}
              layout={{
                margin: { t: 14, r: 16, b: 48, l: 52 },
                xaxis: { title: `${simProgram} z-score cutoff`, gridcolor: "#f4f4f5", zerolinecolor: "#d4d4d8" },
                yaxis: { title: "Rate (%)", range: [-2, 104], gridcolor: "#f4f4f5" },
                legend: { orientation: "h", y: -0.26, font: { size: 11 } },
                shapes: [
                  {
                    type: "line",
                    x0: simCutoff,
                    x1: simCutoff,
                    y0: 0,
                    y1: 100,
                    line: { color: "#09090b", width: 1.4, dash: "dot" },
                  },
                ],
              }}
            />
          </div>

          <div className="grid grid-cols-2 divide-y divide-zinc-200 border border-zinc-200 sm:grid-cols-2 xl:col-span-4">
            <div className="border-r border-zinc-200 p-3.5">
              <p className="text-xs text-zinc-500">Sensitivity</p>
              <p className="mt-1 font-mono text-xl font-semibold text-blue-800 tabular-nums">
                {(cutoffEval.active.sens * 100).toFixed(1)}%
              </p>
              <p className="mt-0.5 font-mono text-xs text-zinc-400">
                TP={cutoffEval.active.tp} / {cutoffEval.active.tp + cutoffEval.active.fn}
              </p>
            </div>
            <div className="p-3.5">
              <p className="text-xs text-zinc-500">Specificity</p>
              <p className="mt-1 font-mono text-xl font-semibold text-zinc-950 tabular-nums">
                {(cutoffEval.active.spec * 100).toFixed(1)}%
              </p>
              <p className="mt-0.5 font-mono text-xs text-zinc-400">
                TN={cutoffEval.active.tn} / {cutoffEval.active.tn + cutoffEval.active.fp}
              </p>
            </div>
            <div className="border-r border-zinc-200 p-3.5">
              <p className="text-xs text-zinc-500">Balanced Acc. / PPV</p>
              <p className="mt-1 font-mono text-lg font-semibold text-zinc-950 tabular-nums">
                {(cutoffEval.active.balAcc * 100).toFixed(1)}%
                <span className="ml-1.5 text-xs font-normal text-zinc-400">
                  ({(cutoffEval.active.ppv * 100).toFixed(0)}%)
                </span>
              </p>
              <p className="mt-0.5 font-mono text-xs text-zinc-400">{endpoint}</p>
            </div>
            <div className="p-3.5">
              <p className="text-xs text-zinc-500">NOMOA mol+ Capture</p>
              <p className="mt-1 font-mono text-lg font-semibold text-emerald-700 tabular-nums">
                {(cutoffEval.active.nomoaCapture * 100).toFixed(1)}%
              </p>
              <p className="mt-0.5 font-mono text-xs text-zinc-400">
                {cutoffEval.active.nomoaPosHit} / {cutoffEval.active.nomoaPosTotal} subclinical
              </p>
            </div>
            <div className="col-span-2 bg-[#FAFAFA] p-3.5">
              <div className="flex items-baseline justify-between">
                <span className="text-xs font-medium text-zinc-700">BKV Confounder FPR</span>
                <span className="font-mono text-lg font-semibold text-rose-700 tabular-nums">
                  {(cutoffEval.active.bkFpr * 100).toFixed(1)}% ({cutoffEval.active.bkFp}/{cutoffEval.active.bkTotal})
                </span>
              </div>
              <p className="mt-1 text-xs text-zinc-500">
                Try switching between <span className="font-mono text-zinc-800">nk_innate_fcgr3a</span> vs{" "}
                <span className="font-mono text-zinc-800">t_cell_effector</span> to see viral mimicry diverge.
              </p>
            </div>
          </div>
        </div>
      </section>
    </div>
  );
}
