"use client";

import { useMemo } from "react";
import { PlotlyChart } from "@/components/PlotlyChart";
import { useI18n } from "@/lib/i18n";
import type { Stage3Response } from "@/types/research";

export function CrossCompartmentTab({ stage3 }: { stage3: Stage3Response }) {
  const { t } = useI18n();
  const h31 = stage3.h3_1_cross_compartment_concordance_gse98320;
  const h33 = stage3.h3_3_cross_compartment_predictive_ablation;

  const heatmapData = useMemo(() => {
    const allPairs = [...h31.top_15_pairs, ...h31.directional_scores_summary];
    const pbmcNames = Array.from(new Set(allPairs.map((p) => p.pbmc_program))).sort();
    const graftNames = Array.from(new Set(allPairs.map((p) => p.intragraft_axis))).sort();
    const lookup = new Map<string, number>();
    for (const p of allPairs) {
      lookup.set(`${p.pbmc_program}__${p.intragraft_axis}`, p.spearman_rho);
    }
    const z = pbmcNames.map((pn) =>
      graftNames.map((gn) => {
        const val = lookup.get(`${pn}__${gn}`);
        return val !== undefined ? val : null;
      })
    );
    return [
      {
        type: "heatmap",
        x: graftNames,
        y: pbmcNames,
        z,
        zmin: -1,
        zmax: 1,
        colorscale: "RdBu",
        reversescale: true,
        colorbar: { title: "Spearman ρ", thickness: 12 },
      },
    ];
  }, [h31]);

  const compartmentBar = useMemo(() => {
    const abmr = h33.abmr_vs_rest;
    const anyRej = h33.any_rejection_vs_no_rejection;
    const categories = [
      "Biopsy: Kidney (9)",
      "Biopsy: PBMC (8)",
      "Blood CV: PBMC (8)",
      "Blood CV: Kidney (9)",
      "Blood CV: Random",
    ];
    return [
      {
        type: "bar",
        name: "ABMR (GSE129166)",
        x: categories,
        y: [
          abmr.kidney_priors_trained_on_tissue.external_cohorts.GSE129166_BIOPSY?.auroc.estimate ?? 0,
          abmr.pbmc_priors_trained_on_tissue.external_cohorts.GSE129166_BIOPSY?.auroc.estimate ?? 0,
          abmr.in_compartment_blood_cv_gse129166.pbmc_priors_cv.auroc.estimate,
          abmr.in_compartment_blood_cv_gse129166.kidney_priors_cv.auroc.estimate,
          abmr.in_compartment_blood_cv_gse129166.random_control_cv.auroc.estimate,
        ],
        marker: { color: "#a1a1aa" },
      },
      {
        type: "bar",
        name: "Any Rejection (GSE129166)",
        x: categories,
        y: [
          anyRej.kidney_priors_trained_on_tissue.external_cohorts.GSE129166_BIOPSY?.auroc.estimate ?? 0,
          anyRej.pbmc_priors_trained_on_tissue.external_cohorts.GSE129166_BIOPSY?.auroc.estimate ?? 0,
          anyRej.in_compartment_blood_cv_gse129166.pbmc_priors_cv.auroc.estimate,
          anyRej.in_compartment_blood_cv_gse129166.kidney_priors_cv.auroc.estimate,
          anyRej.in_compartment_blood_cv_gse129166.random_control_cv.auroc.estimate,
        ],
        marker: { color: "#1d4ed8" },
      },
    ];
  }, [h33]);

  return (
    <div className="divide-y divide-zinc-200">
      {/* Flat 3-Column Stat Ledger */}
      <div className="grid grid-cols-1 divide-y divide-zinc-200 md:grid-cols-3 md:divide-x md:divide-y-0">
        <div className="px-6 py-5">
          <p className="text-xs text-zinc-500">{t.h3.immuneAxis}</p>
          <p className="mt-1.5 font-mono text-2xl font-semibold text-zinc-950 tabular-nums">
            mean |ρ| = {h31.mean_abs_rho_with_intragraft_immune_axes.toFixed(3)}
          </p>
          <p className="mt-1 text-xs text-zinc-500">
            Peak ρ = +{h31.max_abs_rho_with_intragraft_immune_axes.toFixed(3)} (PBMC T_CD8 ↔ Intragraft T_CD8)
          </p>
        </div>

        <div className="px-6 py-5">
          <p className="text-xs text-zinc-500">{t.h3.parenchymalAxis}</p>
          <p className="mt-1.5 font-mono text-2xl font-semibold text-rose-700 tabular-nums">
            mean |ρ| = {h31.mean_abs_rho_with_parenchymal_stromal_axes.toFixed(3)}
          </p>
          <p className="mt-1 text-xs text-zinc-500">
            PTRI (ρ = −0.013) &amp; BPAR (ρ = +0.036)
          </p>
        </div>

        <div className="px-6 py-5">
          <p className="text-xs text-zinc-500">{t.h3.tissueVsBlood}</p>
          <p className="mt-1.5 font-mono text-2xl font-semibold text-zinc-950 tabular-nums">
            0.9214 <span className="text-sm font-normal text-zinc-400">vs 0.6468</span>
          </p>
          <p className="mt-1 text-xs text-zinc-500">
            GSE129166 Any Rejection (9 kidney programs)
          </p>
        </div>
      </div>

      {/* Heatmap Section */}
      <section className="p-6">
        <div className="mb-3 flex flex-wrap items-baseline justify-between gap-2">
          <div>
            <h2 className="text-sm font-semibold text-zinc-950">{t.h3.heatmapTitle}</h2>
            <p className="mt-0.5 text-xs text-zinc-500">{t.h3.heatmapSub}</p>
          </div>
          <span className="inline-flex items-center gap-1.5 text-xs font-medium text-emerald-800">
            <span className="h-1.5 w-1.5 rounded-full bg-emerald-600" />
            {t.h3.confirmed}
          </span>
        </div>
        <PlotlyChart
          height={420}
          data={heatmapData}
          layout={{
            margin: { t: 16, r: 24, b: 118, l: 215 },
            xaxis: { tickangle: -30 },
          }}
        />
      </section>

      {/* Hairline-Divided Bottom Split */}
      <div className="grid grid-cols-1 divide-y divide-zinc-200 xl:grid-cols-2 xl:divide-x xl:divide-y-0">
        <section className="p-6">
          <h3 className="text-sm font-semibold text-zinc-950">{t.h3.discrimTitle}</h3>
          <p className="mb-3 mt-1 text-xs text-zinc-500">{t.h3.discrimSub}</p>
          <PlotlyChart
            height={355}
            data={compartmentBar}
            layout={{
              barmode: "group",
              margin: { t: 24, r: 20, b: 90, l: 55 },
              xaxis: { tickangle: -20, gridcolor: "#f4f4f5" },
              yaxis: { title: "AUROC", range: [0.4, 1.02], gridcolor: "#f4f4f5" },
              legend: { orientation: "h", y: 1.12 },
            }}
          />
        </section>

        <section className="divide-y divide-zinc-200">
          <div className="px-6 py-5">
            <h3 className="text-sm font-semibold text-zinc-950">{t.h3.failTitle}</h3>
            <p className="mt-1 text-xs text-zinc-500">{t.h3.failSub}</p>
          </div>

          <div className="px-6 py-5">
            <h4 className="text-sm font-medium text-zinc-950">
              GSE298312 — PTRI vs Ctrl (Steroid &amp; Erythroid Confounding)
            </h4>
            <p className="mt-2 text-xs leading-relaxed text-zinc-700">
              <span className="font-semibold text-emerald-700">{t.h3.upIn} PTRI:</span>{" "}
              <span className="font-mono">
                {stage3.pbmc_cohorts_audit.GSE298312.ptri_vs_ctrl_signature.top10_up.join(", ")}
              </span>
            </p>
            <p className="mt-1.5 text-xs leading-relaxed text-zinc-700">
              <span className="font-semibold text-rose-700">{t.h3.downIn} PTRI:</span>{" "}
              <span className="font-mono">
                {stage3.pbmc_cohorts_audit.GSE298312.ptri_vs_ctrl_signature.top10_down.join(", ")}
              </span>
            </p>
            <p className="mt-2 text-xs text-zinc-500">
              FKBP5 / TSC22D3 / HBB · zero-shot GSE129166 Blood AUROC = 0.43–0.54.
            </p>
          </div>

          <div className="px-6 py-5">
            <h4 className="text-sm font-medium text-zinc-950">
              GSE224445 — BPAR vs STA Within Bead0+Bead2 (Peripheral T-Cell Trafficking)
            </h4>
            <p className="mt-2 text-xs leading-relaxed text-zinc-700">
              <span className="font-semibold text-emerald-700">{t.h3.upIn} BPAR:</span>{" "}
              <span className="font-mono">
                {stage3.pbmc_cohorts_audit.GSE224445.bpar_vs_sta_within_cartridge_signature.top10_up.join(", ")}
              </span>
            </p>
            <p className="mt-1.5 text-xs leading-relaxed text-zinc-700">
              <span className="font-semibold text-rose-700">{t.h3.downIn} BPAR:</span>{" "}
              <span className="font-mono">
                {stage3.pbmc_cohorts_audit.GSE224445.bpar_vs_sta_within_cartridge_signature.top10_down.join(", ")}
              </span>
            </p>
            <p className="mt-2 text-xs text-zinc-500">
              Peripheral lymphopenia (CD3D, CD3E, LCK, IL7R reduced in blood) inverts against intragraft T-cell
              infiltration (ρ = −0.544).
            </p>
          </div>
        </section>
      </div>
    </div>
  );
}
