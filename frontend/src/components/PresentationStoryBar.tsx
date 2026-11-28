"use client";

import { useEffect } from "react";
import { type Locale, useI18n } from "@/lib/i18n";

export interface StoryChapter {
  id: number;
  title: Record<Locale, string>;
  narrative: Record<Locale, string>;
  metric: string;
}

export const STORY_CHAPTERS: StoryChapter[] = [
  {
    id: 0,
    title: {
      en: "1. Multi-Cohort Architecture & Zero-Fabrication Audit",
      pt: "1. Arquitetura Multi-Coorte e Auditoria Sem Dados Sintéticos",
      es: "1. Arquitectura Multi-Cohorte y Auditoría Sin Datos Sintéticos",
    },
    narrative: {
      en: "NEPHROGEN harmonizes 5 public NCBI GEO cohorts (1,420 bulk transcriptomes + 55,267 post-QC single cells) across 17,115 unambiguous HGNC genes, auditing cohort provenance and confounding before modeling.",
      pt: "O NEPHROGEN harmoniza 5 coortes públicas do NCBI GEO (1.420 transcriptomas bulk + 55.267 células únicas pós-QC) em 17.115 genes HGNC inequívocos, auditando proveniência e confounders antes da modelagem.",
      es: "NEPHROGEN armoniza 5 cohortes públicas de NCBI GEO (1.420 transcriptomas bulk + 55.267 células únicas post-QC) en 17.115 genes HGNC inequívocos, auditando procedencia y confusores antes del modelado.",
    },
    metric: "5 GEO · 1,420 bulk · 55,267 cells",
  },
  {
    id: 1,
    title: {
      en: "2. Silent Subclinical Rejection in Normal Histology (NOMOA)",
      pt: "2. Rejeição Subclínica Silenciosa em Histologia Normal (NOMOA)",
      es: "2. Rechazo Subclínico Silencioso en Histología Normal (NOMOA)",
    },
    narrative: {
      en: "Notice this real NOMOA biopsy: Banff scores look normal (g=0, ptc=0), yet single-cell deconvolution reveals massive FcγRIII+ NK & activated endothelium activation (r = +0.859, q < 0.0001). Try switching to 3D Manifold above.",
      pt: "Observe esta biópsia NOMOA real: os escores Banff parecem normais (g=0, ptc=0), mas a deconvolução single-cell expõe forte ativação de NK FcγRIII+ e endotélio ativado (r = +0,859, q < 0,0001). Experimente o modo Espaço 3D acima.",
      es: "Observa esta biopsia NOMOA real: los puntajes Banff parecen normales (g=0, ptc=0), pero la deconvolución single-cell revela fuerte activación de NK FcγRIII+ y endotelio activado (r = +0,859, q < 0,0001).",
    },
    metric: "NOMOA+ r = +0.859 · q < 1e-4",
  },
  {
    id: 2,
    title: {
      en: "3. Multi-Axis Pathway Heatmap & Genome-Wide Mirror Signal",
      pt: "3. Heatmap Multi-Eixo e Sinal Espelhado em 17.115 Genes",
      es: "3. Heatmap Multi-Eje y Señal Espejo en 17.115 Genes",
    },
    narrative: {
      en: "Across all 17,115 genes, IFN-γ/microvascular genes (CXCL11, CXCL9, CXCL10, GBP5, PLA1A) light up in NOMOA+ and Concordant ABMR, vanish in Hist-ABMR/Mol-NR, and disappear in peripheral blood (where FKBP5 steroid confounding dominates).",
      pt: "Nos 17.115 genes, o módulo IFN-γ/microvascular (CXCL11, CXCL9, CXCL10, GBP5, PLA1A) acende em NOMOA+ e ABMR Concordante, apaga em Hist-ABMR/Mol-NR e desaparece no sangue periférico (onde predomina confusão por corticoide FKBP5).",
      es: "En los 17.115 genes, el módulo IFN-γ/microvascular (CXCL11, CXCL9, CXCL10, GBP5, PLA1A) se activa en NOMOA+ y ABMR Concordante, se apaga en Hist-ABMR/Mol-NR y desaparece en sangre periférica.",
    },
    metric: "5-gene panel: 0.960 Biopsy vs 0.535 Blood",
  },
  {
    id: 3,
    title: {
      en: "4. The Cross-Platform Calibration Trap (GPL15207 → GPL570)",
      pt: "4. A Armadilha de Calibração Entre Plataformas (GPL15207 → GPL570)",
      es: "4. La Trampa de Calibración Entre Plataformas (GPL15207 → GPL570)",
    },
    narrative: {
      en: "External linear models achieve 0.986 AUROC yet collapse catastrophically in probability calibration (Brier 0.685). Tree-based HistGradientBoosting preserves Brier 0.084, while 18 cellular priors crush matched random gene controls (p < 0.001).",
      pt: "Modelos lineares externos atingem 0,986 de AUROC mas colapsam na calibração probabilística (Brier 0,685). HistGradientBoosting mantém Brier 0,084, e 18 priors celulares superam controles aleatórios pareados (p < 0,001).",
      es: "Los modelos lineales externos alcanzan 0,986 de AUROC pero colapsan en calibración probabilística (Brier 0,685). HistGradientBoosting mantiene Brier 0,084 y 18 priors celulares superan controles aleatorios (p < 0,001).",
    },
    metric: "Brier 0.685 → 0.084 · p < 0.001",
  },
  {
    id: 4,
    title: {
      en: "5. Cross-Compartment Limits: PBMC Blood vs. Kidney Graft (H3)",
      pt: "5. Limites Entre Compartimentos: Sangue PBMC vs. Enxerto Renal (H3)",
      es: "5. Límites Inter-Compartimento: Sangre PBMC vs. Injerto Renal (H3)",
    },
    narrative: {
      en: "PBMC immune programs track intragraft immune axes strongly (mean |ρ| = 0.687, peak 0.978), but fibrotic axes show null concordance (ρ = −0.013) and blood ABMR discrimination equals random chance (0.559 vs 0.921 in biopsy).",
      pt: "Programas imunes de PBMC acompanham os eixos imunes intra-enxerto (média |ρ| = 0,687, pico 0,978), mas eixos fibróticos têm concordância nula (ρ = −0,013) e ABMR no sangue equivale ao acaso (0,559 vs 0,921 na biópsia).",
      es: "Los programas inmunes de PBMC siguen los ejes inmunes intragraft (media |ρ| = 0,687, pico 0,978), pero la fibrosis muestra concordancia nula (ρ = −0,013) y ABMR en sangre equivale al azar (0,559 vs 0,921 en biopsia).",
    },
    metric: "Immune |ρ| = 0.687 · Fibrosis ρ = −0.013",
  },
];

export function PresentationStoryBar({
  step,
  onStepChange,
  onClose,
}: {
  step: number;
  onStepChange: (nextStep: number) => void;
  onClose: () => void;
}) {
  const { locale, t } = useI18n();
  const chapter = STORY_CHAPTERS[step] ?? STORY_CHAPTERS[0];

  useEffect(() => {
    const onKeyDown = (e: KeyboardEvent) => {
      if (e.key === "Escape") onClose();
    };
    window.addEventListener("keydown", onKeyDown);
    return () => window.removeEventListener("keydown", onKeyDown);
  }, [onClose]);

  return (
    <div className="sticky bottom-0 z-30 border-t-2 border-zinc-950 bg-white px-6 py-4">
      <div className="mx-auto flex max-w-[1440px] flex-wrap items-center justify-between gap-4">
        <div className="min-w-0 flex-1">
          <div className="flex flex-wrap items-center gap-3">
            <span className="font-mono text-xs font-semibold text-zinc-500">
              {step + 1} / {STORY_CHAPTERS.length}
            </span>
            <h2 className="text-sm font-semibold text-zinc-950">{chapter.title[locale]}</h2>
            <span className="font-mono text-xs text-blue-800">{chapter.metric}</span>
          </div>
          <p className="mt-1 max-w-4xl text-xs leading-relaxed text-zinc-600">
            {chapter.narrative[locale]}
          </p>
        </div>

        <div className="flex shrink-0 items-center gap-2">
          <div className="hidden items-center gap-1 sm:flex">
            {STORY_CHAPTERS.map((ch) => (
              <button
                key={ch.id}
                type="button"
                onClick={() => onStepChange(ch.id)}
                className={`h-6 w-6 border font-mono text-xs transition ${
                  ch.id === step
                    ? "border-zinc-950 bg-zinc-950 font-semibold text-white"
                    : "border-zinc-200 bg-white text-zinc-600 hover:border-zinc-400"
                }`}
              >
                {ch.id + 1}
              </button>
            ))}
          </div>

          <button
            type="button"
            disabled={step === 0}
            onClick={() => onStepChange(Math.max(0, step - 1))}
            className="border border-zinc-300 bg-white px-3 py-1 text-xs font-medium text-zinc-800 hover:bg-zinc-100 disabled:opacity-40"
          >
            ←
          </button>
          <button
            type="button"
            disabled={step === STORY_CHAPTERS.length - 1}
            onClick={() => onStepChange(Math.min(STORY_CHAPTERS.length - 1, step + 1))}
            className="border border-zinc-950 bg-zinc-950 px-3 py-1 text-xs font-medium text-white hover:bg-zinc-800 disabled:opacity-40"
          >
            →
          </button>
          <button
            type="button"
            onClick={onClose}
            className="border border-zinc-200 bg-white px-2.5 py-1 text-xs text-zinc-600 hover:border-zinc-400 hover:text-zinc-950"
          >
            {t.shell.exitStory}
          </button>
        </div>
      </div>
    </div>
  );
}
