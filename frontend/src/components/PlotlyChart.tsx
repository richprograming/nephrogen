"use client";

import { useEffect, useRef } from "react";

interface PlotlyClickEvent {
  points?: Array<{
    customdata?: string;
  }>;
}

interface PlotlyNode extends HTMLDivElement {
  on?: (event: string, handler: (ev: PlotlyClickEvent) => void) => void;
  removeAllListeners?: (event: string) => void;
}

interface PlotlyChartProps {
  data: Array<Record<string, unknown>>;
  layout: Record<string, unknown>;
  height?: number;
  onPointClick?: (sampleId: string) => void;
  autoOrbit?: boolean;
}

export function PlotlyChart({
  data,
  layout,
  height = 420,
  onPointClick,
  autoOrbit = false,
}: PlotlyChartProps) {
  const containerRef = useRef<PlotlyNode | null>(null);
  const plotlyModRef = useRef<{
    relayout: (node: HTMLElement, update: Record<string, unknown>) => Promise<unknown>;
  } | null>(null);

  useEffect(() => {
    let active = true;
    let observer: ResizeObserver | null = null;
    const node = containerRef.current;
    if (!node) return;

    const mergedLayout: Record<string, unknown> = {
      paper_bgcolor: "#ffffff",
      plot_bgcolor: "#ffffff",
      font: { color: "#27272a", family: "IBM Plex Sans, system-ui, sans-serif", size: 12 },
      hoverlabel: {
        bgcolor: "#09090b",
        bordercolor: "#09090b",
        font: { color: "#fafafa", size: 12, family: "IBM Plex Mono, monospace" },
      },
      margin: { t: 20, r: 20, b: 48, l: 58 },
      ...layout,
      autosize: true,
    };

    void import("plotly.js-dist-min").then((mod) => {
      if (!active || !node) return;
      const Plotly = mod.default;
      plotlyModRef.current = Plotly as unknown as {
        relayout: (el: HTMLElement, update: Record<string, unknown>) => Promise<unknown>;
      };
      void Plotly.react(node, data, mergedLayout, {
        responsive: true,
        displaylogo: false,
        modeBarButtonsToRemove: ["lasso2d", "select2d", "autoScale2d"],
      }).then(() => {
        if (!active || !node) return;
        node.removeAllListeners?.("plotly_click");
        if (onPointClick && node.on) {
          node.on("plotly_click", (ev: PlotlyClickEvent) => {
            const id = ev.points?.[0]?.customdata;
            if (typeof id === "string" && id.length > 0) {
              onPointClick(id);
            }
          });
        }
      });

      observer = new ResizeObserver(() => {
        if (node) {
          void Plotly.Plots.resize(node);
        }
      });
      observer.observe(node);
    });

    return () => {
      active = false;
      node.removeAllListeners?.("plotly_click");
      if (observer) observer.disconnect();
    };
  }, [data, layout, onPointClick]);

  // Optional smooth 3D camera orbit for keynote / presentation demos
  useEffect(() => {
    if (!autoOrbit) return;
    let angle = 0.6;
    const timer = window.setInterval(() => {
      const node = containerRef.current;
      const mod = plotlyModRef.current;
      if (!node || !mod) return;
      angle += 0.045;
      const r = 1.85;
      void mod.relayout(node, {
        "scene.camera.eye": {
          x: Number((r * Math.cos(angle)).toFixed(3)),
          y: Number((r * Math.sin(angle)).toFixed(3)),
          z: 0.95,
        },
      });
    }, 80);
    return () => window.clearInterval(timer);
  }, [autoOrbit]);

  return <div ref={containerRef} style={{ width: "100%", height: `${height}px` }} />;
}
