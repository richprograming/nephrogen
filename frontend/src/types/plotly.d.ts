declare module "plotly.js-dist-min" {
  interface PlotlyInstance {
    react: (
      root: HTMLElement,
      data: Array<Record<string, unknown>>,
      layout?: Record<string, unknown>,
      config?: Record<string, unknown>
    ) => Promise<HTMLElement>;
    Plots: {
      resize: (root: HTMLElement) => Promise<void>;
    };
  }
  const Plotly: PlotlyInstance;
  export default Plotly;
}
