import type {
  BiomarkerLeaderboardResponse,
  BiopsyAtlasResponse,
  DifferentialExpressionResponse,
  FiguresResponse,
  GeneNeighborsResponse,
  GenePairResponse,
  GeneProfileResponse,
  GeneSearchResponse,
  GeneSignatureResponse,
  GeneTripletResponse,
  HealthResponse,
  PathwayHeatmapResponse,
  RegistryResponse,
  Stage1Response,
  Stage2Response,
  Stage3Response,
} from "@/types/research";

export const API_BASE =
  process.env.NEXT_PUBLIC_NEPHROGEN_API_URL?.replace(/\/$/, "") ?? "http://127.0.0.1:8000";

async function fetchJson<T>(path: string): Promise<T> {
  const res = await fetch(`${API_BASE}${path}`, { cache: "no-store" });
  if (!res.ok) {
    throw new Error(`NEPHROGEN API error (${res.status}) on ${path}`);
  }
  return (await res.json()) as T;
}

export interface AllResearchData {
  health: HealthResponse;
  registry: RegistryResponse;
  stage1: Stage1Response;
  stage2: Stage2Response;
  stage3: Stage3Response;
  atlas: BiopsyAtlasResponse;
  figures: FiguresResponse;
}

export async function loadAllResearchArtifacts(): Promise<AllResearchData> {
  const [health, registry, stage1, stage2, stage3, atlas, figures] = await Promise.all([
    fetchJson<HealthResponse>("/api/v1/health"),
    fetchJson<RegistryResponse>("/api/v1/registry"),
    fetchJson<Stage1Response>("/api/v1/stage1"),
    fetchJson<Stage2Response>("/api/v1/stage2"),
    fetchJson<Stage3Response>("/api/v1/stage3"),
    fetchJson<BiopsyAtlasResponse>("/api/v1/atlas/biopsies"),
    fetchJson<FiguresResponse>("/api/v1/figures"),
  ]);
  return { health, registry, stage1, stage2, stage3, atlas, figures };
}

export async function searchGenes(query: string, limit = 16): Promise<GeneSearchResponse> {
  const params = new URLSearchParams({ q: query, limit: String(limit) });
  return fetchJson<GeneSearchResponse>(`/api/v1/genes/search?${params.toString()}`);
}

export async function fetchGeneProfile(symbol: string): Promise<GeneProfileResponse> {
  return fetchJson<GeneProfileResponse>(`/api/v1/genes/${encodeURIComponent(symbol.trim().toUpperCase())}`);
}

export async function fetchGenePair(symbolX: string, symbolY: string): Promise<GenePairResponse> {
  const params = new URLSearchParams({
    x: symbolX.trim().toUpperCase(),
    y: symbolY.trim().toUpperCase(),
  });
  return fetchJson<GenePairResponse>(`/api/v1/genes/pair?${params.toString()}`);
}

export async function scoreGeneSignature(genesCsv: string): Promise<GeneSignatureResponse> {
  const params = new URLSearchParams({ genes: genesCsv });
  return fetchJson<GeneSignatureResponse>(`/api/v1/genes/signature?${params.toString()}`);
}

export async function fetchDifferentialExpression(
  contrast: string
): Promise<DifferentialExpressionResponse> {
  const params = new URLSearchParams({ contrast });
  return fetchJson<DifferentialExpressionResponse>(`/api/v1/genes/diff?${params.toString()}`);
}

export async function fetchPathwayHeatmap(genesCsv: string): Promise<PathwayHeatmapResponse> {
  const params = new URLSearchParams({ genes: genesCsv });
  return fetchJson<PathwayHeatmapResponse>(`/api/v1/genes/heatmap?${params.toString()}`);
}

export async function fetchGeneTriplet(
  x: string,
  y: string,
  z: string
): Promise<GeneTripletResponse> {
  const params = new URLSearchParams({
    x: x.trim().toUpperCase(),
    y: y.trim().toUpperCase(),
    z: z.trim().toUpperCase(),
  });
  return fetchJson<GeneTripletResponse>(`/api/v1/genes/triplet?${params.toString()}`);
}

export async function fetchManuscript(): Promise<{
  filename: string;
  markdown: string;
  char_count: number;
}> {
  return fetchJson("/api/v1/manuscript");
}

export async function fetchBiomarkerLeaderboard(
  sortBy: string = "ext_biopsy_abmr",
  limit = 40
): Promise<BiomarkerLeaderboardResponse> {
  const params = new URLSearchParams({ sort_by: sortBy, limit: String(limit) });
  return fetchJson<BiomarkerLeaderboardResponse>(`/api/v1/genes/leaderboard?${params.toString()}`);
}

export async function fetchGeneNeighbors(
  symbol: string,
  topK = 12
): Promise<GeneNeighborsResponse> {
  const params = new URLSearchParams({ top_k: String(topK) });
  return fetchJson<GeneNeighborsResponse>(
    `/api/v1/genes/${encodeURIComponent(symbol.trim().toUpperCase())}/neighbors?${params.toString()}`
  );
}
