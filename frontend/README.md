# NEPHROGEN Scientific Research Explorer (Next.js + TypeScript + Plotly)

> **Non-Clinical Research Notice:** This interface visualizes strictly retrospective computational biology artifacts from public de-identified NCBI GEO cohorts (`GSE98320`, `GSE129166`, `GSE151671`, `GSE298312`, `GSE224445`). It exposes **no** patient prediction or clinical diagnosis features.

## Running Locally

1. Start the read-only FastAPI backend from the repository root:
   ```bash
   uvicorn nephrogen.api.app:app --host 127.0.0.1 --port 8000
   ```
2. Install dependencies and launch the Next.js Explorer:
   ```bash
   cd frontend
   npm install
   npm run dev
   ```
3. Open `http://127.0.0.1:3000`.
