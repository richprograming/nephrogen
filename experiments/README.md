# Experiments Directory

Versioned experiment run manifests, deterministic config snapshots, and evaluation artifacts are written here.

## Rules
- Every run directory must record the exact YAML config, git commit hash, dataset SHA-256 checksums, and random seed.
- Runs executed on synthetic fixtures must carry the `SYNTHETIC_SMOKE_` prefix and are never reported as scientific findings.
