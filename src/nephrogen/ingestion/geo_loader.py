"""Streaming probe-to-HGNC-gene expression loader and clean metadata parsers for audited GEO cohorts.

Memory discipline: streams `*_series_matrix.txt.gz` line-by-line and collapses multi-probe genes
on the fly into a `float32` (samples x genes) matrix, avoiding full probe-level RAM bloat.
"""

from __future__ import annotations

import csv
import gzip
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from nephrogen.ingestion.geo_audit import _extract_primary_gene_symbol
from nephrogen.molecular.expression import MolecularMatrix

_MISSING_STRINGS = {"", "na", "n/a", "#n/a!", "#n/a", "none", "null", "-", "--", "not done", "pending"}


@dataclass(frozen=True)
class GSE98320SampleMeta:
    """Cleaned per-biopsy metadata parsed from GSE98320 Series Matrix."""

    sample_id: str
    d96_histology: str
    archetype_cluster: int
    mmdx_subset: str | None
    banff_scores: dict[str, int | None]
    abmr_histology_label: int  # 1 if d96 in {ABMR, Mixed}, else 0
    any_rejection_histology_label: int  # 1 if d96 in {ABMR, TCMR, Mixed, Bord., ABMRsusp}
    molecular_abmr_or_mixed: int  # 1 if archetype_cluster in {3, 4, 5, 6}
    molecular_any_rejection: int  # 1 if archetype_cluster != 1
    discordance_abmr: str  # "concordant" | "discordant"
    discordance_any_rejection: str  # "concordant" | "discordant"
    is_bk_confounder: bool
    c4d_status: str | None = None


@dataclass(frozen=True)
class GSE129166SampleMeta:
    """Cleaned per-sample metadata parsed from GSE129166 Series Matrix."""

    sample_id: str
    sample_title: str
    tissue: str  # "kidney allograft biopsy" | "BLOOD"
    date_of_sample: str
    abmr_label: int  # 0 or 1
    tcmr_grade: int  # 0=No, 1=Borderline, 2=TCMR
    any_rejection_label: int  # 1 if abmr==1 or tcmr_grade>=1


def load_platform_probe_to_gene_map(path: str | Path) -> dict[str, str]:
    """Build deterministic mapping `{probe_id: HGNC_SYMBOL}` from GPL `.annot.gz` or self SOFT."""
    file_path = Path(path)
    if not file_path.exists():
        raise FileNotFoundError(f"Platform annotation file not found: {file_path}")

    with file_path.open("rb") as probe_handle:
        is_gzip = probe_handle.read(2) == b"\x1f\x8b"

    mapping: dict[str, str] = {}
    in_table = False
    header: list[str] = []
    symbol_col_idx: int | None = None
    id_col_idx = 0

    with (
        gzip.open(file_path, mode="rt", encoding="utf-8", errors="replace")
        if is_gzip
        else file_path.open(mode="r", encoding="utf-8", errors="replace")
    ) as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if line == "!platform_table_begin":
                in_table = True
                continue
            if line == "!platform_table_end":
                break
            if not in_table:
                continue

            if not header:
                header = [c.strip() for c in line.split("\t")]
                lower = {c.lower(): idx for idx, c in enumerate(header)}
                id_col_idx = lower.get("id", 0)
                for cand in ("gene symbol", "symbol", "hgnc_symbol", "gene_symbol"):
                    if cand in lower:
                        symbol_col_idx = lower[cand]
                        break
                if symbol_col_idx is None:
                    raise ValueError(f"No gene symbol column found in {file_path}.")
                continue

            cols = line.split("\t")
            if symbol_col_idx is None or id_col_idx >= len(cols) or symbol_col_idx >= len(cols):
                continue
            probe_id = cols[id_col_idx].strip().strip('"')
            symbol = _extract_primary_gene_symbol(cols[symbol_col_idx])
            if probe_id and symbol is not None:
                mapping[probe_id] = symbol

    if not mapping:
        raise ValueError(f"No probe-to-gene mappings extracted from {file_path}.")
    return mapping


def _parse_characteristics_dict(series_matrix_gz: Path) -> tuple[list[str], list[str], dict[str, list[str]]]:
    """Read `!Sample_*` header metadata from a GEO Series Matrix without loading expression values."""
    sample_ids: list[str] = []
    sample_titles: list[str] = []
    raw_char_rows: list[list[str]] = []

    with gzip.open(series_matrix_gz, mode="rt", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if line == "!series_matrix_table_begin":
                break
            if line.startswith("!Sample_geo_accession"):
                sample_ids = next(csv.reader([line], delimiter="\t"))[1:]
            elif line.startswith("!Sample_title"):
                sample_titles = next(csv.reader([line], delimiter="\t"))[1:]
            elif line.startswith("!Sample_characteristics_ch"):
                raw_char_rows.append(next(csv.reader([line], delimiter="\t"))[1:])

    n = len(sample_ids)
    chars: dict[str, list[str]] = {}
    for row in raw_char_rows:
        padded = row + [""] * max(0, n - len(row))
        for idx, cell in enumerate(padded[:n]):
            text = cell.strip()
            if not text:
                continue
            if ": " in text:
                k, v = text.rsplit(": ", 1)
            elif ":" in text:
                k, v = text.split(":", 1)
            else:
                continue
            key = k.strip().lower()
            if key not in chars:
                chars[key] = [""] * n
            chars[key][idx] = v.strip()
    return sample_ids, sample_titles, chars


def _parse_optional_int(raw: str) -> int | None:
    cleaned = raw.strip()
    if cleaned.lower() in _MISSING_STRINGS:
        return None
    try:
        return int(cleaned)
    except ValueError:
        return None


def parse_gse98320_metadata(series_matrix_gz: str | Path) -> list[GSE98320SampleMeta]:
    """Parse and clean all 1,208 biopsy metadata records from GSE98320."""
    sample_ids, _, chars = _parse_characteristics_dict(Path(series_matrix_gz))
    banff_keys = ("i", "t", "g", "ptc", "v", "cg", "ci", "ct", "cv", "ah")

    records: list[GSE98320SampleMeta] = []
    for idx, gsm in enumerate(sample_ids):
        d96 = chars["d96"][idx].strip()
        cluster = int(chars["archetype cluster"][idx].strip())
        mmdx_raw = chars.get("mmdx", ["-"] * len(sample_ids))[idx].strip()
        mmdx = None if mmdx_raw.lower() in _MISSING_STRINGS else mmdx_raw

        banff = {
            bk: _parse_optional_int(chars.get(bk, [""] * len(sample_ids))[idx])
            for bk in banff_keys
        }

        abmr_hist = 1 if d96 in {"ABMR", "Mixed"} else 0
        any_rej_hist = 1 if d96 in {"ABMR", "TCMR", "Mixed", "Bord.", "ABMRsusp"} else 0
        mol_abmr = 1 if cluster in {3, 4, 5, 6} else 0
        mol_any_rej = 1 if cluster != 1 else 0

        disc_abmr = "concordant" if abmr_hist == mol_abmr else "discordant"
        disc_any = "concordant" if any_rej_hist == mol_any_rej else "discordant"

        c4d_raw = chars.get("c4d", [""] * len(sample_ids))[idx].strip()
        c4d_status = None if c4d_raw.lower() in _MISSING_STRINGS else c4d_raw

        records.append(
            GSE98320SampleMeta(
                sample_id=gsm,
                d96_histology=d96,
                archetype_cluster=cluster,
                mmdx_subset=mmdx,
                banff_scores=banff,
                abmr_histology_label=abmr_hist,
                any_rejection_histology_label=any_rej_hist,
                molecular_abmr_or_mixed=mol_abmr,
                molecular_any_rejection=mol_any_rej,
                discordance_abmr=disc_abmr,
                discordance_any_rejection=disc_any,
                is_bk_confounder=(d96 == "BK"),
                c4d_status=c4d_status,
            )
        )
    return records


def parse_gse129166_metadata(series_matrix_gz: str | Path) -> list[GSE129166SampleMeta]:
    """Parse and clean compartment-separated metadata records from GSE129166."""
    sample_ids, sample_titles, chars = _parse_characteristics_dict(Path(series_matrix_gz))
    abmr_key = next(k for k in chars if "abmr" in k)
    tcmr_key = next(k for k in chars if "tcmr" in k)
    tissue_key = "tissue"
    date_key = "date of sample"

    records: list[GSE129166SampleMeta] = []
    for idx, gsm in enumerate(sample_ids):
        abmr = int(chars[abmr_key][idx].strip())
        tcmr = int(chars[tcmr_key][idx].strip())
        tissue = chars[tissue_key][idx].strip()
        records.append(
            GSE129166SampleMeta(
                sample_id=gsm,
                sample_title=sample_titles[idx] if idx < len(sample_titles) else gsm,
                tissue=tissue,
                date_of_sample=chars.get(date_key, [""] * len(sample_ids))[idx].strip(),
                abmr_label=abmr,
                tcmr_grade=tcmr,
                any_rejection_label=1 if (abmr == 1 or tcmr >= 1) else 0,
            )
        )
    return records


def load_gene_level_expression_from_series_matrix(
    *,
    dataset_id: str,
    series_matrix_gz: str | Path,
    probe_to_gene: dict[str, str],
    allowed_genes: frozenset[str] | None = None,
    is_synthetic: bool = False,
) -> MolecularMatrix:
    """Stream a GEO Series Matrix `.txt.gz` and collapse probes to mean log2 HGNC gene expression."""
    file_path = Path(series_matrix_gz)
    if not file_path.exists():
        raise FileNotFoundError(f"Series matrix not found: {file_path}")

    # Determine target sorted gene universe
    candidate_genes = set(probe_to_gene.values())
    if allowed_genes is not None:
        candidate_genes = candidate_genes.intersection(allowed_genes)
    if not candidate_genes:
        raise ValueError(f"No genes remain after filtering for {dataset_id}.")

    target_genes = tuple(sorted(candidate_genes))
    gene_to_idx = {g: i for i, g in enumerate(target_genes)}
    n_genes = len(target_genes)

    sample_ids: list[str] = []
    gene_sums: np.ndarray | None = None
    gene_counts = np.zeros(n_genes, dtype=np.int32)
    in_table = False

    with gzip.open(file_path, mode="rt", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            if not in_table:
                if line == "!series_matrix_table_begin":
                    in_table = True
                continue
            if line == "!series_matrix_table_end":
                break
            if not sample_ids:
                header = next(csv.reader([line], delimiter="\t"))
                sample_ids = [s.strip() for s in header[1:]]
                gene_sums = np.zeros((len(sample_ids), n_genes), dtype=np.float64)
                continue

            parts = line.split("\t")
            probe_id = parts[0].strip().strip('"')
            gene = probe_to_gene.get(probe_id)
            if gene is None:
                continue
            g_idx = gene_to_idx.get(gene)
            if g_idx is None or gene_sums is None:
                continue

            vals = np.fromiter(
                (float(cell.strip().strip('"')) for cell in parts[1:]),
                dtype=np.float64,
                count=len(sample_ids),
            )
            gene_sums[:, g_idx] += vals
            gene_counts[g_idx] += 1

    if gene_sums is None or not sample_ids:
        raise ValueError(f"No expression table found in {file_path}.")

    observed_mask = gene_counts > 0
    if not np.any(observed_mask):
        raise ValueError(f"Zero mapped genes were observed in {file_path}.")

    kept_genes = tuple(g for g, keep in zip(target_genes, observed_mask, strict=True) if keep)
    mean_expr = (gene_sums[:, observed_mask] / gene_counts[observed_mask][np.newaxis, :]).astype(
        np.float32
    )

    return MolecularMatrix(
        dataset_id=dataset_id,
        sample_ids=tuple(sample_ids),
        gene_names=kept_genes,
        values=mean_expr,
        is_synthetic=is_synthetic,
        normalization_method="geo_log2_probe_mean_collapse",
    )


def subset_molecular_matrix(
    matrix: MolecularMatrix,
    keep_indices: list[int],
    *,
    new_dataset_id: str | None = None,
) -> MolecularMatrix:
    """Return a validated sample-subset MolecularMatrix preserving gene order."""
    if not keep_indices:
        raise ValueError("keep_indices cannot be empty.")
    idx_arr = np.asarray(keep_indices, dtype=np.int64)
    return MolecularMatrix(
        dataset_id=new_dataset_id or matrix.dataset_id,
        sample_ids=tuple(matrix.sample_ids[i] for i in keep_indices),
        gene_names=matrix.gene_names,
        values=matrix.values[idx_arr],
        is_synthetic=matrix.is_synthetic,
        normalization_method=matrix.normalization_method,
    )
