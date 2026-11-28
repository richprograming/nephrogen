"""Streaming NCBI GEO Series Matrix and GPL platform auditor (Stage 0).

Enforces provenance-first governance: no dataset may be downloaded or audited unless it is
already documented in `data/metadata/dataset_registry.yaml`.

Memory discipline: parses `.txt.gz` files line-by-line so multi-hundred-MB GEO files can be
audited safely on a 14 GB RAM CPU workstation without materializing dense float64 matrices.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import re
import urllib.request
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from nephrogen.ingestion.registry import DatasetRegistry

_GEO_FTP_BASE = "https://ftp.ncbi.nlm.nih.gov/geo"
_GENE_SYMBOL_TOKEN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,30}$")
_SYMBOL_COL_CANDIDATES = (
    "gene symbol",
    "symbol",
    "hgnc_symbol",
    "gene_symbol",
    "gene_assignment",
)


@dataclass(frozen=True)
class FieldSummary:
    """Audit summary of a single GEO sample characteristic or header field."""

    field_name: str
    non_missing_count: int
    missing_count: int
    unique_count: int
    top_values: list[tuple[str, int]]


@dataclass(frozen=True)
class ExpressionTableSummary:
    """Streaming numerical summary of a GEO Series Matrix expression table."""

    n_probes: int
    n_samples: int
    n_missing_cells: int
    n_non_numeric_cells: int
    min_value: float | None
    max_value: float | None
    estimated_scale: str
    sample_id_header_matches_metadata: bool


@dataclass(frozen=True)
class SeriesMatrixAuditReport:
    """Complete Stage 0 metadata and matrix structure audit for one GEO series."""

    dataset_id: str
    source_file: str
    file_size_bytes: int
    sha256: str
    series_title: str
    platform_ids: list[str]
    n_metadata_samples: int
    sample_id_prefix_examples: list[str]
    characteristic_fields: list[FieldSummary]
    supplementary_files: list[str]
    has_explicit_patient_id_field: bool
    has_explicit_center_field: bool
    has_histology_label_field: bool
    has_molecular_label_field: bool
    expression_summary: ExpressionTableSummary
    audit_warnings: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class PlatformAnnotationSummary:
    """Audit summary of a GEO Platform (GPL) probe-to-gene annotation table."""

    platform_id: str
    source_file: str
    sha256: str
    n_probes_total: int
    n_probes_with_symbol: int
    n_unique_gene_symbols: int
    symbol_column_used: str
    gene_symbols: frozenset[str]


def geo_series_bucket(accession: str) -> str:
    """Compute NCBI GEO FTP directory bucket (e.g. GSE98320 -> GSE98nnn)."""
    clean = accession.strip().upper()
    if not clean.startswith("GSE") or not clean[3:].isdigit():
        raise ValueError(f"Invalid GEO Series accession: '{accession}'.")
    digits = clean[3:]
    prefix = digits[:-3] if len(digits) > 3 else ""
    return f"GSE{prefix}nnn"


def geo_platform_bucket(platform_id: str) -> str:
    """Compute NCBI GEO FTP directory bucket for a GPL platform (e.g. GPL15207 -> GPL15nnn)."""
    clean = platform_id.strip().upper()
    if not clean.startswith("GPL") or not clean[3:].isdigit():
        raise ValueError(f"Invalid GEO Platform accession: '{platform_id}'.")
    digits = clean[3:]
    prefix = digits[:-3] if len(digits) > 3 else ""
    return f"GPL{prefix}nnn"


def build_series_matrix_url(dataset_id: str, platform_id: str | None = None) -> str:
    """Construct official NCBI GEO HTTPS URL for a Series Matrix `.txt.gz` file."""
    bucket = geo_series_bucket(dataset_id)
    if platform_id:
        filename = f"{dataset_id}-{platform_id}_series_matrix.txt.gz"
    else:
        filename = f"{dataset_id}_series_matrix.txt.gz"
    return f"{_GEO_FTP_BASE}/series/{bucket}/{dataset_id}/matrix/{filename}"


def build_platform_annot_url(platform_id: str) -> str:
    """Construct official NCBI GEO HTTPS URL for a compact platform `.annot.gz` table."""
    bucket = geo_platform_bucket(platform_id)
    return f"{_GEO_FTP_BASE}/platforms/{bucket}/{platform_id}/annot/{platform_id}.annot.gz"


def build_platform_self_soft_url(platform_id: str) -> str:
    """Construct official NCBI GEO self-only SOFT URL (platform table only, zero GSM samples)."""
    clean = platform_id.strip().upper()
    return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={clean}&targ=self&form=text&view=full"


def compute_file_sha256(path: Path) -> str:
    """Stream SHA-256 digest of a file on disk."""
    hasher = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def download_audited_geo_file(
    *,
    dataset_id: str,
    registry: DatasetRegistry,
    url: str,
    destination: Path,
    timeout_seconds: int = 300,
    max_bytes: int = 512 * 1024 * 1024,
    overwrite: bool = False,
) -> Path:
    """Download an official GEO file strictly after provenance check and Content-Length guardrail."""
    registry.require_ingestable(dataset_id, allow_synthetic=False)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and not overwrite:
        return destination

    tmp_path = destination.with_suffix(destination.suffix + ".part")
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "NEPHROGEN-Stage0-Audit/0.1 (computational-medicine-research)"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout_seconds) as resp:
            content_length = resp.headers.get("Content-Length")
            if content_length is not None and int(content_length) > max_bytes:
                raise ValueError(
                    f"Refusing to download {url}: Content-Length ({int(content_length)} bytes) "
                    f"exceeds safety limit ({max_bytes} bytes)."
                )
            downloaded = 0
            with tmp_path.open("wb") as out:
                while True:
                    chunk = resp.read(1024 * 256)
                    if not chunk:
                        break
                    downloaded += len(chunk)
                    if downloaded > max_bytes:
                        raise ValueError(
                            f"Aborted download of {url}: exceeded max_bytes ({max_bytes})."
                        )
                    out.write(chunk)
        tmp_path.replace(destination)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise
    return destination


def _parse_geo_tsv_line(line: str) -> list[str]:
    """Parse a tab-separated GEO line stripping outer quotes cleanly."""
    reader = csv.reader([line], delimiter="\t", quotechar='"')
    row = next(reader, [])
    return [cell.strip() for cell in row]


def _classify_scale(min_val: float | None, max_val: float | None) -> str:
    if min_val is None or max_val is None:
        return "empty_or_non_numeric"
    if min_val >= -5.0 and max_val <= 25.0:
        return "likely_log2_or_normalized"
    if min_val >= -10.0 and max_val > 100.0:
        return "likely_linear_or_raw_counts"
    return "custom_or_zscored"


def _summarize_values(field_name: str, values: list[str], top_k: int = 12) -> FieldSummary:
    non_missing = [v for v in values if v and v.lower() not in {"na", "n/a", "none", "null", "--", ""}]
    missing = len(values) - len(non_missing)
    counts = Counter(non_missing)
    return FieldSummary(
        field_name=field_name,
        non_missing_count=len(non_missing),
        missing_count=missing,
        unique_count=len(counts),
        top_values=counts.most_common(top_k),
    )


def audit_series_matrix_gz(dataset_id: str, path: str | Path) -> SeriesMatrixAuditReport:
    """Stream-audit a GEO `*_series_matrix.txt.gz` file for metadata, labels, and matrix health."""
    file_path = Path(path)
    if not file_path.exists():
        raise FileNotFoundError(f"Series matrix file not found: {file_path}")

    sha256 = compute_file_sha256(file_path)
    size_bytes = file_path.stat().st_size

    series_title = ""
    platform_ids: list[str] = []
    supplementary_files: list[str] = []
    sample_ids: list[str] = []
    sample_titles: list[str] = []
    sample_sources: list[str] = []
    raw_characteristics_rows: list[list[str]] = []

    in_table = False
    table_header_samples: list[str] = []
    n_probes = 0
    n_missing = 0
    n_non_numeric = 0
    min_val: float | None = None
    max_val: float | None = None

    with gzip.open(file_path, mode="rt", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if not line:
                continue

            if not in_table:
                if line == "!series_matrix_table_begin":
                    in_table = True
                    continue
                if line.startswith("!Series_title"):
                    parts = _parse_geo_tsv_line(line)
                    if len(parts) > 1:
                        series_title = parts[1]
                elif line.startswith("!Series_platform_id"):
                    parts = _parse_geo_tsv_line(line)
                    platform_ids.extend([p for p in parts[1:] if p])
                elif line.startswith("!Series_supplementary_file"):
                    parts = _parse_geo_tsv_line(line)
                    supplementary_files.extend([p for p in parts[1:] if p])
                elif line.startswith("!Sample_geo_accession"):
                    sample_ids = _parse_geo_tsv_line(line)[1:]
                elif line.startswith("!Sample_title"):
                    sample_titles = _parse_geo_tsv_line(line)[1:]
                elif line.startswith("!Sample_source_name_ch1"):
                    sample_sources = _parse_geo_tsv_line(line)[1:]
                elif line.startswith("!Sample_characteristics_ch"):
                    raw_characteristics_rows.append(_parse_geo_tsv_line(line)[1:])
            else:
                if line == "!series_matrix_table_end":
                    in_table = False
                    continue
                if not table_header_samples:
                    header_cells = _parse_geo_tsv_line(line)
                    table_header_samples = header_cells[1:]
                    continue

                cells = line.split("\t")
                if len(cells) <= 1:
                    continue
                n_probes += 1
                for raw_cell in cells[1:]:
                    val_str = raw_cell.strip().strip('"')
                    if not val_str or val_str.lower() in {"na", "null", "nan"}:
                        n_missing += 1
                        continue
                    try:
                        val = float(val_str)
                    except ValueError:
                        n_non_numeric += 1
                        continue
                    if min_val is None or val < min_val:
                        min_val = val
                    if max_val is None or val > max_val:
                        max_val = val

    # Parse `key: value` characteristic rows into structured per-field vectors
    n_meta = len(sample_ids)
    char_by_key: dict[str, list[str]] = defaultdict(lambda: [""] * n_meta)
    for row_idx, row_vals in enumerate(raw_characteristics_rows):
        padded = row_vals + [""] * max(0, n_meta - len(row_vals))
        for sample_idx, cell in enumerate(padded[:n_meta]):
            if not cell:
                continue
            if ": " in cell:
                key, char_val = cell.rsplit(": ", 1)
                norm_key = key.strip().lower()
                char_by_key[norm_key][sample_idx] = char_val.strip()
            elif ":" in cell:
                key, char_val = cell.split(":", 1)
                norm_key = key.strip().lower()
                char_by_key[norm_key][sample_idx] = char_val.strip()
            else:
                char_by_key[f"characteristics_row_{row_idx}"][sample_idx] = cell.strip()

    field_summaries: list[FieldSummary] = []
    if sample_sources:
        field_summaries.append(_summarize_values("sample_source_name_ch1", sample_sources))
    if sample_titles:
        field_summaries.append(_summarize_values("sample_title", sample_titles, top_k=6))
    for key in sorted(char_by_key.keys()):
        field_summaries.append(_summarize_values(key, char_by_key[key]))

    lower_keys = {f.field_name.lower() for f in field_summaries}
    has_patient = any(
        token in key for key in lower_keys for token in ("patient", "subject", "donor", "recipient")
    )
    has_center = any(
        token in key for key in lower_keys for token in ("center", "centre", "site", "hospital")
    )
    has_hist = any(
        token in key
        for key in lower_keys
        for token in (
            "hist",
            "banff",
            "diagnosis",
            "dx",
            "rejection",
            "phenotype",
            "pathology",
            "abmr",
            "tcmr",
            "d96",
        )
    )
    has_mol = any(
        token in key
        for key in lower_keys
        for token in ("archetype", "molecular", "mmdx", "cluster", "score", "classifier")
    )

    header_matches = (table_header_samples == sample_ids) if table_header_samples else False
    expr_summary = ExpressionTableSummary(
        n_probes=n_probes,
        n_samples=len(table_header_samples),
        n_missing_cells=n_missing,
        n_non_numeric_cells=n_non_numeric,
        min_value=min_val,
        max_value=max_val,
        estimated_scale=_classify_scale(min_val, max_val),
        sample_id_header_matches_metadata=header_matches,
    )

    warnings: list[str] = []
    if not has_patient:
        warnings.append(
            "No explicit patient/subject ID field detected in Series Matrix characteristics; "
            "patient-disjoint CV cannot be guaranteed without verifying repeat-biopsy identifiers."
        )
    if not has_center:
        warnings.append(
            "No explicit center/site ID field detected; leave-one-center-out CV cannot be run directly."
        )
    if n_probes == 0:
        warnings.append(
            "Expression matrix table inside Series Matrix is empty (0 probes); expression data likely "
            "resides in supplementary files."
        )
    if n_missing > 0:
        warnings.append(f"Expression matrix contains {n_missing} missing cells requiring fold-safe imputation.")
    if not header_matches and n_probes > 0:
        warnings.append("Expression table sample header order/membership differs from !Sample_geo_accession.")

    return SeriesMatrixAuditReport(
        dataset_id=dataset_id,
        source_file=str(file_path),
        file_size_bytes=size_bytes,
        sha256=sha256,
        series_title=series_title,
        platform_ids=sorted(set(platform_ids)),
        n_metadata_samples=n_meta,
        sample_id_prefix_examples=sample_ids[:5],
        characteristic_fields=field_summaries,
        supplementary_files=supplementary_files,
        has_explicit_patient_id_field=has_patient,
        has_explicit_center_field=has_center,
        has_histology_label_field=has_hist,
        has_molecular_label_field=has_mol,
        expression_summary=expr_summary,
        audit_warnings=warnings,
    )


def _extract_primary_gene_symbol(raw_cell: str) -> str | None:
    """Normalize a GPL gene symbol cell, keeping unambiguous single primary symbols."""
    cleaned = raw_cell.strip().strip('"')
    if not cleaned or cleaned in {"---", "NA", "N/A", "null"}:
        return None
    # Reject ambiguous multi-gene probes separated by `///` to preserve mapping fidelity
    if "///" in cleaned:
        parts = [p.strip() for p in cleaned.split("///") if p.strip() and p.strip() != "---"]
        unique_parts = sorted(set(parts))
        if len(unique_parts) != 1:
            return None
        cleaned = unique_parts[0]
    upper = cleaned.upper()
    if _GENE_SYMBOL_TOKEN.match(upper):
        return upper
    return None


def audit_platform_soft_gz(platform_id: str, path: str | Path) -> PlatformAnnotationSummary:
    """Stream-audit a GEO platform `.annot.gz`, `.soft.gz`, or plain `.soft` table for HGNC symbols."""
    file_path = Path(path)
    if not file_path.exists():
        raise FileNotFoundError(f"Platform annotation file not found: {file_path}")

    sha256 = compute_file_sha256(file_path)
    in_platform_table = False
    header: list[str] = []
    symbol_col_idx: int | None = None
    symbol_col_name = ""

    n_probes = 0
    n_mapped = 0
    symbols: set[str] = set()

    with file_path.open("rb") as raw_probe:
        is_gzip = raw_probe.read(2) == b"\x1f\x8b"

    with (
        gzip.open(file_path, mode="rt", encoding="utf-8", errors="replace")
        if is_gzip
        else file_path.open(mode="r", encoding="utf-8", errors="replace")
    ) as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if line == "!platform_table_begin":
                in_platform_table = True
                continue
            if line == "!platform_table_end":
                break
            if not in_platform_table:
                continue

            if not header:
                header = line.split("\t")
                lower_map = {col.strip().lower(): idx for idx, col in enumerate(header)}
                for candidate in _SYMBOL_COL_CANDIDATES:
                    if candidate in lower_map:
                        symbol_col_idx = lower_map[candidate]
                        symbol_col_name = header[symbol_col_idx].strip()
                        break
                if symbol_col_idx is None:
                    raise ValueError(
                        f"Could not locate a gene symbol column in {platform_id}; "
                        f"available columns: {header[:15]}"
                    )
                continue

            cols = line.split("\t")
            n_probes += 1
            if symbol_col_idx is not None and symbol_col_idx < len(cols):
                sym = _extract_primary_gene_symbol(cols[symbol_col_idx])
                if sym is not None:
                    n_mapped += 1
                    symbols.add(sym)

    return PlatformAnnotationSummary(
        platform_id=platform_id,
        source_file=str(file_path),
        sha256=sha256,
        n_probes_total=n_probes,
        n_probes_with_symbol=n_mapped,
        n_unique_gene_symbols=len(symbols),
        symbol_column_used=symbol_col_name,
        gene_symbols=frozenset(symbols),
    )


def compute_platform_gene_overlap(
    left: PlatformAnnotationSummary,
    right: PlatformAnnotationSummary,
) -> dict[str, Any]:
    """Quantify exact HGNC gene symbol overlap between two microarray/sequencing platforms."""
    common = left.gene_symbols.intersection(right.gene_symbols)
    union = left.gene_symbols.union(right.gene_symbols)
    jaccard = (len(common) / len(union)) if union else 0.0
    return {
        "left_platform": left.platform_id,
        "right_platform": right.platform_id,
        "left_unique_genes": left.n_unique_gene_symbols,
        "right_unique_genes": right.n_unique_gene_symbols,
        "overlapping_genes": len(common),
        "jaccard_index": round(jaccard, 4),
        "coverage_of_left": round(len(common) / max(1, left.n_unique_gene_symbols), 4),
        "coverage_of_right": round(len(common) / max(1, right.n_unique_gene_symbols), 4),
    }
