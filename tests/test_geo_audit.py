"""Offline unit tests for GEO Series Matrix and GPL platform streaming auditors."""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from nephrogen.ingestion import (
    DatasetRegistryError,
    audit_platform_soft_gz,
    audit_series_matrix_gz,
    build_platform_annot_url,
    build_series_matrix_url,
    compute_platform_gene_overlap,
    download_audited_geo_file,
    load_dataset_registry,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
REGISTRY_PATH = REPO_ROOT / "data" / "metadata" / "dataset_registry.yaml"


def test_geo_url_builders_follow_ncbi_bucket_rules() -> None:
    assert (
        build_series_matrix_url("GSE98320")
        == "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98320/matrix/GSE98320_series_matrix.txt.gz"
    )
    assert (
        build_series_matrix_url("GSE129166", platform_id="GPL570")
        == "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE129nnn/GSE129166/matrix/GSE129166-GPL570_series_matrix.txt.gz"
    )
    assert (
        build_platform_annot_url("GPL15207")
        == "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL15nnn/GPL15207/annot/GPL15207.annot.gz"
    )
    assert (
        build_platform_annot_url("GPL570")
        == "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"
    )


def test_download_blocks_unregistered_dataset(tmp_path: Path) -> None:
    registry = load_dataset_registry(REGISTRY_PATH)
    with pytest.raises(DatasetRegistryError, match="not registered"):
        download_audited_geo_file(
            dataset_id="GSE999999",
            registry=registry,
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE999nnn/GSE999999/matrix/GSE999999_series_matrix.txt.gz",
            destination=tmp_path / "blocked.txt.gz",
        )


def test_streaming_series_matrix_audit_on_synthetic_fixture(tmp_path: Path) -> None:
    sample_gz = tmp_path / "SYNTH_series_matrix.txt.gz"
    content = "\n".join(
        [
            '!Series_title\t"SYNTHETIC Kidney Allograft Audit Fixture"',
            '!Series_platform_id\t"GPL15207"',
            '!Series_supplementary_file\t"ftp://synthetic/raw.tar"',
            '!Sample_geo_accession\t"SYNTH_GSM1"\t"SYNTH_GSM2"\t"SYNTH_GSM3"',
            '!Sample_title\t"Biopsy 1"\t"Biopsy 2"\t"Biopsy 3"',
            '!Sample_source_name_ch1\t"Kidney biopsy"\t"Kidney biopsy"\t"Kidney biopsy"',
            '!Sample_characteristics_ch1\t"histology diagnosis: TCMR"\t"histology diagnosis: No Rejection"\t"histology diagnosis: ABMR"',
            '!Sample_characteristics_ch1\t"molecular archetype: TCMR"\t"molecular archetype: NR"\t"molecular archetype: NR"',
            '!Sample_characteristics_ch1\t"abmr (no:0_Yes:1): 0"\t"abmr (no:0_Yes:1): 0"\t"abmr (no:0_Yes:1): 1"',
            '!Sample_characteristics_ch1\t"patient id: P001"\t"patient id: P001"\t"patient id: P002"',
            "!series_matrix_table_begin",
            '"ID_REF"\t"SYNTH_GSM1"\t"SYNTH_GSM2"\t"SYNTH_GSM3"',
            '"PROBE_1"\t6.50\t7.10\t8.25',
            '"PROBE_2"\t4.20\tNA\t5.00',
            "!series_matrix_table_end",
        ]
    )
    with gzip.open(sample_gz, "wt", encoding="utf-8") as handle:
        handle.write(content)

    report = audit_series_matrix_gz("SYNTH_SERIES_001", sample_gz)
    assert report.n_metadata_samples == 3
    assert report.platform_ids == ["GPL15207"]
    assert report.has_explicit_patient_id_field is True
    assert report.has_explicit_center_field is False
    assert report.has_histology_label_field is True
    assert report.has_molecular_label_field is True
    assert report.expression_summary.n_probes == 2
    assert report.expression_summary.n_samples == 3
    assert report.expression_summary.n_missing_cells == 1
    assert report.expression_summary.estimated_scale == "likely_log2_or_normalized"
    assert report.expression_summary.sample_id_header_matches_metadata is True
    by_name = {f.field_name: f for f in report.characteristic_fields}
    assert "abmr (no:0_yes:1)" in by_name
    assert dict(by_name["abmr (no:0_yes:1)"].top_values) == {"0": 2, "1": 1}


def test_platform_soft_audit_and_gene_overlap_on_synthetic_fixtures(tmp_path: Path) -> None:
    plat_a = tmp_path / "GPL_A.soft.gz"
    plat_b = tmp_path / "GPL_B.soft.gz"

    with gzip.open(plat_a, "wt", encoding="utf-8") as handle:
        handle.write(
            "\n".join(
                [
                    "^PLATFORM = GPL_A",
                    "!platform_table_begin",
                    "ID\tGene Symbol\tTitle",
                    "P1\tCXCL9\tChemokine 9",
                    "P2\tCXCL10\tChemokine 10",
                    "P3\tGNLY /// NKG7\tAmbiguous multi-gene probe",
                    "P4\t---\tUnmapped",
                    "!platform_table_end",
                ]
            )
        )
    with gzip.open(plat_b, "wt", encoding="utf-8") as handle:
        handle.write(
            "\n".join(
                [
                    "^PLATFORM = GPL_B",
                    "!platform_table_begin",
                    "ID\tGene Symbol\tTitle",
                    "Q1\tCXCL10\tChemokine 10",
                    "Q2\tIFNG\tInterferon gamma",
                    "Q3\tCXCL9 /// CXCL9\tSame symbol duplicated",
                    "!platform_table_end",
                ]
            )
        )

    sum_a = audit_platform_soft_gz("GPL_A", plat_a)
    sum_b = audit_platform_soft_gz("GPL_B", plat_b)

    assert sum_a.n_probes_total == 4
    assert sum_a.gene_symbols == frozenset({"CXCL9", "CXCL10"})
    assert sum_b.gene_symbols == frozenset({"CXCL9", "CXCL10", "IFNG"})

    overlap = compute_platform_gene_overlap(sum_a, sum_b)
    assert overlap["overlapping_genes"] == 2
    assert overlap["coverage_of_left"] == 1.0
    assert overlap["jaccard_index"] == round(2 / 3, 4)
