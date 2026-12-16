"""Consensus endpoints (launcher/app/endpoints/consensus.py): which VCF a job uses and how its
allele frequency is read. Long-read jobs (variant_caller "clair3") keep their VCF under
longread/ and put AF in the sample column; GATK jobs must behave exactly as before."""

import sys

import pytest

from conftest import REPO

sys.path.insert(0, str(REPO / "launcher"))
pytest.importorskip("Bio")
pytest.importorskip("fastapi")

from app.endpoints import consensus  # noqa: E402

HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"


def _vcf(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(HEADER + "".join("\t".join(r) + "\n" for r in rows))
    return path


def test_finds_gatk_vcf_first(tmp_path):
    g = _vcf(tmp_path / "gatk" / "s.vcf", [])
    _vcf(tmp_path / "longread" / "s.clair3.vcf", [])
    assert consensus._find_gatk_vcf(str(tmp_path)) == str(g)


def test_finds_clair3_vcf_for_long_read_jobs(tmp_path):
    c = _vcf(tmp_path / "longread" / "s.clair3.vcf", [])
    _vcf(tmp_path / "longread" / "s.sniffles.vcf", [])     # SVs are not applied
    assert consensus._find_gatk_vcf(str(tmp_path)) == str(c)


def test_clair3_format_af_filters_low_frequency_calls(tmp_path):
    v = _vcf(tmp_path / "x.vcf", [
        ["chr", "10", ".", "A", "G", "30", "PASS", "P", "GT:GQ:DP:AD:AF", "1:30:40:0,40:1.0000"],
        ["chr", "20", ".", "C", "CAA", "15", "PASS", "P", "GT:GQ:DP:AD:AF", "1:15:35:1,23:0.6571"],
    ])
    kept = consensus._parse_vcf_mutations(str(v), 0.9, 0.0, format_af=True)
    assert [(m["pos"], m["type"]) for m in kept] == [(10, "SNP")]
    # Without format_af (GATK jobs) the sample-column AF is ignored, as before.
    assert len(consensus._parse_vcf_mutations(str(v), 0.9, 0.0)) == 2
