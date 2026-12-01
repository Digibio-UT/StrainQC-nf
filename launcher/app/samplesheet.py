"""Samplesheet written for a UI-launched job (one sample, sample id == job id).

Shared by the local runner and the Seqera runner so both write the same columns. Illumina
jobs keep the original three columns; long-read jobs add `platform` and `clair3_model`, which
main.nf uses to route the sample to the long-read path (see assets/schema_input.json).
"""
import re
from typing import List, Optional

PLATFORMS = ("illumina", "ont", "hifi")
_MODEL = re.compile(r"^[A-Za-z0-9_.\-/]*$")   # Clair3 model name or path; no commas or spaces


def samplesheet_text(job_id: str, reads: List[str], platform: Optional[str] = None,
                     clair3_model: Optional[str] = None) -> str:
    """CSV text for one sample. Raises ValueError for input the pipeline would reject."""
    platform = (platform or "illumina").strip().lower()
    if platform not in PLATFORMS:
        raise ValueError(f"Unknown platform {platform!r} (use one of: {', '.join(PLATFORMS)})")
    if platform == "illumina":
        if not 1 <= len(reads) <= 2:
            raise ValueError("Illumina samples take one FASTQ (single-end) or two (paired-end)")
        return f"sample,fastq_1,fastq_2\n{job_id},{reads[0]},{reads[1] if len(reads) > 1 else ''}\n"
    if len(reads) != 1:
        raise ValueError(f"Long-read samples ({platform}) take exactly one FASTQ file, got {len(reads)}")
    model = (clair3_model or "").strip()
    if not _MODEL.match(model):
        raise ValueError(f"Invalid Clair3 model name {model!r}")
    return f"sample,fastq_1,fastq_2,platform,clair3_model\n{job_id},{reads[0]},,{platform},{model}\n"
