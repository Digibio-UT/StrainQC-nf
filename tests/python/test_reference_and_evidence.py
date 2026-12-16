"""bin/gbk_to_fasta.py, and the agreement between the two scripts that share the evidence key.

extract_evidence.py (VARIANT_EVIDENCE) WRITES per-variant evidence files keyed by
`<seq_id>_<position>_<type>`; emit_results.py (EMIT_RESULTS) READS them back by rebuilding the
same key from its own VCF parse. The two keep separate copies of the variant-classification
logic, so if either drifts, evidence links silently vanish from the UI.
"""

import emit_results as er
import extract_evidence as ee
from gbk_to_fasta import gbk_to_fasta


def test_gbk_to_fasta_writes_every_record(fx, tmp_path):
    out = tmp_path / "ref.fasta"
    gbk_to_fasta(str(fx / "tiny.gbk"), str(out))
    lines = out.read_text().splitlines()
    headers = [l for l in lines if l.startswith(">")]
    assert headers == [">I", ">II"]
    seq_i = "".join(lines[1:lines.index(">II")])
    assert seq_i == "ACGT" * 30                                  # uppercased, digits/spaces stripped
    assert max(len(l) for l in lines if not l.startswith(">")) <= 70


def test_both_vcf_parsers_classify_identically(fx):
    writer = ee.parse_vcf_variants(str(fx / "tiny.vcf"))
    reader = er.parse_vcf(str(fx / "tiny.vcf"))
    assert [(v["type"], v["mutation"]) for v in writer] == [(m["type"], m["mutation"]) for m in reader]


def test_evidence_keys_match_between_writer_and_reader(fx):
    writer_keys = [ee._mutation_key(ee._strip_ver(v["seq_id"]), v["position"], v["type"])
                   for v in ee.parse_vcf_variants(str(fx / "tiny.vcf"))]
    reader_keys = [f'{m["seq_id"]}_{m["position"]}_{m["type"]}'
                   for m in er.parse_vcf(str(fx / "tiny.vcf"))]
    assert writer_keys == reader_keys
    assert "II_10_SUB" in reader_keys                            # versioned "II.1" stripped by both


def test_cigar_alignment_reconstruction():
    # read: 2 match, 1 inserted base, 2 match, 1 deleted ref base, 2 match, 1 soft-clip
    aln = ee._build_aligned(seq="ACTGTCAG", qual="IIIIIIII", cigar="2M1I2M1D2M1S",
                            ref_seq="ACGTTCA", ref_start=100)
    assert aln["aligned_ref"] == "AC-GTTCA"
    assert aln["aligned_read"] == "ACTGT-CA"
    assert aln["insertions"] == [{"position": 101, "sequence": "T", "qualities": [40]}]
    assert aln["deletions"] == [{"position": 104, "sequence": "T", "length": 1}]
    assert aln["mismatches"] == []


def test_clipped_alignment_matches_full_alignment_inside_window():
    """--clip-reads (long reads) must give the same bases, mismatches, insertions and deletions
    as the full reconstruction, restricted to the window."""
    import random
    rng = random.Random(7)
    ref = "".join(rng.choice("ACGT") for _ in range(400))           # reference positions 1..400
    pos, cigar = 11, "5S50M3I40M4D100M2S"
    seq, ri = "NNNNN", pos - 1                                       # soft clip
    seq += ref[ri:ri + 50]; ri += 50
    seq = seq[:30] + ("A" if seq[30] != "A" else "C") + seq[31:]    # one mismatch at ref 36
    seq += "GGG"                                                     # insertion after ref 60
    seq += ref[ri:ri + 40]; ri += 40
    ri += 4                                                          # deletion ref 101..104
    seq += ref[ri:ri + 100] + "NN"
    qual = "I" * len(seq)
    full = ee._build_aligned(seq, qual, cigar, ref[pos - 1:], pos)
    for wstart, wend in ((1, 400), (30, 70), (95, 110), (150, 230)):
        clip = ee._build_aligned_clipped(seq, qual, cigar, ref, 1, pos, wstart, wend)
        assert clip["start"] >= wstart and clip["end"] <= wend
        inside = lambda x: wstart <= x <= wend
        assert clip["mismatches"] == [m for m in full["mismatches"] if inside(m["position"])]
        assert clip["insertions"] == [i for i in full["insertions"] if inside(i["position"])]
        assert [d["position"] for d in clip["deletions"]] == \
               [d["position"] for d in full["deletions"] if d["position"] <= wend and d["position"] + d["length"] - 1 >= wstart]
        assert clip["aligned_ref"].replace("-", "") == ref[clip["start"] - 1:clip["end"]]
    whole = ee._build_aligned_clipped(seq, qual, cigar, ref, 1, pos, 1, 400)
    assert whole["aligned_ref"] == full["aligned_ref"] and whole["aligned_read"] == full["aligned_read"]
    assert ee._build_aligned_clipped(seq, qual, cigar, ref, 1, pos, 250, 300)["start"] is None  # no overlap
    # a SEQ-less record (secondary alignment) must not crash the clipped builder
    assert ee._build_aligned_clipped("*", "*", "50M", ref, 1, 11, 20, 40)["aligned_read"] == "N" * 21
