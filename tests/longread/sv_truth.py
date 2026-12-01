#!/usr/bin/env python3
"""Variant truth sets from real reads: edit the reference so the real sample appears to carry known variants.

The reads come from (nearly) the reference strain itself. Editing the reference M creates
"apparent" variants in the sample relative to M:
  * remove an annotated mobile element (IS / Ty) from M  -> sample shows an insertion (INS)
  * insert a random block into M                         -> sample shows a deletion (DEL)
  * reverse-complement a region in M                     -> sample shows an inversion (INV)
  * change one base in M                                 -> sample shows a SNP
  * insert / delete 1-10 bases in M                      -> sample shows a small deletion / insertion
Real read errors, read lengths and the genome's repeat structure are kept. Tandem duplications
cannot be made this way (the sample would need the extra copy); those need simulated reads.

Real strain differences ("background") are found first by calling variants against the unedited
reference; planned events are kept away from them and they are masked from scoring.

Subcommands (stdlib only):
  fasta   <gbk> <out.fa>                                  GenBank -> FASTA (all records)
  build   <gbk> [bg_sv.vcf ...] --out DIR [options]       mutated reference + truth VCFs + BEDs
  diploid <asm_vs_ref.vcf> <confident.bed> <ref.fai> --out DIR [--bg-sv/--bg-small/--exclude-contig]
                                                          heterozygous truth for a two-strain read mix
  paf_inv <aln.paf> <out.vcf> <ref.fa>                    inversions from an assembly-to-reference PAF
  breseq  <truth.vcf> <output.gd>                         score breseq mutations/evidence against truth

build presets:
  --preset ecoli  fixed SV sites in E. coli K-12 U00096.3 (reproduces the ONT SV benchmark)
  --preset auto   seeded random SV sites for any annotated genome (e.g. yeast R64 with Ty elements)
Small variants (--snps / --indels) are placed at random in either preset.

build outputs (DIR): mutref.fa, truth.vcf (SVs), truth_small.vcf (SNPs/indels),
  include.bed (SV scoring: genome minus padded background SVs),
  include_small.bed (small-variant scoring: also minus background small variants and contig ends),
  repeats.bed (mobile elements + rRNA in M coordinates, for stratification).
"""
import argparse
import gzip
import random
import re
import sys
from pathlib import Path

WINDOW_BG = 5000        # keep planned SVs this far from background SVs
EXCLUDE_PAD = 1000      # pad background SVs when masking them from scoring
MAX_BG_SPAN = 100_000   # larger background "SVs" are artefacts, not strain differences
SMALL_BG_PAD = 100      # keep / mask small variants this far from background small variants
SMALL_SV_PAD = 1000     # keep small variants this far from planned SVs
SMALL_SPACING = 30      # min distance between planned small variants
AUTO_CLEAR = 10_000     # auto SV sites: clear of mobile elements / rRNA / other events by this much

# --preset ecoli: isolated IS copies (no other IS within ~10 kb) and unique sites away from IS / rRNA.
ECOLI = dict(
    mob=["IS1D", "IS5F", "IS1H", "IS3E", "IS186C", "IS150"],
    blocks=[(800_000, 200), (1_800_000, 2_000), (2_700_000, 10_000), (3_900_000, 50_000)],
    inv=[(3_300_001, 3_305_000), (1_150_001, 1_180_000)],
)
AUTO_BLOCKS = [200, 2_000, 10_000, 50_000]
AUTO_INV = [5_000, 30_000]


# ---------------------------------------------------------------- input
def read_gbk(path):
    """List of records: dict(id, seq, mobile={name: (s, e)}, avoid=[(s, e)], organelle)."""
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        text = f.read()
    recs = []
    for chunk in text.split("\n//"):
        if "\nORIGIN" not in chunk:
            continue
        head, origin = chunk.split("\nORIGIN", 1)
        m = re.search(r"^VERSION\s+(\S+)", head, re.M) or re.search(r"^LOCUS\s+(\S+)", head, re.M)
        seq = re.sub(r"[^a-zA-Z]", "", "".join(origin.splitlines())).upper()
        mobile, avoid = {}, []
        # feature blocks: 5-space indent key, location, then 21-space qualifier lines
        for fm in re.finditer(r"\n {5}(\S+)\s+(complement\()?(?:join\()?<?(\d+)\.\.>?(\d+)[^\n]*((?:\n {21}[^\n]*)*)", head):
            key, s, e, quals = fm.group(1), int(fm.group(3)), int(fm.group(4)), fm.group(5)
            if key == "mobile_element":
                t = re.search(r'/mobile_element_type="[^":]*:([^"]+)"', quals)
                name = t.group(1) if t else f"mob_{s}"
                mobile[name] = (s, e)
                avoid.append((s, e))
            elif key in ("rRNA", "repeat_region"):
                avoid.append((s, e))
        recs.append(dict(id=m.group(1), seq=seq, mobile=mobile, avoid=avoid,
                         organelle='/organelle="' in head))
    return recs


def write_fasta(path, recs):
    with open(path, "w") as f:
        for name, seq in recs:
            f.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i + 80] + "\n")


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def vcf_records(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if c[6] not in ("PASS", "."):
                continue
            info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in c[7].split(";"))
            yield c, info


def read_vcf_svs(path):
    """(chrom, start, end) spans of PASS SVs >= 50 bp from Sniffles/cuteSV VCFs."""
    spans = []
    for c, info in vcf_records(path):
        pos = int(c[1])
        svlen = abs(int(info.get("SVLEN", 0) or 0))
        if svlen < 50 and info.get("SVTYPE") not in ("INV", "BND", "TRA"):
            continue
        end = int(info.get("END", pos)) if str(info.get("END", "")).isdigit() else pos
        if end - pos > MAX_BG_SPAN:   # e.g. Sniffles' whole-genome DUP on a circular chromosome
            continue
        spans.append((c[0], pos, max(end, pos + 1)))
    return spans


def read_vcf_small(path):
    """(chrom, start, end) of PASS small variants (Clair3 etc.)."""
    return [(c[0], int(c[1]), int(c[1]) + max(len(c[3]), 1)) for c, _ in vcf_records(path)]


# ---------------------------------------------------------------- event selection
def overlaps(a, b, spans, pad=0):
    return any(a - pad <= e and s <= b + pad for s, e in spans)


def pick_site(rng, L, size, blocked, end_pad, tries=20000):
    for _ in range(tries):
        s = rng.randint(end_pad + 1, L - end_pad - size - 1)
        if not overlaps(s, s + size, blocked, AUTO_CLEAR):
            return s
    return None


def plan_svs(recs, preset, bg_sv, rng_sel, n_mob, end_pad):
    """SV events per contig: (orig_start 1-based, orig_end, kind, payload)."""
    plan = {r["id"]: [] for r in recs}
    dropped = []
    near_bg = lambda cid, a, b: overlaps(a, b, [(s, e) for c, s, e in bg_sv if c == cid], WINDOW_BG)
    if preset == "ecoli":
        r = recs[0]
        ev = [(*r["mobile"][n], "MOB", n) for n in ECOLI["mob"]]
        ev += [(p, p, "BLOCK", n) for p, n in ECOLI["blocks"]]
        ev += [(s, e, "INV", None) for s, e in ECOLI["inv"]]
        for x in sorted(ev):
            (dropped if near_bg(r["id"], x[0], x[1]) else plan[r["id"]]).append(x)
        return plan, dropped
    # auto: isolated mobile elements, then blocks and inversions in clear unique sequence
    nuclear = [r for r in recs if not r["organelle"]]
    cands = []
    for r in nuclear:
        for name, (s, e) in r["mobile"].items():
            others = [(a, b) for a, b in r["avoid"] if not (a >= s and b <= e)]  # LTRs inside the element are fine
            if s > end_pad and e < len(r["seq"]) - end_pad and not overlaps(s, e, others, AUTO_CLEAR) \
                    and not near_bg(r["id"], s, e):
                cands.append((r["id"], s, e, name))
    for cid, s, e, name in sorted(rng_sel.sample(cands, min(n_mob, len(cands)))):
        plan[cid].append((s, e, "MOB", name))
    weights = [len(r["seq"]) for r in nuclear]
    for kind, sizes in (("BLOCK", AUTO_BLOCKS), ("INV", AUTO_INV)):
        for size in sizes:
            for _ in range(200):
                r = rng_sel.choices(nuclear, weights)[0]
                blocked = r["avoid"] + [(s, e) for c, s, e in bg_sv if c == r["id"]] \
                    + [(a, b) for a, b, *_ in plan[r["id"]]]
                s = pick_site(rng_sel, len(r["seq"]), size if kind == "INV" else 1, blocked, end_pad, 200)
                if s is not None:
                    plan[r["id"]].append((s, s, kind, size) if kind == "BLOCK" else (s, s + size - 1, kind, None))
                    break
            else:
                print(f"WARNING: no clear site for {kind} {size}", file=sys.stderr)
    for cid in plan:
        plan[cid].sort()
    return plan, dropped


def plan_small(recs, plan, bg_sv, bg_small, rng_small, n_snps, n_indels, end_pad):
    """Small events per contig: (orig_pos, orig_pos, 'SNP'|'SINS'|'SDEL', payload)."""
    nuclear = [r for r in recs if not r["organelle"]]
    weights = [len(r["seq"]) for r in nuclear]
    taken = {r["id"]: [] for r in recs}
    small = {r["id"]: [] for r in recs}
    kinds = ["SNP"] * n_snps + ["INDEL"] * n_indels
    for kind in kinds:
        for _ in range(1000):
            r = rng_small.choices(nuclear, weights)[0]
            cid, L = r["id"], len(r["seq"])
            p = rng_small.randint(max(end_pad, 2) + 1, L - max(end_pad, 12) - 1)
            if overlaps(p, p, [(a, b) for a, b, *_ in plan[cid]], SMALL_SV_PAD) \
                    or overlaps(p, p, [(s, e) for c, s, e in bg_sv if c == cid], EXCLUDE_PAD) \
                    or overlaps(p, p, [(s, e) for c, s, e in bg_small if c == cid], SMALL_BG_PAD) \
                    or overlaps(p, p, taken[cid], SMALL_SPACING) or r["seq"][p - 2:p + 11].count("N"):
                continue
            if kind == "SNP":
                ev = (p, p, "SNP", rng_small.choice([b for b in "ACGT" if b != r["seq"][p - 1]]))
            elif rng_small.random() < 0.5:
                k = rng_small.randint(1, 10)
                ev = (p, p, "SINS", "".join(rng_small.choice("ACGT") for _ in range(k)))
            else:
                ev = (p, p + rng_small.randint(1, 10) - 1, "SDEL", None)
            taken[cid].append((ev[0], ev[1]))
            small[cid].append(ev)
            break
    return small


# ---------------------------------------------------------------- build
def apply_events(seq, events, rng_block):
    """Apply sorted, non-overlapping events. Returns (M seq, sv truth, small truth, edits for lifting)."""
    out, cursor, shift = [], 0, 0
    sv, sm, edits = [], [], []   # edits: (orig_a, orig_b 0-based half-open, delta)
    for s, e, kind, payload in events:
        if kind == "MOB":
            a, b, repl = s - 1, e, ""
            pos = s - 1 + shift
            sv.append((pos, pos + 1, "INS", e - s + 1, payload))
        elif kind == "BLOCK":
            a, b, repl = s, s, "".join(rng_block.choice("ACGT") for _ in range(payload))
            sv.append((s + shift, s + shift + payload, "DEL", payload, f"block{payload}"))
        elif kind == "INV":
            a, b, repl = s - 1, e, revcomp(seq[s - 1:e])
            sv.append((s - 1 + shift, e + shift, "INV", e - s + 1, f"inv{e - s + 1}"))
        elif kind == "SNP":
            a, b, repl = s - 1, s, payload
            sm.append((s + shift, payload, seq[s - 1], "SNP"))
        elif kind == "SINS":     # extra bases in M -> sample has a deletion
            a, b, repl = s, s, payload
            sm.append((s + shift, seq[s - 1] + payload, seq[s - 1], "DEL"))
        elif kind == "SDEL":     # bases missing from M -> sample has an insertion
            a, b, repl = s - 1, e, ""
            sm.append((s - 1 + shift, seq[s - 2], seq[s - 2] + seq[s - 1:e], "INS"))
        out.append(seq[cursor:a]); out.append(repl); cursor = b
        d = len(repl) - (b - a)
        if d:
            edits.append((a, b, d))
        shift += d
    out.append(seq[cursor:])
    return "".join(out), sv, sm, edits


def lift(edits, p):
    """1-based original position -> M position (None if the base was removed)."""
    d = 0
    for a, b, delta in edits:
        if delta < 0 and a < p <= b:
            return None
        if p > b or (delta > 0 and p > a):
            d += delta
    return p + d


def vcf_header(f, contigs):
    f.write("##fileformat=VCFv4.2\n")
    for cid, L in contigs:
        f.write(f"##contig=<ID={cid},length={L}>\n")
    for k, d in (("SVTYPE", "String"), ("SVLEN", "Integer"), ("END", "Integer"), ("EVENT", "String")):
        f.write(f'##INFO=<ID={k},Number=1,Type={d},Description="{k}">\n')
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n")


def complement(contigs, masks):
    """Intervals of each contig not covered by masks."""
    out = {}
    for cid, L in contigs:
        cur, keep = 0, []
        for a, b in sorted(masks.get(cid, [])):
            if a > cur:
                keep.append((cur, min(a, L)))
            cur = max(cur, b)
        if cur < L:
            keep.append((cur, L))
        out[cid] = keep
    return out


def write_bed(path, contigs, ivs):
    with open(path, "w") as f:
        for cid, _ in contigs:
            for a, b in ivs.get(cid, []):
                f.write(f"{cid}\t{a}\t{b}\n")


def write_include(path, contigs, masks):
    write_bed(path, contigs, complement(contigs, masks))


def build(args):
    recs = read_gbk(args.gbk)
    bg_sv = [s for v in args.background for s in read_vcf_svs(v)]
    bg_small = [s for v in args.bg_small for s in read_vcf_small(v)]
    end_pad = args.end_pad if args.end_pad is not None else (0 if args.preset == "ecoli" else 30_000)
    plan, dropped = plan_svs(recs, args.preset, bg_sv, random.Random(args.seed + 1), args.n_mob, end_pad)
    for ev in dropped:
        print(f"DROPPED (background SV within {WINDOW_BG} bp): {ev}", file=sys.stderr)
    small = plan_small(recs, plan, bg_sv, bg_small, random.Random(args.seed + 2),
                       args.snps, args.indels, max(end_pad, 1000) if args.snps + args.indels else 0)

    rng_block = random.Random(args.seed)   # block sequences only: keeps the ecoli SV benchmark reproducible
    o = Path(args.out); o.mkdir(parents=True, exist_ok=True)
    mrecs, contigs, sv_truth, sm_truth = [], [], [], []
    masks_sv, masks_small, repeats = {}, {}, []
    for r in recs:
        cid = r["id"]
        events = sorted(plan[cid] + small[cid], key=lambda x: (x[0], x[1]))
        mseq, sv, sm, edits = apply_events(r["seq"], events, rng_block)
        mrecs.append((cid, mseq)); contigs.append((cid, len(mseq)))
        sv_truth += [(cid, *t) for t in sv]
        sm_truth += [(cid, *t) for t in sm]
        L = len(mseq)
        lifted = lambda spans, pad: [(max(0, la - pad), lb + pad) for s, e in spans
                                     for la, lb in [(lift(edits, s), lift(edits, e))] if la and lb]
        sv_bg = [(s, e) for c, s, e in bg_sv if c == cid]
        sm_bg = [(s, e) for c, s, e in bg_small if c == cid]
        masks_sv[cid] = lifted(sv_bg, EXCLUDE_PAD)
        masks_small[cid] = lifted(sv_bg, EXCLUDE_PAD) + lifted(sm_bg, SMALL_BG_PAD) \
            + [(t[0] - SMALL_SV_PAD, t[1] + SMALL_SV_PAD) for t in sv]
        if r["organelle"]:
            masks_small[cid].append((0, L))
        elif end_pad:
            masks_small[cid] += [(0, end_pad), (L - end_pad, L)]
        for s, e in r["avoid"]:
            ls, le = lift(edits, s), lift(edits, e)
            if ls and le:
                repeats.append((cid, ls - 1, le))

    write_fasta(o / "mutref.fa", mrecs)
    with open(o / "truth.vcf", "w") as f:
        vcf_header(f, contigs)
        seqs = dict(mrecs)
        for i, (cid, pos, end, typ, n, name) in enumerate(sv_truth, 1):
            svlen = -n if typ == "DEL" else n
            f.write(f"{cid}\t{pos}\ttruth{i}\t{seqs[cid][pos - 1]}\t<{typ}>\t.\tPASS\t"
                    f"SVTYPE={typ};SVLEN={svlen};END={end};EVENT={name}\tGT\t1/1\n")
    with open(o / "truth_small.vcf", "w") as f:
        vcf_header(f, contigs)
        for i, (cid, pos, ref, alt, typ) in enumerate(sm_truth, 1):
            assert dict(mrecs)[cid][pos - 1:pos - 1 + len(ref)] == ref, (cid, pos, ref)
            f.write(f"{cid}\t{pos}\tsmall{i}\t{ref}\t{alt}\t.\tPASS\tSVTYPE={typ}\tGT\t1/1\n")
    write_include(o / "include.bed", contigs, masks_sv)
    write_include(o / "include_small.bed", contigs, masks_small)
    with open(o / "repeats.bed", "w") as f:
        for cid, a, b in sorted(repeats):
            f.write(f"{cid}\t{a}\t{b}\n")
    # stratified small-variant regions: unique = include minus repeats; repeats = include minus unique
    rep = {}
    for cid, a, b in repeats:
        rep.setdefault(cid, []).append((a, b))
    unique = complement(contigs, {c: masks_small.get(c, []) + rep.get(c, []) for c, _ in contigs})
    write_bed(o / "include_small_unique.bed", contigs, unique)
    write_include(o / "include_small_repeats.bed", contigs,
                  {c: masks_small.get(c, []) + unique.get(c, []) for c, _ in contigs})

    tot_o, tot_m = sum(len(r["seq"]) for r in recs), sum(L for _, L in contigs)
    print(f"M length {tot_m} (orig {tot_o}); {len(sv_truth)} truth SVs; {len(sm_truth)} small variants; "
          f"{len(bg_sv)} background SVs, {len(bg_small)} background small variants masked", file=sys.stderr)
    for t in sv_truth:
        print("TRUTH", *t, sep="\t")


# ---------------------------------------------------------------- scoring helpers
def fasta_lengths(path):
    lens, cur = {}, None
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                cur = line[1:].split()[0]; lens[cur] = 0
            else:
                lens[cur] += len(line.strip())
    return lens


def paf_inv(args):
    """Assembly blocks aligned on the minority strand of their contig = inversions."""
    rows = [l.split("\t") for l in Path(args.paf).read_text().splitlines() if l]
    strand_len = {}
    for r in rows:
        strand_len.setdefault(r[0], {"+": 0, "-": 0})[r[4]] += int(r[3]) - int(r[2])
    with open(args.out, "w") as f:
        vcf_header(f, fasta_lengths(args.ref).items())
        for r in sorted(rows, key=lambda r: (r[5], int(r[7]))):
            major = max(strand_len[r[0]], key=strand_len[r[0]].get)
            ts, te = int(r[7]), int(r[8])
            if r[4] != major and te - ts >= 1000 and int(r[11]) >= 30:
                f.write(f"{r[5]}\t{ts + 1}\tinv_{ts}\tN\t<INV>\t.\tPASS\t"
                        f"SVTYPE=INV;SVLEN={te - ts};END={te}\tGT\t1/1\n")


def breseq(args):
    truth = []
    for l in Path(args.truth).read_text().splitlines():
        if l.startswith("#"): continue
        c = l.split("\t"); info = dict(kv.split("=") for kv in c[7].split(";"))
        truth.append((c[0], int(c[1]), int(info["END"]), info["SVTYPE"], info["EVENT"]))
    muts, evid = [], []
    for l in Path(args.gd).read_text().splitlines():
        c = l.split("\t")
        if len(c) < 5 or l.startswith("#"): continue
        if c[0] in ("DEL", "INS", "MOB", "INV", "AMP", "SUB", "CON"):
            size = int(c[5]) if c[0] in ("DEL", "INV", "AMP") and c[5].isdigit() else 0
            if c[0] == "INS": size = len(c[5])
            if c[0] == "MOB" or size >= 50:
                muts.append((c[0], c[3], int(c[4]), int(c[4]) + max(size, 1)))
        elif c[0] == "JC":
            evid.append(("JC", c[3], int(c[4]), int(c[4]))); evid.append(("JC", c[6], int(c[7]), int(c[7])))
        elif c[0] == "MC":
            evid.append(("MC", c[3], int(c[4]), int(c[5])))
    hit = lambda t, x: t[0] == x[1] and x[2] - 1000 <= t[2] and t[1] <= x[3] + 1000
    used = set()
    for t in truth:
        m = [x for x in muts if hit(t, x)]
        used.update(m)
        ev = [x for x in evid if hit(t, x)]
        status = f"called ({','.join(sorted({x[0] for x in m}))})" if m else \
                 (f"evidence only ({','.join(sorted({x[0] for x in ev}))})" if ev else "missed")
        print(f"BRESEQ\t{t[4]}\t{t[3]}\t{t[0]}:{t[1]}\t{status}")
    fps = [x for x in muts if x not in used]
    print(f"BRESEQ_SUMMARY\tcalled={sum(1 for t in truth if any(hit(t, x) for x in muts))}"
          f"/{len(truth)}\tother_SV_mutations={len(fps)}")
    for x in fps:
        print("BRESEQ_OTHER", *x, sep="\t")


def diploid(args):
    """In-silico diploid truth: reference strain reads + second strain reads, aligned to the reference.

    The second strain's differences from the reference (paftools call on its assembly) become
    heterozygous truth inside its confident regions (covered by exactly one assembly contig).
    Masked: background differences of the reference-strain sample itself, organelles, contig ends.
    """
    lens = [(l.split("\t")[0], int(l.split("\t")[1])) for l in Path(args.fai).read_text().splitlines()]
    conf = {}
    for l in Path(args.confident).read_text().splitlines():
        c, a, b = l.split("\t")[:3]
        conf.setdefault(c, []).append((int(a), int(b)))
    masks = {c: [] for c, _ in lens}
    for c, L in lens:   # outside confident regions
        cur = 0
        for a, b in sorted(conf.get(c, [])):
            if a > cur: masks[c].append((cur, a))
            cur = max(cur, b)
        masks[c].append((cur, L))
        if c in args.exclude_contig:
            masks[c].append((0, L))
        else:
            masks[c] += [(0, args.end_pad), (max(0, L - args.end_pad), L)]
    for v in args.bg_sv:
        for c, s, e in read_vcf_svs(v):
            masks.setdefault(c, []).append((max(0, s - EXCLUDE_PAD), e + EXCLUDE_PAD))
    for v in args.bg_small:
        for c, s, e in read_vcf_small(v):
            masks.setdefault(c, []).append((max(0, s - SMALL_BG_PAD), e + SMALL_BG_PAD))
    o = Path(args.out); o.mkdir(parents=True, exist_ok=True)
    write_include(o / "include.bed", lens, masks)
    inc = complement(lens, masks)
    inside = lambda c, p: any(a < p <= b for a, b in inc.get(c, []))
    n = {"small": 0, "sv": 0}
    with open(o / "truth_small.vcf", "w") as fs, open(o / "truth.vcf", "w") as fv:
        for f in (fs, fv):
            vcf_header(f, lens)
        for line in Path(args.vcf).read_text().splitlines():
            if line.startswith("#"):
                continue
            c = line.split("\t")
            ref, alt = c[3], c[4]
            d = len(alt) - len(ref)
            if not inside(c[0], int(c[1])) or "," in alt:
                continue
            if abs(d) >= 50:
                typ = "INS" if d > 0 else "DEL"
                fv.write(f"{c[0]}\t{c[1]}\tsv{n['sv']}\t{ref}\t{alt}\t.\tPASS\t"
                         f"SVTYPE={typ};SVLEN={d};END={int(c[1]) + len(ref) - 1};EVENT={typ}{abs(d)}_{c[0]}_{c[1]}\tGT\t0/1\n")
                n["sv"] += 1
            else:
                fs.write(f"{c[0]}\t{c[1]}\tsm{n['small']}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t0/1\n")
                n["small"] += 1
    bp = sum(b - a for iv in inc.values() for a, b in iv)
    print(f"diploid truth: {n['small']} small + {n['sv']} SVs heterozygous in {bp} bp", file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd", required=True)
    a = sp.add_parser("fasta"); a.add_argument("gbk"); a.add_argument("out")
    a = sp.add_parser("build"); a.add_argument("gbk")
    a.add_argument("background", nargs="*", help="background SV VCFs (reads vs unedited reference)")
    a.add_argument("--bg-small", nargs="*", default=[], help="background small-variant VCFs")
    a.add_argument("--out", required=True)
    a.add_argument("--preset", choices=["ecoli", "auto"], default="ecoli")
    a.add_argument("--n-mob", type=int, default=6, help="auto: mobile elements to remove")
    a.add_argument("--snps", type=int, default=0)
    a.add_argument("--indels", type=int, default=0)
    a.add_argument("--end-pad", type=int, default=None, help="keep events this far from contig ends "
                   "(default 0 for ecoli, 30000 for auto: subtelomeres)")
    a.add_argument("--seed", type=int, default=42)
    a = sp.add_parser("diploid"); a.add_argument("vcf"); a.add_argument("confident"); a.add_argument("fai")
    a.add_argument("--bg-sv", nargs="*", default=[]); a.add_argument("--bg-small", nargs="*", default=[])
    a.add_argument("--exclude-contig", nargs="*", default=[]); a.add_argument("--end-pad", type=int, default=30_000)
    a.add_argument("--out", required=True)
    a = sp.add_parser("paf_inv"); a.add_argument("paf"); a.add_argument("out"); a.add_argument("ref")
    a = sp.add_parser("breseq"); a.add_argument("truth"); a.add_argument("gd")
    args = p.parse_args()
    if args.cmd == "fasta":
        write_fasta(args.out, [(r["id"], r["seq"]) for r in read_gbk(args.gbk)])
    else:
        {"build": build, "diploid": diploid, "paf_inv": paf_inv, "breseq": breseq}[args.cmd](args)


if __name__ == "__main__":
    main()
