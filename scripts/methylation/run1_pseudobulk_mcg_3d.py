#!/usr/bin/env python3
"""
Cluster Run 1: Quantitative single-cell pseudobulk mCG & mCH (GSE215353 human, GSE132489 mouse)
and cell-type-resolved 3D chromatin contact extraction (snm3C-seq / PLAC-seq)
across both the AP1S2 (chrX) and AP1S1 (human chr7 / mouse chr5) loci.

First-class cell classes: ODC, OPC, ASC, MGC, EXC (cortical excitatory neurons), and VIP (VIP interneurons).
Both mCG (CG*) and mCH (CA*, CT*, CC*) are extracted in a SINGLE pass over each ALLC file.
All coordinates are exact Ensembl-lifted / canonical-transcript annotation coordinates
(human AP1S1: ENST00000337619; mouse Ap1s1: ENSMUST00000111080; no interpolation).
Statistical test selection is explicit (--stat-test fisher|ztest; no silent fallback)
and recorded in stats_run1.json.

Usage:
  # Run built-in planted controls (no external data required):
  python3 run1_pseudobulk_mcg_3d.py --self-test --stat-test fisher
  python3 run1_pseudobulk_mcg_3d.py --self-test --stat-test ztest

  # Run on cluster data:
  python3 run1_pseudobulk_mcg_3d.py \
      --methyl-manifest methyl_manifest.tsv \
      --out-dir results_run1 \
      --subwindow-bp 100 \
      --stat-test fisher \
      [--cool-manifest cool_manifest.tsv] \
      [--loops-manifest loops_manifest.tsv]

Manifest formats (tab-separated with header):
  methyl_manifest.tsv:
    species    assembly  cell_class  donor     format  path
    human      GRCh38    ODC         H19_30_001 allc   /path/to/ODC.H19.allc.tsv.gz
    human      GRCh38    ASC         H19_30_001 allc   /path/to/ASC.H19.allc.tsv.gz
    human      GRCh38    EXC         H19_30_001 allc   /path/to/L23_IT.H19.allc.tsv.gz
    human      GRCh38    VIP         H19_30_001 allc   /path/to/VIP.H19.allc.tsv.gz
    mouse      mm10      ODC         CEMBA_M1   allc   /path/to/ODC.M1.allc.tsv.gz
    mouse      mm10      EXC         CEMBA_M1   allc   /path/to/IT_L23.M1.allc.tsv.gz
    mouse      mm10      VIP         CEMBA_M1   allc   /path/to/CGE_Vip.M1.allc.tsv.gz
    ...
    Supported `format`: "allc" (.tsv.gz with .tbi index, or plain/gz TSV) or "bigwig" (.bw; mCG only).
    Supported `cell_class`: ODC, OPC, ASC, MGC, EXC, VIP (aliases NEU/L23_IT/IT_L23 -> EXC; CGE_VIP/CGE-VIP -> VIP).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

FIRST_CLASS_GLIA = ("ODC", "OPC", "ASC", "MGC")
FIRST_CLASS_NEURONS = ("EXC", "VIP")
FIRST_CLASS_CELLS = ("ODC", "OPC", "ASC", "MGC", "EXC", "VIP")
CELL_CLASS_ALIASES = {
    "ODC": "ODC",
    "OPC": "OPC",
    "ASC": "ASC",
    "MGC": "MGC",
    "EXC": "EXC",
    "NEU": "EXC",
    "L23_IT": "EXC",
    "IT_L23": "EXC",
    "VIP": "VIP",
    "CGE_VIP": "VIP",
    "CGE-VIP": "VIP",
}
ALLOWED_STAT_TESTS = ("fisher", "ztest")
BACKGROUND_LOCI = {"desert_bg", "desert_bg_excl", "AP1S1_intergenic_bg"}
# Backgrounds that must contain NO tested locus (asserted by control C14).
CLEAN_BACKGROUND_LOCI = ("AP1S1_intergenic_bg", "desert_bg_excl")


@dataclass(frozen=True)
class Locus:
    name: str
    gene: str
    species: str
    assembly: str
    chrom: str
    start: int  # 1-based inclusive
    end: int    # 1-based inclusive
    note: str = ""
    exclude: Tuple[Tuple[int, int], ...] = ()  # 1-based inclusive intervals removed from this locus

    @property
    def width(self) -> int:
        """Raw span. Unchanged by `exclude`, so sub-window binning stays stable."""
        return self.end - self.start + 1

    @property
    def net_width(self) -> int:
        """Span minus the excluded intervals: the real denominator for a cleaned background."""
        return sum(e - s + 1 for s, e in kept_intervals(self))


def merge_intervals(ivs: Iterable[Tuple[int, int]]) -> Tuple[Tuple[int, int], ...]:
    """Merge overlapping or adjacent 1-based inclusive intervals."""
    out: List[List[int]] = []
    for s_, e_ in sorted(ivs):
        if out and s_ <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e_)
        else:
            out.append([s_, e_])
    return tuple((a, b) for a, b in out)


def kept_intervals(locus: "Locus") -> List[Tuple[int, int]]:
    """The locus span with its excluded intervals removed, as disjoint gaps."""
    if not locus.exclude:
        return [(locus.start, locus.end)]
    kept: List[Tuple[int, int]] = []
    cur = locus.start
    for s_, e_ in locus.exclude:
        if s_ > cur:
            kept.append((cur, min(s_ - 1, locus.end)))
        cur = max(cur, e_ + 1)
    if cur <= locus.end:
        kept.append((cur, locus.end))
    return [(a, b) for a, b in kept if a <= b]


def build_excluded_background(loci: List["Locus"], bg_name: str, new_name: str) -> "Locus":
    """
    Build <bg_name>_excl: the background span minus the UNION of every tested locus
    inside it on the same chromosome.

    Union, not a per-locus read subtraction: promoter_refgene overlaps promoter_ensembl
    in human, and element1_dip_w1/w2 sit inside element1 in mouse, so subtracting each
    locus separately would double-subtract the shared CpGs. The union gives the exact
    non-overlapping denominator and also strips the unmethylated half of the AP1S2
    promoter CpG island out of the background.
    """
    bg = next(l for l in loci if l.name == bg_name)
    raw: List[Tuple[int, int]] = []
    for l in loci:
        if l.name in BACKGROUND_LOCI or l.chrom != bg.chrom:
            continue
        s_, e_ = max(l.start, bg.start), min(l.end, bg.end)
        if s_ <= e_:
            raw.append((s_, e_))
    merged = merge_intervals(raw)
    n_excl = sum(e - s + 1 for s, e in merged)
    return Locus(
        new_name, bg.gene, bg.species, bg.assembly, bg.chrom, bg.start, bg.end,
        f"{bg_name} minus the union of all tested {bg.gene} loci "
        f"({n_excl:,} bp in {len(merged)} intervals removed from {bg.width:,} bp)",
        merged,
    )


# Exact lifted & annotation-defined coordinates (1-based inclusive).
# - AP1S2: mouse mm10 TSS is exact Ensembl lift GRCm39 162,691,623 -> GRCm38/mm10 163,908,627.
# - AP1S1: canonical Ensembl transcripts human ENST00000337619 (chr7, +) and mouse ENSMUST00000111080 (chr5, -).
# - AP1S1_intergenic_bg: excludes SERPINE1, AP1S1, VGF, and mouse ODC_320611.
LOCI: Dict[Tuple[str, str], List[Locus]] = {
    ("human", "GRCh38"): [
        # AP1S2 (chrX, minus strand)
        Locus("promoter_ensembl", "AP1S2", "human", "GRCh38", "chrX", 15854705, 15856705, "Ensembl TSS 15,855,705 +/- 1 kb"),
        Locus("promoter_refgene", "AP1S2", "human", "GRCh38", "chrX", 15853813, 15855813, "refGene TSS ~900 bp offset +/- 1 kb"),
        Locus("element1", "AP1S2", "human", "GRCh38", "chrX", 15873295, 15874360, "17.6 kb upstream of AP1S2"),
        Locus("ODC_445421", "AP1S2", "human", "GRCh38", "chrX", 15886910, 15887375, "Lifted mouse ODC_445421 ortholog (31.2 kb upstream)"),
        Locus("element2", "AP1S2", "human", "GRCh38", "chrX", 16023956, 16024956, "168 kb upstream of AP1S2"),
        Locus("desert_bg", "AP1S2", "human", "GRCh38", "chrX", 15855705, 16123545, "AP1S2-GRPR upstream gene desert (~268 kb)"),
        # AP1S1 (chr7, plus strand, ENST00000337619)
        Locus("AP1S1_promoter", "AP1S1", "human", "GRCh38", "chr7", 101153476, 101155476, "ENST00000337619 TSS 101,154,476 +/- 1 kb"),
        Locus("AP1S1_intron1", "AP1S1", "human", "GRCh38", "chr7", 101154518, 101156593, "ENST00000337619 intron 1 (2,076 bp)"),
        Locus("AP1S1_gene_body", "AP1S1", "human", "GRCh38", "chr7", 101154518, 101161276, "ENST00000337619 gene body (post-exon 1 to 3' end)"),
        Locus("AP1S1_intron1_postprom", "AP1S1", "human", "GRCh38", "chr7", 101155477, 101156593, "ENST00000337619 intron 1 minus promoter CpG island (1,117 bp of 2,076)"),
        Locus("AP1S1_gene_body_postprom", "AP1S1", "human", "GRCh38", "chr7", 101155477, 101161276, "ENST00000337619 gene body minus promoter CpG island (5,800 bp of 6,759)"),
        Locus("AP1S1_3utr", "AP1S1", "human", "GRCh38", "chr7", 101160567, 101161276, "ENST00000337619 3' UTR (710 bp)"),
        Locus("AP1S1_intergenic_bg", "AP1S1", "human", "GRCh38", "chr7", 101141000, 101152000, "Clean SERPINE1-AP1S1 intergenic background (11 kb)"),
    ],
    ("mouse", "mm10"): [
        # Ap1s2 (chrX, plus strand)
        Locus("promoter_ensembl", "AP1S2", "mouse", "mm10", "chrX", 163907627, 163909627, "Lifted mm10 Ap1s2 TSS 163,908,627 +/- 1 kb"),
        Locus("element1", "AP1S2", "mouse", "mm10", "chrX", 163885491, 163886448, "Exact lifted mouse Element 1 (958 bp)"),
        Locus("element1_dip_w1", "AP1S2", "mouse", "mm10", "chrX", 163885891, 163885990, "100 bp sub-window 1 (mm9 160,323,823)"),
        Locus("element1_dip_w2", "AP1S2", "mouse", "mm10", "chrX", 163885991, 163886090, "100 bp sub-window 2 (mm9 160,323,923; OPC/ASC dip ~163,885,990)"),
        Locus("ODC_445421", "AP1S2", "mouse", "mm10", "chrX", 163880787, 163881206, "Mouse ODC_445421 DMR (420 bp, 27.4 kb upstream)"),
        Locus("element2", "AP1S2", "mouse", "mm10", "chrX", 163663402, 163664215, "Exact lifted mouse Element 2 (814 bp)"),
        Locus("desert_bg", "AP1S2", "mouse", "mm10", "chrX", 163663000, 163908627, "Mouse Ap1s2 upstream desert background (to lifted TSS 163,908,627)"),
        # Ap1s1 (chr5, minus strand, ENSMUST00000111080)
        Locus("AP1S1_promoter", "AP1S1", "mouse", "mm10", "chr5", 137045151, 137047151, "ENSMUST00000111080 lifted mm10 TSS 137,046,151 +/- 1 kb"),
        Locus("AP1S1_intron1", "AP1S1", "mouse", "mm10", "chr5", 137043243, 137046007, "ENSMUST00000111080 lifted mm10 intron 1 (2,765 bp)"),
        Locus("AP1S1_gene_body", "AP1S1", "mouse", "mm10", "chr5", 137034993, 137046007, "ENSMUST00000111080 lifted mm10 gene body (11,015 bp)"),
        Locus("AP1S1_intron1_postprom", "AP1S1", "mouse", "mm10", "chr5", 137043243, 137045150, "ENSMUST00000111080 lifted mm10 intron 1 minus promoter CpG island (1,908 bp of 2,765)"),
        Locus("AP1S1_gene_body_postprom", "AP1S1", "mouse", "mm10", "chr5", 137034993, 137045150, "ENSMUST00000111080 lifted mm10 gene body minus promoter CpG island (10,158 bp of 11,015)"),
        Locus("AP1S1_3utr", "AP1S1", "mouse", "mm10", "chr5", 137034993, 137035743, "ENSMUST00000111080 lifted mm10 3' UTR (751 bp)"),
        Locus("AP1S1_ODC_320611", "AP1S1", "mouse", "mm10", "chr5", 137051350, 137051850, "Mouse ODC_320611 DMR (501 bp, 5.2 kb upstream; rodent-specific sequence)"),
        Locus("AP1S1_intergenic_bg", "AP1S1", "mouse", "mm10", "chr5", 137053646, 137060646, "Clean Serpine1-Ap1s1 intergenic background excluding ODC_320611 (7 kb)"),
    ],
}

for _bg_key in (("human", "GRCh38"), ("mouse", "mm10")):
    LOCI[_bg_key].append(build_excluded_background(LOCI[_bg_key], "desert_bg", "desert_bg_excl"))


SHARED_SPECIES_LOCI = (
    "promoter_ensembl",
    "element1",
    "ODC_445421",
    "element2",
    "desert_bg_excl",
    "AP1S1_promoter",
    "AP1S1_intron1",
    "AP1S1_gene_body",
    "AP1S1_intron1_postprom",
    "AP1S1_gene_body_postprom",
    "AP1S1_3utr",
    "AP1S1_intergenic_bg",
)

HUMAN_3D_ANCHORS: Dict[str, Tuple[str, int, int]] = {
    "AP1S2_TSS": ("chrX", 15850705, 15860705),
    "Element1": ("chrX", 15868828, 15878828),
    "ODC_445421": ("chrX", 15882143, 15892143),
    "Element2": ("chrX", 16019456, 16029456),
    "GRPR_TSS": ("chrX", 16118545, 16128545),
}

HUMAN_3D_PAIRS: List[Tuple[str, str]] = [
    ("AP1S2_TSS", "Element1"),
    ("AP1S2_TSS", "ODC_445421"),
    ("AP1S2_TSS", "Element2"),
    ("Element1", "Element2"),
    ("Element2", "GRPR_TSS"),
    ("AP1S2_TSS", "GRPR_TSS"),
]


def _normal_two_sided_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def two_proportion_test(
    mc1: int,
    cov1: int,
    mc2: int,
    cov2: int,
    stat_test: str = "fisher",
) -> Tuple[Optional[float], Optional[float], str]:
    """
    Explicit two-proportion test with NO silent fallback between methods.
    - stat_test='fisher': two-sided Fisher's exact test (requires scipy; raises if absent).
    - stat_test='ztest': two-sided pooled normal-approximation z-test (stdlib only).
    Returns (diff = p2 - p1, two_sided_p, test_name).
    """
    if stat_test not in ALLOWED_STAT_TESTS:
        raise ValueError(f"Unsupported stat_test '{stat_test}'; choose one of {ALLOWED_STAT_TESTS}")
    if cov1 <= 0 or cov2 <= 0:
        return None, None, stat_test

    p1 = mc1 / cov1
    p2 = mc2 / cov2
    diff = p2 - p1

    if stat_test == "fisher":
        try:
            from scipy.stats import fisher_exact  # type: ignore
        except ImportError as exc:
            raise RuntimeError(
                "stat_test='fisher' requires scipy, which is not installed in this environment. "
                "Install scipy or explicitly pass --stat-test ztest."
            ) from exc
        _, pval = fisher_exact([[mc1, cov1 - mc1], [mc2, cov2 - mc2]], alternative="two-sided")
        return diff, float(pval), "fisher_exact_two_sided"

    p_pool = (mc1 + mc2) / (cov1 + cov2)
    se = math.sqrt(max(p_pool * (1.0 - p_pool) * (1.0 / cov1 + 1.0 / cov2), 0.0))
    if se == 0.0:
        return diff, 1.0, "two_proportion_ztest_two_sided"
    z = diff / se
    return diff, _normal_two_sided_p(z), "two_proportion_ztest_two_sided"


def classify_cytosine_context(ctx: str) -> Optional[str]:
    """Return 'CG' for CG* contexts, 'CH' for CA*/CT*/CC* contexts, else None."""
    c = ctx.upper()
    if len(c) < 2 or c[0] != "C":
        return None
    if c[1] == "G":
        return "CG"
    if c[1] in ("A", "T", "C"):
        return "CH"
    return None


def iter_allc_region(path: Path, chrom: str, start: int, end: int) -> Iterable[Tuple[int, str, int, int]]:
    """
    Yield (pos, ctx_class ['CG'|'CH'], mc, cov) within [start, end] (1-based inclusive)
    in a single pass over an ALLC file (chrom, pos, strand, context, mc, cov[, pval]).
    Uses tabix if .tbi exists and tabix is installed; otherwise streams gzip/plain text.
    """
    tbi = Path(str(path) + ".tbi")
    if tbi.exists() and shutil.which("tabix"):
        for chrom_try in (chrom, chrom.replace("chr", "")):
            cmd = ["tabix", str(path), f"{chrom_try}:{start}-{end}"]
            proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
            if proc.returncode == 0 and proc.stdout:
                for line in proc.stdout.splitlines():
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split("\t")
                    if len(parts) < 6:
                        continue
                    pos = int(parts[1])
                    if not (start <= pos <= end):
                        continue
                    cclass = classify_cytosine_context(parts[3])
                    if cclass is None:
                        continue
                    yield pos, cclass, int(parts[4]), int(parts[5])
                return
        return

    opener = gzip.open if str(path).endswith(".gz") else open
    accepted_chroms = {chrom, chrom.replace("chr", "")}
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            if parts[0] not in accepted_chroms:
                continue
            pos = int(parts[1])
            if pos < start or pos > end:
                continue
            cclass = classify_cytosine_context(parts[3])
            if cclass is None:
                continue
            yield pos, cclass, int(parts[4]), int(parts[5])


def extract_locus_allc(
    path: Path,
    locus: Locus,
    subwindow_bp: int,
) -> Tuple[Dict[str, object], List[Dict[str, object]]]:
    """Extract read-weighted mCG AND mCH in a single pass for a locus and exact fixed-width sub-windows."""
    if subwindow_bp <= 0:
        raise ValueError(f"subwindow_bp must be positive, got {subwindow_bp}")

    cg_mc = cg_cov = 0
    ch_mc = ch_cov = 0
    cpg_positions = set()
    ch_positions = set()

    n_bins = math.ceil(locus.width / subwindow_bp)
    bin_cg_mc = [0] * n_bins
    bin_cg_cov = [0] * n_bins
    bin_ch_mc = [0] * n_bins
    bin_ch_cov = [0] * n_bins
    bin_cpgs = [set() for _ in range(n_bins)]

    excl = locus.exclude
    for pos, cclass, mc, cov in iter_allc_region(path, locus.chrom, locus.start, locus.end):
        if cov <= 0:
            continue
        if excl and any(s_ <= pos <= e_ for s_, e_ in excl):
            continue
        idx = (pos - locus.start) // subwindow_bp
        if cclass == "CG":
            cg_mc += mc
            cg_cov += cov
            cpg_positions.add(pos)
            if 0 <= idx < n_bins:
                bin_cg_mc[idx] += mc
                bin_cg_cov[idx] += cov
                bin_cpgs[idx].add(pos)
        else:
            ch_mc += mc
            ch_cov += cov
            ch_positions.add(pos)
            if 0 <= idx < n_bins:
                bin_ch_mc[idx] += mc
                bin_ch_cov[idx] += cov

    summary = {
        "mc": cg_mc,
        "cov": cg_cov,
        "n_cpgs": len(cpg_positions),
        "mcg": (cg_mc / cg_cov) if cg_cov > 0 else None,
        "mch_mc": ch_mc,
        "mch_cov": ch_cov,
        "n_chs": len(ch_positions),
        "mch": (ch_mc / ch_cov) if ch_cov > 0 else None,
    }

    subwindows: List[Dict[str, object]] = []
    if locus.name not in BACKGROUND_LOCI:
        for i in range(n_bins):
            w_start = locus.start + i * subwindow_bp
            w_end = min(w_start + subwindow_bp - 1, locus.end)
            actual_width = w_end - w_start + 1
            assert actual_width <= subwindow_bp, f"Subwindow width overflow: {actual_width} > {subwindow_bp}"
            subwindows.append(
                {
                    "gene": locus.gene,
                    "locus": locus.name,
                    "chrom": locus.chrom,
                    "start": w_start,
                    "end": w_end,
                    "width": actual_width,
                    "mc": bin_cg_mc[i],
                    "cov": bin_cg_cov[i],
                    "n_cpgs": len(bin_cpgs[i]),
                    "mcg": (bin_cg_mc[i] / bin_cg_cov[i]) if bin_cg_cov[i] > 0 else None,
                    "mch_mc": bin_ch_mc[i],
                    "mch_cov": bin_ch_cov[i],
                    "mch": (bin_ch_mc[i] / bin_ch_cov[i]) if bin_ch_cov[i] > 0 else None,
                }
            )
    return summary, subwindows


def extract_locus_bigwig(path: Path, locus: Locus, subwindow_bp: int) -> Tuple[Dict[str, object], List[Dict[str, object]]]:
    """Fallback extraction for cluster-merged mCG bigWig tracks (mean mCG, no raw read counts or mCH)."""
    try:
        import pyBigWig  # type: ignore
    except ImportError as exc:
        raise RuntimeError("pyBigWig is required for format=bigwig tracks.") from exc

    bw = pyBigWig.open(str(path))
    try:
        chrom = locus.chrom if locus.chrom in bw.chroms() else locus.chrom.replace("chr", "")
        if locus.exclude:
            num = den = 0.0
            for s_, e_ in kept_intervals(locus):
                v = bw.stats(chrom, s_ - 1, e_, type="mean")[0]
                if v is not None:
                    num += float(v) * (e_ - s_ + 1)
                    den += (e_ - s_ + 1)
            mean_val = (num / den) if den > 0 else None
        else:
            mean_val = bw.stats(chrom, locus.start - 1, locus.end, type="mean")[0]
        summary = {
            "mc": None,
            "cov": None,
            "n_cpgs": None,
            "mcg": float(mean_val) if mean_val is not None else None,
            "mch_mc": None,
            "mch_cov": None,
            "n_chs": None,
            "mch": None,
        }
        subwindows: List[Dict[str, object]] = []
        if locus.name not in BACKGROUND_LOCI:
            n_bins = math.ceil(locus.width / subwindow_bp)
            for i in range(n_bins):
                w_start = locus.start + i * subwindow_bp
                w_end = min(w_start + subwindow_bp - 1, locus.end)
                val = bw.stats(chrom, w_start - 1, w_end, type="mean")[0]
                subwindows.append(
                    {
                        "gene": locus.gene,
                        "locus": locus.name,
                        "chrom": locus.chrom,
                        "start": w_start,
                        "end": w_end,
                        "width": w_end - w_start + 1,
                        "mc": None,
                        "cov": None,
                        "n_cpgs": None,
                        "mcg": float(val) if val is not None else None,
                        "mch_mc": None,
                        "mch_cov": None,
                        "mch": None,
                    }
                )
        return summary, subwindows
    finally:
        bw.close()


def check_bedpe_loops(bedpe_path: Path, anchors: Dict[str, Tuple[str, int, int]]) -> List[Dict[str, object]]:
    """Find any BEDPE loops connecting pairs of target anchors (e.g. Element 2 <-> AP1S2 or GRPR)."""
    hits: List[Dict[str, object]] = []

    def overlaps(c1: str, s1: int, e1: int, anchor: Tuple[str, int, int]) -> bool:
        ac, as_, ae = anchor
        return (c1 == ac or c1 == ac.replace("chr", "")) and not (e1 < as_ or s1 > ae)

    opener = gzip.open if str(bedpe_path).endswith(".gz") else open
    with opener(bedpe_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#") or line.startswith("chr1\t"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            c1, s1, e1 = parts[0], int(parts[1]), int(parts[2])
            c2, s2, e2 = parts[3], int(parts[4]), int(parts[5])
            score = parts[7] if len(parts) > 7 else (parts[6] if len(parts) > 6 else "")
            for a_name, b_name in HUMAN_3D_PAIRS:
                a_box = anchors[a_name]
                b_box = anchors[b_name]
                if (overlaps(c1, s1, e1, a_box) and overlaps(c2, s2, e2, b_box)) or (
                    overlaps(c1, s1, e1, b_box) and overlaps(c2, s2, e2, a_box)
                ):
                    hits.append(
                        {
                            "pair": f"{a_name}--{b_name}",
                            "anchor1": f"{c1}:{s1}-{e1}",
                            "anchor2": f"{c2}:{s2}-{e2}",
                            "score": score,
                        }
                    )
    return hits


def extract_cool_contacts(cool_path: str, anchors: Dict[str, Tuple[str, int, int]]) -> List[Dict[str, object]]:
    """Extract balanced and raw contact sums from a cooler (.cool / .mcool::resolutions/10000) file."""
    try:
        import cooler  # type: ignore
    except ImportError as exc:
        raise RuntimeError("cooler package is required for --cool-manifest.") from exc

    clr = cooler.Cooler(cool_path)
    out: List[Dict[str, object]] = []
    for a_name, b_name in HUMAN_3D_PAIRS:
        ac, as_, ae = anchors[a_name]
        bc, bs_, be = anchors[b_name]
        mat_raw = clr.matrix(balance=False).fetch(f"{ac}:{as_}-{ae}", f"{bc}:{bs_}-{be}")
        mat_bal = clr.matrix(balance=True).fetch(f"{ac}:{as_}-{ae}", f"{bc}:{bs_}-{be}")
        raw_sum = float(mat_raw.sum())
        bal_vals = [float(x) for row in mat_bal for x in row if not math.isnan(float(x))]
        bal_mean = (sum(bal_vals) / len(bal_vals)) if bal_vals else None
        out.append(
            {
                "pair": f"{a_name}--{b_name}",
                "raw_contact_sum": raw_sum,
                "balanced_contact_mean": bal_mean,
            }
        )
    return out


def format_opt(val: Optional[float], digits: int = 4) -> str:
    return "NA" if val is None else f"{val:.{digits}f}"


def normalize_cell_class(raw: str) -> str:
    key = raw.strip().upper()
    if key not in CELL_CLASS_ALIASES:
        raise ValueError(f"Unsupported cell_class '{raw}'; expected one of {sorted(CELL_CLASS_ALIASES.keys())}")
    return CELL_CLASS_ALIASES[key]


def run_pipeline(
    methyl_manifest: Path,
    out_dir: Path,
    subwindow_bp: int = 100,
    stat_test: str = "fisher",
    cool_manifest: Optional[Path] = None,
    loops_manifest: Optional[Path] = None,
) -> Dict[str, object]:
    if stat_test not in ALLOWED_STAT_TESTS:
        raise ValueError(f"Unsupported stat_test '{stat_test}'; choose one of {ALLOWED_STAT_TESTS}")

    out_dir.mkdir(parents=True, exist_ok=True)

    donor_rows: List[Dict[str, object]] = []
    subwindow_rows: List[Dict[str, object]] = []
    pooled: Dict[Tuple[str, str, str, str], Dict[str, object]] = defaultdict(
        lambda: {"mc": 0, "cov": 0, "mch_mc": 0, "mch_cov": 0, "n_donors": 0, "donor_mcgs": [], "donor_mchs": []}
    )

    with open(methyl_manifest, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            species = row["species"].strip().lower()
            assembly = row["assembly"].strip()
            cell_class = normalize_cell_class(row["cell_class"])
            donor = row["donor"].strip()
            fmt = row["format"].strip().lower()
            path = Path(row["path"].strip())

            key = (species, assembly)
            if key not in LOCI:
                raise ValueError(f"Unsupported (species, assembly)={key}; expected one of {list(LOCI.keys())}")
            if not path.exists():
                raise FileNotFoundError(f"Input methylation file not found: {path}")

            for locus in LOCI[key]:
                if fmt == "allc":
                    summary, subs = extract_locus_allc(path, locus, subwindow_bp)
                elif fmt == "bigwig":
                    summary, subs = extract_locus_bigwig(path, locus, subwindow_bp)
                else:
                    raise ValueError(f"Unsupported format '{fmt}'; use 'allc' or 'bigwig'")

                donor_rows.append(
                    {
                        "species": species,
                        "assembly": assembly,
                        "cell_class": cell_class,
                        "donor": donor,
                        "gene": locus.gene,
                        "locus": locus.name,
                        "chrom": locus.chrom,
                        "start": locus.start,
                        "end": locus.end,
                        "width": locus.width,
                        "net_width": locus.net_width,
                        "n_cpgs": summary["n_cpgs"] if summary["n_cpgs"] is not None else "NA",
                        "mc": summary["mc"] if summary["mc"] is not None else "NA",
                        "cov": summary["cov"] if summary["cov"] is not None else "NA",
                        "mcg": format_opt(summary["mcg"]),  # type: ignore[arg-type]
                        "n_chs": summary["n_chs"] if summary["n_chs"] is not None else "NA",
                        "mch_mc": summary["mch_mc"] if summary["mch_mc"] is not None else "NA",
                        "mch_cov": summary["mch_cov"] if summary["mch_cov"] is not None else "NA",
                        "mch": format_opt(summary["mch"]),  # type: ignore[arg-type]
                    }
                )

                for sw in subs:
                    subwindow_rows.append(
                        {
                            "species": species,
                            "assembly": assembly,
                            "cell_class": cell_class,
                            "donor": donor,
                            **{
                                k: ("NA" if v is None else (format_opt(v) if k in ("mcg", "mch") else v))
                                for k, v in sw.items()
                            },
                        }
                    )

                pkey = (species, assembly, cell_class, locus.name)
                if summary["mc"] is not None and summary["cov"] is not None:
                    pooled[pkey]["mc"] = int(pooled[pkey]["mc"]) + int(summary["mc"])
                    pooled[pkey]["cov"] = int(pooled[pkey]["cov"]) + int(summary["cov"])
                if summary["mch_mc"] is not None and summary["mch_cov"] is not None:
                    pooled[pkey]["mch_mc"] = int(pooled[pkey]["mch_mc"]) + int(summary["mch_mc"])
                    pooled[pkey]["mch_cov"] = int(pooled[pkey]["mch_cov"]) + int(summary["mch_cov"])
                if summary["mcg"] is not None:
                    pooled[pkey]["donor_mcgs"].append(float(summary["mcg"]))  # type: ignore[union-attr]
                if summary["mch"] is not None:
                    pooled[pkey]["donor_mchs"].append(float(summary["mch"]))  # type: ignore[union-attr]
                pooled[pkey]["n_donors"] = int(pooled[pkey]["n_donors"]) + 1

    donor_tsv = out_dir / "mcg_by_donor.tsv"
    if donor_rows:
        with open(donor_tsv, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(donor_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(donor_rows)

    sub_tsv = out_dir / "subwindows_100bp.tsv"
    if subwindow_rows:
        with open(sub_tsv, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(subwindow_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(subwindow_rows)

    locus_meta = {(sp, asm, l.name): l for (sp, asm), llist in LOCI.items() for l in llist}
    class_rows: List[Dict[str, object]] = []
    for (species, assembly, cell_class, locus_name), vals in sorted(pooled.items()):
        lobj = locus_meta[(species, assembly, locus_name)]
        mc = int(vals["mc"])
        cov = int(vals["cov"])
        mch_mc = int(vals["mch_mc"])
        mch_cov = int(vals["mch_cov"])
        dm = vals["donor_mcgs"]
        dmh = vals["donor_mchs"]
        pooled_mcg = (mc / cov) if cov > 0 else ((sum(dm) / len(dm)) if dm else None)  # type: ignore[arg-type]
        pooled_mch = (mch_mc / mch_cov) if mch_cov > 0 else ((sum(dmh) / len(dmh)) if dmh else None)  # type: ignore[arg-type]
        class_rows.append(
            {
                "species": species,
                "assembly": assembly,
                "cell_class": cell_class,
                "locus": locus_name,
                "width": lobj.width,
                "net_width": lobj.net_width,
                "n_donors": vals["n_donors"],
                "mc": mc if cov > 0 else "NA",
                "cov": cov if cov > 0 else "NA",
                "pooled_mcg": format_opt(pooled_mcg),
                "donor_mean_mcg": format_opt((sum(dm) / len(dm)) if dm else None),  # type: ignore[arg-type]
                "mch_mc": mch_mc if mch_cov > 0 else "NA",
                "mch_cov": mch_cov if mch_cov > 0 else "NA",
                "pooled_mch": format_opt(pooled_mch),
            }
        )

    class_tsv = out_dir / "mcg_by_class.tsv"
    if class_rows:
        with open(class_tsv, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(class_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(class_rows)

    # 1. Cross-species tests (mouse - human) within EVERY first-class cell type (ODC, OPC, ASC, MGC, EXC, VIP)
    species_tests: Dict[str, Dict[str, object]] = {}
    recorded_test_name: Optional[str] = None
    for locus_name in SHARED_SPECIES_LOCI:
        species_tests[locus_name] = {}
        for cc in FIRST_CLASS_CELLS:
            h = pooled.get(("human", "GRCh38", cc, locus_name))
            m = pooled.get(("mouse", "mm10", cc, locus_name))
            if h and m and int(h["cov"]) > 0 and int(m["cov"]) > 0:
                diff, pval, test_name = two_proportion_test(
                    int(h["mc"]), int(h["cov"]), int(m["mc"]), int(m["cov"]), stat_test=stat_test
                )
                recorded_test_name = test_name
                entry: Dict[str, object] = {
                    "human_mcg": round(int(h["mc"]) / int(h["cov"]), 4),
                    "human_cov": int(h["cov"]),
                    "mouse_mcg": round(int(m["mc"]) / int(m["cov"]), 4),
                    "mouse_cov": int(m["cov"]),
                    "mouse_minus_human": round(diff, 4) if diff is not None else None,
                    "p_value": pval,
                    "stat_test": test_name,
                }
                if int(h["mch_cov"]) > 0 and int(m["mch_cov"]) > 0:
                    ch_diff, ch_p, _ = two_proportion_test(
                        int(h["mch_mc"]), int(h["mch_cov"]), int(m["mch_mc"]), int(m["mch_cov"]), stat_test=stat_test
                    )
                    entry["human_mch"] = round(int(h["mch_mc"]) / int(h["mch_cov"]), 4)
                    entry["human_mch_cov"] = int(h["mch_cov"])
                    entry["mouse_mch"] = round(int(m["mch_mc"]) / int(m["mch_cov"]), 4)
                    entry["mouse_mch_cov"] = int(m["mch_cov"])
                    entry["mch_mouse_minus_human"] = round(ch_diff, 4) if ch_diff is not None else None
                    entry["mch_p_value"] = ch_p
                species_tests[locus_name][cc] = entry

    # 2. Within-species neuron (EXC, VIP) vs. glia tests
    neuron_vs_glia_tests: Dict[str, Dict[str, Dict[str, Dict[str, object]]]] = {
        "human": {n: {} for n in FIRST_CLASS_NEURONS},
        "mouse": {n: {} for n in FIRST_CLASS_NEURONS},
    }
    for species, assembly in (("human", "GRCh38"), ("mouse", "mm10")):
        for neu_class in FIRST_CLASS_NEURONS:
            for locus in LOCI[(species, assembly)]:
                if locus.name in BACKGROUND_LOCI:
                    continue
                neu = pooled.get((species, assembly, neu_class, locus.name))
                if not neu or int(neu["cov"]) <= 0:
                    continue
                locus_map: Dict[str, object] = {}
                for cc in FIRST_CLASS_GLIA:
                    gl = pooled.get((species, assembly, cc, locus.name))
                    if gl and int(gl["cov"]) > 0:
                        diff, pval, test_name = two_proportion_test(
                            int(gl["mc"]), int(gl["cov"]), int(neu["mc"]), int(neu["cov"]), stat_test=stat_test
                        )
                        recorded_test_name = test_name
                        item: Dict[str, object] = {
                            "glia_mcg": round(int(gl["mc"]) / int(gl["cov"]), 4),
                            "glia_cov": int(gl["cov"]),
                            "neuron_mcg": round(int(neu["mc"]) / int(neu["cov"]), 4),
                            "neuron_cov": int(neu["cov"]),
                            "neuron_minus_glia": round(diff, 4) if diff is not None else None,
                            "p_value": pval,
                            "stat_test": test_name,
                        }
                        if int(gl["mch_cov"]) > 0 and int(neu["mch_cov"]) > 0:
                            item["glia_mch"] = round(int(gl["mch_mc"]) / int(gl["mch_cov"]), 4)
                            item["neuron_mch"] = round(int(neu["mch_mc"]) / int(neu["mch_cov"]), 4)
                        locus_map[cc] = item
                if locus_map:
                    neuron_vs_glia_tests[species][neu_class][locus.name] = locus_map

    # 3. AP1S1 post-promoter gene body minus clean intergenic background (both mCG and mCH) per species and cell class,
    #    with annotation-defined AP1S1_gene_body reported alongside for provenance.
    ap1s1_vs_bg: Dict[str, Dict[str, object]] = {"human": {}, "mouse": {}}
    for species, assembly in (("human", "GRCh38"), ("mouse", "mm10")):
        for cc in FIRST_CLASS_CELLS:
            body = pooled.get((species, assembly, cc, "AP1S1_gene_body_postprom"))
            body_annot = pooled.get((species, assembly, cc, "AP1S1_gene_body"))
            bg = pooled.get((species, assembly, cc, "AP1S1_intergenic_bg"))
            if body and bg and int(body["cov"]) > 0 and int(bg["cov"]) > 0:
                b_mcg = int(body["mc"]) / int(body["cov"])
                g_mcg = int(bg["mc"]) / int(bg["cov"])
                rec: Dict[str, object] = {
                    "body_locus": "AP1S1_gene_body_postprom",
                    "body_mcg": round(b_mcg, 4),
                    "bg_mcg": round(g_mcg, 4),
                    "body_minus_bg_mcg": round(b_mcg - g_mcg, 4),
                }
                if body_annot and int(body_annot["cov"]) > 0:
                    ba_mcg = int(body_annot["mc"]) / int(body_annot["cov"])
                    rec["body_annot_mcg"] = round(ba_mcg, 4)
                    rec["body_annot_minus_bg_mcg"] = round(ba_mcg - g_mcg, 4)
                if int(body["mch_cov"]) > 0 and int(bg["mch_cov"]) > 0:
                    b_mch = int(body["mch_mc"]) / int(body["mch_cov"])
                    g_mch = int(bg["mch_mc"]) / int(bg["mch_cov"])
                    rec["body_mch"] = round(b_mch, 4)
                    rec["bg_mch"] = round(g_mch, 4)
                    rec["bg_to_body_mch_ratio"] = round(g_mch / b_mch, 3) if b_mch > 0 else None
                ap1s1_vs_bg[species][cc] = rec

    mouse_dip_summary: Dict[str, Dict[str, object]] = {}
    for dip_loc in ("element1_dip_w1", "element1_dip_w2"):
        mouse_dip_summary[dip_loc] = {}
        for cc in FIRST_CLASS_CELLS:
            m = pooled.get(("mouse", "mm10", cc, dip_loc))
            if m and int(m["cov"]) > 0:
                mouse_dip_summary[dip_loc][cc] = {
                    "pooled_mcg": round(int(m["mc"]) / int(m["cov"]), 4),
                    "cov": int(m["cov"]),
                    "n_donors": int(m["n_donors"]),
                }

    contacts_3d: Dict[str, object] = {"cooler": [], "bedpe_loops": []}
    if cool_manifest and cool_manifest.exists():
        with open(cool_manifest, "r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                contacts_3d["cooler"].append(  # type: ignore[union-attr]
                    {
                        "cell_class": normalize_cell_class(row["cell_class"]),
                        "resolution": int(row["resolution"]),
                        "contacts": extract_cool_contacts(row["path"].strip(), HUMAN_3D_ANCHORS),
                    }
                )
    if loops_manifest and loops_manifest.exists():
        with open(loops_manifest, "r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                contacts_3d["bedpe_loops"].append(  # type: ignore[union-attr]
                    {
                        "cell_class": normalize_cell_class(row["cell_class"]),
                        "source": row["source"].strip(),
                        "hits": check_bedpe_loops(Path(row["path"].strip()), HUMAN_3D_ANCHORS),
                    }
                )

    stats = {
        "subwindow_bp": subwindow_bp,
        "stat_test_requested": stat_test,
        "stat_test_executed": recorded_test_name or stat_test,
        "first_class_cells": list(FIRST_CLASS_CELLS),
        "species_tests": species_tests,
        "neuron_vs_glia_tests": neuron_vs_glia_tests,
        "ap1s1_vs_intergenic_bg": ap1s1_vs_bg,
        "mouse_element1_dip": mouse_dip_summary,
        "contacts_3d": contacts_3d,
    }
    with open(out_dir / "stats_run1.json", "w", encoding="utf-8") as fh:
        json.dump(stats, fh, indent=2)
    return stats


def run_self_test(stat_test: str = "fisher") -> Dict[str, bool]:
    """
    Run 14 planted controls covering AP1S2, AP1S1 annotation widths, post-promoter island exclusion
    (human + strand and mouse - strand), clean intergenic background, EXC & VIP classes, single-pass
    mCG+mCH extraction, no silent stat_test fallback, and BEDPE loops.
    """
    controls: Dict[str, bool] = {}
    with tempfile.TemporaryDirectory(prefix="run1_test_") as tmp:
        td = Path(tmp)

        hs_odc = td / "hs_ODC.allc.tsv.gz"
        with gzip.open(hs_odc, "wt", encoding="utf-8") as fh:
            fh.write("chrX\t15873400\t+\tCGG\t1\t20\n")
            fh.write("chrX\t15873405\t+\tCAA\t20\t20\n")  # CH site: tracked in mCH, excluded from mCG
            fh.write("chrX\t15887000\t+\tCGT\t19\t20\n")
            fh.write("chr7\t101145000\t+\tCGG\t16\t20\n")  # AP1S1_intergenic_bg mCG 0.80
            # Three human AP1S1 sites separating promoter island, post-promoter intron 1, and gene body:
            fh.write("chr7\t101154800\t+\tCGG\t18\t20\n")  # inside island: promoter, intron1, gene_body; NOT *_postprom
            fh.write("chr7\t101156000\t+\tCGG\t14\t20\n")  # post-island intron 1: intron1(+postprom), gene_body(+postprom)
            fh.write("chr7\t101158000\t+\tCGG\t10\t20\n")  # post-intron1 gene body: gene_body(+postprom) only
            fh.write("chrX\t15900000\t+\tCGG\t4\t20\n")   # desert interior, outside every tested locus

        hs_asc = td / "hs_ASC.allc.tsv.gz"
        with gzip.open(hs_asc, "wt", encoding="utf-8") as fh:
            fh.write("chrX\t15873400\t+\tCGG\t18\t20\n")
            fh.write("chrX\t15887000\t+\tCGT\t18\t20\n")
            fh.write("chr7\t101158000\t+\tCGG\t18\t20\n")  # post-promoter AP1S1 gene body

        hs_exc = td / "hs_EXC.allc.tsv.gz"
        with gzip.open(hs_exc, "wt", encoding="utf-8") as fh:
            fh.write("chr7\t101145000\t+\tCGG\t16\t20\n")  # intergenic bg mCG 0.80
            fh.write("chr7\t101145010\t+\tCAC\t10\t100\n") # intergenic bg mCH 0.10
            fh.write("chr7\t101158000\t+\tCGG\t8\t20\n")   # post-promoter AP1S1 gene_body mCG 0.40
            fh.write("chr7\t101158010\t+\tCAT\t2\t100\n")  # post-promoter AP1S1 gene_body mCH 0.02 (5x depletion!)

        hs_vip = td / "hs_VIP.allc.tsv.gz"
        with gzip.open(hs_vip, "wt", encoding="utf-8") as fh:
            fh.write("chr7\t101145000\t+\tCGG\t16\t20\n")
            fh.write("chr7\t101145010\t+\tCAC\t8\t100\n")  # bg mCH 0.08
            fh.write("chr7\t101158000\t+\tCGG\t10\t20\n")  # post-promoter body mCG 0.50
            fh.write("chr7\t101158010\t+\tCAT\t2\t100\n")  # post-promoter body mCH 0.02 (4x depletion!)

        mm_odc = td / "mm_ODC.allc.tsv.gz"
        with gzip.open(mm_odc, "wt", encoding="utf-8") as fh:
            fh.write("chrX\t163885600\t+\tCGA\t19\t20\n")
            fh.write("chrX\t163886000\t+\tCGC\t10\t10\n")
            fh.write("chrX\t163880900\t+\tCGG\t2\t20\n")
            # Three mouse Ap1s1 sites (minus strand: island at HIGH end >=137,045,151) mirroring human:
            fh.write("chr5\t137045600\t+\tCGG\t18\t20\n")  # inside island: promoter, intron1, gene_body; NOT *_postprom
            fh.write("chr5\t137044000\t+\tCGG\t14\t20\n")  # post-island intron 1: intron1(+postprom), gene_body(+postprom)
            fh.write("chr5\t137040000\t+\tCGG\t10\t20\n")  # post-intron1 gene body: gene_body(+postprom) only
            fh.write("chr5\t137051600\t+\tCGG\t1\t20\n")   # ODC_320611 mCG 0.05
            fh.write("chr5\t137055000\t+\tCGG\t16\t20\n")  # intergenic bg mCG 0.80
            fh.write("chrX\t163870000\t+\tCGG\t6\t20\n")   # desert interior, outside every tested locus

        mm_asc = td / "mm_ASC.allc.tsv.gz"
        with gzip.open(mm_asc, "wt", encoding="utf-8") as fh:
            fh.write("chrX\t163885600\t+\tCGA\t9\t10\n")
            fh.write("chrX\t163886000\t+\tCGC\t2\t10\n")
            fh.write("chrX\t163880900\t+\tCGG\t4\t20\n")
            fh.write("chr5\t137044000\t+\tCGG\t18\t20\n")

        mm_exc = td / "mm_EXC.allc.tsv.gz"
        with gzip.open(mm_exc, "wt", encoding="utf-8") as fh:
            fh.write("chr5\t137044000\t+\tCGG\t17\t20\n")
            fh.write("chr5\t137044010\t+\tCAC\t5\t100\n")  # mCH 0.05
            fh.write("chr5\t137051600\t+\tCGG\t19\t20\n")
            fh.write("chr5\t137055000\t+\tCGG\t16\t20\n")
            fh.write("chr5\t137055010\t+\tCAC\t5\t100\n")  # bg mCH 0.05

        mm_vip = td / "mm_VIP.allc.tsv.gz"
        with gzip.open(mm_vip, "wt", encoding="utf-8") as fh:
            fh.write("chr5\t137044000\t+\tCGG\t17\t20\n")
            fh.write("chr5\t137044010\t+\tCAC\t6\t100\n")
            fh.write("chr5\t137055000\t+\tCGG\t16\t20\n")
            fh.write("chr5\t137055010\t+\tCAC\t6\t100\n")

        manifest = td / "methyl_manifest.tsv"
        with open(manifest, "w", encoding="utf-8") as fh:
            fh.write("species\tassembly\tcell_class\tdonor\tformat\tpath\n")
            fh.write(f"human\tGRCh38\tODC\tH1\tallc\t{hs_odc}\n")
            fh.write(f"human\tGRCh38\tASC\tH1\tallc\t{hs_asc}\n")
            fh.write(f"human\tGRCh38\tL23_IT\tH1\tallc\t{hs_exc}\n")
            fh.write(f"human\tGRCh38\tCGE-VIP\tH1\tallc\t{hs_vip}\n")
            fh.write(f"mouse\tmm10\tODC\tM1\tallc\t{mm_odc}\n")
            fh.write(f"mouse\tmm10\tASC\tM1\tallc\t{mm_asc}\n")
            fh.write(f"mouse\tmm10\tIT_L23\tM1\tallc\t{mm_exc}\n")
            fh.write(f"mouse\tmm10\tVIP\tM1\tallc\t{mm_vip}\n")

        bedpe = td / "odc_loops.bedpe"
        with open(bedpe, "w", encoding="utf-8") as fh:
            fh.write("chrX\t15855000\t15856000\tchrX\t16024000\t16025000\tloop1\t12.5\n")
        loops_manifest = td / "loops_manifest.tsv"
        with open(loops_manifest, "w", encoding="utf-8") as fh:
            fh.write("species\tassembly\tcell_class\tsource\tpath\n")
            fh.write(f"human\tGRCh38\tODC\tsynthetic\t{bedpe}\n")

        out_dir = td / "out"
        stats = run_pipeline(manifest, out_dir, subwindow_bp=100, stat_test=stat_test, loops_manifest=loops_manifest)

        e1_odc = stats["species_tests"]["element1"]["ODC"]  # type: ignore[index]
        controls["C1_cg_filter_and_exact_mcg"] = (
            e1_odc["human_mcg"] == 0.05 and e1_odc["mouse_mcg"] == round(29 / 30, 4)
        )
        dmr_odc = stats["species_tests"]["ODC_445421"]["ODC"]  # type: ignore[index]
        controls["C2_converse_mirror_direction"] = (
            dmr_odc["human_mcg"] == 0.95 and dmr_odc["mouse_mcg"] == 0.10 and dmr_odc["mouse_minus_human"] == -0.85
        )
        controls["C3_asc_first_class_output"] = "ASC" in stats["species_tests"]["element1"]  # type: ignore[operator]
        dip = stats["mouse_element1_dip"]["element1_dip_w2"]  # type: ignore[index]
        controls["C4_mouse_dip_odc_vs_asc"] = dip["ODC"]["pooled_mcg"] == 1.0 and dip["ASC"]["pooled_mcg"] == 0.2
        with open(out_dir / "mcg_by_donor.tsv", "r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        e2_rows = [r for r in rows if r["locus"] == "element2"]
        controls["C5_zero_cov_is_NA"] = all(r["mcg"] == "NA" for r in e2_rows) and len(e2_rows) == 8
        with open(out_dir / "subwindows_100bp.tsv", "r", encoding="utf-8") as fh:
            srows = list(csv.DictReader(fh, delimiter="\t"))
        controls["C6_subwindow_width_guard"] = len(srows) > 0 and all(int(r["width"]) <= 100 for r in srows)
        hits = stats["contacts_3d"]["bedpe_loops"][0]["hits"]  # type: ignore[index]
        controls["C7_bedpe_loop_overlap"] = len(hits) == 1 and hits[0]["pair"] == "AP1S2_TSS--Element2"

        mm_prom = next(l for l in LOCI[("mouse", "mm10")] if l.name == "promoter_ensembl")
        mm_bg = next(l for l in LOCI[("mouse", "mm10")] if l.name == "desert_bg")
        expected_name = "fisher_exact_two_sided" if stat_test == "fisher" else "two_proportion_ztest_two_sided"
        controls["C8_mm10_tss_and_explicit_stat_test"] = (
            mm_prom.start == 163907627
            and mm_prom.end == 163909627
            and mm_bg.end == 163908627
            and e1_odc["stat_test"] == expected_name
            and stats["stat_test_executed"] == expected_name
        )

        hs_i1 = next(l for l in LOCI[("human", "GRCh38")] if l.name == "AP1S1_intron1")
        mm_i1 = next(l for l in LOCI[("mouse", "mm10")] if l.name == "AP1S1_intron1")
        hs_utr = next(l for l in LOCI[("human", "GRCh38")] if l.name == "AP1S1_3utr")
        mm_utr = next(l for l in LOCI[("mouse", "mm10")] if l.name == "AP1S1_3utr")
        mm_320611 = next(l for l in LOCI[("mouse", "mm10")] if l.name == "AP1S1_ODC_320611")
        mm_ap1s1_bg = next(l for l in LOCI[("mouse", "mm10")] if l.name == "AP1S1_intergenic_bg")
        controls["C9_ap1s1_annotation_widths_and_bg_clear"] = (
            hs_i1.width == 2076
            and mm_i1.width == 2765
            and hs_i1.width != mm_i1.width
            and hs_utr.width == 710
            and mm_utr.width == 751
            and mm_320611.width == 501
            and mm_ap1s1_bg.start > mm_320611.end  # clean intergenic bg excludes ODC_320611
        )

        hs_nvg = stats["neuron_vs_glia_tests"]["human"]["EXC"]["AP1S1_gene_body_postprom"]["ODC"]  # type: ignore[index]
        mm_nvg_320611 = stats["neuron_vs_glia_tests"]["mouse"]["EXC"]["AP1S1_ODC_320611"]["ODC"]  # type: ignore[index]
        exc_sp = stats["species_tests"]["AP1S1_gene_body_postprom"]["EXC"]  # type: ignore[index]
        controls["C10_ap1s1_exc_vs_glia_and_species"] = (
            hs_nvg["neuron_minus_glia"] == -0.20
            and exc_sp["mouse_minus_human"] == 0.45
            and mm_nvg_320611["neuron_minus_glia"] == 0.90
        )

        controls["C11_no_silent_stat_fallback"] = (
            stats["stat_test_requested"] == stat_test
            and stats["stat_test_executed"] == expected_name
            and hs_nvg["stat_test"] == expected_name
        )

        # C12: Single-pass mCH extraction, VIP first-class output, and post-promoter AP1S1 body vs. intergenic bg
        hs_exc_bg = stats["ap1s1_vs_intergenic_bg"]["human"]["EXC"]  # type: ignore[index]
        hs_vip_bg = stats["ap1s1_vs_intergenic_bg"]["human"]["VIP"]  # type: ignore[index]
        vip_sp = stats["species_tests"]["AP1S1_gene_body_postprom"]["VIP"]  # type: ignore[index]
        controls["C12_mch_single_pass_vip_and_bg_delta"] = (
            hs_exc_bg["body_locus"] == "AP1S1_gene_body_postprom"
            and hs_exc_bg["body_minus_bg_mcg"] == -0.40
            and hs_exc_bg["bg_to_body_mch_ratio"] == 5.0
            and hs_vip_bg["bg_to_body_mch_ratio"] == 4.0
            and vip_sp["human_mch"] == 0.02
            and vip_sp["mouse_mch"] == 0.06
        )

        # C13: Promoter CpG-island exclusion in both species (human + strand and mouse - strand)
        hs_prom = next(l for l in LOCI[("human", "GRCh38")] if l.name == "AP1S1_promoter")
        hs_gbp = next(l for l in LOCI[("human", "GRCh38")] if l.name == "AP1S1_gene_body_postprom")
        hs_i1p = next(l for l in LOCI[("human", "GRCh38")] if l.name == "AP1S1_intron1_postprom")
        mm_ap1s1_prom = next(l for l in LOCI[("mouse", "mm10")] if l.name == "AP1S1_promoter")
        mm_gbp = next(l for l in LOCI[("mouse", "mm10")] if l.name == "AP1S1_gene_body_postprom")
        mm_i1p = next(l for l in LOCI[("mouse", "mm10")] if l.name == "AP1S1_intron1_postprom")
        by_key = {(r["species"], r["cell_class"], r["locus"]): r for r in rows}
        c13_ok = (
            hs_gbp.start == hs_prom.end + 1
            and hs_i1p.start == hs_prom.end + 1
            and mm_gbp.end == mm_ap1s1_prom.start - 1
            and mm_i1p.end == mm_ap1s1_prom.start - 1
        )
        for sp in ("human", "mouse"):
            gb = by_key[(sp, "ODC", "AP1S1_gene_body")]
            gbp = by_key[(sp, "ODC", "AP1S1_gene_body_postprom")]
            i1 = by_key[(sp, "ODC", "AP1S1_intron1")]
            i1p = by_key[(sp, "ODC", "AP1S1_intron1_postprom")]
            c13_ok = (
                c13_ok
                and int(gb["n_cpgs"]) == 3
                and int(gbp["n_cpgs"]) == 2
                and float(gb["mcg"]) == 0.7
                and float(gbp["mcg"]) == 0.6
                and float(gb["mcg"]) != float(gbp["mcg"])
                and int(i1["n_cpgs"]) == 2
                and int(i1p["n_cpgs"]) == 1
                and float(i1["mcg"]) == 0.8
                and float(i1p["mcg"]) == 0.7
                and float(i1["mcg"]) != float(i1p["mcg"])
            )
        controls["C13_ap1s1_postprom_excludes_island_both_species"] = c13_ok

        # C14: every CLEAN background must contain no tested locus after its exclusion
        # (structural), AND the exclusion must actually drop reads (data level). The
        # structural half alone would pass an extractor that ignored `exclude`.
        c14_ok = True
        for sp2, asm2 in (("human", "GRCh38"), ("mouse", "mm10")):
            loci2 = LOCI[(sp2, asm2)]
            for bg_name in CLEAN_BACKGROUND_LOCI:
                bg2 = next((l for l in loci2 if l.name == bg_name), None)
                if bg2 is None:
                    continue
                keep2 = kept_intervals(bg2)
                for l2 in loci2:
                    if l2.name in BACKGROUND_LOCI or l2.chrom != bg2.chrom:
                        continue
                    resid = sum(
                        max(0, min(l2.end, ke) - max(l2.start, ks) + 1) for ks, ke in keep2
                    )
                    if resid != 0:
                        c14_ok = False
        hs_db = by_key[("human", "ODC", "desert_bg")]
        hs_dbx = by_key[("human", "ODC", "desert_bg_excl")]
        mm_db = by_key[("mouse", "ODC", "desert_bg")]
        mm_dbx = by_key[("mouse", "ODC", "desert_bg_excl")]
        with open(out_dir / "mcg_by_class.tsv", "r", encoding="utf-8") as fh:
            crows = list(csv.DictReader(fh, delimiter="	"))
        width_ok = (
            int(hs_dbx["net_width"]) == 264307
            and int(hs_dbx["width"]) == 267841
            and int(hs_dbx["net_width"]) < int(hs_dbx["width"])
            and int(mm_dbx["net_width"]) == 242435
            and int(mm_dbx["width"]) == 245628
            and int(mm_dbx["net_width"]) < int(mm_dbx["width"])
            and all(
                int(r["net_width"]) == int(r["width"])
                for r in rows
                if r["locus"] != "desert_bg_excl"
            )
            and all(
                (int(r["net_width"]) < int(r["width"])) if r["locus"] == "desert_bg_excl"
                else (int(r["net_width"]) == int(r["width"]))
                for r in crows
            )
            and "ODC" in stats["species_tests"].get("desert_bg_excl", {})  # type: ignore[union-attr]
        )
        c14_ok = (
            c14_ok
            and width_ok
            and int(hs_db["n_cpgs"]) == 3 and int(hs_dbx["n_cpgs"]) == 1
            and float(hs_db["mcg"]) == 0.4 and float(hs_dbx["mcg"]) == 0.2
            and int(mm_db["n_cpgs"]) == 4 and int(mm_dbx["n_cpgs"]) == 1
            and float(mm_db["mcg"]) == 0.5286 and float(mm_dbx["mcg"]) == 0.3
        )
        controls["C14_clean_backgrounds_exclude_tested_loci"] = c14_ok

    return controls


def main() -> None:
    ap = argparse.ArgumentParser(description="Run 1: Single-cell pseudobulk mCG/mCH & 3D contacts at AP1S2 and AP1S1.")
    ap.add_argument("--self-test", action="store_true", help="Run built-in planted controls and exit.")
    ap.add_argument("--methyl-manifest", type=Path, help="TSV manifest of ALLC or bigWig files.")
    ap.add_argument("--out-dir", type=Path, default=Path("results_run1"), help="Output directory.")
    ap.add_argument("--subwindow-bp", type=int, default=100, help="Fixed sub-window width in bp (default: 100).")
    ap.add_argument(
        "--stat-test",
        choices=ALLOWED_STAT_TESTS,
        default="fisher",
        help="Statistical test for proportion comparisons (default: fisher; no silent fallback).",
    )
    ap.add_argument("--cool-manifest", type=Path, default=None, help="Optional TSV manifest of 10 kb .cool files.")
    ap.add_argument("--loops-manifest", type=Path, default=None, help="Optional TSV manifest of BEDPE loop files.")
    args = ap.parse_args()

    if args.self_test:
        res = run_self_test(stat_test=args.stat_test)
        print(json.dumps(res, indent=2))
        if not all(res.values()):
            sys.exit(1)
        return

    if not args.methyl_manifest:
        ap.error("--methyl-manifest is required unless --self-test is set.")

    stats = run_pipeline(
        methyl_manifest=args.methyl_manifest,
        out_dir=args.out_dir,
        subwindow_bp=args.subwindow_bp,
        stat_test=args.stat_test,
        cool_manifest=args.cool_manifest,
        loops_manifest=args.loops_manifest,
    )
    print(
        json.dumps(
            {
                "status": "ok",
                "out_dir": str(args.out_dir),
                "stat_test": stats["stat_test_executed"],
                "loci_tested": list(stats["species_tests"].keys()),  # type: ignore[union-attr]
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()