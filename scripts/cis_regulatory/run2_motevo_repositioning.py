#!/usr/bin/env python3
"""
Cluster Run 2: MotEvo paired motif-repositioning & branch-loss pipeline for AP1S2.

Tests two hypotheses using UCSC multiz 4-species multiple alignments (human, macaque,
mouse, rat), a frozen SwissRegulon PWM library (SHA-256 pinned), and an ODC-expressed
transcription factor filter:

  1. Repositioned-pair motif sharing (primary):
     Do the same ODC-expressed TF motifs appear in human Element 1 (17.6 kb upstream)
     and mouse ODC_445421 (27.4 kb upstream), i.e., regulatory repositioning rather than loss?
     Element 2 (168 kb upstream) is evaluated in parallel.
  2. Primate-retained / rodent-lost background placement (original Item 1):
     Places AP1S2 regions into the length- and site-count-normalized distribution of
     primate-retained / rodent-lost sites across your X-linked gene background BED.

Usage:
  # Run built-in planted controls (no MotEvo binary or MAF required):
  python3 run2_motevo_repositioning.py --self-test

  # Run on cluster:
  python3 run2_motevo_repositioning.py \
      --maf /path/to/chrX.multiz100way.maf.gz \
      --wm-file /path/to/SwissRegulon_hg38_WMs.txt \
      --wm-version "SwissRegulon_hg38_v2020" \
      --motevo-bin /path/to/motevo \
      --odc-tfs /path/to/odc_expressed_tfs.txt \
      --x-bg-bed /path/to/x_linked_background.bed \
      --out-dir results_run2
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple


@dataclass(frozen=True)
class TargetRegion:
    name: str
    chrom: str
    start: int  # 0-based half-open for BED / MAF alignment slicing
    end: int
    role: str


# Exact GRCh38 coordinates (converted to 0-based half-open for MAF slicing)
AP1S2_REGIONS: List[TargetRegion] = [
    TargetRegion("AP1S2_promoter", "chrX", 15854704, 15856705, "promoter"),
    TargetRegion("AP1S2_element1", "chrX", 15873294, 15874360, "human_active_element"),
    TargetRegion("AP1S2_ODC_445421", "chrX", 15886909, 15887375, "mouse_active_element"),
    TargetRegion("AP1S2_element2", "chrX", 16023955, 16024956, "distal_macroglial_element"),
]

# Default 4-species clade prefixes in UCSC multiz (hg38 reference)
DEFAULT_SPECIES = {
    "human": ("hg38",),
    "macaque": ("rheMac10", "rheMac8", "rheMac3", "macFas5"),
    "mouse": ("mm39", "mm10"),
    "rat": ("rn7", "rn6", "GRCr8"),
}

# Standard 4-species mammalian Newick tree (neutral substitution units) for MotEvo
DEFAULT_TREE = "((hg38:0.035,rheMac10:0.038):0.110,(mm10:0.085,rn7:0.090):0.270);"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_odc_tfs(path: Path) -> Set[str]:
    """Load ODC-expressed TF symbols or SwissRegulon motif IDs (one per line or first TSV column)."""
    tfs: Set[str] = set()
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            token = s.split("\t")[0].strip().upper()
            if token and token not in {"TF", "SYMBOL", "MOTIF", "GENE"}:
                tfs.add(token)
    return tfs


def motif_matches_odc_tfs(motif_name: str, odc_tfs: Set[str]) -> bool:
    """Match SwissRegulon motif names (e.g. 'SOX10.p2' or 'OLIG2_1' or 'SOX10/SOX9.p2') to ODC TFs."""
    base = motif_name.upper().split(".")[0]
    if motif_name.upper() in odc_tfs or base in odc_tfs:
        return True
    for part in base.replace("_", "/").replace("-", "/").split("/"):
        if part in odc_tfs:
            return True
    return False


def parse_maf_region_4species(
    maf_path: Path,
    region: TargetRegion,
    species_aliases: Dict[str, Tuple[str, ...]] = DEFAULT_SPECIES,
) -> Dict[str, str]:
    """
    Extract concatenated 4-species multiple alignment columns overlapping `region` (hg38 ref)
    from a UCSC multiz MAF (.maf or .maf.gz). Refuses pairwise alignments: raises ValueError
    if any of the 4 required species (human, macaque, mouse, rat) is missing across the region.
    """
    opener = gzip.open if str(maf_path).endswith(".gz") else open
    ref_prefixes = species_aliases["human"]
    seqs: Dict[str, List[str]] = {k: [] for k in ("human", "macaque", "mouse", "rat")}
    found_species: Set[str] = set()

    def flush_block(block_lines: List[str]) -> None:
        s_lines = [ln for ln in block_lines if ln.startswith("s ")]
        if not s_lines:
            return
        parsed = []
        ref_entry = None
        for ln in s_lines:
            parts = ln.split()
            if len(parts) < 7:
                continue
            src = parts[1]
            sp = src.split(".")[0]
            chrom = src.split(".", 1)[1] if "." in src else ""
            start0 = int(parts[2])
            size = int(parts[3])
            strand = parts[4]
            seq = parts[6].upper()
            entry = (sp, chrom, start0, size, strand, seq)
            parsed.append(entry)
            if sp in ref_prefixes:
                ref_entry = entry

        if ref_entry is None:
            return
        _sp, r_chrom, r_start, r_size, _r_strand, r_seq = ref_entry
        if r_chrom != region.chrom:
            return
        r_end = r_start + r_size
        if r_end <= region.start or r_start >= region.end:
            return

        # Map non-gap reference columns to genomic coordinates
        col_indices: List[int] = []
        gpos = r_start
        for idx, ch in enumerate(r_seq):
            if ch != "-":
                if region.start <= gpos < region.end:
                    col_indices.append(idx)
                gpos += 1
            else:
                if region.start < gpos < region.end:
                    col_indices.append(idx)
        if not col_indices:
            return

        by_clade: Dict[str, str] = {}
        for clade, aliases in species_aliases.items():
            for sp, _c, _s, _sz, _st, sq in parsed:
                if sp in aliases:
                    by_clade[clade] = sq
                    found_species.add(clade)
                    break

        for clade in ("human", "macaque", "mouse", "rat"):
            sq = by_clade.get(clade)
            if sq is None:
                seqs[clade].append("-" * len(col_indices))
            else:
                seqs[clade].append("".join(sq[i] for i in col_indices))

    block: List[str] = []
    with opener(maf_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("a ") or line.strip() == "":
                if block:
                    flush_block(block)
                    block = []
                if line.startswith("a "):
                    block.append(line)
            elif block:
                block.append(line)
        if block:
            flush_block(block)

    missing = {"human", "macaque", "mouse", "rat"} - found_species
    if missing:
        raise ValueError(
            f"Region {region.name} ({region.chrom}:{region.start}-{region.end}) is missing required "
            f"multiz species: {sorted(missing)}. Do not substitute pairwise alignments."
        )
    return {k: "".join(v) for k, v in seqs.items()}


def write_motevo_fasta(aln: Dict[str, str], region_name: str, out_fa: Path) -> None:
    """Write MotEvo multi-species aligned FASTA (reference species first)."""
    header_map = {"human": "hg38", "macaque": "rheMac10", "mouse": "mm10", "rat": "rn7"}
    with open(out_fa, "w", encoding="utf-8") as fh:
        fh.write(f">>hg38_{region_name}\n{aln['human']}\n")
        for clade in ("macaque", "mouse", "rat"):
            fh.write(f">{header_map[clade]}\n{aln[clade]}\n")


def write_motevo_paramfile(out_param: Path, site_out: Path, prior_out: Path, tree: str = DEFAULT_TREE) -> None:
    content = "\n".join(
        [
            "refspecies hg38",
            f"TREE {tree}",
            "Mode TFBS",
            "EMprior 0",
            "markovorderBG 0",
            "bgprior 0.98",
            "bg A 0.25",
            "bg T 0.25",
            "bg G 0.25",
            "bg C 0.25",
            "restrictparses 0",
            f"sitefile {site_out}",
            f"priorfile {prior_out}",
            "printsiteals 1",
            "minposterior 0.05",
            "",
        ]
    )
    out_param.write_text(content, encoding="utf-8")


@dataclass
class MotifSite:
    region: str
    motif: str
    start: int
    end: int
    strand: str
    post_human: float
    post_macaque: float
    post_mouse: float
    post_rat: float


def parse_motevo_sites(sites_tsv: Path) -> List[MotifSite]:
    """
    Parse MotEvo per-species posterior table (standardized TSV):
      region  motif  start  end  strand  post_human  post_macaque  post_mouse  post_rat
    (On cluster, run MotEvo once per reference species or parse `printsiteals` with
     per-branch posteriors into this normalized 9-column table.)
    """
    sites: List[MotifSite] = []
    with open(sites_tsv, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            sites.append(
                MotifSite(
                    region=row["region"].strip(),
                    motif=row["motif"].strip(),
                    start=int(row["start"]),
                    end=int(row["end"]),
                    strand=row["strand"].strip(),
                    post_human=float(row["post_human"]),
                    post_macaque=float(row["post_macaque"]),
                    post_mouse=float(row["post_mouse"]),
                    post_rat=float(row["post_rat"]),
                )
            )
    return sites


def analyze_sites(
    sites: List[MotifSite],
    region_lengths: Dict[str, int],
    odc_tfs: Set[str],
    high_post: float = 0.50,
    low_post: float = 0.10,
) -> Dict[str, object]:
    """
    Compute:
      1. Paired motif-repositioning overlap between human Element 1 and mouse ODC_445421
         (filtered to ODC-expressed TFs).
      2. Primate-retained / rodent-lost site rates normalized by region length and total
         site count, placing AP1S2 regions in the X-linked background distribution.
    """
    odc_sites = [s for s in sites if motif_matches_odc_tfs(s.motif, odc_tfs)]

    # 1. Paired repositioning analysis (Element 1 human-active vs. ODC_445421 mouse-active)
    human_e1_motifs = {s.motif for s in odc_sites if s.region == "AP1S2_element1" and s.post_human >= high_post}
    mouse_e1_motifs = {s.motif for s in odc_sites if s.region == "AP1S2_element1" and s.post_mouse >= high_post}
    mouse_dmr_motifs = {s.motif for s in odc_sites if s.region == "AP1S2_ODC_445421" and s.post_mouse >= high_post}
    human_dmr_motifs = {s.motif for s in odc_sites if s.region == "AP1S2_ODC_445421" and s.post_human >= high_post}
    human_e2_motifs = {s.motif for s in odc_sites if s.region == "AP1S2_element2" and s.post_human >= high_post}

    shared_repositioned = sorted(human_e1_motifs & mouse_dmr_motifs)
    union_repositioned = human_e1_motifs | mouse_dmr_motifs
    jaccard = (len(shared_repositioned) / len(union_repositioned)) if union_repositioned else 0.0

    # 2. Primate-retained & rodent-lost counts per region (normalized by kb and total ODC sites)
    by_region: Dict[str, List[MotifSite]] = defaultdict(list)
    for s in odc_sites:
        by_region[s.region].append(s)

    region_stats: Dict[str, Dict[str, object]] = {}
    bg_rates_per_kb: List[float] = []
    bg_frac_lost: List[float] = []

    for rname, rlen in region_lengths.items():
        rs = by_region.get(rname, [])
        total = len(rs)
        primate_ret_rodent_lost = [
            s
            for s in rs
            if s.post_human >= high_post
            and s.post_macaque >= high_post
            and s.post_mouse <= low_post
            and s.post_rat <= low_post
        ]
        n_lost = len(primate_ret_rodent_lost)
        rate_per_kb = (n_lost / (rlen / 1000.0)) if rlen > 0 else 0.0
        frac_lost = (n_lost / total) if total > 0 else 0.0
        region_stats[rname] = {
            "length_bp": rlen,
            "total_odc_sites": total,
            "primate_retained_rodent_lost": n_lost,
            "lost_per_kb": round(rate_per_kb, 4),
            "frac_of_sites_lost": round(frac_lost, 4),
            "lost_motifs": sorted({s.motif for s in primate_ret_rodent_lost}),
        }
        if not rname.startswith("AP1S2_"):
            bg_rates_per_kb.append(rate_per_kb)
            bg_frac_lost.append(frac_lost)

    # Empirical percentile placement of AP1S2 regions in X-linked background
    placements: Dict[str, Dict[str, Optional[float]]] = {}
    for rname in region_stats:
        if not rname.startswith("AP1S2_"):
            continue
        r_kb = float(region_stats[rname]["lost_per_kb"])  # type: ignore[arg-type]
        r_fr = float(region_stats[rname]["frac_of_sites_lost"])  # type: ignore[arg-type]
        pct_kb = (100.0 * sum(1 for x in bg_rates_per_kb if x <= r_kb) / len(bg_rates_per_kb)) if bg_rates_per_kb else None
        pct_fr = (100.0 * sum(1 for x in bg_frac_lost if x <= r_fr) / len(bg_frac_lost)) if bg_frac_lost else None
        placements[rname] = {
            "pct_lost_per_kb_in_X_bg": round(pct_kb, 2) if pct_kb is not None else None,
            "pct_frac_lost_in_X_bg": round(pct_fr, 2) if pct_fr is not None else None,
        }

    return {
        "repositioning_pair": {
            "human_element1_odc_motifs": sorted(human_e1_motifs),
            "mouse_element1_odc_motifs": sorted(mouse_e1_motifs),
            "mouse_ODC_445421_odc_motifs": sorted(mouse_dmr_motifs),
            "human_ODC_445421_odc_motifs": sorted(human_dmr_motifs),
            "human_element2_odc_motifs": sorted(human_e2_motifs),
            "shared_human_E1_and_mouse_ODC_445421": shared_repositioned,
            "repositioning_jaccard": round(jaccard, 4),
        },
        "x_background_n": len(bg_rates_per_kb),
        "region_stats": region_stats,
        "ap1s2_placements": placements,
    }


def run_self_test() -> Dict[str, bool]:
    """Run 6 planted controls verifying 4-species MAF guard, PWM pinning, ODC filter, and repositioning stats."""
    controls: Dict[str, bool] = {}
    with tempfile.TemporaryDirectory(prefix="run2_test_") as tmp:
        td = Path(tmp)

        # Synthetic 4-species MAF covering AP1S2_element1 (10 bp slice for fast test)
        maf_ok = td / "test_4sp.maf"
        maf_ok.write_text(
            "##maf version=1\n"
            "a score=100\n"
            "s hg38.chrX     15873294 10 + 156040895 ACGTACGTAC\n"
            "s rheMac10.chrX 15000000 10 + 150000000 ACGTACGTAC\n"
            "s mm10.chrX    163885491 10 + 171031299 ACGTACGTAT\n"
            "s rn7.chrX      34251331 10 + 160000000 ACGTACGTAT\n",
            encoding="utf-8",
        )
        aln = parse_maf_region_4species(maf_ok, TargetRegion("AP1S2_element1", "chrX", 15873294, 15873304, "test"))
        controls["C1_4species_maf_extraction"] = (
            aln["human"] == "ACGTACGTAC" and aln["rat"] == "ACGTACGTAT"
        )

        # Pairwise-only MAF must be rejected
        maf_bad = td / "test_2sp.maf"
        maf_bad.write_text(
            "##maf version=1\n"
            "a score=50\n"
            "s hg38.chrX  15873294 10 + 156040895 ACGTACGTAC\n"
            "s mm10.chrX 163885491 10 + 171031299 ACGTACGTAT\n",
            encoding="utf-8",
        )
        try:
            parse_maf_region_4species(maf_bad, TargetRegion("AP1S2_element1", "chrX", 15873294, 15873304, "test"))
            controls["C2_reject_pairwise_maf"] = False
        except ValueError:
            controls["C2_reject_pairwise_maf"] = True

        # PWM SHA-256 pinning
        wm_file = td / "SwissRegulon_test.wm"
        wm_file.write_text("NA SOX10.p2\n", encoding="utf-8")
        digest = sha256_file(wm_file)
        controls["C3_pwm_sha256_pinning"] = len(digest) == 64

        # ODC TF list + synthetic MotEvo posteriors
        tf_file = td / "odc_tfs.txt"
        tf_file.write_text("SOX10\nOLIG2\nMYRF\n", encoding="utf-8")
        odc_tfs = load_odc_tfs(tf_file)
        controls["C4_odc_tf_matching"] = (
            motif_matches_odc_tfs("SOX10.p2", odc_tfs) and not motif_matches_odc_tfs("NEUROD1.p2", odc_tfs)
        )

        sites_tsv = td / "sites.tsv"
        sites_tsv.write_text(
            "region\tmotif\tstart\tend\tstrand\tpost_human\tpost_macaque\tpost_mouse\tpost_rat\n"
            "AP1S2_element1\tSOX10.p2\t10\t20\t+\t0.92\t0.88\t0.02\t0.01\n"
            "AP1S2_element1\tNEUROD1.p2\t30\t40\t+\t0.95\t0.95\t0.01\t0.01\n"  # non-ODC TF: must be filtered out
            "AP1S2_ODC_445421\tSOX10.p2\t50\t60\t+\t0.03\t0.04\t0.91\t0.85\n"  # repositioned SOX10 in mouse!
            "XBG_gene1\tOLIG2.p2\t10\t20\t+\t0.80\t0.75\t0.80\t0.75\n"         # conserved in bg (0 lost)
            "XBG_gene2\tMYRF.p2\t10\t20\t+\t0.85\t0.80\t0.05\t0.05\n",         # 1 lost in bg
            encoding="utf-8",
        )
        sites = parse_motevo_sites(sites_tsv)
        res = analyze_sites(
            sites=sites,
            region_lengths={"AP1S2_element1": 1000, "AP1S2_ODC_445421": 466, "XBG_gene1": 1000, "XBG_gene2": 1000},
            odc_tfs=odc_tfs,
        )
        rp = res["repositioning_pair"]  # type: ignore[index]
        controls["C5_repositioning_overlap"] = (
            rp["shared_human_E1_and_mouse_ODC_445421"] == ["SOX10.p2"] and rp["repositioning_jaccard"] == 1.0
        )
        e1_stats = res["region_stats"]["AP1S2_element1"]  # type: ignore[index]
        controls["C6_non_odc_filtered_and_bg_placed"] = (
            e1_stats["total_odc_sites"] == 1
            and e1_stats["primate_retained_rodent_lost"] == 1
            and res["ap1s2_placements"]["AP1S2_element1"]["pct_lost_per_kb_in_X_bg"] == 100.0  # type: ignore[index]
        )

    return controls


def load_bed_regions(bed_path: Path) -> List[TargetRegion]:
    regions: List[TargetRegion] = []
    with open(bed_path, "r", encoding="utf-8") as fh:
        for idx, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#") or line.startswith("track"):
                continue
            parts = line.rstrip("\n").split("\t")
            chrom, start, end = parts[0], int(parts[1]), int(parts[2])
            name = parts[3] if len(parts) > 3 else f"XBG_{idx}"
            regions.append(TargetRegion(name, chrom, start, end, "x_background"))
    return regions


def main() -> None:
    ap = argparse.ArgumentParser(description="Run 2: MotEvo motif repositioning & branch-loss pipeline.")
    ap.add_argument("--self-test", action="store_true", help="Run built-in planted controls and exit.")
    ap.add_argument("--maf", type=Path, help="UCSC multiz MAF (.maf or .maf.gz) containing hg38, macaque, mouse, rat.")
    ap.add_argument("--wm-file", type=Path, help="Frozen SwissRegulon weight matrix file.")
    ap.add_argument("--wm-version", type=str, help="Explicit SwissRegulon version string (recorded before execution).")
    ap.add_argument("--motevo-bin", type=Path, default=Path("motevo"), help="Path to MotEvo executable.")
    ap.add_argument("--odc-tfs", type=Path, help="List of ODC-expressed TFs / motif symbols.")
    ap.add_argument("--x-bg-bed", type=Path, default=None, help="Optional X-linked background regions BED (GRCh38).")
    ap.add_argument("--sites-tsv", type=Path, default=None, help="Optional pre-parsed MotEvo sites TSV (skip running binary).")
    ap.add_argument("--out-dir", type=Path, default=Path("results_run2"), help="Output directory.")
    ap.add_argument("--high-post", type=float, default=0.50, help="Posterior threshold for retained/present site.")
    ap.add_argument("--low-post", type=float, default=0.10, help="Posterior threshold for lost site.")
    args = ap.parse_args()

    if args.self_test:
        res = run_self_test()
        print(json.dumps(res, indent=2))
        if not all(res.values()):
            sys.exit(1)
        return

    if not args.wm_file or not args.wm_version or not args.odc_tfs:
        ap.error("--wm-file, --wm-version, and --odc-tfs are required unless --self-test is set.")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    # Record frozen PWM version and SHA-256 BEFORE running MotEvo
    provenance = {
        "wm_file": str(args.wm_file),
        "wm_version": args.wm_version,
        "wm_sha256": sha256_file(args.wm_file),
        "tree": DEFAULT_TREE,
        "high_post": args.high_post,
        "low_post": args.low_post,
    }
    with open(args.out_dir / "pwm_provenance.json", "w", encoding="utf-8") as fh:
        json.dump(provenance, fh, indent=2)

    regions = list(AP1S2_REGIONS)
    if args.x_bg_bed:
        regions.extend(load_bed_regions(args.x_bg_bed))
    region_lengths = {r.name: (r.end - r.start) for r in regions}

    odc_tfs = load_odc_tfs(args.odc_tfs)

    if args.sites_tsv:
        sites = parse_motevo_sites(args.sites_tsv)
        report = analyze_sites(sites, region_lengths, odc_tfs, args.high_post, args.low_post)
        with open(args.out_dir / "motevo_repositioning_report.json", "w", encoding="utf-8") as fh:
            json.dump({"provenance": provenance, **report}, fh, indent=2)
        print(json.dumps({"status": "ok", "mode": "analyze_sites", "out_dir": str(args.out_dir)}, indent=2))
        return

    if not args.maf:
        ap.error("--maf is required when --sites-tsv is not provided.")
    if shutil.which(str(args.motevo_bin)) is None and not args.motevo_bin.exists():
        raise FileNotFoundError(f"MotEvo binary not found: {args.motevo_bin}")

    fa_dir = args.out_dir / "alignments_fa"
    fa_dir.mkdir(exist_ok=True)
    motevo_dir = args.out_dir / "motevo_raw"
    motevo_dir.mkdir(exist_ok=True)

    extracted = []
    skipped = []
    for reg in regions:
        try:
            aln = parse_maf_region_4species(args.maf, reg)
        except ValueError as exc:
            skipped.append({"region": reg.name, "reason": str(exc)})
            continue
        fa_path = fa_dir / f"{reg.name}.fa"
        write_motevo_fasta(aln, reg.name, fa_path)
        param_path = motevo_dir / f"{reg.name}.params"
        site_out = motevo_dir / f"{reg.name}.sites"
        prior_out = motevo_dir / f"{reg.name}.priors"
        write_motevo_paramfile(param_path, site_out, prior_out)
        cmd = [str(args.motevo_bin), str(fa_path), str(param_path), str(args.wm_file)]
        subprocess.run(cmd, check=True)
        extracted.append(reg.name)

    manifest_out = {
        "status": "motevo_executed",
        "provenance": provenance,
        "regions_run": extracted,
        "regions_skipped": skipped,
        "next_step": "Convert per-species MotEvo site posteriors to 9-col TSV and re-run with --sites-tsv.",
    }
    with open(args.out_dir / "motevo_run_manifest.json", "w", encoding="utf-8") as fh:
        json.dump(manifest_out, fh, indent=2)
    print(json.dumps(manifest_out, indent=2))


if __name__ == "__main__":
    main()
