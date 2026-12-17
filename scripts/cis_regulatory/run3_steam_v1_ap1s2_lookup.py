#!/usr/bin/env python3
"""
Run 3: STEAM-v1 (Qiu et al. 2026) distal-enhancer track lookup and UCSC repeat
screen across the three AP1S2 regulatory elements in hg38 and mm10.

Design rules (strictly enforced to prevent label drift and estimator misuse):
1. Prints the complete interval registry at startup before any lookup, separating:
   - Track-lookup windows (1 kb / full pipeline element windows from
     run1_pseudobulk_mcg_3d.py lines 168-170 [hg38] and 184, 187-188 [mm10]),
     appropriate for 100-bp resolution STEAM-v1 BigWigs.
   - DMR core intervals (published human DMRs and mouse DMR_202 calls),
     used for UCSC Simple Repeats (TRF) and RepeatMasker screening (both direct
     core overlap and +/- flank check for adjacent tandem repeats).
   - Provenance flags: mouse DMR_202 element1/element2 cores are backed by
     dmr_report/mouse_dmr202_calls.tsv (OPC/ASC calls, no mature ODC).
2. Uses strictly run-length-invariant and width-invariant statistics:
   - weighted_mean (across full interval width, uncovered bases = 0)
   - covered_mean (across covered bases only, separating coverage from strength)
   - max_val (maximum over covered bases)
   - Explicit status ("OK" | "NO_DATA" | "CHROM_MISSING" | "ERROR") and covered_bp/width_bp on
     every printed and TSV row so missing tracks never masquerade as flat zeros.
3. Enforces control loci (--extra-loci-bed) for BigWig lookup mode (unless
   --allow-no-controls is explicitly passed for debugging) and runs those
   control loci through BOTH the repeat screen and the track lookup.
4. Never crashes on a single failed URL or corrupt BigWig: writes an explicit
   status="ERROR" row to both repeat_screen and track_lookup TSVs.
5. Offline self-test suite (--self-test) verifies 9 planted controls including
   RLE invariance (merged run vs 100-bp bins), coverage-vs-strength separation,
   NO_DATA distinction, control gating, and per-track error isolation.

Usage examples:
  # 1) Verify all 9 planted controls offline:
  python3 run3_steam_v1_ap1s2_lookup.py --self-test

  # 2) Print locked interval table only:
  python3 run3_steam_v1_ap1s2_lookup.py --print-intervals

  # 3) Run UCSC RepeatMasker + Simple Repeats (TRF) screen on all DMR cores (+ optional controls):
  python3 run3_steam_v1_ap1s2_lookup.py --repeat-screen --out-dir results_run3

  # 4) Inspect jax_hub_link_list.txt (downloaded from chengxiangqiu.github.io/jax-atac-website):
  python3 run3_steam_v1_ap1s2_lookup.py --inspect-hub-list jax_hub_link_list.txt

  # 5) Query local STEAM-v1 BigWig directories + repeat screen + required controls:
  python3 run3_steam_v1_ap1s2_lookup.py \
      --hg38-bw-dir ./steam_v1_hg38_bw \
      --mm10-bw-dir ./steam_v1_mm10_bw \
      --repeat-screen \
      --extra-loci-bed controls.bed \
      --out-dir results_run3
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple


# ---------------------------------------------------------------------------
# 1. Locked Interval Registry (1-based inclusive genomic coordinates)
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class GenomicInterval:
    name: str
    role: str          # "track_window" | "dmr_core" | "control"
    element_group: str # "element1" | "ODC_445421" | "element2" | "control"
    species: str       # "human" | "mouse"
    assembly: str      # "hg38" | "mm10"
    chrom: str
    start_1b: int      # 1-based inclusive
    end_1b: int        # 1-based inclusive
    provenance: str

    @property
    def width_bp(self) -> int:
        return self.end_1b - self.start_1b + 1

    @property
    def start_0b(self) -> int:
        return self.start_1b - 1

    @property
    def end_0b(self) -> int:
        return self.end_1b

    @property
    def coord_1b(self) -> str:
        return f"{self.chrom}:{self.start_1b:,}-{self.end_1b:,}"


# Track-lookup windows (1 kb / full pipeline element windows from run1_pseudobulk_mcg_3d.py)
TRACK_WINDOWS: Tuple[GenomicInterval, ...] = (
    GenomicInterval(
        name="hg38_element1_window",
        role="track_window",
        element_group="element1",
        species="human",
        assembly="hg38",
        chrom="chrX",
        start_1b=15873295,
        end_1b=15874360,
        provenance="run1_pseudobulk_mcg_3d.py L168 (17.6 kb upstream of AP1S2)",
    ),
    GenomicInterval(
        name="hg38_ODC_445421_ortholog",
        role="track_window",
        element_group="ODC_445421",
        species="human",
        assembly="hg38",
        chrom="chrX",
        start_1b=15886910,
        end_1b=15887375,
        provenance="run1_pseudobulk_mcg_3d.py L169; dmrscripts/dmr_overlap_v2.py L13 (lifted mouse ODC_445421 ortholog)",
    ),
    GenomicInterval(
        name="hg38_element2_window",
        role="track_window",
        element_group="element2",
        species="human",
        assembly="hg38",
        chrom="chrX",
        start_1b=16023956,
        end_1b=16024956,
        provenance="run1_pseudobulk_mcg_3d.py L170 (168 kb upstream of AP1S2; 1,001 bp window)",
    ),
    GenomicInterval(
        name="mm10_element1_window",
        role="track_window",
        element_group="element1",
        species="mouse",
        assembly="mm10",
        chrom="chrX",
        start_1b=163885491,
        end_1b=163886448,
        provenance="run1_pseudobulk_mcg_3d.py L184; annoj/mouse_dmr.py L7 (lifted mouse Element 1, 958 bp)",
    ),
    GenomicInterval(
        name="mm10_ODC_445421_window",
        role="track_window",
        element_group="ODC_445421",
        species="mouse",
        assembly="mm10",
        chrom="chrX",
        start_1b=163880787,
        end_1b=163881206,
        provenance="run1_pseudobulk_mcg_3d.py L187 (mouse ODC_445421 DMR, 420 bp, 27.4 kb upstream)",
    ),
    GenomicInterval(
        name="mm10_element2_window",
        role="track_window",
        element_group="element2",
        species="mouse",
        assembly="mm10",
        chrom="chrX",
        start_1b=163663402,
        end_1b=163664215,
        provenance="run1_pseudobulk_mcg_3d.py L188; annoj/mouse_dmr.py L8 (lifted mouse Element 2, 814 bp)",
    ),
)

# Published DMR core intervals (for RepeatMasker / Simple Repeats screening)
DMR_CORES: Tuple[GenomicInterval, ...] = (
    GenomicInterval(
        name="hg38_dmr_chrX_20212_element1_core",
        role="dmr_core",
        element_group="element1",
        species="human",
        assembly="hg38",
        chrom="chrX",
        start_1b=15873557,
        end_1b=15873922,
        provenance="dmr_report/dmr_rows.tsv L9; annoj/annoj_fetch.py L167 (dmr_chrX_20212; 366 bp, 5 CpGs)",
    ),
    GenomicInterval(
        name="hg38_dmr_chrX_20229_ODC_445421_human_dmr",
        role="dmr_core",
        element_group="ODC_445421",
        species="human",
        assembly="hg38",
        chrom="chrX",
        start_1b=15886665,
        end_1b=15887188,
        provenance="dmr_report/dmr_rows.tsv L11 (dmr_chrX_20229; 524 bp, 9 DMSs; offsets -245/+187 bp vs lifted ODC_445421)",
    ),
    GenomicInterval(
        name="hg38_dmr_chrX_20425_element2_core",
        role="dmr_core",
        element_group="element2",
        species="human",
        assembly="hg38",
        chrom="chrX",
        start_1b=16024194,
        end_1b=16024411,
        provenance="dmr_report/dmr_rows.tsv L13; annoj/annoj_fetch.py L167 (dmr_chrX_20425; 218 bp, 3 DMSs)",
    ),
    GenomicInterval(
        name="mm10_dmr202_element1_core",
        role="dmr_core",
        element_group="element1",
        species="mouse",
        assembly="mm10",
        chrom="chrX",
        start_1b=163885623,
        end_1b=163886230,
        provenance="dmr_report/mouse_dmr202_calls.tsv (DMR_202 Element 1 call; 608 bp; OPC_753849 / ASC_463070, no mature ODC; verified 2026-12-07)",
    ),
    GenomicInterval(
        name="mm10_dmr202_ODC_445421_core",
        role="dmr_core",
        element_group="ODC_445421",
        species="mouse",
        assembly="mm10",
        chrom="chrX",
        start_1b=163880787,
        end_1b=163881206,
        provenance="run1_pseudobulk_mcg_3d.py L187 (mouse ODC_445421 DMR_202 call; 420 bp)",
    ),
    GenomicInterval(
        name="mm10_dmr202_element2_core",
        role="dmr_core",
        element_group="element2",
        species="mouse",
        assembly="mm10",
        chrom="chrX",
        start_1b=163663631,
        end_1b=163663881,
        provenance="dmr_report/mouse_dmr202_calls.tsv (DMR_202 Element 2 call; 251 bp; OPC_753777 / ASC_463039, no mature ODC; verified 2026-12-07)",
    ),
)


def print_interval_registry(
    track_windows: Sequence[GenomicInterval],
    dmr_cores: Sequence[GenomicInterval],
    extra_controls: Sequence[GenomicInterval] = (),
) -> None:
    """Print every locked interval before running any lookup so labels never drift."""
    print("=" * 100)
    print("LOCKED INTERVAL REGISTRY (1-based inclusive; converted to 0-based half-open for BigWig/UCSC)")
    print("=" * 100)
    print("\n[A] TRACK-LOOKUP WINDOWS (100-bp STEAM-v1 BigWig queries):")
    for iv in track_windows:
        print(
            f"  {iv.assembly:<4} | {iv.name:<28} | {iv.coord_1b:<26} | "
            f"{iv.width_bp:>5} bp | {iv.provenance}"
        )
    print("\n[B] DMR CORES (UCSC simpleRepeat / rmsk repeat screens):")
    for iv in dmr_cores:
        print(
            f"  {iv.assembly:<4} | {iv.name:<40} | {iv.coord_1b:<26} | "
            f"{iv.width_bp:>5} bp | {iv.provenance}"
        )
    if extra_controls:
        print("\n[C] USER-SUPPLIED CONTROL LOCI (--extra-loci-bed; run through BOTH repeat screen & BigWig lookup):")
        for iv in extra_controls:
            print(
                f"  {iv.assembly:<4} | {iv.name:<28} | {iv.coord_1b:<26} | "
                f"{iv.width_bp:>5} bp | {iv.provenance}"
            )
    print("=" * 100)


def load_extra_loci_bed(bed_path: Path) -> List[GenomicInterval]:
    """
    Load user-supplied positive/negative control loci from a 5-column TSV/BED:
      assembly  chrom  start_0b  end_0b  name  [provenance]
    Lines starting with '#' or blank lines are skipped.
    """
    out: List[GenomicInterval] = []
    with open(bed_path, "r", encoding="utf-8") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 5:
                raise ValueError(
                    f"{bed_path}:{lineno}: expected >=5 tab-separated columns "
                    f"(assembly, chrom, start_0b, end_0b, name [, provenance])"
                )
            assembly, chrom, s0_str, e0_str, name = parts[:5]
            prov = parts[5] if len(parts) >= 6 else f"extra_loci_bed:{bed_path.name}:{lineno}"
            s0, e0 = int(s0_str), int(e0_str)
            if e0 <= s0:
                raise ValueError(f"{bed_path}:{lineno}: end_0b ({e0}) must exceed start_0b ({s0})")
            species = "human" if assembly.lower().startswith("hg") else (
                "mouse" if assembly.lower().startswith("mm") else assembly
            )
            out.append(
                GenomicInterval(
                    name=name,
                    role="control",
                    element_group="control",
                    species=species,
                    assembly=assembly,
                    chrom=chrom,
                    start_1b=s0 + 1,
                    end_1b=e0,
                    provenance=prov,
                )
            )
    return out


# ---------------------------------------------------------------------------
# 2. UCSC RepeatMasker & Tandem Repeat (simpleRepeat / TRF) Screen
# ---------------------------------------------------------------------------

@dataclass
class RepeatHit:
    track: str          # "simpleRepeat" | "rmsk"
    chrom: str
    start_0b: int
    end_0b: int
    repeat_name: str
    repeat_class: str
    overlap_core_bp: int
    overlap_flank_bp: int
    relation: str       # "core_overlap" | "flank_only"


def _interval_overlap_0b(a0: int, a1: int, b0: int, b1: int) -> int:
    return max(0, min(a1, b1) - max(a0, b0))


def classify_repeat_records(
    iv: GenomicInterval,
    records: Sequence[Dict[str, object]],
    track: str,
    flank_bp: int = 250,
) -> List[RepeatHit]:
    """Classify repeat records against a DMR core/control and its +/- flank_bp neighborhood."""
    core_s, core_e = iv.start_0b, iv.end_0b
    flank_s, flank_e = max(0, core_s - flank_bp), core_e + flank_bp
    hits: List[RepeatHit] = []
    for rec in records:
        chrom = str(rec.get("chrom") or rec.get("genoName") or iv.chrom)
        if chrom != iv.chrom:
            continue
        r_s = int(rec.get("chromStart", rec.get("genoStart", -1)))
        r_e = int(rec.get("chromEnd", rec.get("genoEnd", -1)))
        if r_s < 0 or r_e <= r_s:
            continue
        ov_core = _interval_overlap_0b(core_s, core_e, r_s, r_e)
        ov_flank = _interval_overlap_0b(flank_s, flank_e, r_s, r_e)
        if ov_flank <= 0:
            continue
        if track == "simpleRepeat":
            period = rec.get("period", "?")
            copy_num = rec.get("copyNum", "?")
            seq = rec.get("sequence", "")
            rname = f"TRF_period{period}_x{copy_num}" + (f"_{seq}" if seq else "")
            rclass = "Simple_repeat/TRF"
        else:
            rname = str(rec.get("repName", rec.get("name", "unknown")))
            rc = str(rec.get("repClass", ""))
            rf = str(rec.get("repFamily", ""))
            rclass = f"{rc}/{rf}" if rf and rf != rc else (rc or "rmsk")
        hits.append(
            RepeatHit(
                track=track,
                chrom=chrom,
                start_0b=r_s,
                end_0b=r_e,
                repeat_name=rname,
                repeat_class=rclass,
                overlap_core_bp=ov_core,
                overlap_flank_bp=ov_flank,
                relation="core_overlap" if ov_core > 0 else "flank_only",
            )
        )
    return hits


def query_ucsc_repeat_track(
    iv: GenomicInterval,
    track: str,
    flank_bp: int = 250,
    timeout_s: int = 20,
) -> List[RepeatHit]:
    """Query UCSC REST API for simpleRepeat or rmsk over interval +/- flank_bp."""
    q_s = max(0, iv.start_0b - flank_bp)
    q_e = iv.end_0b + flank_bp
    url = (
        f"https://api.genome.ucsc.edu/getData/track"
        f"?genome={urllib.parse.quote(iv.assembly)}"
        f";track={urllib.parse.quote(track)}"
        f";chrom={urllib.parse.quote(iv.chrom)}"
        f";start={q_s};end={q_e}"
    )
    req = urllib.request.Request(url, headers={"User-Agent": "run3_steam_v1_ap1s2_lookup/1.1"})
    with urllib.request.urlopen(req, timeout=timeout_s) as resp:
        payload = json.loads(resp.read().decode("utf-8"))
    recs = payload.get(track, [])
    if not isinstance(recs, list):
        recs = []
    return classify_repeat_records(iv, recs, track=track, flank_bp=flank_bp)


# ---------------------------------------------------------------------------
# 3. UCSC Track Hub / jax_hub_link_list.txt Discovery & Parser
# ---------------------------------------------------------------------------

def parse_hub_link_list(text: str) -> List[str]:
    """Extract unique http(s) URLs from jax_hub_link_list.txt or similar file."""
    urls = re.findall(r"https?://[^\s'\"<>]+", text)
    seen = set()
    ordered: List[str] = []
    for u in urls:
        u_clean = u.rstrip(".,;)")
        if u_clean not in seen:
            seen.add(u_clean)
            ordered.append(u_clean)
    return ordered


def parse_trackdb_stanzas(trackdb_text: str, base_url: str = "") -> List[Dict[str, str]]:
    """Parse UCSC trackDb.txt stanzas and resolve relative bigDataUrl paths."""
    stanzas: List[Dict[str, str]] = []
    cur: Dict[str, str] = {}
    for raw in trackdb_text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            if cur:
                stanzas.append(cur)
                cur = {}
            continue
        parts = line.split(None, 1)
        key = parts[0]
        val = parts[1].strip() if len(parts) > 1 else ""
        if key == "track" and cur:
            stanzas.append(cur)
            cur = {}
        cur[key] = val
    if cur:
        stanzas.append(cur)

    resolved: List[Dict[str, str]] = []
    for st in stanzas:
        if "bigDataUrl" in st:
            raw_u = st["bigDataUrl"]
            if base_url and not re.match(r"^https?://", raw_u):
                st["bigDataUrl_resolved"] = urllib.parse.urljoin(base_url, raw_u)
            else:
                st["bigDataUrl_resolved"] = raw_u
            resolved.append(st)
    return resolved


def inspect_hub_link_list_file(path: Path) -> None:
    """Inspect jax_hub_link_list.txt and print hub URLs."""
    text = path.read_text(encoding="utf-8")
    urls = parse_hub_link_list(text)
    print(f"\nFound {len(urls)} URL(s) in {path}:")
    for idx, u in enumerate(urls, 1):
        print(f"  [{idx}] {u}")


# ---------------------------------------------------------------------------
# 4. BigWig / bedGraph Run-Length-Invariant Signal Aggregation
# ---------------------------------------------------------------------------

@dataclass
class TrackSignalSummary:
    assembly: str
    interval_name: str
    role: str
    element_group: str
    coord_1b: str
    width_bp: int
    class_name: str
    track_source: str
    status: str            # "OK" | "NO_DATA" | "CHROM_MISSING" | "ERROR"
    n_covered_bp: int
    covered_frac: float
    weighted_mean: float   # base-weighted mean over full interval width (uncovered = 0)
    covered_mean: Optional[float]  # base-weighted mean over covered bases only (None if NO_DATA/ERROR)
    max_val: Optional[float]       # max over covered bases (None if NO_DATA/ERROR)
    peak_bin_coord: str
    error_msg: str = ""


def summarize_bedgraph_intervals(
    iv: GenomicInterval,
    segments: Sequence[Tuple[int, int, float]],
    class_name: str,
    track_source: str,
) -> TrackSignalSummary:
    """
    Aggregate (start_0b, end_0b, value) segments clipped to iv's [start_0b, end_0b).
    All reported statistics (weighted_mean, covered_mean, max_val, n_covered_bp,
    covered_frac) are strictly invariant to run-length encoding (merged runs vs
    100-bp bins) and comparable across intervals of different widths.
    """
    q_s, q_e = iv.start_0b, iv.end_0b
    total_width = max(1, q_e - q_s)
    covered_bp = 0
    weighted_sum = 0.0
    max_val: Optional[float] = None
    peak_s, peak_e = -1, -1

    for s0, e0, val in segments:
        cs = max(q_s, int(s0))
        ce = min(q_e, int(e0))
        if ce <= cs:
            continue
        v = float(val)
        if math.isnan(v):
            continue
        w = ce - cs
        covered_bp += w
        weighted_sum += w * v
        if max_val is None or v > max_val:
            max_val = v
            peak_s, peak_e = cs, ce

    if covered_bp == 0:
        return TrackSignalSummary(
            assembly=iv.assembly,
            interval_name=iv.name,
            role=iv.role,
            element_group=iv.element_group,
            coord_1b=iv.coord_1b,
            width_bp=iv.width_bp,
            class_name=class_name,
            track_source=track_source,
            status="NO_DATA",
            n_covered_bp=0,
            covered_frac=0.0,
            weighted_mean=0.0,
            covered_mean=None,
            max_val=None,
            peak_bin_coord="NA",
            error_msg="",
        )

    peak_coord = f"{iv.chrom}:{peak_s + 1:,}-{peak_e:,}"
    return TrackSignalSummary(
        assembly=iv.assembly,
        interval_name=iv.name,
        role=iv.role,
        element_group=iv.element_group,
        coord_1b=iv.coord_1b,
        width_bp=iv.width_bp,
        class_name=class_name,
        track_source=track_source,
        status="OK",
        n_covered_bp=covered_bp,
        covered_frac=covered_bp / total_width,
        weighted_mean=weighted_sum / total_width,
        covered_mean=weighted_sum / covered_bp,
        max_val=max_val,
        peak_bin_coord=peak_coord,
        error_msg="",
    )


def make_error_summary(
    iv: GenomicInterval,
    class_name: str,
    track_source: str,
    error_msg: str,
    status: str = "ERROR",
) -> TrackSignalSummary:
    return TrackSignalSummary(
        assembly=iv.assembly,
        interval_name=iv.name,
        role=iv.role,
        element_group=iv.element_group,
        coord_1b=iv.coord_1b,
        width_bp=iv.width_bp,
        class_name=class_name,
        track_source=track_source,
        status=status,
        n_covered_bp=0,
        covered_frac=0.0,
        weighted_mean=0.0,
        covered_mean=None,
        max_val=None,
        peak_bin_coord="NA",
        error_msg=error_msg,
    )


def _resolve_chrom(chroms: Dict[str, int], chrom: str) -> Optional[str]:
    """Resolve UCSC vs Ensembl chromosome naming (e.g. chrX <-> X); return None if absent."""
    if chrom in chroms:
        return chrom
    alt = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
    return alt if alt in chroms else None


def read_bigwig_segments(
    bw_source: str,
    chrom: str,
    start_0b: int,
    end_0b: int,
) -> List[Tuple[int, int, float]]:
    """
    Read (start_0b, end_0b, value) intervals from a local or HTTP BigWig file.
    Tries pyBigWig first, then falls back to UCSC bigWigToBedGraph CLI if available.
    """
    try:
        import pyBigWig  # type: ignore
        bw = pyBigWig.open(bw_source)
        if bw is None:
            raise RuntimeError(f"pyBigWig.open returned None for {bw_source}")
        try:
            chroms = bw.chroms()
            resolved = _resolve_chrom(chroms, chrom)
            if resolved is None:
                raise KeyError(
                    f"{chrom} absent from {bw_source}; file names "
                    f"{len(chroms)} sequence(s), e.g. {sorted(chroms)[:5]}"
                )
            chrom_len = chroms[resolved]
            if start_0b >= chrom_len:
                raise ValueError(
                    f"Interval start {start_0b} exceeds {resolved} length ({chrom_len}) in {bw_source}"
                )
            clamped_end = min(end_0b, chrom_len)
            raw = bw.intervals(resolved, start_0b, clamped_end)
            if not raw:
                return []
            return [(int(s), int(e), float(v)) for s, e, v in raw]
        finally:
            bw.close()
    except ImportError:
        pass

    cli = shutil.which("bigWigToBedGraph")
    if cli is None:
        raise RuntimeError(
            "Neither Python package 'pyBigWig' nor UCSC CLI 'bigWigToBedGraph' is installed. "
            "Install one of them (e.g., `pip install pyBigWig` or `conda install -c bioconda pybigwig`)."
        )

    # Resolve chromosome naming for CLI path via bigWigInfo -chroms if available
    info_cli = shutil.which("bigWigInfo")
    query_chrom = chrom
    if info_cli is not None:
        info_proc = subprocess.run([info_cli, "-chroms", bw_source], capture_output=True, text=True)
        if info_proc.returncode == 0:
            cli_chroms: Dict[str, int] = {}
            for line in info_proc.stdout.splitlines():
                m = re.match(r"^\s*(\S+)\s+\d+\s+(\d+)\s*$", line)
                if m:
                    cli_chroms[m.group(1)] = int(m.group(2))
            if cli_chroms:
                resolved_cli = _resolve_chrom(cli_chroms, chrom)
                if resolved_cli is None:
                    raise KeyError(
                        f"{chrom} absent from {bw_source}; file names "
                        f"{len(cli_chroms)} sequence(s), e.g. {sorted(cli_chroms)[:5]}"
                    )
                if start_0b >= cli_chroms[resolved_cli]:
                    raise ValueError(
                        f"Interval start {start_0b} exceeds {resolved_cli} length ({cli_chroms[resolved_cli]}) in {bw_source}"
                    )
                query_chrom = resolved_cli

    def _run_cli(c_name: str) -> List[Tuple[int, int, float]]:
        with tempfile.NamedTemporaryFile(suffix=".bedGraph", delete=False) as tmp:
            tmp_path = tmp.name
        try:
            cmd = [
                cli,
                f"-chrom={c_name}",
                f"-start={start_0b}",
                f"-end={end_0b}",
                bw_source,
                tmp_path,
            ]
            subprocess.run(cmd, check=True, capture_output=True, text=True)
            segs: List[Tuple[int, int, float]] = []
            with open(tmp_path, "r", encoding="utf-8") as fh:
                for line in fh:
                    parts = line.strip().split("\t")
                    if len(parts) >= 4:
                        segs.append((int(parts[1]), int(parts[2]), float(parts[3])))
            return segs
        finally:
            if os.path.exists(tmp_path):
                os.remove(tmp_path)

    if info_cli is not None:
        return _run_cli(query_chrom)

    # Without bigWigInfo, try requested chrom then alternate chr/no-chr naming
    alt_chrom = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
    try:
        segs = _run_cli(chrom)
        if segs:
            return segs
    except subprocess.CalledProcessError:
        segs = []
    try:
        alt_segs = _run_cli(alt_chrom)
        if alt_segs:
            return alt_segs
    except subprocess.CalledProcessError:
        if not segs:
            raise KeyError(f"Neither {chrom} nor {alt_chrom} could be queried in {bw_source} via bigWigToBedGraph")
    return segs


def discover_local_bigwigs(bw_dir: Path) -> Dict[str, str]:
    """Discover all *.bw / *.bigWig files in a directory, keyed by clean stem."""
    found: Dict[str, str] = {}
    for p in sorted(bw_dir.iterdir()):
        if p.is_file() and p.suffix.lower() in {".bw", ".bigwig"}:
            found[p.stem] = str(p.resolve())
    return found


def parse_named_bw_args(items: Sequence[str]) -> Dict[str, str]:
    """Parse CLASS=PATH_OR_URL arguments."""
    out: Dict[str, str] = {}
    for item in items:
        if "=" not in item:
            raise ValueError(f"Expected CLASS=PATH_OR_URL, got: {item}")
        cls, src = item.split("=", 1)
        out[cls.strip()] = src.strip()
    return out


def _fmt_opt(val: Optional[float]) -> str:
    return "NA" if val is None else f"{val:.4f}"


# ---------------------------------------------------------------------------
# 5. Built-in Offline Self-Test Suite (9 Planted Controls)
# ---------------------------------------------------------------------------

def run_self_tests() -> bool:
    controls: Dict[str, bool] = {}

    # C1: Interval registry exactness, core-vs-window separation & mouse buffer provenance tag
    by_name = {iv.name: iv for iv in (*TRACK_WINDOWS, *DMR_CORES)}
    odc_lift = by_name["hg38_ODC_445421_ortholog"]
    odc_dmr = by_name["hg38_dmr_chrX_20229_ODC_445421_human_dmr"]
    el2_win = by_name["hg38_element2_window"]
    el2_core = by_name["hg38_dmr_chrX_20425_element2_core"]
    el1_win = by_name["hg38_element1_window"]
    mm_el1 = by_name["mm10_element1_window"]
    mm_odc = by_name["mm10_ODC_445421_window"]
    mm_el2 = by_name["mm10_element2_window"]
    mm_el1_core = by_name["mm10_dmr202_element1_core"]
    mm_el2_core = by_name["mm10_dmr202_element2_core"]

    controls["C1_interval_registry_exact"] = (
        len(TRACK_WINDOWS) == 6
        and len(DMR_CORES) == 6
        and (odc_lift.start_1b - odc_dmr.start_1b) == 245
        and (odc_lift.end_1b - odc_dmr.end_1b) == 187
        and el2_win.width_bp == 1001
        and el2_core.width_bp == 218
        and el1_win.start_1b == 15873295 and el1_win.end_1b == 15874360
        and mm_el1.start_1b == 163885491 and mm_el1.end_1b == 163886448
        and mm_odc.start_1b == 163880787 and mm_odc.end_1b == 163881206
        and mm_el2.start_1b == 163663402 and mm_el2.end_1b == 163664215
        and mm_el1_core.start_1b == 163885623 and mm_el1_core.end_1b == 163886230
        and mm_el2_core.start_1b == 163663631 and mm_el2_core.end_1b == 163663881
        and "mouse_dmr202_calls.tsv" in mm_el1_core.provenance
        and "mouse_dmr202_calls.tsv" in mm_el2_core.provenance
    )

    # C2: 1-based inclusive -> 0-based half-open conversion
    controls["C2_1based_to_0based_conversion"] = (
        el2_core.start_0b == 16024193
        and el2_core.end_0b == 16024411
        and (el2_core.end_0b - el2_core.start_0b) == el2_core.width_bp == 218
    )

    # C3: Repeat overlap vs +/-250 bp flank vs clean exclusion
    fake_trf = [
        {"chrom": "chrX", "chromStart": 16024200, "chromEnd": 16024240, "period": 6, "copyNum": 6.7, "sequence": "TTAGGG"},
        {"chrom": "chrX", "chromStart": 16024500, "chromEnd": 16024550, "period": 2, "copyNum": 25.0, "sequence": "CA"},
        {"chrom": "chrX", "chromStart": 16025000, "chromEnd": 16025050, "period": 4, "copyNum": 12.5, "sequence": "GATA"},
    ]
    hits = classify_repeat_records(el2_core, fake_trf, track="simpleRepeat", flank_bp=250)
    controls["C3_repeat_overlap_and_flank"] = (
        len(hits) == 2
        and hits[0].relation == "core_overlap" and hits[0].overlap_core_bp == 40
        and hits[1].relation == "flank_only" and hits[1].overlap_core_bp == 0 and hits[1].overlap_flank_bp == 50
    )

    # C4: Hub link list + trackDb parser
    sample_hub_list = """
    # Example hub links
    Human STEAM-v1: https://example.org/steam/hg38/hub.txt
    Mouse STEAM-v1: https://example.org/steam/mm10/hub.txt
    """
    sample_trackdb = """
    track steam_oligodendrocytes
    shortLabel Oligodendrocytes
    type bigWig
    bigDataUrl bw/oligodendrocytes.bw

    track steam_endothelium
    shortLabel Endothelium
    type bigWig
    bigDataUrl bw/endothelium.bw
    """
    urls = parse_hub_link_list(sample_hub_list)
    stanzas = parse_trackdb_stanzas(sample_trackdb, base_url="https://example.org/steam/hg38/")
    controls["C4_hub_parser_and_class_list"] = (
        len(urls) == 2
        and len(stanzas) == 2
        and stanzas[0]["bigDataUrl_resolved"] == "https://example.org/steam/hg38/bw/oligodendrocytes.bw"
        and stanzas[1]["track"] == "steam_endothelium"
    )

    # C5: 100-bp bin weighted mean, covered mean, max, peak bin, and class ranking
    odc_segs = [
        (16024100, 16024200, 0.20),
        (16024200, 16024300, 0.85),  # peak bin
        (16024300, 16024400, 0.45),
    ]
    endo_segs = [
        (16024200, 16024300, 0.05),
    ]
    s_odc = summarize_bedgraph_intervals(el2_win, odc_segs, "oligodendrocytes", "synthetic_odc.bw")
    s_endo = summarize_bedgraph_intervals(el2_win, endo_segs, "endothelium", "synthetic_endo.bw")
    expected_odc_wmean = (100 * 0.20 + 100 * 0.85 + 100 * 0.45) / 1001.0
    expected_odc_cmean = (100 * 0.20 + 100 * 0.85 + 100 * 0.45) / 300.0
    controls["C5_bedgraph_signal_aggregation"] = (
        s_odc.status == "OK"
        and abs(s_odc.weighted_mean - expected_odc_wmean) < 1e-9
        and s_odc.covered_mean is not None and abs(s_odc.covered_mean - expected_odc_cmean) < 1e-9
        and s_odc.max_val is not None and abs(s_odc.max_val - 0.85) < 1e-9
        and s_odc.peak_bin_coord == "chrX:16,024,201-16,024,300"
        and s_endo.max_val is not None and s_odc.max_val > s_endo.max_val
    )

    # C6: Extra control BED loader
    with tempfile.TemporaryDirectory() as td:
        bed = Path(td) / "controls.bed"
        bed.write_text(
            "# assembly\tchrom\tstart_0b\tend_0b\tname\tprovenance\n"
            "hg38\tchr1\t100000\t101000\tpos_ctrl_human\tknown_divergent_enhancer\n"
            "mm10\tchr1\t200000\t201000\tneg_ctrl_mouse\tknown_conserved_enhancer\n",
            encoding="utf-8",
        )
        loaded = load_extra_loci_bed(bed)
        controls["C6_extra_control_bed_loader"] = (
            len(loaded) == 2
            and loaded[0].start_1b == 100001 and loaded[0].end_1b == 101000
            and loaded[1].species == "mouse" and loaded[1].role == "control"
        )

    # C7: RLE invariance (merged run vs 100-bp bins), coverage-vs-strength separation, and NO_DATA vs flat zero
    merged_run = [(el2_win.start_0b, el2_win.end_0b, 0.9)]
    binned_runs = [
        (s, min(s + 100, el2_win.end_0b), 0.9)
        for s in range(el2_win.start_0b, el2_win.end_0b, 100)
    ]
    s_merged = summarize_bedgraph_intervals(el2_win, merged_run, "odc", "merged.bw")
    s_binned = summarize_bedgraph_intervals(el2_win, binned_runs, "odc", "binned.bw")
    half_win = [(el2_win.start_0b, el2_win.start_0b + 500, 0.9)]
    full_half = [(el2_win.start_0b, el2_win.end_0b, 0.45)]
    s_half = summarize_bedgraph_intervals(el2_win, half_win, "odc", "half.bw")
    s_full_half = summarize_bedgraph_intervals(el2_win, full_half, "odc", "full_half.bw")
    s_nodata = summarize_bedgraph_intervals(el2_win, [], "odc", "empty.bw")
    s_flatzero = summarize_bedgraph_intervals(el2_win, [(el2_win.start_0b, el2_win.end_0b, 0.0)], "odc", "zero.bw")

    controls["C7_rle_invariance_and_coverage_separation"] = (
        abs(s_merged.weighted_mean - s_binned.weighted_mean) < 1e-12
        and s_merged.covered_mean is not None and s_binned.covered_mean is not None
        and abs(s_merged.covered_mean - s_binned.covered_mean) < 1e-12
        and s_merged.max_val is not None and s_binned.max_val is not None
        and abs(s_merged.max_val - s_binned.max_val) < 1e-12
        and s_merged.n_covered_bp == s_binned.n_covered_bp == 1001
        and abs(s_half.weighted_mean - s_full_half.weighted_mean) < 0.001
        and s_half.covered_mean is not None and abs(s_half.covered_mean - 0.90) < 1e-9
        and s_full_half.covered_mean is not None and abs(s_full_half.covered_mean - 0.45) < 1e-9
        and s_nodata.status == "NO_DATA" and s_nodata.covered_mean is None and s_nodata.max_val is None
        and s_flatzero.status == "OK" and s_flatzero.n_covered_bp == 1001 and s_flatzero.max_val == 0.0
    )

    # C8: Control-locus gate in BigWig mode + per-track error isolation
    with tempfile.TemporaryDirectory() as td:
        out_dir = Path(td) / "out"
        rc_blocked = main(["--hg38-bw", "odc=/nonexistent/bad.bw"])
        rc_isolated = main([
            "--hg38-bw", "odc=/nonexistent/bad.bw",
            "--allow-no-controls",
            "--out-dir", str(out_dir),
        ])
        sig_tsv = out_dir / "steam_v1_track_lookup.tsv"
        err_rows_ok = False
        if sig_tsv.exists():
            with open(sig_tsv, "r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            err_rows_ok = len(rows) == 3 and all(r["status"] == "ERROR" and r["error_msg"] != "" for r in rows)
        controls["C8_control_gate_and_error_isolation"] = (
            rc_blocked == 2 and rc_isolated == 0 and err_rows_ok
        )

    # C9: Chromosome-naming mismatch (X vs chrX) must resolve cleanly, and absent chrom must raise KeyError
    resolver_ok = (
        _resolve_chrom({"X": 156040895}, "chrX") == "X"
        and _resolve_chrom({"X": 156040895}, "X") == "X"
        and _resolve_chrom({"chrX": 156040895}, "X") == "chrX"
        and _resolve_chrom({"X": 156040895}, "chr99") is None
    )
    controls["C9_chrom_naming_resolver"] = resolver_ok
    skipped: List[str] = []
    try:
        import pyBigWig  # type: ignore
        with tempfile.TemporaryDirectory() as td:
            bw_path = Path(td) / "oligodendrocytes.bw"
            bw = pyBigWig.open(str(bw_path), "w")
            bw.addHeader([("X", 156040895)])
            starts = list(range(el2_win.start_0b, el2_win.end_0b, 100))
            bw.addEntries(
                ["X"] * len(starts),
                starts,
                ends=[min(s + 100, el2_win.end_0b) for s in starts],
                values=[0.93] * len(starts),
            )
            bw.close()
            segs_alt = read_bigwig_segments(str(bw_path), "chrX", el2_win.start_0b, el2_win.end_0b)
            s_alt = summarize_bedgraph_intervals(el2_win, segs_alt, "odc", str(bw_path))
            segs_native = read_bigwig_segments(str(bw_path), "X", el2_win.start_0b, el2_win.end_0b)
            s_native = summarize_bedgraph_intervals(el2_win, segs_native, "odc", str(bw_path))
            missing_raised = False
            try:
                read_bigwig_segments(str(bw_path), "chr99", el2_win.start_0b, el2_win.end_0b)
            except KeyError:
                missing_raised = True
            controls["C10_chrom_naming_pybigwig_roundtrip"] = (
                s_alt.status == "OK"
                and s_alt.max_val is not None
                and abs(s_alt.max_val - 0.93) < 1e-6
                and s_native.status == "OK"
                and abs(s_alt.weighted_mean - s_native.weighted_mean) < 1e-12
                and missing_raised
            )
    except ImportError:
        skipped.append("C10_chrom_naming_pybigwig_roundtrip (pyBigWig not installed)")

    print("=== RUN 3 SELF-TEST RESULTS ===")
    passed = 0
    for k, ok in controls.items():
        status = "PASS" if ok else "FAIL"
        print(f"  [{status}] {k}")
        if ok:
            passed += 1
    for s in skipped:
        print(f"  [SKIP] {s}")
    skip_note = f" ({len(skipped)} skipped)" if skipped else ""
    print(f"Summary: {passed}/{len(controls)} controls passed{skip_note}.")
    return passed == len(controls)


# ---------------------------------------------------------------------------
# 6. CLI Entrypoint
# ---------------------------------------------------------------------------

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="STEAM-v1 distal-enhancer track lookup & UCSC repeat screen for AP1S2 (hg38 & mm10)."
    )
    ap.add_argument("--self-test", action="store_true", help="Run 9 offline planted controls and exit.")
    ap.add_argument("--print-intervals", action="store_true", help="Print locked interval table and exit.")
    ap.add_argument("--inspect-hub-list", type=Path, help="Parse a local jax_hub_link_list.txt file.")
    ap.add_argument("--repeat-screen", action="store_true", help="Query UCSC REST API (simpleRepeat + rmsk) on all DMR cores and any --extra-loci-bed controls.")
    ap.add_argument("--flank-bp", type=int, default=250, help="Flanking window (bp) around screened intervals for adjacent repeat check (default: 250).")
    ap.add_argument("--hg38-bw-dir", type=Path, help="Directory of hg38 STEAM-v1 *.bw files.")
    ap.add_argument("--mm10-bw-dir", type=Path, help="Directory of mm10 STEAM-v1 *.bw files.")
    ap.add_argument("--hg38-bw", action="append", default=[], help="Explicit hg38 track as CLASS=PATH_OR_URL (repeatable).")
    ap.add_argument("--mm10-bw", action="append", default=[], help="Explicit mm10 track as CLASS=PATH_OR_URL (repeatable).")
    ap.add_argument("--extra-loci-bed", type=Path, help="5-col TSV/BED of positive/negative control loci (REQUIRED for BigWig lookup unless --allow-no-controls).")
    ap.add_argument("--allow-no-controls", action="store_true", help="Explicitly override the control-locus requirement in BigWig mode (debugging only).")
    ap.add_argument("--top-k", type=int, default=5, help="Number of top-scoring classes to display per element (default: 5).")
    ap.add_argument("--out-dir", type=Path, help="Optional output directory for TSV summaries.")
    args = ap.parse_args(argv)

    if args.self_test:
        return 0 if run_self_tests() else 1

    extra_controls: List[GenomicInterval] = []
    if args.extra_loci_bed:
        extra_controls = load_extra_loci_bed(args.extra_loci_bed)

    has_bw_request = bool(args.hg38_bw_dir or args.mm10_bw_dir or args.hg38_bw or args.mm10_bw)
    if has_bw_request and not extra_controls and not args.allow_no_controls:
        print(
            "ERROR: BigWig track lookup requires --extra-loci-bed with positive and negative "
            "cross-species control loci (pass --allow-no-controls only for debugging).",
            file=sys.stderr,
        )
        return 2

    # Always print the locked interval registry first so labels can never drift
    print_interval_registry(TRACK_WINDOWS, DMR_CORES, extra_controls)

    if args.print_intervals:
        return 0

    if args.inspect_hub_list:
        inspect_hub_link_list_file(args.inspect_hub_list)

    if args.out_dir:
        args.out_dir.mkdir(parents=True, exist_ok=True)

    # Step 1: Repeat screen on DMR cores + any user-supplied control loci
    repeat_rows: List[Dict[str, object]] = []
    if args.repeat_screen:
        screen_targets = list(DMR_CORES) + list(extra_controls)
        print(f"\n=== UCSC REPEAT SCREEN (simpleRepeat + rmsk; {len(screen_targets)} intervals, +/-{args.flank_bp} bp flank) ===")
        for iv in screen_targets:
            for trk in ("simpleRepeat", "rmsk"):
                try:
                    hits = query_ucsc_repeat_track(iv, track=trk, flank_bp=args.flank_bp)
                except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, OSError) as exc:
                    print(f"  [ERROR] {iv.assembly} {iv.name} ({trk}): {exc}")
                    repeat_rows.append(
                        {
                            "assembly": iv.assembly,
                            "interval_name": iv.name,
                            "role": iv.role,
                            "coord_1b": iv.coord_1b,
                            "track": trk,
                            "status": "ERROR",
                            "relation": "error",
                            "repeat_name": "",
                            "repeat_class": "",
                            "overlap_core_bp": 0,
                            "overlap_flank_bp": 0,
                            "error_msg": str(exc),
                        }
                    )
                    continue
                if not hits:
                    print(f"  [CLEAN] {iv.assembly} {iv.name} ({trk}): 0 hits within +/-{args.flank_bp} bp")
                    repeat_rows.append(
                        {
                            "assembly": iv.assembly,
                            "interval_name": iv.name,
                            "role": iv.role,
                            "coord_1b": iv.coord_1b,
                            "track": trk,
                            "status": "CLEAN",
                            "relation": "none",
                            "repeat_name": "",
                            "repeat_class": "",
                            "overlap_core_bp": 0,
                            "overlap_flank_bp": 0,
                            "error_msg": "",
                        }
                    )
                else:
                    for h in hits:
                        print(
                            f"  [{h.relation.upper()}] {iv.assembly} {iv.name} ({trk}): "
                            f"{h.repeat_name} [{h.repeat_class}] core_ov={h.overlap_core_bp}bp "
                            f"flank_ov={h.overlap_flank_bp}bp ({h.chrom}:{h.start_0b+1:,}-{h.end_0b:,})"
                        )
                        repeat_rows.append(
                            {
                                "assembly": iv.assembly,
                                "interval_name": iv.name,
                                "role": iv.role,
                                "coord_1b": iv.coord_1b,
                                "track": trk,
                                "status": "HIT",
                                "relation": h.relation,
                                "repeat_name": h.repeat_name,
                                "repeat_class": h.repeat_class,
                                "overlap_core_bp": h.overlap_core_bp,
                                "overlap_flank_bp": h.overlap_flank_bp,
                                "error_msg": "",
                            }
                        )

    # Step 2: STEAM-v1 BigWig track queries on 1 kb / element windows + control loci
    tracks_by_asm: Dict[str, Dict[str, str]] = {"hg38": {}, "mm10": {}}
    if args.hg38_bw_dir:
        tracks_by_asm["hg38"].update(discover_local_bigwigs(args.hg38_bw_dir))
    if args.mm10_bw_dir:
        tracks_by_asm["mm10"].update(discover_local_bigwigs(args.mm10_bw_dir))
    tracks_by_asm["hg38"].update(parse_named_bw_args(args.hg38_bw))
    tracks_by_asm["mm10"].update(parse_named_bw_args(args.mm10_bw))

    signal_rows: List[TrackSignalSummary] = []
    query_intervals = list(TRACK_WINDOWS) + list(extra_controls)

    for asm in ("hg38", "mm10"):
        cls_map = tracks_by_asm[asm]
        if not cls_map:
            continue
        print(f"\n=== STEAM-v1 TRACK LOOKUP ({asm}: {len(cls_map)} class track(s) loaded) ===")
        print("  Classes:", ", ".join(sorted(cls_map.keys())))
        asm_ivs = [iv for iv in query_intervals if iv.assembly == asm]
        for iv in asm_ivs:
            per_iv: List[TrackSignalSummary] = []
            for cls_name, bw_src in sorted(cls_map.items()):
                try:
                    segs = read_bigwig_segments(bw_src, iv.chrom, iv.start_0b, iv.end_0b)
                    summ = summarize_bedgraph_intervals(iv, segs, cls_name, bw_src)
                except KeyError as exc:
                    summ = make_error_summary(iv, cls_name, bw_src, str(exc), status="CHROM_MISSING")
                except Exception as exc:
                    summ = make_error_summary(iv, cls_name, bw_src, str(exc), status="ERROR")
                per_iv.append(summ)
                signal_rows.append(summ)

            # Sort: OK rows by (max_val, weighted_mean) descending, then NO_DATA, CHROM_MISSING, ERROR
            status_order = {"OK": 0, "NO_DATA": 1, "CHROM_MISSING": 2, "ERROR": 3}
            per_iv.sort(
                key=lambda r: (
                    status_order.get(r.status, 4),
                    -(r.max_val if r.max_val is not None else -1.0),
                    -r.weighted_mean,
                )
            )
            print(f"\n  {iv.name} ({iv.coord_1b}, {iv.width_bp} bp) - top {min(args.top_k, len(per_iv))} classes:")
            for rank, r in enumerate(per_iv[: args.top_k], 1):
                if r.status in ("ERROR", "CHROM_MISSING"):
                    print(f"    #{rank:<2} {r.class_name:<30} [{r.status}] {r.error_msg}")
                elif r.status == "NO_DATA":
                    print(f"    #{rank:<2} {r.class_name:<30} [NO_DATA] covered_bp=0/{r.width_bp}")
                else:
                    print(
                        f"    #{rank:<2} {r.class_name:<30} max={_fmt_opt(r.max_val)}  "
                        f"wmean={r.weighted_mean:.4f}  cmean={_fmt_opt(r.covered_mean)}  "
                        f"cov={r.n_covered_bp}/{r.width_bp}bp  peak={r.peak_bin_coord}"
                    )

    if args.out_dir:
        if repeat_rows:
            rep_tsv = args.out_dir / "repeat_screen_dmr_cores.tsv"
            with open(rep_tsv, "w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=list(repeat_rows[0].keys()), delimiter="\t")
                w.writeheader()
                w.writerows(repeat_rows)
            print(f"\nWrote repeat screen TSV: {rep_tsv}")
        if signal_rows:
            sig_tsv = args.out_dir / "steam_v1_track_lookup.tsv"
            dicts = []
            for r in signal_rows:
                d = asdict(r)
                d["covered_mean"] = "NA" if r.covered_mean is None else f"{r.covered_mean:.6f}"
                d["max_val"] = "NA" if r.max_val is None else f"{r.max_val:.6f}"
                d["weighted_mean"] = f"{r.weighted_mean:.6f}"
                d["covered_frac"] = f"{r.covered_frac:.6f}"
                dicts.append(d)
            with open(sig_tsv, "w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=list(dicts[0].keys()), delimiter="\t")
                w.writeheader()
                w.writerows(dicts)
            print(f"Wrote track lookup TSV: {sig_tsv}")

    return 0


if __name__ == "__main__":
    sys.exit(main())