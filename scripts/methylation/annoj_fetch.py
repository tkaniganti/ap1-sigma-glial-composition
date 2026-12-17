#!/usr/bin/env python3
"""
Anno-J track fetcher for the Salk methylation browsers (neomorph.salk.edu).
Human: Tian et al. 2023 (hg38).  Mouse: Liu et al. 2021 (mm10).

--------------------------------------------------------------------------
API (established by capturing a live browser POST, then probing)
--------------------------------------------------------------------------
  POST  http://neomorph.salk.edu/aj2/tracks/hchen/<track>.php
  EIGHT form fields, every one required:
      action=range   assembly=<bare chrom, no "chr">
      left=<int>     right=<int>     bases=<int>   pixels=<int>
      action2=<empty>                urls=<empty>
  * Omitting action2 or urls returns {"success":true,"data":""} with NO error.
  * GET is accepted and ALWAYS returns empty. POST is required.
  * left/right must be an exact 100 kb-aligned block: left=k*100000,
    right=left+99999. Any other range returns an empty string.
  * bases/pixels are validated but do not change the payload.
  * Both species live under /aj2/tracks/hchen/ (hanliu/ 404s), even though
    the mouse page config is served from /aj2/pages/hanliu/.

Payload: {"CG":[...], "CH":[...], "coverage":[...]}
  CG/CH record = [pos, 1, plus_pct, minus_pct]
      pos = 1-based cytosine position of that strand; exactly one of the two
      value fields is non-zero; values are PERCENT 0-100 (integers).
  coverage record = [pos, 10, plus_depth, minus_depth]   (10 bp bins)

--------------------------------------------------------------------------
TWO TRAPS, both handled here
--------------------------------------------------------------------------
1. ZERO OMISSION. Cytosines at 0% are absent from the CG/CH arrays (a
   zero-height bar is not drawn). Averaging only the returned records
   overestimates methylation badly at hypomethylated loci: in the AP1S2
   promoter island, 108 of 108 reference CpGs are covered but only 47 have
   a CG record, so 61 sites sit at 0% and are invisible. Always zero-fill
   against reference CpGs that have coverage>0. site_values() does this.

2. DMR BED INTERVALS ARE 1-BASED INCLUSIVE. For the published DMR BED
   (dmr.MajorType...bed.gz), reading it as 0-based half-open and converting
   with start+1 drops the first CpG of every DMR. Taking the interval as
   1-based [start, end] makes the CpG count equal number_of_dms from the
   companion TSV on every locus tested (5, 3 and 9). Use dmr_span().

--------------------------------------------------------------------------
WHAT THIS CANNOT DO
--------------------------------------------------------------------------
These tracks serve PERCENTAGES. There are no per-cytosine read counts, and
coverage is only 10 bp binned, so read-weighted mCG/mCH and exact Fisher
tests are NOT possible from them. Zero-filling fixes the omission bias but
still does not reproduce the published per-cell-type values (element 1 core
0.0400 here vs 0.038 published; element 2 core 0.1433 vs 0.052). For
quantified per-cell-type values use the published DMR TSV; for read-level
work the only source is per-cell ALLC (47.88 TB on NeMO).
"""
import json, subprocess

HOST  = "http://neomorph.salk.edu"
BLOCK = 100_000

HUMAN_MAJOR   = "hba-majortype/mC/{ct}"            # 40 major types
HUMAN_SUBTYPE = "hba-majortype/mC-subtype/{ct}"    # 188 subtypes
MOUSE_MAJOR   = "mouse_brain_161/mC_41/{ct}"       # 41 major types
MOUSE_CLUSTER = "mouse_brain_161/mC/{ct}"          # 161 clusters
MOUSE_DMR     = "mouse_brain_161/DMR_202/{ct}"     # 202 DMR tracks
GENOME = {"human": "homo_sapiens_hg38", "mouse": "mus_musculus_mm10"}

_blocks, _seq = {}, {}

def fetch_block(track, chrom, blk_start, timeout=120):
    if blk_start % BLOCK:
        raise ValueError(f"left must be {BLOCK}-aligned, got {blk_start}")
    key = (track, chrom, blk_start)
    if key in _blocks: return _blocks[key]
    args = ["curl","-s","-L","--max-time",str(timeout),"-X","POST",
            f"{HOST}/aj2/tracks/hchen/{track}.php",
            "--data","action=range","--data",f"assembly={chrom}",
            "--data",f"left={blk_start}","--data",f"right={blk_start+BLOCK-1}",
            "--data","bases=1","--data","pixels=1","--data","action2=","--data","urls="]
    o = json.loads(subprocess.run(args, capture_output=True, text=True).stdout)
    if not o.get("success"): raise RuntimeError(o.get("message","request failed"))
    d = o["data"]
    _blocks[key] = {"CG":[],"CH":[],"coverage":[]} if isinstance(d, str) else d
    return _blocks[key]

def reference_cpg(chrom, lo, hi, species="human"):
    """1-based positions of the + strand C of every CpG in [lo,hi]."""
    key = (chrom, lo, hi, species)
    if key in _seq: return _seq[key]
    g = subprocess.run(["curl","-s","-L","--max-time","90",
        f"{HOST}/aj2/genomes/{GENOME[species]}.php?action=range&assembly={chrom}"
        f"&left={lo-1}&right={hi}&bases={hi-lo+1}&pixels={hi-lo+1}"],
        capture_output=True, text=True).stdout
    sd = json.loads(g)["data"]; st, s = sd[1], sd[2].upper()
    _seq[key] = [st+i for i in range(len(s)-1) if s[i:i+2] == "CG"]
    return _seq[key]

def dmr_span(bed_start, bed_end):
    """Published DMR BED interval -> 1-based inclusive span. See trap 2."""
    return bed_start, bed_end

def site_values(track, chrom, lo, hi, species="human", context="CG"):
    """
    Zero-filled per-CpG methylation fractions over [lo,hi] (1-based inclusive).
    A reference CpG with no record but coverage>0 contributes 0.0.
    One with no record and no coverage is omitted (not sequenced).
    Returns [(cpg_pos, fraction), ...].
    """
    rec, cov = {}, {}
    b = ((lo-2)//BLOCK)*BLOCK
    while b <= hi+2:
        d = fetch_block(track, chrom, b)
        rec.update({r[0]:(r[2],r[3]) for r in d[context]})
        cov.update({r[0]:(r[2],r[3]) for r in d["coverage"]})
        b += BLOCK
    out = []
    for c in [x for x in reference_cpg(chrom, lo-2, hi+2, species) if lo <= x <= hi]:
        p, m = rec.get(c), rec.get(c+1)
        got = []
        if p: got.append(p[0] if p[0] else p[1])
        if m: got.append(m[0] if m[0] else m[1])
        if got:                                  out.append((c, sum(got)/len(got)/100.0))
        elif sum(cov.get(10*(c//10), (0,0))) > 0: out.append((c, 0.0))
    return out

def mean_fraction(vals):
    return (sum(v for _, v in vals) / len(vals)) if vals else None

# ----------------------------- controls -----------------------------------
def controls(verbose=True):
    c, T = {}, HUMAN_MAJOR.format(ct="ODC")
    d = fetch_block(T, "X", 15_800_000)
    c["C1_keys_present"]        = set(d) == {"CG","CH","coverage"}
    c["C2_cg_span_is_1"]        = all(r[1] == 1  for r in d["CG"])
    c["C3_cov_span_is_10"]      = all(r[1] == 10 for r in d["coverage"])
    c["C4_one_strand_per_rec"]  = not any(r[2] and r[3] for r in d["CG"])
    c["C5_values_are_percent"]  = max(max(r[2],r[3]) for r in d["CG"]) <= 100
    # positions must be a cytosine of a reference CpG
    ok = set(reference_cpg("X", 15_873_400, 15_874_100))
    ok |= {p+1 for p in ok}
    trk = [r[0] for r in d["CG"] if 15_873_400 <= r[0] <= 15_874_100]
    c["C6_positions_are_reference_CpG"] = bool(trk) and all(p in ok for p in trk)
    # unaligned block must raise, not silently mislead
    try:
        fetch_block(T, "X", 15_873_558); c["C7_unaligned_raises"] = False
    except ValueError:
        c["C7_unaligned_raises"] = True
    # ZERO CASE: a span with no reference CpG must give no values, not 0.0
    c["C8_zero_case_no_cpg_is_empty"] = site_values(T, "X", 15_873_559, 15_873_570) == []
    # KNOWN ANSWER: zero-filled CpG count must equal number_of_dms from the TSV
    known = {"dmr_chrX_20212": (15_873_557, 15_873_922, 5),
             "dmr_chrX_20425": (16_024_194, 16_024_411, 3),
             "dmr_chrX_20229": (15_886_665, 15_887_188, 9)}
    for name, (bs, be, ndms) in known.items():
        lo, hi = dmr_span(bs, be)
        c[f"C9_{name}_nCpG_eq_{ndms}"] = len(site_values(T, "X", lo, hi)) == ndms
    # zero-omission must actually be corrected: more sites than raw records
    raw = sum(1 for r in d["CG"] if 15_854_705 <= r[0] <= 15_856_705)
    filled = len(site_values(T, "X", 15_854_705, 15_856_705))
    c["C10_zero_fill_adds_sites"] = filled > raw
    if verbose:
        for k, v in c.items(): print(f"  {'PASS' if v else 'FAIL'}  {k}")
    assert all(c.values()), {k:v for k,v in c.items() if not v}
    return c

if __name__ == "__main__":
    print("controls:"); controls(); print()
    T = HUMAN_MAJOR.format(ct="ODC")
    for nm,(bs,be) in [("element1_core",(15_873_557,15_873_922)),
                       ("element2_core",(16_024_194,16_024_411))]:
        v = site_values(T, "X", *dmr_span(bs, be))
        print(f"{nm}: nCpG={len(v)} mean={mean_fraction(v):.4f}  sites={[(p,round(f,2)) for p,f in v]}")
