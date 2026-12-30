#!/usr/bin/env python3
"""Single-pass, parallelized local macOS runner for the X-linked MotEvo background null.

Uses your 5 TB HDD ($DATA_DIR) for chrX.maf.gz, extracted 4-species FASTAs, and outputs:
1. Builds matched chrX background intervals from TIER 3 X-linked glial paralog genes
   (TSS+-1kb promoters and 17.6kb-upstream +-500bp 1-kb distal windows) using UCSC refGene.
2. Streams chrX.maf.gz in ONE pass to extract 4-species alignments (hg38, rheMac3 pinned,
   mm10, rn6) for all background intervals.
3. Runs MotEvo across all 4 reference species in parallel across CPU cores using your
   existing 4-species UFE model and frozen SwissRegulon hg38 WMs.
4. Computes empirical X-linked background percentiles for the 4 AP1S2 loci at both
   high_post=0.50 (strict) and high_post=0.35 (capturing Element 2 SREBF2=0.376).
"""
import bisect
import csv
import gzip
import json
import os
import subprocess
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

DATA_DIR = Path(os.environ["DATA_DIR"])
XBG_DIR = DATA_DIR / "results_xbg"
FA_DIR = XBG_DIR / "fa"
RAW_DIR = XBG_DIR / "raw"
for d in (XBG_DIR, FA_DIR, RAW_DIR):
    d.mkdir(parents=True, exist_ok=True)

MAF_GZ = DATA_DIR / "maf" / "chrX.maf.gz"
REFGENE_GZ = DATA_DIR / "maf" / "refGene.txt.gz"
GENES_TXT = XBG_DIR / "x_tier3_genes.txt"
WM_FILE = DATA_DIR / "wm" / "SwissRegulon_hg38_WMs.txt"
UFE_FILE = DATA_DIR / "ufe" / "UFE_4species.wm"
FG_TSV = DATA_DIR / "results_4loci" / "ap1s2_4loci_sites.tsv"

SPECIES = ["hg38", "rheMac10", "mm10", "rn7"]
# Hard-pin macaque to rheMac3 (eliminating the macFas5 chimera in multiz100way hg38)
CLADE_ALIASES = {
    "hg38": ("hg38",),
    "rheMac10": ("rheMac3", "rheMac10", "rheMac8"),
    "mm10": ("mm10", "mm39"),
    "rn7": ("rn6", "rn7"),
}
TREE = "((hg38:0.035,rheMac10:0.038):0.110,(mm10:0.085,rn7:0.090):0.270);"

AP1S2_LENGTHS = {
    "AP1S2_promoter": 2001,
    "AP1S2_element1": 1066,
    "AP1S2_ODC_445421": 466,
    "AP1S2_element2": 1001,
}


def build_bg_bed():
    """Map TIER 3 X-linked gene symbols to canonical chrX TSS via UCSC refGene."""
    want = {g.strip() for g in GENES_TXT.read_text().splitlines() if g.strip()}
    best_tx = {}
    with gzip.open(REFGENE_GZ, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 13:
                continue
            chrom = parts[2]
            if chrom != "chrX":
                continue
            sym = parts[12]
            if sym not in want:
                continue
            strand = parts[3]
            tx_start, tx_end = int(parts[4]), int(parts[5])
            span = tx_end - tx_start
            tss = tx_start if strand == "+" else tx_end
            if sym not in best_tx or span > best_tx[sym][2]:
                best_tx[sym] = (tss, strand, span)

    regions = []
    for sym in sorted(best_tx):
        tss, strand, _ = best_tx[sym]
        # Skip anything within 250 kb of AP1S2 TSS (chrX:15,855,705)
        if abs(tss - 15855705) < 250000:
            continue
        p_st, p_en = max(0, tss - 1000), tss + 1001
        regions.append((f"XBG_{sym}_prom", "chrX", p_st, p_en, "promoter"))
        # 17.6 kb upstream 1-kb distal control (strand-aware)
        dist_center = (tss - 17600) if strand == "+" else (tss + 17600)
        d_st, d_en = max(0, dist_center - 500), dist_center + 501
        regions.append((f"XBG_{sym}_dist1k", "chrX", d_st, d_en, "distal_1kb"))

    bed_path = XBG_DIR / "x_tier3_bg.bed"
    with bed_path.open("w") as fh:
        for name, chrom, st, en, role in regions:
            fh.write(f"{chrom}\t{st}\t{en}\t{name}\t0\t+\t{role}\n")
    print(f"Mapped {len(best_tx)}/{len(want)} TIER 3 chrX genes -> {len(regions)} background intervals ({bed_path})")
    return regions


def extract_all_maf_single_pass(regions):
    """Stream chrX.maf.gz ONCE and extract 4-species alignments for all regions."""
    sorted_regs = sorted(regions, key=lambda r: r[2])
    starts = [r[2] for r in sorted_regs]
    max_len = max(r[3] - r[2] for r in sorted_regs)

    seqs = {r[0]: {sp: [] for sp in SPECIES} for r in sorted_regs}
    found = {r[0]: set() for r in sorted_regs}

    def flush(block):
        s_lines = [ln for ln in block if ln.startswith("s ")]
        if not s_lines:
            return
        parsed = []
        ref = None
        for ln in s_lines:
            p = ln.split()
            if len(p) < 7:
                continue
            src = p[1]
            sp = src.split(".")[0]
            chrom = src.split(".", 1)[1] if "." in src else ""
            entry = (sp, chrom, int(p[2]), int(p[3]), p[6].upper())
            parsed.append(entry)
            if sp == "hg38":
                ref = entry
        if ref is None or ref[1] != "chrX":
            return
        r_start, r_size, r_seq = ref[2], ref[3], ref[4]
        r_end = r_start + r_size

        # Find candidate regions overlapping [r_start, r_end)
        lo = bisect.bisect_left(starts, r_start - max_len)
        hi = bisect.bisect_right(starts, r_end)
        if lo >= hi:
            return

        # Priority-ordered species resolution (prevents macaque chimera)
        by_sp = {}
        for target_sp, aliases in CLADE_ALIASES.items():
            for alias in aliases:
                hit = next((sq for sp, _, _, _, sq in parsed if sp == alias), None)
                if hit is not None:
                    by_sp[target_sp] = hit
                    break

        for idx in range(lo, hi):
            rname, _, reg_st, reg_en, _ = sorted_regs[idx]
            if r_end <= reg_st or r_start >= reg_en:
                continue
            cols = []
            gpos = r_start
            for i, ch in enumerate(r_seq):
                if ch != "-":
                    if reg_st <= gpos < reg_en:
                        cols.append(i)
                    gpos += 1
                else:
                    if reg_st < gpos < reg_en:
                        cols.append(i)
            if not cols:
                continue
            for sp in SPECIES:
                sq = by_sp.get(sp)
                if sq is None:
                    seqs[rname][sp].append("-" * len(cols))
                else:
                    found[rname].add(sp)
                    seqs[rname][sp].append("".join(sq[i] for i in cols))

    print(f"Streaming {MAF_GZ} in a single pass...")
    block = []
    with gzip.open(MAF_GZ, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("a ") or line.strip() == "":
                if block:
                    flush(block)
                    block = []
                if line.startswith("a "):
                    block.append(line)
            elif block:
                block.append(line)
        if block:
            flush(block)

    kept = []
    for rname, chrom, st, en, role in sorted_regs:
        if len(found[rname]) < 4:
            continue
        aln = {sp: "".join(seqs[rname][sp]) for sp in SPECIES}
        # Require at least 50% non-gap coverage in human and mouse
        rlen = en - st
        if sum(1 for c in aln["hg38"] if c != "-") < 0.5 * rlen:
            continue
        if sum(1 for c in aln["mm10"] if c != "-") < 0.5 * rlen:
            continue
        fa_path = FA_DIR / f"{rname}.fa"
        with fa_path.open("w") as out:
            out.write(f">>hg38_{rname}\n{aln['hg38']}\n")
            for sp in SPECIES[1:]:
                out.write(f">{sp}\n{aln[sp]}\n")
        kept.append((rname, rlen, role))

    print(f"Extracted {len(kept)}/{len(sorted_regs)} regions with >=50% human+mouse 4-species coverage.")
    return kept


def run_one_region(args):
    rname, rlen, role = args
    fa_in = FA_DIR / f"{rname}.fa"
    lines = fa_in.read_text().splitlines()
    seqs = {lines[i].lstrip(">").split("_")[0]: lines[i + 1] for i in range(0, len(lines), 2)}

    maps = {}
    for sp, seq in seqs.items():
        m = {}
        pos = 0
        for col, ch in enumerate(seq):
            if ch != "-":
                pos += 1
                m[pos] = col
        maps[sp] = m

    merged = defaultdict(lambda: {"hg38": 0.0, "rheMac10": 0.0, "mm10": 0.0, "rn7": 0.0})
    for sp in SPECIES:
        fa = RAW_DIR / f"{rname}.{sp}.fa"
        prm = RAW_DIR / f"{rname}.{sp}.params"
        sfile = RAW_DIR / f"{rname}.{sp}.sites"
        pfile = RAW_DIR / f"{rname}.{sp}.priors"
        with fa.open("w") as fh:
            fh.write(f">>{sp}_{rname}\n{seqs[sp]}\n")
            for osp in SPECIES:
                if osp != sp:
                    fh.write(f">{osp}\n{seqs[osp]}\n")
        prm.write_text(
            "\n".join([
                f"refspecies {sp}",
                f"TREE {TREE}",
                "Mode TFBS",
                "EMprior 0",
                "markovorderBG 0",
                "bgprior 0.98",
                "bg A 0.25",
                "bg T 0.25",
                "bg G 0.25",
                "bg C 0.25",
                "restrictparses 0",
                f"sitefile {sfile}",
                f"priorfile {pfile}",
                "printsiteals 0",
                "minposterior 0.05",
                f"UFEwmfile {UFE_FILE}",
                "UFEwmlen 8",
                "UFEwmprior 200.0",
                "UFEprint 0",
                "",
            ])
        )
        subprocess.run(
            ["motevo", str(fa), str(prm), str(WM_FILE)],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=True,
        )
        if sfile.exists():
            for line in sfile.read_text().splitlines():
                parts = line.split()
                if len(parts) == 5 and "-" in parts[0] and parts[1] in ("+", "-"):
                    st, en = map(int, parts[0].split("-"))
                    if st in maps[sp] and en in maps[sp]:
                        key = (parts[3], maps[sp][st], maps[sp][en], parts[1])
                        post = float(parts[2])
                        if post > merged[key][sp]:
                            merged[key][sp] = post
        # Clean up per-region raw files to keep disk tidy
        for f in (fa, prm, sfile, pfile):
            if f.exists():
                f.unlink()

    stats = {"region": rname, "length_bp": rlen, "role": role, "total_sites": len(merged)}
    for thr in (0.50, 0.35):
        pr_rl = sum(
            1 for d in merged.values()
            if d["hg38"] >= thr and d["rheMac10"] >= thr and d["mm10"] <= 0.10 and d["rn7"] <= 0.10
        )
        stats[f"pr_rl_{int(thr*100)}"] = pr_rl
        stats[f"pr_rl_per_kb_{int(thr*100)}"] = round(pr_rl / (rlen / 1000.0), 4)
    return stats


def summarize_against_fg(bg_rows):
    fg_by_reg = defaultdict(list)
    with FG_TSV.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            fg_by_reg[row["region"]].append({
                "motif": row["motif"],
                "hg38": float(row["post_human"]),
                "rheMac10": float(row["post_macaque"]),
                "mm10": float(row["post_mouse"]),
                "rn7": float(row["post_rat"]),
            })

    summary = {"n_bg_total": len(bg_rows), "placements": {}}
    for role_filter in ("all", "promoter", "distal_1kb"):
        sub = bg_rows if role_filter == "all" else [r for r in bg_rows if r["role"] == role_filter]
        if not sub:
            continue
        summary["placements"][role_filter] = {"n_bg": len(sub)}
        for rname, rlen in AP1S2_LENGTHS.items():
            rs = fg_by_reg.get(rname, [])
            entry = {}
            for thr in (0.50, 0.35):
                tag = int(thr * 100)
                n_lost = sum(
                    1 for d in rs
                    if d["hg38"] >= thr and d["rheMac10"] >= thr and d["mm10"] <= 0.10 and d["rn7"] <= 0.10
                )
                rate = round(n_lost / (rlen / 1000.0), 4)
                bg_rates = [r[f"pr_rl_per_kb_{tag}"] for r in sub]
                pct = 100.0 * sum(1 for x in bg_rates if x <= rate) / len(bg_rates)
                gt_pct = 100.0 * sum(1 for x in bg_rates if x >= rate) / len(bg_rates)
                entry[f"thr_{tag}"] = {
                    "n_primate_ret_rodent_lost": n_lost,
                    "rate_per_kb": round(rate, 4),
                    "percentile_le": round(pct, 2),
                    "empirical_p_ge": round(gt_pct / 100.0, 4),
                }
            summary["placements"][role_filter][rname] = entry

    out_json = XBG_DIR / "xbg_empirical_summary.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"\nSaved summary to {out_json}")
    print(json.dumps(summary, indent=2))


def main():
    regions = build_bg_bed()
    kept = extract_all_maf_single_pass(regions)
    workers = max(1, (os.cpu_count() or 4) - 1)
    print(f"Running 4-reference MotEvo across {len(kept)} background regions on {workers} CPU cores...")
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(run_one_region, item): item[0] for item in kept}
        for i, fut in enumerate(as_completed(futs), 1):
            rows.append(fut.result())
            if i % 25 == 0 or i == len(kept):
                print(f"  Completed {i}/{len(kept)} regions")

    out_csv = XBG_DIR / "xbg_per_region_rates.csv"
    with out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: r["region"]))
    print(f"Wrote per-region background rates to {out_csv}")
    summarize_against_fg(rows)


if __name__ == "__main__":
    main()