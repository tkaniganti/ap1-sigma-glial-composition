#!/usr/bin/env python3
"""Run MotEvo across all 4 reference species (hg38, rheMac10, mm10, rn7) for the
4 AP1S2 loci and merge per-species posteriors into the 9-column TSV expected by
Run2_Motevo_Repositioning.py --sites-tsv.
"""
import csv
import os
import subprocess
from collections import defaultdict
from pathlib import Path

DATA_DIR = Path(os.environ["DATA_DIR"])
IN_DIR = DATA_DIR / "inputs"
OUT_DIR = DATA_DIR / "results_4loci" / "four_ref"
OUT_DIR.mkdir(parents=True, exist_ok=True)
WM_FILE = DATA_DIR / "wm" / "SwissRegulon_hg38_WMs.txt"
UFE_FILE = DATA_DIR / "ufe" / "UFE_4species.wm"

REGIONS = ["AP1S2_promoter", "AP1S2_element1", "AP1S2_ODC_445421", "AP1S2_element2"]
SPECIES = ["hg38", "rheMac10", "mm10", "rn7"]
TREE = "((hg38:0.035,rheMac10:0.038):0.110,(mm10:0.085,rn7:0.090):0.270);"


def read_4sp_fa(path: Path):
    seqs = {}
    cur = None
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">>"):
            cur = s[2:].split("_")[0]
            seqs[cur] = []
        elif s.startswith(">"):
            cur = s[1:].split("_")[0]
            seqs[cur] = []
        else:
            seqs[cur].append(s)
    return {k: "".join(v) for k, v in seqs.items()}


def ungapped_to_aln_map(seq: str):
    """Map 1-based ungapped coordinate -> 0-based alignment column."""
    mapping = {}
    pos = 0
    for col, ch in enumerate(seq):
        if ch != "-":
            pos += 1
            mapping[pos] = col
    return mapping


def write_rotated_fa(seqs, ref_sp, reg, out_fa: Path):
    with out_fa.open("w") as fh:
        fh.write(f">>{ref_sp}_{reg}\n{seqs[ref_sp]}\n")
        for sp in SPECIES:
            if sp != ref_sp:
                fh.write(f">{sp}\n{seqs[sp]}\n")


def write_params(ref_sp, site_out: Path, prior_out: Path, out_p: Path):
    out_p.write_text(
        "\n".join(
            [
                f"refspecies {ref_sp}",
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
                f"sitefile {site_out}",
                f"priorfile {prior_out}",
                "printsiteals 1",
                "minposterior 0.05",
                f"UFEwmfile {UFE_FILE}",
                "UFEwmlen 8",
                "UFEwmprior 200.0",
                "UFEprint 0",
                "",
            ]
        )
    )


def parse_sites_file(path: Path):
    sites = []
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) == 5 and "-" in parts[0] and parts[1] in ("+", "-"):
            st, en = map(int, parts[0].split("-"))
            sites.append((st, en, parts[1], float(parts[2]), parts[3]))
    return sites


def main():
    merged = defaultdict(
        lambda: {"hg38": 0.0, "rheMac10": 0.0, "mm10": 0.0, "rn7": 0.0}
    )

    for reg in REGIONS:
        seqs = read_4sp_fa(IN_DIR / f"{reg}.fa")
        maps = {sp: ungapped_to_aln_map(seqs[sp]) for sp in SPECIES}
        for sp in SPECIES:
            fa = OUT_DIR / f"{reg}.{sp}.fa"
            prm = OUT_DIR / f"{reg}.{sp}.params"
            sfile = OUT_DIR / f"{reg}.{sp}.sites"
            pfile = OUT_DIR / f"{reg}.{sp}.priors"
            write_rotated_fa(seqs, sp, reg, fa)
            write_params(sp, sfile, pfile, prm)
            subprocess.run(
                ["motevo", str(fa), str(prm), str(WM_FILE)],
                stdout=subprocess.DEVNULL,
                check=True,
            )
            for st, en, strand, post, motif in parse_sites_file(sfile):
                if st in maps[sp] and en in maps[sp]:
                    aln_st, aln_en = maps[sp][st], maps[sp][en]
                    key = (reg, motif, aln_st, aln_en, strand)
                    if post > merged[key][sp]:
                        merged[key][sp] = post

    out_tsv = DATA_DIR / "results_4loci" / "ap1s2_4loci_sites.tsv"
    with out_tsv.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(
            [
                "region",
                "motif",
                "start",
                "end",
                "strand",
                "post_human",
                "post_macaque",
                "post_mouse",
                "post_rat",
            ]
        )
        for (reg, motif, st, en, strand), d in sorted(merged.items()):
            w.writerow(
                [
                    reg,
                    motif,
                    st,
                    en,
                    strand,
                    f"{d['hg38']:.6f}",
                    f"{d['rheMac10']:.6f}",
                    f"{d['mm10']:.6f}",
                    f"{d['rn7']:.6f}",
                ]
            )

    print(f"Wrote {len(merged)} merged sites to {out_tsv}")
    for reg in REGIONS:
        hi_h = sorted(
            {m for (r, m, _, _, _), d in merged.items() if r == reg and d["hg38"] >= 0.50}
        )
        hi_m = sorted(
            {m for (r, m, _, _, _), d in merged.items() if r == reg and d["mm10"] >= 0.50}
        )
        pr_rl = sorted(
            {
                m
                for (r, m, _, _, _), d in merged.items()
                if r == reg
                and d["hg38"] >= 0.50
                and d["rheMac10"] >= 0.50
                and d["mm10"] <= 0.10
                and d["rn7"] <= 0.10
            }
        )
        print(f"\n=== {reg} ===")
        print(f"  Human >=0.50 ({len(hi_h)}): {hi_h}")
        print(f"  Mouse >=0.50 ({len(hi_m)}): {hi_m}")
        print(f"  Primate-retained / Rodent-lost ({len(pr_rl)}): {pr_rl}")


if __name__ == "__main__":
    main()