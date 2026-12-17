#!/usr/bin/env python3
"""Self-contained macOS runner for the 4-locus, 4-reference-species MotEvo posterior run.

Reproduces the per-motif MotEvo posterior table for:
  - AP1S2_promoter
  - AP1S2_element1
  - AP1S2_ODC_445421
  - AP1S2_element2

Defaults to the same $DATA_DIR layout used by run_xbg_motevo.py and run_4ref_and_merge.py:
  $DATA_DIR/wm/SwissRegulon_hg38_WMs.txt
  $DATA_DIR/ufe/UFE_4species.wm
  $DATA_DIR/results_4loci/

Usage on macOS:
  export DATA_DIR="/Volumes/Your5TBDrive/ap1s2"
  python3 run_motevo_4loci_mac.py \
      --inputs-tar /path/to/ap1_sigma_glial_composition_v1.1.4/data/cis_regulatory/motevo_run2_4species_inputs.tar.gz
"""
from __future__ import annotations

import argparse
import csv
import os
import shutil
import subprocess
import tarfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

REGIONS = ["AP1S2_promoter", "AP1S2_element1", "AP1S2_ODC_445421", "AP1S2_element2"]
SPECIES = ["hg38", "rheMac10", "mm10", "rn7"]
TREE = "((hg38:0.035,rheMac10:0.038):0.110,(mm10:0.085,rn7:0.090):0.270);"


def read_4sp_fa(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    cur = None
    for line in path.read_text(encoding="utf-8").splitlines():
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
            assert cur is not None
            seqs[cur].append(s)
    return {k: "".join(v) for k, v in seqs.items()}


def ungapped_to_aln_map(seq: str) -> dict[int, int]:
    """Map 1-based ungapped coordinate -> 0-based alignment column."""
    mapping: dict[int, int] = {}
    pos = 0
    for col, ch in enumerate(seq):
        if ch != "-":
            pos += 1
            mapping[pos] = col
    return mapping


def write_rotated_fa(seqs: dict[str, str], ref_sp: str, reg: str, out_fa: Path) -> None:
    with out_fa.open("w", encoding="utf-8") as fh:
        fh.write(f">>{ref_sp}_{reg}\n{seqs[ref_sp]}\n")
        for sp in SPECIES:
            if sp != ref_sp:
                fh.write(f">{sp}\n{seqs[sp]}\n")


def write_params(ref_sp: str, site_out: Path, prior_out: Path, ufe_file: Path, out_p: Path) -> None:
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
                f"UFEwmfile {ufe_file}",
                "UFEwmlen 8",
                "UFEwmprior 200.0",
                "UFEprint 0",
                "",
            ]
        ),
        encoding="utf-8",
    )


def parse_sites_file(path: Path) -> list[tuple[int, int, str, float, str]]:
    sites = []
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) == 5 and "-" in parts[0] and parts[1] in ("+", "-"):
            st, en = map(int, parts[0].split("-"))
            sites.append((st, en, parts[1], float(parts[2]), parts[3]))
    return sites


def run_one_job(task: tuple[str, str, str, str, str, str]) -> tuple[str, str, list[tuple[int, int, str, float, str]]]:
    reg, sp, fa_s, prm_s, sfile_s, wm_s = task
    subprocess.run(
        ["motevo", fa_s, prm_s, wm_s],
        stdout=subprocess.DEVNULL,
        check=True,
    )
    return reg, sp, parse_sites_file(Path(sfile_s))


def extract_inputs_if_needed(inputs_tar: Path | None, inputs_dir: Path) -> None:
    needed = [inputs_dir / f"{reg}.fa" for reg in REGIONS]
    if all(p.exists() for p in needed):
        return
    if inputs_tar is None or not inputs_tar.exists():
        raise FileNotFoundError(
            f"Missing input FASTAs in {inputs_dir} and no valid --inputs-tar provided."
        )
    inputs_dir.mkdir(parents=True, exist_ok=True)
    with tarfile.open(inputs_tar, "r:gz") as tf:
        for member in tf.getmembers():
            name = Path(member.name).name
            if name.endswith(".fa") and any(name == f"{r}.fa" for r in REGIONS):
                data = tf.extractfile(member)
                assert data is not None
                (inputs_dir / name).write_bytes(data.read())


def main() -> None:
    ap = argparse.ArgumentParser(description="Run 4-reference MotEvo posteriors on macOS.")
    ap.add_argument(
        "--data-dir",
        type=Path,
        default=Path(os.environ["DATA_DIR"]) if "DATA_DIR" in os.environ else None,
        help="Root data directory (defaults to $DATA_DIR).",
    )
    ap.add_argument(
        "--inputs-tar",
        type=Path,
        default=None,
        help="Path to motevo_run2_4species_inputs.tar.gz (auto-detected if run inside repo).",
    )
    ap.add_argument(
        "--wm-file",
        type=Path,
        default=None,
        help="Path to SwissRegulon_hg38_WMs.txt (defaults to $DATA_DIR/wm/SwissRegulon_hg38_WMs.txt).",
    )
    ap.add_argument(
        "--ufe-file",
        type=Path,
        default=None,
        help="Path to UFE_4species.wm (defaults to $DATA_DIR/ufe/UFE_4species.wm).",
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Output directory (defaults to $DATA_DIR/results_4loci).",
    )
    ap.add_argument(
        "--workers",
        type=int,
        default=min(8, os.cpu_count() or 4),
        help="Parallel worker processes (default: min(8, cpu_count)).",
    )
    args = ap.parse_args()

    if shutil.which("motevo") is None:
        raise RuntimeError("'motevo' executable not found on PATH.")

    script_dir = Path(__file__).resolve().parent
    candidate_tar = script_dir / "data" / "cis_regulatory" / "motevo_run2_4species_inputs.tar.gz"
    if args.inputs_tar is None and candidate_tar.exists():
        args.inputs_tar = candidate_tar

    data_dir = args.data_dir
    if data_dir is None and (args.wm_file is None or args.ufe_file is None or args.out_dir is None):
        raise SystemExit("Provide --data-dir (or set $DATA_DIR), or pass --wm-file, --ufe-file, and --out-dir explicitly.")

    wm_file = args.wm_file or (data_dir / "wm" / "SwissRegulon_hg38_WMs.txt")
    ufe_file = args.ufe_file or (data_dir / "ufe" / "UFE_4species.wm")
    out_root = args.out_dir or (data_dir / "results_4loci")
    inputs_dir = (data_dir / "inputs") if data_dir is not None else (out_root / "inputs")
    four_ref_dir = out_root / "four_ref"
    four_ref_dir.mkdir(parents=True, exist_ok=True)

    if not wm_file.exists():
        raise FileNotFoundError(f"Weight matrix file not found: {wm_file}")
    if not ufe_file.exists():
        raise FileNotFoundError(
            f"UFE model file not found: {ufe_file}\n"
            f'Generate it first with: runUFE "{TREE}" {ufe_file} 8 1'
        )

    extract_inputs_if_needed(args.inputs_tar, inputs_dir)

    seqs_by_reg = {}
    maps_by_reg = {}
    jobs = []
    for reg in REGIONS:
        seqs = read_4sp_fa(inputs_dir / f"{reg}.fa")
        seqs_by_reg[reg] = seqs
        maps_by_reg[reg] = {sp: ungapped_to_aln_map(seqs[sp]) for sp in SPECIES}
        for sp in SPECIES:
            fa = four_ref_dir / f"{reg}.{sp}.fa"
            prm = four_ref_dir / f"{reg}.{sp}.params"
            sfile = four_ref_dir / f"{reg}.{sp}.sites"
            pfile = four_ref_dir / f"{reg}.{sp}.priors"
            write_rotated_fa(seqs, sp, reg, fa)
            write_params(sp, sfile, pfile, ufe_file, prm)
            jobs.append((reg, sp, str(fa), str(prm), str(sfile), str(wm_file)))

    print(f"Running {len(jobs)} MotEvo jobs across {args.workers} worker(s)...")
    merged: dict[tuple[str, str, int, int, str], dict[str, float]] = defaultdict(
        lambda: {"hg38": 0.0, "rheMac10": 0.0, "mm10": 0.0, "rn7": 0.0}
    )

    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(run_one_job, job) for job in jobs]
        for fut in as_completed(futs):
            reg, sp, sites = fut.result()
            sp_map = maps_by_reg[reg][sp]
            for st, en, strand, post, motif in sites:
                if st in sp_map and en in sp_map:
                    aln_st, aln_en = sp_map[st], sp_map[en]
                    key = (reg, motif, aln_st, aln_en, strand)
                    if post > merged[key][sp]:
                        merged[key][sp] = post

    # 1. Full 9-column site table
    sites_tsv = out_root / "ap1s2_4loci_sites.tsv"
    with sites_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["region", "motif", "start", "end", "strand", "post_human", "post_macaque", "post_mouse", "post_rat"])
        for (reg, motif, st, en, strand), d in sorted(merged.items()):
            w.writerow(
                [reg, motif, st, en, strand, f"{d['hg38']:.6f}", f"{d['rheMac10']:.6f}", f"{d['mm10']:.6f}", f"{d['rn7']:.6f}"]
            )

    # 2. Per-motif max posterior table per region
    motif_max: dict[tuple[str, str], dict[str, float]] = defaultdict(
        lambda: {"hg38": 0.0, "rheMac10": 0.0, "mm10": 0.0, "rn7": 0.0}
    )
    for (reg, motif, _, _, _), d in merged.items():
        for sp in SPECIES:
            if d[sp] > motif_max[(reg, motif)][sp]:
                motif_max[(reg, motif)][sp] = d[sp]

    summary_tsv = out_root / "motevo_4loci_posteriors_summary.tsv"
    with summary_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["region", "motif", "max_post_human", "max_post_macaque", "max_post_mouse", "max_post_rat"])
        for (reg, motif), d in sorted(motif_max.items()):
            w.writerow([reg, motif, f"{d['hg38']:.6f}", f"{d['rheMac10']:.6f}", f"{d['mm10']:.6f}", f"{d['rn7']:.6f}"])

    # 3. Ready-to-deposit Markdown report replacing MOTEVO_POSTERIORS_PLACEHOLDER.md
    el1_ge20 = {m for (r, m), d in motif_max.items() if r == "AP1S2_element1" and max(d.values()) >= 0.20}
    odc_ge20 = {m for (r, m), d in motif_max.items() if r == "AP1S2_ODC_445421" and max(d.values()) >= 0.20}
    shared_ge20 = sorted(el1_ge20 & odc_ge20)

    md_lines = [
        "# MotEvo Per-Motif Posterior Output Table (4 AP1S2 Loci)",
        "",
        f"Generated from `motevo_run2_4species_inputs.tar.gz` across all 4 reference species (`hg38`, `rheMac10`, `mm10`, `rn7`) using `{wm_file.name}` and `{ufe_file.name}`.",
        "",
        f"- Total merged site coordinates (`post >= 0.05` in >= 1 species): **{len(merged)}** (collapsed to **{len(motif_max)}** unique region-motif pairs in `motevo_4loci_posteriors_summary.tsv`)",
        f"- `AP1S2_element1` motifs with `post >= 0.20`: **{len(el1_ge20)}**",
        f"- `AP1S2_ODC_445421` motifs with `post >= 0.20`: **{len(odc_ge20)}**",
        f"- Shared motifs (`post >= 0.20`) between `AP1S2_element1` and `AP1S2_ODC_445421`: **{len(shared_ge20)}** {shared_ge20}",
        "",
        "## Key AP1S2_element2 Motifs",
        "",
        "| Motif | Human (`hg38`) | Macaque (`rheMac10`) | Mouse (`mm10`) | Rat (`rn7`) |",
        "|---|---|---|---|---|",
    ]
    for (r, m), d in sorted(motif_max.items()):
        if r == "AP1S2_element2" and ("SREBF" in m.upper() or "BACH1" in m.upper() or "NFE2L2" in m.upper() or max(d.values()) >= 0.35):
            md_lines.append(f"| `{m}` | {d['hg38']:.3f} | {d['rheMac10']:.3f} | {d['mm10']:.3f} | {d['rn7']:.3f} |")

    md_lines += [
        "",
        "## All Motifs with Posterior >= 0.20 (Element 1 vs. ODC_445421)",
        "",
        "| Region | Motif | Human (`hg38`) | Macaque (`rheMac10`) | Mouse (`mm10`) | Rat (`rn7`) |",
        "|---|---|---|---|---|---|",
    ]
    for (r, m), d in sorted(motif_max.items()):
        if r in ("AP1S2_element1", "AP1S2_ODC_445421") and max(d.values()) >= 0.20:
            md_lines.append(f"| `{r}` | `{m}` | {d['hg38']:.3f} | {d['rheMac10']:.3f} | {d['mm10']:.3f} | {d['rn7']:.3f} |")

    md_path = out_root / "MOTEVO_POSTERIORS_TABLE.md"
    md_path.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    print(f"\nWrote:\n  {sites_tsv}\n  {summary_tsv}\n  {md_path}")
    print(f"Element 1 vs. ODC_445421 shared motifs (post >= 0.20): {len(shared_ge20)} {shared_ge20}")


if __name__ == "__main__":
    main()