#!/usr/bin/env python3
"""Reproduce data/cis_regulatory/steam_v1_specificity.csv from steam_v1_track_lookup.tsv.

Computes desert-normalized predicted activity (ODC_x, NEU_x) and oligodendrocyte-to-neuron
specificity ratios (spec = ODC_x / NEU_x) per assembly using the assembly-matched gene-desert
baseline row (classD_desert_bg_excl on hg38; classD_desert_bg_excl_mm10 on mm10).
"""
import argparse
import csv
from pathlib import Path


def _fmt4(val: float) -> str:
    s = f"{val:.4f}".rstrip("0")
    return s + "0" if s.endswith(".") else s


def compute_specificity(lookup_tsv: Path, out_csv: Path, check_only: bool = False) -> None:
    rows = list(csv.DictReader(lookup_tsv.open(encoding="utf-8"), delimiter="\t"))
    by_locus = {}
    order = []
    for r in rows:
        key = (r["assembly"], r["interval_name"])
        if key not in by_locus:
            by_locus[key] = {}
            order.append(key)
        cls = "ODC" if r["class_name"] == "Oligodendrocytes" else "NEU"
        by_locus[key][cls] = float(r["weighted_mean"])

    desert = {}
    for (asm, loc), vals in by_locus.items():
        if loc.startswith("classD_desert_bg_excl"):
            desert[asm] = vals

    computed = {}
    for asm, loc in order:
        odc = by_locus[(asm, loc)]["ODC"]
        neu = by_locus[(asm, loc)]["NEU"]
        odc_x = odc / desert[asm]["ODC"]
        neu_x = neu / desert[asm]["NEU"]
        spec = odc_x / neu_x
        computed[(asm, loc)] = {
            "assembly": asm,
            "locus": loc,
            "ODC": _fmt4(odc),
            "NEU": _fmt4(neu),
            "ODC_x": _fmt4(odc_x),
            "NEU_x": _fmt4(neu_x),
            "spec": _fmt4(spec),
        }

    if check_only:
        existing = list(csv.DictReader(out_csv.open(encoding="utf-8")))
        assert len(existing) == len(computed), f"Row count mismatch: {len(existing)} vs {len(computed)}"
        for e in existing:
            key = (e["assembly"], e["locus"])
            assert key in computed, f"Missing key in lookup TSV: {key}"
            c = computed[key]
            for col in ("ODC", "NEU", "ODC_x", "NEU_x", "spec"):
                assert abs(float(e[col]) - float(c[col])) <= 1e-4, f"{e['locus']} {col}: {e[col]} vs {c[col]}"
        print(f"PASS: {len(existing)} rows in {out_csv.name} match {lookup_tsv.name} within 1e-4.")
        return

    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["assembly", "locus", "ODC", "NEU", "ODC_x", "NEU_x", "spec"])
        w.writeheader()
        for key in order:
            w.writerow(computed[key])
    print(f"Wrote {len(order)} rows to {out_csv}")


def main() -> None:
    repo = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Compute STEAM-v1 desert-normalized specificity table.")
    ap.add_argument("--lookup-tsv", type=Path, default=repo / "data/cis_regulatory/steam_v1_track_lookup.tsv")
    ap.add_argument("--out-csv", type=Path, default=repo / "data/cis_regulatory/steam_v1_specificity.csv")
    ap.add_argument("--check", action="store_true", help="Verify existing CSV without overwriting.")
    args = ap.parse_args()
    compute_specificity(args.lookup_tsv, args.out_csv, check_only=args.check)


if __name__ == "__main__":
    main()
