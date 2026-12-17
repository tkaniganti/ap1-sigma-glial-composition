#!/usr/bin/env python3
"""Reproduce data/cis_regulatory/motevo_4species_input_coverage.csv from motevo_run2_4species_inputs.tar.gz.

Reads motevo_input_manifest.json and verifies alignment lengths, nongap counts, and FA MD5
checksums directly against the four bundled 4-species FASTA files inside the tarball.
"""
import argparse
import csv
import hashlib
import json
import tarfile
from pathlib import Path

FIELDS = [
    "region",
    "role",
    "interval_hg38_bed",
    "interval_bp",
    "alignment_columns",
    "hg38_nongap",
    "macaque_rheMac3_nongap",
    "mouse_mm10_nongap",
    "rat_rn6_nongap",
    "macaque_first_in_block_chimera_nongap",
    "chimera_inflation_bp",
    "fa_md5",
]


def parse_fa_bytes(raw: bytes) -> dict:
    seqs = {}
    cur = None
    for line in raw.decode("utf-8").splitlines():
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


def compute_coverage(inputs_tar: Path, out_csv: Path, check_only: bool = False) -> None:
    with tarfile.open(inputs_tar, "r:gz") as tf:
        members = {Path(m.name).name: m for m in tf.getmembers() if m.isfile()}
        manifest = json.loads(tf.extractfile(members["motevo_input_manifest.json"]).read().decode("utf-8"))
        rows = []
        for reg_meta in manifest["regions"]:
            fa_name = f"{reg_meta['region']}.fa"
            raw = tf.extractfile(members[fa_name]).read()
            md5 = hashlib.md5(raw).hexdigest()
            seqs = parse_fa_bytes(raw)
            aln_cols = len(seqs["hg38"])
            assert md5 == reg_meta["fa_md5"], f"MD5 mismatch for {fa_name}"
            assert aln_cols == reg_meta["alignment_columns"], f"Columns mismatch for {fa_name}"
            assert sum(c != "-" for c in seqs["hg38"]) == reg_meta["hg38_nongap"]
            assert sum(c != "-" for c in seqs["rheMac10"]) == reg_meta["macaque_rheMac3_nongap"]
            assert sum(c != "-" for c in seqs["mm10"]) == reg_meta["mouse_mm10_nongap"]
            assert sum(c != "-" for c in seqs["rn7"]) == reg_meta["rat_rn6_nongap"]
            rows.append({k: str(reg_meta[k]) for k in FIELDS})

    if check_only:
        existing = list(csv.DictReader(out_csv.open(encoding="utf-8")))
        assert existing == rows, "Coverage CSV differs from tarball contents"
        print(f"PASS: {len(rows)} rows in {out_csv.name} verified against {inputs_tar.name}.")
        return

    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} rows to {out_csv}")


def main() -> None:
    repo = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Compute/verify MotEvo 4-species input coverage CSV.")
    ap.add_argument("--inputs-tar", type=Path, default=repo / "data/cis_regulatory/motevo_run2_4species_inputs.tar.gz")
    ap.add_argument("--out-csv", type=Path, default=repo / "data/cis_regulatory/motevo_4species_input_coverage.csv")
    ap.add_argument("--check", action="store_true", help="Verify existing CSV without overwriting.")
    args = ap.parse_args()
    compute_coverage(args.inputs_tar, args.out_csv, check_only=args.check)


if __name__ == "__main__":
    main()
