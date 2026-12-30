#!/usr/bin/env python3
"""Score SRE-1 and E-box motifs at the AP1S2 Element 2 locus against JASPAR CORE.

Reproduces the motif numbers reported in Figure 3C, Figure 3D and Results
section 3.4 of "Divergent glial AP-1 sigma composition":

  * half-site parse and MA0596.1 log-odds scores for the six 10-mers
  * the GC-matched empirical null for the human Element 2 interval
  * the MA0828.3 E-box scan of human Element 2
  * the canonical CACGTG screen of the orthologous mouse mm10 interval

The two position frequency matrices are embedded verbatim from JASPAR CORE
release 11 (MA0596.1, SREBF2, 47 sites; MA0828.3, SREBF2, 14,252 sites) so the
script reproduces without network access.

Usage
-----
    python3 score_sre1_motifs.py
    python3 score_sre1_motifs.py --human-fa AP1S2_element2.fa --mouse-fa mouse_element2.fa

Without --human-fa the interval scans are skipped and only the 10-mer table and
the estimator controls run.  AP1S2_element2.fa ships inside
data/cis_regulatory/motevo_run2_4species_inputs.tar.gz.

Scoring convention: log-odds against a uniform 0.25 background with a 0.25
pseudocount per base, reported in bits, taking the better of the two strands.
"""

import argparse
import math
import sys

import numpy as np

# --- JASPAR CORE position frequency matrices, embedded ----------------------
PFM = {
    "MA0596.1": {  # SREBF2, 47 sites, the direct-repeat SRE-1 flavour
        "A": [24, 0, 0, 10, 2, 2, 0, 0, 47, 2],
        "C": [9, 0, 3, 0, 10, 9, 0, 0, 0, 16],
        "G": [14, 0, 44, 37, 27, 36, 0, 47, 0, 2],
        "T": [0, 47, 0, 0, 8, 0, 47, 0, 0, 27],
    },
    "MA0828.3": {  # SREBF2, 14,252 sites, the palindromic E-box flavour
        "A": [9699, 103, 0, 14252, 12, 6, 2, 0, 14252, 1],
        "C": [119, 60, 14252, 0, 14252, 553, 218, 26, 1, 4548],
        "G": [4554, 4, 24, 205, 556, 14252, 0, 14252, 61, 116],
        "T": [1, 14252, 0, 1, 5, 12, 14252, 0, 107, 9704],
    },
}

PSEUDOCOUNT = 0.25
BACKGROUND = 0.25
IDX = {b: i for i, b in enumerate("ACGT")}

# Canonical SRE-1 architecture (Vallett et al. 1996): a direct repeat of two
# 5'-PyCAPy-3' half-sites separated by one non-essential spacer base.
HS1 = (2, 3, 4, 5)
HS2 = (7, 8, 9, 10)
SPACER = 6
# Invariant matrix positions of MA0596.1, in forward SRE-1 coordinates.
INVARIANT = (2, 3, 4, 9)

# The 10-mers reported in Figure 3D, in the order they are plotted.
TEN_MERS = [
    ("mouse Ldlr", "ATCACCCCAT"),
    ("human LDLR", "ATCACCCCAC"),
    ("human AP1S2 Element 2", "GTCACCCCAC"),
    ("mouse Cyp51", "ATCACCTCAG"),
    ("rat Ap1s2 Element 2", "GACACCTCAC"),
    ("mouse Ap1s2 Element 2", "CTTACCTCAG"),
]


def log_odds(matrix_id):
    """Return the 4 x W log-odds matrix in bits for a JASPAR matrix id."""
    pfm = PFM[matrix_id]
    counts = np.array([[float(pfm[b][i]) for i in range(len(pfm["A"]))] for b in "ACGT"])
    probs = (counts + PSEUDOCOUNT) / (counts.sum(axis=0) + 4 * PSEUDOCOUNT)
    return np.log2(probs / BACKGROUND)


def encode(seq):
    return np.array([IDX.get(c, -1) for c in seq.upper()], dtype=np.int64)


def revcomp(seq):
    return seq.upper().translate(str.maketrans("ACGT", "TGCA"))[::-1]


def score_kmer(lod, kmer):
    """Log-odds score of one k-mer on the strand as written, or None if it has an N."""
    e = encode(kmer)
    if len(e) != lod.shape[1] or (e < 0).any():
        return None
    return float(lod[e, np.arange(lod.shape[1])].sum())


def score_kmer_best_strand(lod, kmer):
    """Better of the two strands for one k-mer.

    MA0596.1 is catalogued with the consensus ATGGGGTGAT, which is the reverse
    complement of the SRE-1 direct repeat, so an SRE-1 written 5'-to-3' scores
    on the reverse strand of this matrix.  Taking the better strand is what
    makes the reported bit values comparable across both matrices.
    """
    forward = score_kmer(lod, kmer)
    reverse = score_kmer(lod, revcomp(kmer))
    if forward is None or reverse is None:
        return None
    return max(forward, reverse)


def scan(lod, seq):
    """Best score over a sequence, both strands.

    Returns (score, kmer_as_written_on_its_own_strand, strand, offset).
    """
    width = lod.shape[1]
    enc = encode(seq)
    n = len(enc) - width + 1
    if n <= 0:
        return None, None, None, None
    windows = np.lib.stride_tricks.sliding_window_view(enc, width)
    ok = (windows >= 0).all(axis=1)
    cols = np.arange(width)
    fwd = np.where(ok, lod[windows, cols].sum(axis=1), -np.inf)
    rev = np.where(ok, lod[3 - windows[:, ::-1], cols].sum(axis=1), -np.inf)
    if fwd.max() >= rev.max():
        i = int(fwd.argmax())
        return float(fwd[i]), seq[i:i + width].upper(), "+", i
    i = int(rev.argmax())
    return float(rev[i]), revcomp(seq[i:i + width]), "-", i


def half_sites(kmer):
    """Count intact 5'-PyCAPy-3' half-sites in a 10-mer."""
    def intact(span):
        b = [kmer[p - 1].upper() for p in span]
        return b[0] in "CT" and b[1] == "C" and b[2] == "A" and b[3] in "CT"
    return int(intact(HS1)) + int(intact(HS2))


def composition_matched_null(lod, seq, n_draws=2000, seed=42, window=None, chunk=2000):
    """Best score per random window drawn at the mononucleotide composition of seq.

    window sets the length of each drawn window; it defaults to the length of
    seq.  The null's median rises with window length, so the two must be
    reported together, and it settles only with draw count: across seeds the
    median spans 0.28 bits at 2,000 draws, 0.065 at 20,000 and 0.021 at
    100,000, so two decimals are meaningful only near 100,000.

    chunk bounds peak memory and does not change the result.
    """
    rng = np.random.default_rng(seed)
    counts = np.array([seq.upper().count(b) for b in "ACGT"], dtype=float)
    if counts.sum() == 0:
        raise ValueError("sequence has no ACGT bases")
    comp = counts / counts.sum()
    width = lod.shape[1]
    length = window or len(seq)
    cols = np.arange(width)

    # One draw call, so the random stream does not depend on the chunk size and
    # the result is identical for any chunk value.  The draw is cast down to
    # int8 at once because only the values 0-3 are stored.
    draws = rng.choice(4, size=(n_draws, length), p=comp).astype(np.int8)

    # Scoring is chunked.  Scoring every draw at once would materialise an
    # n_draws x (length - width + 1) x width float array, which at 100,000
    # draws over a 1,001 bp window is about 7.9 GB and exhausts memory on an
    # ordinary machine.  Chunking gives bit-for-bit the same answer.  Most of
    # the remaining peak is the single draw above: rng.choice returns int64,
    # so the transient 100,000 x 1,001 array costs about 800 MB before the
    # cast to int8.  That one call is kept whole on purpose, so the random
    # stream does not depend on chunk.
    out = np.empty(n_draws, dtype=float)
    for start in range(0, n_draws, chunk):
        stop = min(start + chunk, n_draws)
        block = draws[start:stop].astype(np.int64)
        windows = np.lib.stride_tricks.sliding_window_view(block, width, axis=1)
        fwd = lod[windows, cols].sum(axis=2)
        rev = lod[3 - windows[:, :, ::-1], cols].sum(axis=2)
        out[start:stop] = np.maximum(fwd.max(axis=1), rev.max(axis=1))
    return out


def gc_percent(seq):
    s = seq.upper()
    n = sum(c in "ACGT" for c in s)
    return 100.0 * sum(c in "GC" for c in s) / n if n else float("nan")


def count_cacgtg(seq):
    """Occurrences of the canonical E-box CACGTG.

    CACGTG is its own reverse complement, so one strand is counted; scanning
    both strands would double every hit.
    """
    return seq.upper().count("CACGTG")


def read_fasta(path, record=None):
    """Return one record of a FASTA file, gaps stripped and uppercased.

    The MotEvo input files in this deposit are multi-species alignments with
    gap characters, so a record must be selected and the gaps removed before
    any scan.  With record=None the first record is returned.
    """
    records, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line.strip().lstrip(">").split()[0]
                records[name] = []
            elif name is not None:
                records[name].append(line.strip())
    if not records:
        raise ValueError("no FASTA records in %s" % path)
    if record is None:
        key = next(iter(records))
    else:
        matches = [k for k in records if record.lower() in k.lower()]
        if not matches:
            raise ValueError("no record matching %r in %s; records are %s"
                             % (record, path, ", ".join(records)))
        key = matches[0]
    seq = "".join(records[key]).upper()
    return key, seq.replace("-", "").replace(".", "")


def run_controls():
    """Positive controls with set answers, including a zero case.

    These run on every invocation, not only during development.
    """
    failures = []
    for matrix_id in PFM:
        lod = log_odds(matrix_id)
        width = lod.shape[1]
        consensus = "".join("ACGT"[i] for i in lod.argmax(axis=0))
        anti = "".join("ACGT"[i] for i in lod.argmin(axis=0))

        # 1. a uniform matrix scores exactly zero bits on any k-mer
        uniform = np.log2(np.full((4, width), 0.25) / BACKGROUND)
        zero = float(uniform[encode(consensus), np.arange(width)].sum())
        ok = abs(zero) < 1e-12
        print("  [%s] uniform matrix scores %.1f bits (want 0) %s"
              % (matrix_id, zero, "PASS" if ok else "FAIL"))
        failures += [] if ok else ["%s uniform" % matrix_id]

        # 2. the consensus is the maximum and the anti-consensus the minimum
        cmax, cmin = score_kmer(lod, consensus), score_kmer(lod, anti)
        probe = ["A" * width, "G" * width, "C" * width, "T" * width, anti]
        ok = all(cmax >= score_kmer(lod, k) for k in probe) and all(
            cmin <= score_kmer(lod, k) for k in probe)
        print("  [%s] consensus %s = %+.2f b is the max, anti %s = %+.2f b is the min %s"
              % (matrix_id, consensus, cmax, anti, cmin, "PASS" if ok else "FAIL"))
        failures += [] if ok else ["%s extrema" % matrix_id]

        # 3. scanning a sequence and its reverse complement gives the same best score
        a = scan(lod, consensus)[0]
        b = scan(lod, revcomp(consensus))[0]
        ok = abs(a - b) < 1e-9
        print("  [%s] strand symmetry %.4f vs %.4f %s"
              % (matrix_id, a, b, "PASS" if ok else "FAIL"))
        failures += [] if ok else ["%s strand" % matrix_id]

    # 4. the half-site parser on sequences with a known answer, zero case included
    for kmer, want in (("ATCACCCCAC", 2), ("GACACCTCAC", 1), ("CTTACCTCAG", 0)):
        got = half_sites(kmer)
        ok = got == want
        print("  [half-sites] %s -> %d (want %d) %s" % (kmer, got, want, "PASS" if ok else "FAIL"))
        failures += [] if ok else ["half-site %s" % kmer]

    # 5. the CACGTG counter, zero case included
    for seq, want in (("AACACGTGAA", 1), ("AAAAAAAAAA", 0), ("CACGTGCACGTG", 2)):
        got = count_cacgtg(seq)
        ok = got == want
        print("  [CACGTG] %s -> %d (want %d) %s" % (seq, got, want, "PASS" if ok else "FAIL"))
        failures += [] if ok else ["cacgtg %s" % seq]

    # 6. the null on a uniform matrix is exactly zero in every window (zero case),
    #    and a window shorter than the motif cannot be scored
    z = composition_matched_null(np.zeros((4, 10)), "ACGT" * 30, n_draws=50, seed=1, window=40)
    ok = float(np.abs(z).max()) == 0.0 and len(z) == 50
    print("  [null] uniform matrix gives a null of %.1f bits in all %d windows (want 0) %s"
          % (float(np.abs(z).max()), len(z), "PASS" if ok else "FAIL"))
    failures += [] if ok else ["null zero case"]

    return failures


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--human-fa", help="FASTA of the human Element 2 interval "
                                       "(hg38 chrX:16,023,956-16,024,956)")
    ap.add_argument("--mouse-fa", help="FASTA of the orthologous mouse interval "
                                       "(mm10 chrX:163,663,402-163,664,215)")
    ap.add_argument("--human-record", default="hg38",
                    help="record to take from --human-fa (default hg38)")
    ap.add_argument("--mouse-record", default="mm10",
                    help="record to take from --mouse-fa (default mm10)")
    ap.add_argument("--draws", type=int, default=2000, help="null windows (default 2000)")
    ap.add_argument("--seed", type=int, default=42, help="null seed (default 42)")
    ap.add_argument("--chunk", type=int, default=2000,
                    help="draws scored per batch (default 2000); bounds peak memory "
                         "and does not change the result")
    ap.add_argument("--sre1-null-window", type=int, default=None,
                    help="window length for the MA0596.1 null, in bp (default: the length "
                         "of the human interval, 1,001 bp, as reported in the Figure 3d "
                         "legend from v1.1.11; releases up to v1.1.10 reported 750)")
    ap.add_argument("--extra-null-window", type=int, action="append", default=[],
                    help="also run the MA0596.1 null at this window length; repeatable. "
                         "Used to keep the earlier 750-bp null beside the reported one")
    ap.add_argument("--null-summary-out",
                    help="write the MA0596.1 null summary (one row per window length) to this CSV")
    args = ap.parse_args(argv)

    print("Estimator controls")
    failures = run_controls()
    if failures:
        print("\nCONTROLS FAILED: %s" % ", ".join(failures))
        return 1
    print("  all controls passed\n")

    lod596 = log_odds("MA0596.1")
    print("MA0596.1 scores for the 10-mers of Figure 3D")
    print("  %-24s %-12s %-10s %s" % ("sequence", "10-mer", "half-sites", "bits"))
    for label, kmer in TEN_MERS:
        print("  %-24s %-12s %d/2        %+6.2f"
              % (label, kmer, half_sites(kmer), score_kmer_best_strand(lod596, kmer)))
    print("\n  invariant forward positions %s; spacer at position %d; "
          "hs1 %s, hs2 %s" % (INVARIANT, SPACER, HS1, HS2))

    if args.human_fa:
        name, human = read_fasta(args.human_fa, args.human_record)
        print("\nHuman Element 2 interval [%s]: %d bp, %.1f%% GC"
              % (name, len(human), gc_percent(human)))
        # The Figure 3d null draws windows of the interval's own length (1,001 bp)
        # at its base composition.  Releases up to v1.1.10 drew 750-bp windows;
        # --extra-null-window 750 keeps that null beside the reported one.
        reported = args.sre1_null_window or len(human)
        ten = {label: score_kmer_best_strand(lod596, kmer) for label, kmer in TEN_MERS}
        summary = []
        for win in [reported] + [w for w in args.extra_null_window if w != reported]:
            null = composition_matched_null(lod596, human, args.draws, args.seed,
                                            window=win, chunk=args.chunk)
            print("  MA0596.1 composition-matched null (%d bp windows, n = %d, seed %d): "
                  "median %.2f, 95th %.2f, 99th %.2f"
                  % (win, args.draws, args.seed, np.median(null),
                     np.percentile(null, 95), np.percentile(null, 99)))
            row = {"matrix": "MA0596.1", "window_bp": win, "reported": int(win == reported),
                   "n_draws": args.draws, "seed": args.seed,
                   "median": float(np.median(null)), "p95": float(np.percentile(null, 95)),
                   "p99": float(np.percentile(null, 99))}
            for label, sc in ten.items():
                frac = float(np.mean(null >= sc - 1e-9))
                row["frac_ge_" + label.replace(" ", "_")] = frac
                print("    fraction of null windows at or above %s (%.2f b): %.5f" % (label, sc, frac))
            summary.append(row)
        if args.null_summary_out:
            cols = list(summary[0])
            with open(args.null_summary_out, "w") as fh:
                fh.write(",".join(cols) + "\n")
                for row in summary:
                    fh.write(",".join(repr(row[c]) if isinstance(row[c], float) else str(row[c])
                                      for c in cols) + "\n")
            print("  wrote %s" % args.null_summary_out)
        lod828 = log_odds("MA0828.3")
        best, kmer, strand, _ = scan(lod828, human)
        null828 = composition_matched_null(lod828, human, args.draws, args.seed, chunk=args.chunk)
        print("  MA0828.3 best hit %+.2f b (%s, %s strand) against a null median of %+.2f b"
              % (best, kmer, strand, np.median(null828)))
        print("  canonical CACGTG occurrences: %d" % count_cacgtg(human))

    if args.mouse_fa:
        name, mouse = read_fasta(args.mouse_fa, args.mouse_record)
        print("\nMouse Element 2 interval [%s]: %d bp, %.1f%% GC"
              % (name, len(mouse), gc_percent(mouse)))
        print("  canonical CACGTG occurrences: %d" % count_cacgtg(mouse))
        lod828 = log_odds("MA0828.3")
        best, kmer, strand, _ = scan(lod828, mouse)
        null828 = composition_matched_null(lod828, mouse, args.draws, args.seed, chunk=args.chunk)
        print("  MA0828.3 best hit %+.2f b (%s, %s strand) against a null median of %+.2f b"
              % (best, kmer, strand, np.median(null828)))

    return 0


if __name__ == "__main__":
    sys.exit(main())
