#!/usr/bin/env python3
"""Protein-DNA contacts in PDB 1AM9 and SREBF1/SREBF2 identity at the interface.

Reproduces the structural numbers reported in section 4.2 of "Divergent glial
AP-1 sigma composition":

  * the seven SREBP-1a residues that contact a base atom within 3.5 A
  * their identity in SREBP-2, against 22 differences over 77 aligned positions
  * the per-position contact map over the SRE-1 10-mer, showing that the
    tolerant positions 1 and 6 make no base-specific polar contact and that
    position 3 is the tightest anchor in the structure

1AM9 is SREBP-1a bound to the LDL receptor SRE-1 at 2.3 A (Parraga et al.,
Structure 1998; PMID 9634703).  Its duplex carries CATGAGATCACCCCACTGCAA, which
contains the canonical ATCACCCCAC and no E-box.

Usage
-----
    python3 contacts_1am9.py --cif 1AM9.cif
    python3 contacts_1am9.py --cif 1AM9.cif --srebf1 P36956.fasta --srebf2 Q12772.fasta

Inputs are read from disk only; nothing is fetched.  Obtain them from
https://files.rcsb.org/download/1AM9.cif and
https://rest.uniprot.org/uniprotkb/P36956.fasta (and Q12772.fasta).  Without the
two FASTA files the alignment section is skipped and the contact map still runs.

Numbering: author residue numbers are used throughout, which for the 1AM9
construct are the mmCIF label_seq_id plus 318.
"""

import argparse
import math
import sys

AUTHOR_NUMBER_OFFSET = 318
CONTACT_CUTOFF_A = 3.5

# mmCIF chain labels: B and D carry the forward strand CATGAGATCACCCCACTGCAA,
# A and C the reverse strand.  ATCACCCCAC sits at label_seq 7-16 of B and D, so
# forward SRE-1 position p is residue 6 + p there and residue 16 - p on A and C.
FORWARD_CHAIN_OFFSET = {"B": 6, "D": 6}
REVERSE_CHAIN_OFFSET = {"A": 16, "C": 16}

# Atoms that belong to a base rather than the sugar-phosphate backbone.  mmCIF
# quotes primed atom names, so the quotes are stripped before the test and any
# remaining prime disqualifies the atom.
BASE_ATOMS = {
    "N1", "C2", "N3", "C4", "C5", "C6", "N7", "C8", "N9",
    "O2", "O4", "O6", "N2", "N4", "N6", "C7", "C5M",
}
DNA_COMPS = {"DA", "DC", "DG", "DT", "A", "C", "G", "T"}
INVARIANT_POSITIONS = (2, 3, 4, 9)


def is_base_atom(name):
    cleaned = name.strip('"')
    return "'" not in cleaned and cleaned in BASE_ATOMS


def parse_cif_atoms(path):
    """Yield (atom_name, comp_id, asym_id, seq_id, x, y, z) for every atom record."""
    atoms = []
    columns = []
    in_loop = False
    with open(path) as fh:
        for line in fh:
            stripped = line.strip()
            if stripped.startswith("_atom_site."):
                columns.append(stripped.split(".", 1)[1])
                in_loop = True
                continue
            if in_loop and (stripped.startswith("ATOM") or stripped.startswith("HETATM")):
                fields = stripped.split()
                rec = dict(zip(columns, fields))
                seq = rec.get("label_seq_id", ".")
                atoms.append((
                    rec["label_atom_id"],
                    rec["label_comp_id"],
                    rec["label_asym_id"],
                    int(seq) if seq not in (".", "?") else None,
                    float(rec["Cartn_x"]), float(rec["Cartn_y"]), float(rec["Cartn_z"]),
                ))
            elif in_loop and stripped.startswith("#"):
                in_loop = False
    if not atoms:
        raise ValueError("no atom records parsed from %s" % path)
    return atoms


def distance(a, b):
    return math.dist((a[4], a[5], a[6]), (b[4], b[5], b[6]))


def position_of(chain, seq):
    """Map a DNA residue to its forward SRE-1 position, or None if outside the 10-mer."""
    if chain in FORWARD_CHAIN_OFFSET:
        p = seq - FORWARD_CHAIN_OFFSET[chain]
    elif chain in REVERSE_CHAIN_OFFSET:
        p = REVERSE_CHAIN_OFFSET[chain] - seq
    else:
        return None
    return p if 1 <= p <= 10 else None


def contacts(atoms, cutoff=CONTACT_CUTOFF_A):
    """Protein-to-base-atom contacts within cutoff, as a list of dicts."""
    protein = [a for a in atoms
               if a[1] not in DNA_COMPS and a[1] != "HOH" and a[3] is not None]
    dna = [a for a in atoms if a[1] in DNA_COMPS]
    rows = []
    for base in dna:
        if not is_base_atom(base[0]):
            continue
        pos = position_of(base[2], base[3])
        if pos is None:
            continue
        for prot in protein:
            d = distance(prot, base)
            if d <= cutoff:
                rows.append({
                    "position": pos,
                    "residue": "%s%d" % (prot[1], prot[3] + AUTHOR_NUMBER_OFFSET),
                    "protein_atom": prot[0],
                    "chain": base[2],
                    "base": base[1],
                    "base_atom": base[0].strip('"'),
                    "distance": d,
                    "hbond": prot[0][0] in "NOS" and base[0].strip('"')[0] in "NO",
                })
    return rows


def smith_waterman(a, b, match=2, mismatch=-1, gap=-2):
    """Local alignment.  Returns (score, aligned_a, aligned_b, start_a, start_b), 1-based starts."""
    n, m = len(a), len(b)
    H = [[0] * (m + 1) for _ in range(n + 1)]
    ptr = [[0] * (m + 1) for _ in range(n + 1)]
    best = (0, 0, 0)
    for i in range(1, n + 1):
        row, prev = H[i], H[i - 1]
        for j in range(1, m + 1):
            diag = prev[j - 1] + (match if a[i - 1] == b[j - 1] else mismatch)
            up, left = prev[j] + gap, row[j - 1] + gap
            v = max(0, diag, up, left)
            row[j] = v
            ptr[i][j] = 0 if v == 0 else (1 if v == diag else (2 if v == up else 3))
            if v > best[0]:
                best = (v, i, j)
    score, i, j = best
    aa, bb = [], []
    while i > 0 and j > 0 and ptr[i][j] != 0:
        p = ptr[i][j]
        if p == 1:
            aa.append(a[i - 1]); bb.append(b[j - 1]); i -= 1; j -= 1
        elif p == 2:
            aa.append(a[i - 1]); bb.append("-"); i -= 1
        else:
            aa.append("-"); bb.append(b[j - 1]); j -= 1
    return score, "".join(reversed(aa)), "".join(reversed(bb)), i + 1, j + 1


def read_fasta(path):
    with open(path) as fh:
        return "".join(l.strip() for l in fh if not l.startswith(">"))


def run_controls():
    """Positive controls with set answers, including zero cases."""
    failures = []

    probe = ("X", "ALA", "Z", 1, 0.0, 0.0, 0.0)
    other = ("Y", "ALA", "Z", 1, 3.0, 4.0, 0.0)
    ok = distance(probe, probe) == 0.0
    print("  [distance] identical atoms -> %.1f A (want 0) %s"
          % (distance(probe, probe), "PASS" if ok else "FAIL"))
    failures += [] if ok else ["distance zero"]
    ok = abs(distance(probe, other) - 5.0) < 1e-9
    print("  [distance] 3-4-5 triangle -> %.1f A (want 5) %s"
          % (distance(probe, other), "PASS" if ok else "FAIL"))
    failures += [] if ok else ["distance 345"]

    accept = ["N1", "O4", "N7", "C7", "N4", "O6", "C2", "C5"]
    reject = ['"C2\'"', '"O5\'"', '"C1\'"', "P", "OP1", '"O4\'"', '"C3\'"', '"C4\'"', '"C5\'"']
    ok = all(is_base_atom(x) for x in accept) and not any(is_base_atom(x) for x in reject)
    print("  [base-atom filter] accepts %d base atoms, rejects %d backbone atoms %s"
          % (len(accept), len(reject), "PASS" if ok else "FAIL"))
    failures += [] if ok else ["base filter"]

    for a, b, want in (("AAAA", "AAAA", 8), ("AAAA", "CCCC", 0), ("ACGTACGT", "ACGT", 8)):
        got = smith_waterman(a, b)[0]
        ok = got == want
        print("  [alignment] sw(%s, %s) = %d (want %d) %s" % (a, b, got, want,
                                                              "PASS" if ok else "FAIL"))
        failures += [] if ok else ["sw %s/%s" % (a, b)]

    return failures


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cif", required=True, help="path to 1AM9.cif")
    ap.add_argument("--srebf1", help="FASTA of UniProt P36956 (SREBF1)")
    ap.add_argument("--srebf2", help="FASTA of UniProt Q12772 (SREBF2)")
    ap.add_argument("--cutoff", type=float, default=CONTACT_CUTOFF_A,
                    help="contact cutoff in angstrom (default 3.5)")
    args = ap.parse_args(argv)

    print("Estimator controls")
    failures = run_controls()
    if failures:
        print("\nCONTROLS FAILED: %s" % ", ".join(failures))
        return 1
    print("  all controls passed\n")

    atoms = parse_cif_atoms(args.cif)
    rows = contacts(atoms, args.cutoff)
    print("Protein contacts to DNA base atoms within %.1f A, by SRE-1 position" % args.cutoff)
    for pos in range(1, 11):
        hits = sorted((r for r in rows if r["position"] == pos), key=lambda r: r["distance"])
        tag = "invariant" if pos in INVARIANT_POSITIONS else "tolerant "
        nhb = sum(1 for h in hits if h["hbond"])
        print("  position %-2d %s  %2d contact(s), %d hydrogen bond(s)" % (pos, tag, len(hits), nhb))
        for h in hits[:4]:
            print("        %-7s %-4s chain %s %s.%-3s %.2f A  %s"
                  % (h["residue"], h["protein_atom"], h["chain"], h["base"],
                     h["base_atom"], h["distance"], "H-bond" if h["hbond"] else "C-H...O / vdW"))

    residues = sorted({r["residue"] for r in rows}, key=lambda s: int(s[3:]))
    print("\nResidues contacting a base atom within %.1f A (n = %d): %s"
          % (args.cutoff, len(residues), ", ".join(residues)))
    no_hbond = [p for p in range(1, 11)
                if not any(r["position"] == p and r["hbond"] for r in rows)]
    print("Positions with no base-specific hydrogen bond: %s" % no_hbond)

    if args.srebf1 and args.srebf2:
        p1, p2 = read_fasta(args.srebf1), read_fasta(args.srebf2)
        # The 1AM9 construct spans SREBF1 residues 319-400.
        segment = p1[318:400]
        score, al1, al2, start1, start2 = smith_waterman(segment, p2)
        identical = sum(1 for x, y in zip(al1, al2) if x == y)
        print("\nSREBF1 (P36956) vs SREBF2 (Q12772) over the crystallized span")
        print("  alignment score %d, identity %d/%d = %.1f%%"
              % (score, identical, len(al1), 100.0 * identical / len(al1)))
        i1, i2 = 318 + start1, start2
        pairs, diffs = {}, []
        for x, y in zip(al1, al2):
            if x != "-" and y != "-":
                pairs[i1] = (x, i2, y)
                if x != y:
                    diffs.append("%s%d%s" % (x, i1, y))
            if x != "-":
                i1 += 1
            if y != "-":
                i2 += 1
        print("  %d differences: %s" % (len(diffs), ", ".join(diffs)))
        print("  contact residues, SREBP-1a -> SREBP-2:")
        at_interface = []
        for res in residues:
            num = int(res[3:])
            if num in pairs:
                aa1, num2, aa2 = pairs[num]
                same = aa1 == aa2
                at_interface += [] if same else [res]
                print("     %s -> %s%-4d  %s" % (res, aa2, num2,
                                                 "identical" if same else "DIFFERENT"))
            else:
                print("     %s outside the confident alignment" % res)
        print("  contact residues among the differences: %s" % (at_interface or "none"))

    return 0


if __name__ == "__main__":
    sys.exit(main())
