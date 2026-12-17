import sys, json
sys.path.insert(0, "/home/claude/annoj")
import annoj_fetch as af

# mm10 1-based inclusive spans carried in the doc
LOCI = [("ODC_445421",   "X", 163880787, 163881206),
        ("element1_mouse","X", 163885491, 163886448),
        ("element2_mouse","X", 163663402, 163664215),
        ("ODC_320611",   "5", 137051350, 137051850)]

def models(ct, chrom, blk):
    d = af.fetch_block(f"mouse_brain_161/DMR_202/{ct}", chrom, blk)
    return d if isinstance(d, list) else []

print("ModelsTrack record shape check (mouse DMR_202/ODC, chrX block 163,800,000):")
probe = models("ODC", "X", 163800000)
print("  n_records:", len(probe))
print("  first 3:", probe[:3])
print()
for ct in ["ODC","OPC","ASC","MGC"]:
    print(f"=== DMR_202/{ct} ===")
    for name, chrom, lo, hi in LOCI:
        blk = (lo//100000)*100000
        recs = models(ct, chrom, blk)
        hits = []
        for r in recs:
            try:
                start, length = int(r[4]), int(r[5])
            except Exception:
                continue
            # ModelsTrack gives a 0-BASED start plus a length, so the 1-based
            # inclusive span is [start+1, start+length]. This is NOT the human
            # DMR BED convention (1-based inclusive start). See error 8.
            start_1, end_1 = start + 1, start + length
            if start_1 <= hi and end_1 >= lo:
                hits.append((start_1, end_1, length, r[1] if len(r) > 1 else "?"))
        tag = f"{len(hits)} overlap" if hits else "none"
        print(f"  {name:<15} mm10 {chrom}:{lo}-{hi}  -> {tag}")
        for h in hits:
            print(f"       {h[0]}-{h[1]}  len={h[2]}  id={h[3]}")
