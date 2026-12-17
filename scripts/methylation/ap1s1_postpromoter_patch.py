"""
Patch notes for run1_pseudobulk_mcg_3d.py: remove AP1S1 promoter CpG-island
spillover from the gene-body and intron-1 windows.

WHY
  human promoter GRCh38 chr7:101,153,476-101,155,476   (2,001 bp, 108 reference CpGs)
  mouse  promoter mm10   chr5:137,045,151-137,047,151   (2,001 bp,  55 reference CpGs)

  The annotation-defined windows start (human, + strand) or end (mouse, - strand)
  inside that island:
    human AP1S1_intron1    101,154,518-101,156,593   959 bp overlap = 46.2% of window
    human AP1S1_gene_body  101,154,518-101,161,276   959 bp overlap = 14.2% of window
    mouse AP1S1_intron1    137,043,243-137,046,007   857 bp overlap = 31.0% of window
    mouse AP1S1_gene_body  137,034,993-137,046,007   857 bp overlap =  7.8% of window
    3' UTR windows are clean in both species.

  Unmethylated island CpGs drag the window down, and ~2x harder in human because
  the human island is CpG-denser. Measured on the browser tracks, body-minus-
  background went from -0.18/-0.21/-0.21/-0.14 (ODC/OPC/ASC/MGC) to +0.11/+0.08/
  +0.08/+0.15 once the overlap was removed, and the glial species delta collapsed
  from about -0.20 to between -0.034 and +0.029. The first published human gene-body
  DMR, dmr_chr7_162326, starts at 101,155,477: one base past the island.

HOW
  Keep the annotation-defined windows under their own names, for provenance, and
  ADD post-promoter windows. Do not redefine "gene body" in place: a window that no
  longer matches its name is the error one layer down.

1. ADD to LOCI, human block (after the existing AP1S1_gene_body line):
"""
HUMAN_ADD = '''
        Locus("AP1S1_intron1_postprom",   "AP1S1", "human", "GRCh38", "chr7", 101155477, 101156593,
              "intron 1 minus promoter CpG island (1,117 bp of 2,076)"),
        Locus("AP1S1_gene_body_postprom", "AP1S1", "human", "GRCh38", "chr7", 101155477, 101161276,
              "gene body minus promoter CpG island (5,800 bp of 6,759)"),
'''

# 2. ADD to LOCI, mouse block (minus strand, so the island is at the HIGH end):
MOUSE_ADD = '''
        Locus("AP1S1_intron1_postprom",   "AP1S1", "mouse", "mm10", "chr5", 137043243, 137045150,
              "intron 1 minus promoter CpG island (1,908 bp of 2,765)"),
        Locus("AP1S1_gene_body_postprom", "AP1S1", "mouse", "mm10", "chr5", 137034993, 137045150,
              "gene body minus promoter CpG island (10,158 bp of 11,015)"),
'''

# 3. ADD both names to SHARED_SPECIES_LOCI (they exist in both species):
SHARED_ADD = ['AP1S1_intron1_postprom', 'AP1S1_gene_body_postprom']

# 4. CHANGE analysis step 3 (around line 688) to use the post-promoter body as
#    primary, and report the annotation-defined one beside it:
STEP3 = '''
            body = pooled.get((species, assembly, cc, "AP1S1_gene_body_postprom"))
            body_annot = pooled.get((species, assembly, cc, "AP1S1_gene_body"))
            bg = pooled.get((species, assembly, cc, "AP1S1_intergenic_bg"))
'''

# 5. FIX THE CONTROL. The existing planted site at chr7:101,155,000 sits inside the
#    promoter island, so it falls in promoter, intron1 AND gene_body together and
#    passes regardless of where the boundaries are. Replace it with three sites that
#    separate the windows, and assert the separation.
CONTROL_FIXTURE = '''
            # 101,154,800: inside the island -> promoter, intron1, gene_body; NOT *_postprom
            fh.write("chr7\\t101154800\\t+\\tCGG\\t18\\t20\\n")
            # 101,156,000: past the island, still intron 1 -> intron1(+postprom), gene_body(+postprom)
            fh.write("chr7\\t101156000\\t+\\tCGG\\t14\\t20\\n")
            # 101,158,000: gene body only -> gene_body(+postprom), not intron1
            fh.write("chr7\\t101158000\\t+\\tCGG\\t10\\t20\\n")
'''

CONTROL_ASSERT = '''
def control_13_promoter_island_excluded(pooled, species="human", assembly="GRCh38", cc=TEST_CLASS):
    """C13: a cytosine inside the promoter CpG island must count toward the
    annotation-defined windows and NOT toward the post-promoter windows.
    With the fixture above, gene_body pools 3 sites (18+14+10 / 60 = 0.700) while
    gene_body_postprom pools only 2 (14+10 / 40 = 0.600). Equal values mean the
    post-promoter boundary is not being applied."""
    gb  = pooled[(species, assembly, cc, "AP1S1_gene_body")]
    gbp = pooled[(species, assembly, cc, "AP1S1_gene_body_postprom")]
    assert gb["n_sites"] == 3 and gbp["n_sites"] == 2, (gb, gbp)
    assert abs(gb["mcg"]  - 0.700) < 1e-9, gb
    assert abs(gbp["mcg"] - 0.600) < 1e-9, gbp
    assert gb["mcg"] != gbp["mcg"], "post-promoter window is not excluding the island"
    return True
'''
print(__doc__)
for n, v in [("HUMAN_ADD", HUMAN_ADD), ("MOUSE_ADD", MOUSE_ADD),
             ("SHARED_ADD", SHARED_ADD), ("STEP3", STEP3),
             ("CONTROL_FIXTURE", CONTROL_FIXTURE), ("CONTROL_ASSERT", CONTROL_ASSERT)]:
    print(f"\n----- {n} -----"); print(v if isinstance(v, str) else v)
