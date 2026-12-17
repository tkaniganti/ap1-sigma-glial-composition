# Divergent Glial AP-1 Sigma Paralog Composition Across Five Vertebrates

Analysis code, intermediate regulatory tables, and figure source data supporting the computational study **"Divergent glial AP-1 sigma paralog composition across five vertebrates"** (Tarun Kaniganti, Columbia University Irving Medical Center).

## Repository Structure

```text
ap1_sigma_glial_composition_v1.0.0/
├── README.md
├── CITATION.cff
├── .zenodo.json
├── LICENSE
├── .gitignore
├── requirements.txt
├── MANIFEST.sha256
├── scripts/
│   ├── methylation/
│   │   ├── run1_pseudobulk_mcg_3d.py        # Quantitative pseudobulk mCG/mCH across GSE215353 (human) and GSE132489 (mouse)
│   │   ├── annoj_fetch.py                   # Salk Anno-J methylation browser track fetcher (hg38 / mm10)
│   │   ├── mouse_dmr.py                     # Mouse DMR_202 query with 0-based-to-1-based ModelsTrack coordinate fix
│   │   └── ap1s1_postpromoter_patch.py      # Patch notes for excluding AP1S1 promoter CpG-island spillover
│   └── cis_regulatory/
│       ├── run2_motevo_repositioning.py     # MotEvo paired motif-repositioning & branch-loss pipeline at AP1S2
│       ├── run_4ref_and_merge.py            # 4-species reference runner (hg38, rheMac10, mm10, rn7) and posterior merger
│       ├── run_xbg_motevo.py                # Parallelized X-linked background null MotEvo runner
│       └── run3_steam_v1_ap1s2_lookup.py    # STEAM-v1 enhancer specificity lookup and UCSC repeat screen
├── data/
│   ├── expression/                          # CZ CELLxGENE Census, SEA-AD, purified bulk FPKM, suspension/region tables, positive controls
│   ├── cis_regulatory/                      # STEAM-v1 scores, DMR cores, UCSC multiz slices, MotEvo 4-species inputs, X-linked null outputs
│   ├── proteomics/                          # PRIDE untargeted proteome checks and AP1G2 peptide uniqueness tables
│   └── weigel2026_audit/                    # Independent rat primary ODC FGF2 perturbation audit (Weigel et al., 2026, Nature)
└── source_data/
    └── figure_source_data_and_statistics.xlsx
```

## Software Requirements

- Python >= 3.10
- Python packages listed in `requirements.txt` (`numpy`, `pandas`, `scipy`, `openpyxl`, `requests`, `matplotlib`)
- **External binary (for re-running MotEvo steps):** [MotEvo v1.12](https://swissregulon.unibas.ch/sr/software) (SwissRegulon; not redistributed inside this archive due to third-party licensing). All pre-computed MotEvo input alignments (`data/cis_regulatory/motevo_run2_4species_inputs.tar.gz`) and X-linked background null outputs (`data/cis_regulatory/xbg_per_region_rates.csv`, `xbg_empirical_summary.json`) are included so downstream statistics can be reproduced without recompiling MotEvo.

Install Python dependencies:

```bash
pip install -r requirements.txt
```

## Reproducing Key Analyses

1. **Pseudobulk DNA methylation (Run 1):**
   `scripts/methylation/run1_pseudobulk_mcg_3d.py` computes quantitative pseudobulk mCG and mCH across human (`GSE215353`, hg38) and mouse (`GSE132489`, mm10) glial classes, while `scripts/methylation/annoj_fetch.py` and `scripts/methylation/mouse_dmr.py` reproduce the Salk Anno-J DMR calls stored in `data/cis_regulatory/mouse_dmr202_calls.tsv`.
2. **Comparative motif analysis and X-linked null (Run 2):**
   `scripts/cis_regulatory/run2_motevo_repositioning.py`, `run_4ref_and_merge.py`, and `run_xbg_motevo.py` evaluate SwissRegulon motifs across hg38, rheMac10, mm10, and rn7 and calibrate motif-loss rates against 244 matched X-linked promoters and 76 distal 1-kb windows (`data/cis_regulatory/xbg_per_region_rates.csv`).
3. **STEAM-v1 specificity lookup and repeat screen (Run 3):**
   `scripts/cis_regulatory/run3_steam_v1_ap1s2_lookup.py` queries the STEAM-v1 enhancer tracks and UCSC RepeatMasker annotations, reproducing `data/cis_regulatory/steam_v1_specificity.csv`, `steam_v1_track_lookup.tsv`, and `repeat_screen_dmr_cores.tsv`.
4. **Independent rat ODC FGF2 perturbation audit:**
   `data/weigel2026_audit/` archives the per-sample audit of Weigel et al. (2026, *Nature*, DOI `10.1038/s41586-026-11415-5`) across `GSE351790`, `GSE351749`, `GSE313481`, and `PXD086067` with full documentation in `weigel2026_ap1_audit_README.md`.
5. **Publication figures (Figures 1 to 3):**
   `python3 scripts/figures/build_nature_figures.py --dpi 600` regenerates the 600-DPI PNG and vector PDF versions of Figures 1 to 3 (`figures/Figure1_nature_style.*` through `Figure3_nature_style.*`) directly from `source_data/` and `data/`. Rebuilding reproduces all plotted values, statistics, and panel layout, though output files are not expected to be byte-identical to `MANIFEST.sha256` across different `matplotlib` or FreeType font builds because glyph rasterization and `FancyBboxPatch` annotation-box padding vary slightly by version (exact build versions are pinned in `requirements.txt` and `environment.lock.json`).

> **Path note:** Several scripts were originally executed on local macOS/HPC workspaces and accept CLI path arguments (or define top-level input/output directory constants). Inspect `--help` or the configuration block at the top of each script before running on a new filesystem.

## Public Data Sources

- **Single-cell atlases:** CZ CELLxGENE Census (release `2025-11-08`) and Seattle Alzheimer's Disease Brain Cell Atlas (SEA-AD).
- **Purified whole-cell RNA-seq:** GEO `GSE73721` (human) and `GSE52564` (mouse).
- **Methylation & chromatin:** GEO `GSE215353` (human), `GSE132489` (mouse), Salk Brainome Anno-J, Zemke et al. (2023) ATAC-seq, and Qiu et al. (2026) STEAM-v1.
- **Comparative genomics:** UCSC `multiz100way` alignments on `hg38`.
- **Proteomics & rat ODC perturbation:** UniProt reference proteomes, PRIDE `PXD048771`, `PXD071075`, `PXD086067`, and GEO `GSE351790`, `GSE351749`, `GSE313481`.

## GitHub and Zenodo Deposit Workflow

1. Create a public GitHub repository (for example, `ap1-sigma-glial-composition`) and push the extracted contents of this archive to `main`.
2. Connect the repository to Zenodo (`https://zenodo.org/account/settings/github/`).
3. Create a GitHub Release tagged `v1.1.9`. Zenodo will read `.zenodo.json` automatically, archive the snapshot, and mint a permanent DOI.
4. Paste the minted Zenodo DOI and GitHub URL into `CITATION.cff` and the manuscript **Data and Code Availability** section.

## License

- **Code (`scripts/`):** MIT License (see `LICENSE`).
- **Derived data tables and source data (`data/`, `source_data/`):** CC-BY-4.0 International.

## Composition pipeline (added in merge)

`scripts/composition/` and `data/composition/` carry the two-member share and
stoichiometric-ratio estimators, the Census and GEO ingest, every per-donor table and the
full control suite behind Figures 1 and 2. Run order: `pip install -r requirements.txt`, fetch the public Census and GEO inputs listed above,
run `python scripts/composition/configure_paths.py --root <repo_root> --adipose <adipose_dir>`
(which rewrites hardcoded paths across all subdirectories under `scripts/`), then
`bash scripts/composition/run_all.sh`. Diff your output against
`data/composition/report_tables/` and check `data/composition/expected_values.csv`.

Controls run on every execution and the pipeline aborts if any fails:
`scripts/composition/verify_controls.py` against `data/composition/expected_controls.json`,
plus the per-analysis `controls_*.json` files in `data/composition/report_tables/` and
`data/cis_regulatory/background/`.

Note on `data/cis_regulatory/classC_pool.json`: serialized with JSON `null` for missing
`min_lfc_OPC` / `min_lfc_ODC` values. An earlier copy used a bare `nan` token, which is not
valid JSON and fails strict parsers outside Python.

## Scope of the figure scripts

The manuscript presents three main figures. This deposit also ships the companion analysis
and extended figure scripts the project ran (`make_figure4_v2.py`, `make_figure4_v3.py`,
`make_figure10.py`, `make_figure11.py`, `make_figure12.py`, `make_figure13.py`,
`make_figures_new.py`, `make_statement_figures.py`) together with their source data and
statistics. Those analyses support claims the manuscript condenses into Figures 1 to 3,
and they share `master_shares.csv` with the core pipeline, so they are retained alongside the main figure scripts. `figure_source_data_and_statistics.xlsx` indexes all of them by sheet.

## Open items

- Supplementary table of per-panel CZ CELLxGENE Census dataset accessions not yet compiled.
- Figure-drawing script for the manuscript figures not included.
- Archive DOI to be pasted into `CITATION.cff` and the manuscript Data and Code
  Availability section after the first release. The repository URL is set as of v1.1.8.


## Version 1.1.0 Additions (Manuscript rev13 Provenance)

- `data/bulk_controls/GSE73721_AP_family_ratios.csv`: Within-study GSE73721 human/mouse adaptor-protein and clathrin expression table with separate `rank_pctile_human_matureCtxAstro_n10` and `rank_pctile_human_allSamples_n41` columns.
- `scripts/cis_regulatory/score_sre1_motifs.py`: Self-contained JASPAR CORE `MA0596.1` and `MA0828.3` scorer with built-in estimator controls, 10-mer half-site parse, GC-matched null, and canonical `CACGTG` screen. Note: `AP1S2_element2.fa` inside `motevo_run2_4species_inputs.tar.gz` is a 4-species alignment (1,470 columns); selecting `hg38` and stripping gaps yields the exact 1,001-bp interval at 42.8% GC.
- `scripts/structural/contacts_1am9.py`: Reproduces PDB `1AM9` base-atom contacts within 3.5 A (seven residues: Arg325, His328, Asn329, Ile331, Glu332, Tyr335, Arg336) and UniProt `P36956` vs. `Q12772` alignment (22/77 differences, 71.4% identity, 0 at interface).
- `scripts/figures/make_ma0596_figure.py` and `scripts/figures/build_rev13_prism.py`: Publication figure scripts plus rendered Prism-style Figure 2, Figure 3 (A-C), and Figure 3D panels in `figures/`.
- `data/cis_regulatory/MOTEVO_POSTERIORS_TABLE.md` and `data/cis_regulatory/motevo_4loci_posteriors_summary.tsv`: Full 4-reference-species MotEvo per-motif posterior outputs (`330` merged site coordinates collapsed to `276` unique region-motif pairs; Element 2 `SREBF2` `0.376` in human/macaque vs. `0.000` in mouse/rat; `NFE2L2` `0.875`/`0.876`; `0` shared motifs at `>= 0.20` between `AP1S2_element1` and `AP1S2_ODC_445421`), generated via `scripts/cis_regulatory/run_motevo_4loci_mac.py`.


## Version 1.1.1 Fixes (Self-Contained Reproducibility Release)

- `scripts/composition/configure_paths.py`: Extended to walk the entire `scripts/` directory tree recursively (including `scripts/cis_regulatory/` and `scripts/methylation/`), remapping `/home/claude/cisbg/report/` (via `--cisbg-out`, default `<root>/data/cis_regulatory/background/`) and `/home/claude/annoj` (via `--annoj`, default `<root>/scripts/methylation`) in addition to `triage`, `adipose`, and `rs`, with expanded built-in positive controls and full-tree completeness verification.
- `data/structural/`: Bundled `1AM9.cif` (RCSB PDB, public domain), `P36956.fasta`, and `Q12772.fasta` (UniProt, CC-BY-4.0) so `scripts/structural/contacts_1am9.py` runs completely offline:
  ```bash
  python scripts/structural/contacts_1am9.py \
      --cif data/structural/1AM9.cif \
      --srebf1 data/structural/P36956.fasta \
      --srebf2 data/structural/Q12772.fasta
  ```
- Cleaned residual local scratch path prefixes from `data/cis_regulatory/steam_v1_track_lookup.tsv` (`bw/...`) and `data/cis_regulatory/background/mechanism_tests.json` (`data/composition/report_tables/sex_split_shares.csv`).


## Version 1.1.2 Updates (Manuscript rev14 Null Sync)

- `scripts/cis_regulatory/score_sre1_motifs.py`: Chunked the null-scoring loop (`--chunk`, default 2,000) while keeping a single `rng.choice` draw so results are bit-for-bit independent of chunk size and `--draws 100000 --seed 42` completes within ~1.1 to 1.5 GB RAM.
- `scripts/figures/make_ma0596_figure.py` and `figures/AP1S2_MA0596_SRE1_halfsite_analysis.png`: Synced to the converged 100,000-draw `seed = 42` Element 2 composition-matched null (`6.45` / `12.28` / `14.43` bits for MA0596.1; `-2.43` bits for MA0828.3), matching manuscript `rev14`.

## Version 1.1.3 Updates (Manuscript rev15 Nature / Communications Biology Figures)

- `scripts/figures/build_nature_figures.py`: Portable publication-figure builder (`--repo-root`, `--out-dir`, `--dpi`, default `600`) rendering unified lowercase-panel (`a` to `d`) Figures 1 to 3 in *Communications Biology* / *Nature* Portfolio style directly from bundled `source_data/` and `data/` tables with zero hardcoded paths.
- `figures/Figure1_nature_style.{png,pdf}`, `figures/Figure2_nature_style.{png,pdf}`, and `figures/Figure3_nature_style.{png,pdf}`: Publication-resolution 600-DPI raster PNGs and vector PDFs embedded in manuscript `rev15` (unified 4-panel Figure 3 `a` to `d`, synced to the converged 100,000-draw `seed = 42` Element 2 null).

## Version 1.1.4 Updates (Build Environment Pinning)

- `requirements.txt` and `environment.lock.json`: Pinned the exact Python `3.11.2` / `matplotlib==3.10.1` / FreeType `2.6.1` stack used to render the shipped 600-DPI figures.
- `README.md`: Added the `build_nature_figures.py` reproduction entry under **Reproducing Key Analyses** and documented that figure rebuilds reproduce content and layout while exact byte hashes depend on the `matplotlib` and font stack.

## Version 1.1.5 Updates (MotEvo Per-Motif Posterior Table)

- `data/cis_regulatory/MOTEVO_POSTERIORS_TABLE.md` and `data/cis_regulatory/motevo_4loci_posteriors_summary.tsv`: Replaced `MOTEVO_POSTERIORS_PLACEHOLDER.md` with the verified 4-reference-species MotEvo posterior tables (`hg38`, `rheMac10`, `mm10`, `rn7`; `330` merged sites at `post >= 0.05`; Element 2 `SREBF2` `0.376`/`0.376`/`0.000`/`0.000`; `NFE2L2` `0.875`/`0.875`/`0.876`/`0.876`; `0` shared motifs at `>= 0.20` between `AP1S2_element1` and `AP1S2_ODC_445421`).
- `scripts/cis_regulatory/run_motevo_4loci_mac.py`: Added the parallelized 4-reference MotEvo runner script used to generate the posterior tables.

## Version 1.1.6 Updates (MotEvo Summary Reconciliation)

- `data/cis_regulatory/MOTEVO_POSTERIORS_TABLE.md` and `scripts/cis_regulatory/run_motevo_4loci_mac.py`: Clarified that `330` counts merged site-coordinate records in `ap1s2_4loci_sites.tsv`, collapsed to `276` unique `(region, motif)` pairs in `motevo_4loci_posteriors_summary.tsv` (matching manuscript `rev18`).

## Version 1.1.7 Updates (Manuscript rev20 Provenance and Figure 3 Fixes)

- `scripts/figures/build_nature_figures.py` and `scripts/figures/build_rev13_prism.py`: Replaced the hardcoded `0.737` Element 2 turnover label with dynamic lookup from `data/cis_regulatory/xbg_empirical_summary.json` (`P = 0.355`), relabeled the Element 2 Figure 3c box from `Human ODC ATAC peak` to `STEAM-v1 ODC peak bin` (`chrX:16,024,659-16,024,758`), and added the `ODC_445421` specificity pair (`1.60 vs. 1.14`) in Figure 3a; re-rendered 600-DPI `Figure3_nature_style.{png,pdf}`.
- `scripts/cis_regulatory/compute_steam_specificity.py`: Added the normalization script reproducing `data/cis_regulatory/steam_v1_specificity.csv` from `steam_v1_track_lookup.tsv`.
- `scripts/cis_regulatory/compute_motevo_input_coverage.py`: Added the script reproducing and checksum-verifying `data/cis_regulatory/motevo_4species_input_coverage.csv` from `motevo_run2_4species_inputs.tar.gz`.

## Version 1.1.8 Updates (Manuscript rev26 SEA-AD Slot Composition)

- `data/expression/seaad_sigma_gamma_per_donor_v3matched.csv`: Filter-matched per-donor SEA-AD table (82 donors; `assay == "10x 3' v3"`, without the `is_primary_data` filter, as SEA-AD nuclei are flagged non-primary in Census) carrying AP1S1, AP1S2, AP1G1 and AP1G2 sums, nuclei counts, and `sigma1b_share` and `gamma1_share` for oligodendrocytes and OPCs separately. Source table for the rev26 gamma1 within-complex negative control.
- `data/expression/seaad_ap1_all_subunits_per_donor.csv`: The same 82 donors extended to all eight AP-1 subunits (AP1B1, AP1G1, AP1G2, AP1M1, AP1M2, AP1S1, AP1S2, AP1S3) in both cell types, with nuclei counts.
- `data/expression/seaad_ap1_slot_composition_82donors.csv`: The preceding table with derived within-position shares added: per-paralog sigma fractions and the AP1B1 fraction of all AP-1 for both cell types, plus `gamma1_share_odc` and `mu1b_share_odc`.
- `CITATION.cff`: `repository-code` set to `https://github.com/tkaniganti/ap1-sigma-glial-composition`. The `doi` field remains commented out: Zenodo does not support pre-reserving a DOI through its GitHub integration, so it is filled in the release following the first mint.
- `MANIFEST.sha256`: Regenerated.

### Superseded by v1.1.9

- v1.1.8 was not released. The SEA-AD reproduction script it lacked, and a correction to `seaad_ap1_slot_composition_82donors.csv`, are described under v1.1.9 below.

## Version 1.1.9 Updates (SEA-AD Reproduction Script)

- `scripts/composition/reproduce_seaad_ap1_composition.py`: Added. Regenerates the SEA-AD per-donor AP-1 slot composition from CZ CELLxGENE Census `2025-11-08` end to end: finds the four SEA-AD oligodendrocyte and OPC datasets by title (asserting that two match per cell type), restricts to `assay == "10x 3' v3"` without the `is_primary_data` filter, rebuilds the 82-donor cohort from `data/expression/seaad_odc_per_donor_results.csv`, runs the share estimator's positive controls at 1.0, 0.0 and 0.5, and asserts both published Mann-Whitney controls for aged normal against dementia (sigma1B `U = 776.0`, gamma1 `U = 767.0`). Verified on 2026-12-17: cohort nuclei 225,845 oligodendrocyte and 51,702 OPC; sigma1B share 0.7423 to 0.9070 (median paired difference +0.1595, 82 of 82 donors, `W = 0`); gamma1 share 0.9094 to 0.9068 (+0.0023, 44 of 82, `W = 1,566`). Each matches the manuscript.
- `data/expression/seaad_ap1_slot_composition_82donors.csv`: `gamma1_share_odc` corrected to AP1G1 / (AP1G1 + AP1G2), the quantity the manuscript reports, and `mu1_share_odc` renamed `mu1b_share_odc` because AP1M2 encodes mu-1B.
- `requirements.txt`: `cellxgene-census==1.18.0` added, with the versions under which the new script was verified.
- `MANIFEST.sha256`: Regenerated.

### Subunit naming and share column convention

Paralog names follow UniProt: AP1G1 is gamma-1 and AP1G2 is gamma-2; AP1M1 is mu-1A and AP1M2 is mu-1B; AP1S1, AP1S2 and AP1S3 are sigma-1A, sigma-1B and sigma-1C. Every share column therefore carries the paralog it is named for in its numerator:

- `sigma1b_share_*` = AP1S2 / (AP1S1 + AP1S2), the share the manuscript reports
- `gamma1_share_*` = AP1G1 / (AP1G1 + AP1G2), the share the manuscript reports
- `mu1b_share_*` = AP1M2 / (AP1M1 + AP1M2); no mu statistic is reported in the manuscript
- `<gene>_sigfrac_*` = that gene / (AP1S1 + AP1S2 + AP1S3), the three-way sigma composition, which is not the two-way sigma1B share
- `AP1B1_ap1frac_*` = AP1B1 / (all eight AP-1 subunits)
