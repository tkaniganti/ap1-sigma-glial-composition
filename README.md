# Divergent AP-1 Sigma Subunit Composition in Primate and Rodent Oligodendrocytes

Analysis code, intermediate regulatory tables, and figure source data supporting the computational study **"Divergent AP-1 sigma subunit composition in primate and rodent oligodendrocytes"** (Tarun Kaniganti, Columbia University Irving Medical Center).

## Repository Structure

```text
ap1_sigma_glial_composition_v1.1.15/
├── README.md
├── CITATION.cff
├── .zenodo.json
├── LICENSE
├── .gitignore
├── requirements.txt
├── environment.lock.json
├── MANIFEST.sha256
├── scripts/
│   ├── composition/                         # Cross-species share pipelines, donor-level statistics, and control verification (39 files)
│   ├── methylation/
│   │   ├── run1_pseudobulk_mcg_3d.py        # Quantitative pseudobulk mCG and mCH across GSE215353 (human) and GSE132489 (mouse)
│   │   ├── annoj_fetch.py                   # Salk Anno-J methylation browser track fetcher (hg38 and mm10)
│   │   ├── mouse_dmr.py                     # Mouse DMR_202 query with 0-based-to-1-based ModelsTrack coordinate fix
│   │   └── ap1s1_postpromoter_patch.py      # Patch notes for excluding AP1S1 promoter CpG-island spillover
│   ├── cis_regulatory/
│   │   ├── run2_motevo_repositioning.py     # MotEvo paired motif-repositioning and branch-loss pipeline at AP1S2
│   │   ├── run_4ref_and_merge.py            # 4-species reference runner (hg38, rheMac10, mm10, rn7) and posterior merger
│   │   ├── run_xbg_motevo.py                # Parallelized X-linked background null MotEvo runner
│   │   ├── run3_steam_v1_ap1s2_lookup.py    # STEAM-v1 enhancer specificity lookup and UCSC repeat screen
│   │   └── score_sre1_motifs.py             # Element 2 MA0596 SRE-1 motif scoring and element-length null
│   ├── figures/
│   │   ├── build_nature_figures.py          # Publication Figures 1 to 3 (SigCurve styling, 600-DPI PNG and vector PDF)
│   │   ├── make_ma0596_figure.py            # Supplementary MA0596 SRE-1 half-site figure generator
│   │   └── build_rev13_prism.py             # Historical rev13 Prism-style figure script record
│   └── structural/
│       └── contacts_1am9.py                 # AP-1 core complex (PDB 1AM9) subunit interface contact audit
├── data/
│   ├── composition/                         # Individual- and unit-level share tables, paired OPC-to-ODC tables, FILE_MANIFEST.csv (80 files)
│   ├── expression/                          # CZ CELLxGENE Census, SEA-AD, purified bulk FPKM, suspension/region tables, positive controls
│   ├── bulk_controls/                       # Purified whole-cell bulk RNA-seq control table
│   ├── cis_regulatory/                      # STEAM-v1 scores, DMR cores, UCSC multiz slices, MotEvo 4-species inputs, X-linked null outputs
│   ├── proteomics/                          # PRIDE untargeted proteome checks and AP1G2 peptide uniqueness tables
│   └── structural/                          # PDB 1AM9 AP-1 core structural contact tables
├── figures/                                 # Publication Figures 1 to 3 and MA0596 SRE-1 analysis (PNG and vector PDF, 8 files)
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
4. **Publication figures (Figures 1 to 3):**
   `python3 scripts/figures/build_nature_figures.py --dpi 600` regenerates the 600-DPI PNG and vector PDF versions of Figures 1 to 3 (`figures/Figure1_nature_style.*` through `Figure3_nature_style.*`) directly from `source_data/` and `data/`. Rebuilding reproduces all plotted values, statistics, and panel layout, though output files are not expected to be byte-identical to `MANIFEST.sha256` across different `matplotlib` or FreeType font builds because glyph rasterization and `FancyBboxPatch` annotation-box padding vary slightly by version (exact build versions are pinned in `requirements.txt` and `environment.lock.json`).
5. **Individual-level statistics and the Figure 3d null (run before the figure script):**
   `python3 scripts/composition/donor_level_stats.py` collapses the units of `master_shares.csv` to one value per individual and writes the `donor_level_*` and `individual_level_*` tables in `data/composition/report_tables/`. `python3 scripts/cis_regulatory/score_sre1_motifs.py --human-fa AP1S2_element2.fa --draws 100000 --extra-null-window 750 --null-summary-out data/cis_regulatory/sre1_ma0596_null_summary.csv` writes the null (`AP1S2_element2.fa` ships inside `data/cis_regulatory/motevo_run2_4species_inputs.tar.gz`). `build_nature_figures.py` and `make_ma0596_figure.py` read these tables.

> **Path note:** Several scripts were originally executed on local macOS/HPC workspaces and accept CLI path arguments (or define top-level input/output directory constants). Inspect `--help` or the configuration block at the top of each script before running on a new filesystem.

## Public Data Sources

- **Single-cell atlases:** CZ CELLxGENE Census (release `2025-11-08`) and Seattle Alzheimer's Disease Brain Cell Atlas (SEA-AD).
- **Purified whole-cell RNA-seq:** GEO `GSE73721` (human) and `GSE52564` (mouse).
- **Methylation & chromatin:** GEO `GSE215353` (human), `GSE132489` (mouse), Salk Brainome Anno-J, Zemke et al. (2023) ATAC-seq, and Qiu et al. (2026) STEAM-v1.
- **Comparative genomics:** UCSC `multiz100way` alignments on `hg38`.
- **Proteomics:** UniProt reference proteomes and PRIDE `PXD048771` and `PXD071075`.

## GitHub and Zenodo Deposit Workflow

1. Create a public GitHub repository (for example, `ap1-sigma-glial-composition`) and push the extracted contents of this archive to `main`.
2. Connect the repository to Zenodo (`https://zenodo.org/account/settings/github/`).
3. Create a GitHub Release tagged `v1.1.13`. Zenodo will read `.zenodo.json` automatically, archive the snapshot, and mint a permanent DOI.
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

- `scripts/figures/build_nature_figures.py` and `scripts/figures/build_rev13_prism.py`: Replaced the hardcoded `0.737` Element 2 turnover label with dynamic lookup from `data/cis_regulatory/xbg_empirical_summary.json` (`P = 0.737` after the v1.1.12 tie-rounding fix), relabeled the Element 2 Figure 3c box from `Human ODC ATAC peak` to `STEAM-v1 ODC peak bin` (`chrX:16,024,659-16,024,758`), and added the `ODC_445421` specificity pair (`1.60 vs. 1.14`) in Figure 3a; re-rendered 600-DPI `Figure3_nature_style.{png,pdf}`.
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

## Version 1.1.10 Updates (Release Hygiene)

Two lines in `scripts/figures/make_ma0596_figure.py` carried artefacts of the environment the
script was developed in, and neither belonged in a public release. No analysis, data file or
reported value changes in this version.

- The script sent its JASPAR request with a `User-Agent` string imitating a Google crawler. It
  now identifies itself honestly as `make_ma0596_figure/1.0`, matching the convention already
  used by `scripts/cis_regulatory/run3_steam_v1_ap1s2_lookup.py`.
- The output directory was a hard-coded sandbox path. It now defaults to `figures/` inside this
  bundle and accepts `--out-dir`, matching `scripts/figures/build_nature_figures.py`.
- `MANIFEST.sha256`: Regenerated.

### Also fixed in 1.1.10

`scripts/figures/build_rev13_prism.py` carried four absolute paths from the machine it was
written on, pointing at a sandbox working directory. One of them pointed outside the bundle at
`xbg_per_region_rates.csv`, which ships here as `data/cis_regulatory/xbg_per_region_rates.csv`,
so the script could not run as distributed. All four are now resolved relative to the bundle and
overridable: `--out-dir`, `--xbg-csv`, `--rev12`, `--rev13`. The manuscript `.docx` is not part of
this deposit, so with no `--rev12` the script rebuilds the two figures and stops there.

`scripts/composition/configure_paths.py` rewrote and checked only `/home/claude/` prefixes, so it
reported success while those four paths survived untouched. Its completeness check now scans
`/working_dir/` as well.


## Version 1.1.11 Updates (Individual-Level Statistics and Element-Length Null)

### The problem this release corrects

A row of `data/composition/report_tables/master_shares.csv` is a unit: one donor in one dataset
and one region. For mouse, rat, macaque and zebrafish every unit is a different animal or pool.
For human the same four donors (`H18.30.001`, `H18.30.002`, `H19.30.001`, `H19.30.002`) recur
across the Jorstad MTG and Siletti datasets and across regions, so the 13 human oligodendrocyte
rows are 13 units from 4 donors. Releases up to v1.1.10 labelled those units as donors in Figure 1a
(`n = 13`), in `data/composition/expected_values.csv` (`n=13 donors`), in the workbook README
and in row 12B of its `Statistics` sheet (`12 donors`), and the tests printed on Figures 1a and 2b
treated the units as independent. Every conclusion holds with one value per individual; the
values are below.

### Added

- `scripts/composition/donor_level_stats.py`: collapses every species to one value per individual
  (the median of that individual's units) and recomputes the tests behind Figures 1a, 1b and 2b.
  Nine controls run on every execution and the script exits non-zero if any fails: exact
  Mann-Whitney on planted complete separation and on an interleaved zero case, exact Wilcoxon on
  seven positive pairs and on a symmetric zero case, Benjamini-Hochberg on a known vector and on a
  zero case, the collapse on a planted table and on a zero case, and reproduction of the unit-level
  Kruskal-Wallis `H` in `figure_stats.json`.
- `data/composition/report_tables/donor_level_F1a_values.csv`, `donor_level_F1a_pairwise.csv`,
  `individual_level_paired_opc_oligo.csv`, `individual_level_paired_summary.csv`,
  `donor_level_by_class.csv`, `donor_level_stats.json`, `controls_donor_level.json`: its outputs.
- `data/cis_regulatory/sre1_ma0596_null_summary.csv`: the MA0596.1 composition-matched null at
  the element's length (1,001 bp, `reported = 1`) and at 750 bp, written by
  `score_sre1_motifs.py --null-summary-out`.

### Changed

- `scripts/figures/build_nature_figures.py` and `figures/Figure1_nature_style.*`,
  `Figure2_nature_style.*`, `Figure3_nature_style.*`: the statistics on Figures 1a, 1b, 2b and 3d
  are read from the tables above. In earlier releases they were typed into the script.
  - **Figure 1a.** Boxes, filled points and tests use one value per individual; the 13 human
    units are drawn behind them as open circles. Human median 0.8638 over 4 donors
    (0.8418 over 13 units). Kruskal-Wallis across 61 individuals: `H = 38.74`,
    `p = 7.87e-8`. Human against mouse, exact Mann-Whitney: `U = 56`, `p = 6.54e-4`,
    Benjamini-Hochberg `q = 1.09e-3` across the 10 species pairs. The values printed before
    (`H = 51.75`, `q = 5.63e-5`) were unit-level with an asymptotic p; they remain in `figure_stats.json`.
  - **Figure 1b.** Primates now use all 15 paired units in `master_shares.csv`, from 7
    individuals (4 human donors and 3 macaques): 7 of 7 go up, per-individual medians
    0.6638 to 0.8678 (median change +0.2040), exact Wilcoxon `p = 0.0156`, the
    smallest value seven pairs can return. Earlier releases plotted 12 primate units read from the
    workbook's `Fig2` sheet, which leaves out the three human Jorstad MTG units. Human alone:
    4 of 4 donors up (12 units), which cannot reach `p < 0.125`. Mouse M1 (12 of 12
    down, `p = 4.88e-4`) and rat amygdala (13 of 19 up, `p = 2.84e-3`) are one unit
    per animal and do not change.
  - **Figure 1c.** Label only: the 39 normal donors aged 80 or over are marked as a subset of the
    42 normal donors, which the script now asserts.
  - **Figure 2b.** One value per human donor against one per rodent animal, exact two-sided
    Mann-Whitney, Benjamini-Hochberg across the 12 classes with human and rodent data. The control
    box now says the GSE73721 comparison is in astrocytes, as its source table's columns do.

    | Class | Human units | Human donors | Rodent animals | Gap | AUC | Exact p | BH q | Unit-level gap | Unit-level BH q |
    |---|---|---|---|---|---|---|---|---|---|
    | Astrocyte | 13 | 4 | 48 | +0.655 | 1.00 | 7.39e-6 | 4.43e-5 | +0.660 | 2.46e-7 |
    | Oligodendrocyte | 13 | 4 | 50 | +0.579 | 1.00 | 6.32e-6 | 4.43e-5 | +0.557 | 2.46e-7 |
    | Microglia | 8 | 3 | 20 | +0.526 | 1.00 | 1.13e-3 | 2.71e-3 | +0.526 | 1.46e-4 |
    | OPC | 12 | 4 | 33 | +0.406 | 1.00 | 3.03e-5 | 1.21e-4 | +0.362 | 1.60e-6 |
    | PVALB interneuron | 5 | 5 | 5 | +0.331 | 1.00 | 7.94e-3 | 1.59e-2 | +0.331 | 1.59e-2 |
    | SST interneuron | 5 | 5 | 21 | +0.256 | 0.99 | 6.08e-5 | 1.82e-4 | +0.256 | 1.46e-4 |

    The six classes not on the figure: L5 extratelencephalic projecting glutamatergic cortical neuron (5 vs 2, gap +0.447, p = 0.0952), lamp5 GABAergic interneuron (5 vs 2, gap +0.347, p = 0.0952), endothelial cell (1 vs 16, gap +0.149, p = 0.118), sncg GABAergic interneuron (3 vs 2, gap +0.382, p = 0.2), VIP GABAergic interneuron (5 vs 2, gap -0.015, p = 0.381), L6b glutamatergic cortical neuron (5 vs 1, gap +0.008, p = 1).
  - **Figure 3d.** The null draws windows of the element's own length. At 1,001 bp: median
    7.12, 95th 12.80, 99th 14.68 bits (750 bp, as reported before: 6.45, 12.28, 14.43).
    Human AP1S2 Element 2 at 14.89 bits is above the 99th percentile under both; the fraction of
    null windows at or above it is 0.00824 at 1,001 bp and 0.00638 at 750 bp. Mouse Cyp51 at
    13.15 bits is above the 95th percentile under both.
- `scripts/cis_regulatory/score_sre1_motifs.py`: `--sre1-null-window` now defaults to the length
  of the human interval; `--extra-null-window` and `--null-summary-out` added; a zero-case control
  on the null added (a uniform matrix gives 0 bits in every window).
- `scripts/figures/make_ma0596_figure.py` and `figures/AP1S2_MA0596_SRE1_halfsite_analysis.*`:
  the null values are read from `sre1_ma0596_null_summary.csv`. `--offline` uses the embedded copy
  of MA0596.1 and makes no JASPAR request; the live path now asserts that the fetched matrix
  equals the embedded one. The shipped figure was built with `--offline`.
- `scripts/composition/build_workbook.py` and `source_data/figure_source_data_and_statistics.xlsx`:
  sheets `MS_Fig1a`, `MS_Fig1b`, `MS_Fig2b` and `MS_Fig3d_null` added; individual-level rows added
  to `Statistics` (figure labels `MS 1a`, `MS 1b`, `MS 2b`, `MS 3d`); row 12B relabelled
  `12 units from 4 donors`; the unit-level 1A rows marked as unit level; "per donor" replaced by
  "per unit" where human units recur. Before these edits the script reproduced the v1.1.10
  workbook cell for cell.
- `data/composition/expected_values.csv`: the human oligodendrocyte row reads
  `n=13 units from 4 donors`, the two human-minus-mouse gap rows name their units, and seven rows
  were added for the individual-level values and the 1,001-bp null.
- `data/composition/FILE_MANIFEST.csv`: every row brought to the current files. Seven of its
  hashes were already out of date in v1.1.10 (`scripts/verify_controls.py`,
  `expected_controls.json`, `depgraph.json`, `scripts/run_all.sh`,
  `figure_source_data_and_statistics.xlsx`, `scripts/configure_paths.py`, `requirements.txt`),
  as were both directory counts. Eight rows were added for the new files.
- `CITATION.cff`, `.zenodo.json`: version 1.1.11. `MANIFEST.sha256`: regenerated.

### Not changed

- The unit-level tables (`figure_stats.json`, `stats_F1.csv`, `stats_F2.csv`, `stats_F3.csv`,
  `stats_F5.csv`, `figure12_stats.json`) are kept as they were. Their human rows are units.
- `scripts/figures/build_rev13_prism.py` is kept as a historical script record; the superseded
  `figures/fig2_prism_rev13.png` and `figures/fig3_prism_rev13.png` renderings were removed
  prior to tagging because `Figure*_nature_style.{png,pdf}` (rebased with SigCurve styling)
  supersede them.
- The whole-cell OPC-to-oligodendrocyte replication described in manuscript rev26 has no source
  table or script in this deposit.

### Build environment for this release

Figures 1 to 3, the MA0596 figure, the workbook and the new tables were regenerated under Python
3.13.18, matplotlib 3.11.2, FreeType 2.14.3, numpy 2.5.3, pandas 3.0.5 and scipy 1.18.1, not the
stack pinned in `requirements.txt`. `environment.lock.json` records both. Panels that this
release does not touch may differ from the v1.1.10 renderings in glyph rasterization.

## Version 1.1.12 Fix (Float-Rounding Tie-Drop in MotEvo Background Summary)

- `scripts/cis_regulatory/run_xbg_motevo.py`: Rounded foreground `rate` in `summarize_against_fg` to 4 decimal places (`round(n_lost / (rlen / 1000.0), 4)`) to match the 4-decimal background rates stored in `xbg_per_region_rates.csv`, fixing a floating-point tie-drop (`0.999 >= 0.999000999...`) that excluded 29 tied distal 1-kb windows at Element 2.
- `data/cis_regulatory/xbg_empirical_summary.json`: Recomputed with fixed tie handling (`distal_1kb.AP1S2_element2.thr_35`: `0.7368`, 56/76; `all.AP1S2_element2.thr_35`: `0.6125`, 196/320).
- `figures/Figure3_nature_style.{png,pdf}`: Re-rendered with `Elem. 2 SREBF2 P = 0.737`.
- `CITATION.cff`, `.zenodo.json`, `MANIFEST.sha256`: Updated to `v1.1.12`.


## Version 1.1.13 Updates (Manuscript rev32 & Major Revision Audit)

- **Title updated** to *"Divergent AP-1 sigma subunit composition in primate and rodent oligodendrocytes"*, focusing the primary claim on primate-versus-rodent oligodendrocytes and removing the omnibus three-clade Kruskal-Wallis statistic from Figure 1a.
- **Uniform `>= 100` mature oligodendrocyte floor and feature-presence QC**: Applied uniformly across all primary and replication cohorts, and identically to both donor medians and pooled sums.
- `data/expression/census_nonseaad_nuclear_reference.csv`: Cleaned of two feature-absent datasets (`d3cb449b` 96/96 zero `AP1S2` units; `94c41723` 2/2 zero `AP1S2` units; archived separately in `census_nonseaad_nuclear_reference_excluded_feature_absent.csv`) and annotated with tissue labels (`1,982` units across `134` datasets; cell-level `is_primary_data == True` filter applied across 129 fully primary and 5 mixed datasets).
- `data/expression/mouse_census_10x_nuclear_odc.csv`: Added all `42` mouse `10x` nuclear oligodendrocyte units across `6` `is_primary_data == True` datasets (`31` cortical units across `3` datasets, median `0.3269`, range `0.1538-0.4493`, zero overlap with `1,676` cortical human units, median `0.9201`, minimum `0.5759`).
- `data/expression/yao2021_mouse_M1_nuclear_decomposition.csv` & `mouse_M1_ap1s_by_suspension_dataset.csv`: Decomposed the `35081d47` mixed-chemistry nuclear artifact (`0.6823`) into pure `10X_nuclei_v3_Broad` (`a9affc92`, `12` donors, `20,377` nuclei, `0.3430`), `10X_nuclei_v3_AIBS` (`50d79de5`, `1` donor, `143` nuclei, `0.1538`), and `SMARTer_nuclei_MOp` (`1304e107`, `4` donors, `99` non-UMI nuclei, `0.8765`). Annotated the legacy unfiltered `oligodendrocyte/nucleus` row in `mouse_M1_ap1s_by_suspension.csv` (`2 x 20,619 + 1,316 = 42,554` nuclei, `0.6759`) with `chemistry_and_qc_note` and added a clean `nucleus_10xv3_Broad_a9affc92` row (`20,377` nuclei, `12` donors, `0.3430`).
- `data/expression/point8_marker_matched_odc.csv`: Added floor-consistent (`>= 100` nuclei/donor) marker-matched late oligodendrocyte gates (`All ODC`, `OPALIN+`, `KLK6+`, `OPALIN+ or KLK6+`, `MOG+`) across Human M1 (`5bdc423a`), Mouse M1 (`a9affc92`), and Mouse M2 (`1229ecc2`), with Mouse M2 `KLK6+` marked not evaluable (`n = 1`).
- `data/expression/sex_stratified_odc_summary.csv`, `threeway_ap1s3_and_per_ap1b1_summary.csv`, and `census_dataset_primary_audit.csv`: Added sex-stratified and male-only XCI controls (Human `n = 32` vs. Mouse `n = 6`, `U = 192.0`, exact `p = 7.24e-7`), three-way `AP1S3` and per-`AP1B1` stoichiometry summaries, and per-dataset `is_primary_data` audit records.
- `data/composition/report_tables/stats_F3.csv`: Standardized region-matched human-versus-rat amygdala exact permutation `p = 0.001299` (`2 / C(22,3)`) uniformly across oligodendrocytes, astrocytes, and OPCs (`U = 57.0`).
- `figures/` & `scripts/figures/build_figure3_rev32.py`: Updated `Figure1_nature_style.{png,pdf}`, introduced new 4-panel `Figure3_nature_style.{png,pdf}` (multi-dataset breadth, marker-matched late ODCs, sex/XCI control, three-way `AP1S3`/per-`AP1B1`), and demoted the Element 2 cis-regulatory figure to `Supplementary_Figure1_Element2.{png,pdf}`.
- `CITATION.cff`, `.zenodo.json`, `MANIFEST.sha256`: Updated to `v1.1.13`.


## Version 1.1.15 Updates

- `scripts/composition/build_threeway_summary.py`: **new**. Regenerates
  `data/expression/threeway_ap1s3_and_per_ap1b1_summary.csv`, which previously had no
  generating script in the repository. Carries five estimator controls (known-answer,
  zero case, and one per floor) that must pass before the table is written.
- `data/expression/threeway_ap1s3_and_per_ap1b1_summary.csv`: regenerated. Pooled columns
  now apply the uniform cohort floor (>=100 mature oligodendrocytes and >=20 summed
  AP1S1+AP1S2 counts per donor) to every cohort. Per-AP1B1 median columns additionally
  apply the >=20 AP1B1 reference floor of `scripts/composition/stoich_ratio.py`, so the
  medians and the pooled sums are computed over deliberately different donor sets, which
  the script documents. Previously blank Macaque MTG and Mouse M2 cells are now filled.
- `scripts/figures/build_figure3_rev32.py`: panel d no longer carries hardcoded cohort
  values. It reads `n_donors`, `pooled_3way_s1b`, `pooled_ap1s3_share` and both per-AP1B1
  medians from `data/expression/threeway_ap1s3_and_per_ap1b1_summary.csv` (already loaded
  in the script) and raises if a cohort does not match exactly one row, so the figure
  cannot drift from the table. `figures/Figure3_nature_style.png` and `.pdf` regenerated.
- Figure legends and keys: every legend and annotation key drawn inside a panel is now
  frameless. `build_figure3_rev32.py` panel a drops the shaded non-overlap band and its
  italic callout (the two dotted reference lines remain, and the zero-overlap result is
  stated in the figure caption); panel b's legend moves below the axes, clear of the
  OPALIN+/KLK6+ points. `build_nature_figures.py` unboxes the Figure 1b statistics key
  and the Figure 2b within-study control key; `make_ma0596_figure.py` unboxes its
  within-pair delta callout. All four figures regenerated.
- `build_nature_figures.py` no longer writes `figures/Figure3_nature_style.png`. That script
  builds Figure 1, Figure 2 and a superseded SRE-1 half-site panel, which now has a filename
  of its own, `Figure_SRE1_halfsite_superseded.png`. Previously both it and
  `build_figure3_rev32.py` wrote the same path with different figures, so running them in the
  wrong order silently replaced manuscript Figure 3 with the half-site panel.
  `build_figure3_rev32.py` is now the only writer of `figures/Figure3_nature_style.png`.
- `make_ma0596_figure.py`: the within-pair delta callout carries a borderless white halo so the
  dotted 95th-percentile reference line no longer runs through its text.
- `scripts/verify_manuscript_claims.py`: **new**. Recomputes every reported statistic from
  the archived donor-level tables and asserts exact agreement with the manuscript at the
  precision printed, writing `data/verification/manuscript_claim_provenance.csv` with
  (claim, printed value, recomputed value, source file, filter rule) for each. Provenance
  is emitted where each number is computed; it is not reconstructed afterwards by matching
  printed values against the archive, which across ~227,000 numeric cells attributes values
  to unrelated files by coincidence. Covers 49 reported values, the Fig 2a
  dotted-line bounds included. Carries five estimator controls, including a zero case
  and one per floor, and exits non-zero on any disagreement. Verified to fail on a planted
  wrong value and on a tampered source cell.
- `CITATION.cff`, `.zenodo.json`, `MANIFEST.sha256`, `data/composition/FILE_MANIFEST.csv`:
  updated to `v1.1.15`.

## Version 1.1.14 Updates (Manuscript rev33 & Round 2 Minor Revision)

- **Dropped zebrafish outgroup**: Narrowed the cross-species dataset to four mammalian species (human, rhesus macaque, mouse, rat) and updated `figures/Figure1_nature_style.{png,pdf}` accordingly, because zebrafish `results_zebrafish_two_copies.csv` shows lineage-broad σ1B dominance across neural, mesenchymal, mesodermal, and germ lineages (0.775–0.926) against epithelial/excretory lineages (0.009–0.161) and lacks the mammalian glial-versus-neuronal contrast.
- **Mouse sequencing depth (`data/expression/mouse_census_10x_nuclear_odc.csv`)**: Added `total_raw_sum` and `umi_per_nucleus` across all 42 primary 10x nuclear mouse oligodendrocyte units from CZ CELLxGENE Census `2025-11-08` (mouse cortex median `3,270.7` UMI/nucleus, range `1,975.8–4,754.4`), enabling a direct depth-matched cortical contrast against human (`n = 594` human cortical units in the exact mouse depth band: median `0.9089`, minimum `0.6250`, zero overlap).
- **Combined `>= 100` nuclei and `>= 20` summed σ count floor**: Applied to `figures/Figure3_nature_style.{png,pdf}` and cortical range reporting, dropping the single low-count AIBS mouse unit (`35081d47`, donor `427311`, `tot = 13`, `0.1538`) and tightening the mouse cortical range to `0.2159–0.4493` (`n = 30`, median `0.3274`).
- `CITATION.cff`, `.zenodo.json`, `MANIFEST.sha256`: Updated to `v1.1.14`.
