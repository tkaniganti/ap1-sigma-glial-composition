#!/usr/bin/env bash
# Run the pipeline in dependency order.
#
# Generated from the read/write graph of the scripts themselves (depgraph.json),
# not from the prose in HANDOVER.md. Scripts within one STEP have no dependency
# on each other and may be run in parallel; steps must run in order.
#
# Run from <root>, after configure_paths.py. Exploratory scripts that feed
# nothing, and the superseded make_figure4_v2.py, are excluded; see HANDOVER #5.
set -euo pipefail
cd "$(dirname "$0")/.."   # <root>
mkdir -p report/figs report/statement

echo "=== STEP 1"
python scripts/amygdala_match.py
python scripts/macaque_m1_replicate.py
python scripts/mouse_m2_replicate.py
python scripts/rat2_gating.py
python scripts/rat_run.py
python scripts/region_test.py
python scripts/sigma_share.py
python scripts/stoich_mouse_m2.py
python scripts/stoich_ratio.py
python scripts/vip_pvalb_cdk5.py
python scripts/x_background_fetch.py   # network: Ensembl REST
python scripts/zebrafish_recompute.py
python scripts/zebrahub_run.py

echo "=== STEP 2"
python scripts/autosomal_control.py
python scripts/build_master.py
python scripts/make_figure10.py
python scripts/stoich_analyze.py
python scripts/x_background_test.py

echo "=== STEP 3"
python scripts/adipose_sigma.py
python scripts/make_figure11.py
python scripts/make_figure4_v3.py
python scripts/make_figures.py
python scripts/make_figures_new.py
python scripts/phenotype_composition_map.py

echo "=== STEP 4"
python scripts/make_figure12.py
python scripts/make_figure13.py

echo "=== STEP 5"
python scripts/build_workbook.py
python scripts/make_statement_figures.py

echo "=== controls"
python scripts/verify_controls.py .
python scripts/verify_controls.py report
echo "=== done"
