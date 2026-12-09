#!/usr/bin/env bash
set -euo pipefail
cd "${1:-.}"
if [ -n "$(git status --porcelain -- analysis release references)" ]; then echo "tracked code is modified; run from a clean checkout" >&2; exit 1; fi
run() { echo "== $(date -u +%H:%M:%S) $*"; Rscript "$@"; }
run analysis/primary/test_utils.R
run analysis/primary/run_all.R
run analysis/hirisa/download.R
run analysis/hirisa/pilot.R
run analysis/hirisa/analysis.R
run analysis/hirisa/triangulation.R
run analysis/hirisa/preparation_download.R
run analysis/hirisa/preparation.R
run analysis/hirisa/batch_download.R design
run analysis/hirisa/batch_download.R
run analysis/hirisa/batch.R
run analysis/timecourse/manifest.R
run analysis/timecourse/download.R
run analysis/timecourse/annotation.R
run analysis/timecourse/test_gse226572.R
run analysis/timecourse/analysis.R
run analysis/timecourse/download_author_object.R
run analysis/timecourse/extract_author_metadata.R
run analysis/timecourse/map_author_labels.R
run analysis/timecourse/test_rds_stream.R
run analysis/timecourse/validation.R
run analysis/timecourse/crossing.R
run analysis/synthesis/eligible_genes.R
run analysis/synthesis/hallmark.R
run analysis/synthesis/baseline_harmonization.R
N=cache/collectri/collectri_human.tsv; [ -f "$N" ] || { mkdir -p cache/collectri; curl -fsSL "$(awk -F'\t' '$1=="url"{print $2}' analysis/synthesis/regulators_network.tsv)" -o "$N"; }
run analysis/synthesis/regulators.R
if [ ! -f cache/perez2022/perez2022_cM_NK_panel_counts.csv.gz ]; then
  PY="${PEREZ_PYTHON:-.venv-perez/bin/python}"
  if [ ! -x "$PY" ]; then python3.12 -m venv .venv-perez && .venv-perez/bin/pip install -q -r analysis/synthesis/sle_requirements.txt; PY=.venv-perez/bin/python; fi
  echo "== $(date -u +%H:%M:%S) $PY analysis/synthesis/sle_fetch.py"; "$PY" -I analysis/synthesis/sle_fetch.py
fi
run analysis/synthesis/sle_bound.R
python3 -I analysis/hcd/download.py
run analysis/synthesis/test_count_model.R
run analysis/hcd/dictionary.R
run analysis/synthesis/subtypes.R
E=cache/signalling/europepmc; [ -f "$E/supp.zip" ] || { mkdir -p "$E"; curl -fsSL "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13172048/supplementaryFiles" -o "$E/supp.zip"; unzip -oq "$E/supp.zip" -d "$E/supp"; }
shasum -a 256 -c analysis/synthesis/signalling_inputs.sha256
python3 -I analysis/synthesis/signalling.py
CM_NBOOT="${CM_NBOOT:-200}" CM_CORES="${CM_CORES:-6}" run analysis/synthesis/count_model.R
for s in decomposition hcd_specificity tables feasibility models bias_removed estimand_simulation estimator_reconciliation hcd_donor_distribution normalisation_sensitivity hcd_bootstrap_extra bootstrap_monte_carlo; do run "analysis/sbs2026/$s.R"; done
G=cache/gse181897
[ -f "$G/GSE181897_concat.4.raw.h5ad" ] || { mkdir -p "$G"; curl -fsSL "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE181nnn/GSE181897/suppl/GSE181897_concat.4.raw.h5ad.gz" -o "$G/GSE181897_concat.4.raw.h5ad.gz"; gunzip -k "$G/GSE181897_concat.4.raw.h5ad.gz"; }
well() { g=$((5513967 + $1)); f="$G/GSM${g}_well$1_raw_feature_bc_matrix.h5"; [ -s "$f" ] && return 0; for t in 1 2 3 4 5 6; do curl -fsSL -C - "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5513nnn/GSM${g}/suppl/$(basename "$f")" -o "$f.part" && mv -f "$f.part" "$f" && return 0; sleep $((t * t * 5)); done; return 1; }
export -f well; export G
seq 1 12 | xargs -P 3 -n 1 bash -c 'well "$0"'
for s in build_pseudobulks endpoints simulation ligands normalisation dose_time design_power gse181897_triage gse181897 gse181897_build gse181897_audit treatment_code_design_match hcd_cross_cytokine gse181897_citeseq_pools; do run "analysis/stimulated/$s.R"; done
run analysis/stimulated/test_gse181897.R
python3 -I analysis/stimulated/hcd_plate_download.py
for s in ceiling_test hcd_well_positions hcd_plate_model gse191317_potency gse191317_rank1 gate_rankings; do run "analysis/stimulated/$s.R"; done
R=cache/gse85176
[ -d "$R/rcc" ] || { mkdir -p "$R/raw" "$R/rcc"; curl -fsSL "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE85nnn/GSE85176/suppl/GSE85176_RAW.tar" -o "$R/raw/GSE85176_RAW.tar"; curl -fsSL "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE85nnn/GSE85176/matrix/GSE85176_series_matrix.txt.gz" -o "$R/raw/GSE85176_series_matrix.txt.gz"; tar -xf "$R/raw/GSE85176_RAW.tar" -C "$R/rcc"; }
for s in gse181897_partitions_build resting_structure measurement_validation measurement_simulation gse85176_replication; do run "analysis/stimulated/$s.R"; done
run analysis/stimulated/test_measurement.R
run analysis/stimulated/context_dependence.R
run analysis/stimulated/test_context.R
for s in covariance_architecture cellular_origin bulk_composition_audit; do run "analysis/stimulated/$s.R"; done
for t in test_e3_keys test_extensions test_closeout; do run "analysis/stimulated/$t.R"; done
run analysis/sbs2026/synthesis_verification.R
python3 -I analysis/sbs2026/key_results.py /dev/null
run analysis/figures/figures.R
run analysis/figures/test_figures.R
if grep -rlq -- "-dirty" results --include="*.csv" --include="*.tsv" --include="*.txt" 2>/dev/null && grep -rhoE "[0-9]{8}T[0-9]{6}Z-[0-9a-f]+-dirty" results | grep -q "$(git rev-parse --short HEAD)-dirty"; then echo "a run at HEAD was marked dirty" >&2; exit 1; fi
echo "== done $(git rev-parse --short HEAD)"
