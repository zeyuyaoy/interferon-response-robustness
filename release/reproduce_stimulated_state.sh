#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
run() { echo "== $(date -u +%H:%M:%S) $1"; Rscript "$1"; }
G=cache/gse181897
[ -f "$G/GSE181897_concat.4.raw.h5ad" ] || { mkdir -p "$G"; curl -fsSL "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE181nnn/GSE181897/suppl/GSE181897_concat.4.raw.h5ad.gz" -o "$G/GSE181897_concat.4.raw.h5ad.gz"; gunzip -k "$G/GSE181897_concat.4.raw.h5ad.gz"; }
well() { g=$((5513967 + $1)); f="$G/GSM${g}_well$1_raw_feature_bc_matrix.h5"; [ -s "$f" ] && return 0; for t in 1 2 3 4 5 6; do curl -fsSL -C - "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5513nnn/GSM${g}/suppl/$(basename "$f")" -o "$f.part" && mv -f "$f.part" "$f" && return 0; sleep $((t * t * 5)); done; return 1; }
export -f well; export G
seq 1 12 | xargs -P 3 -n 1 bash -c 'well "$0"'
for s in build_pseudobulks endpoints simulation ligands normalisation dose_time design_power gse181897_triage gse181897 gse181897_build gse181897_audit treatment_code_design_match hcd_cross_cytokine gse181897_citeseq_pools; do run "analysis/stimulated-state/$s.R"; done
run analysis/stimulated-state/tests/test_gse181897.R
R=cache/gse85176
[ -d "$R/rcc" ] || { mkdir -p "$R/raw" "$R/rcc"; curl -fsSL "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE85nnn/GSE85176/suppl/GSE85176_RAW.tar" -o "$R/raw/GSE85176_RAW.tar"; curl -fsSL "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE85nnn/GSE85176/matrix/GSE85176_series_matrix.txt.gz" -o "$R/raw/GSE85176_series_matrix.txt.gz"; tar -xf "$R/raw/GSE85176_RAW.tar" -C "$R/rcc"; }
for s in gse181897_partitions_build resting_structure measurement_validation measurement_simulation gse85176_replication; do run "analysis/stimulated-state/$s.R"; done
run analysis/stimulated-state/tests/test_measurement.R
for s in context_dependence; do run "analysis/stimulated-state/$s.R"; done
run analysis/stimulated-state/tests/test_context.R
for s in covariance_architecture cellular_origin bulk_composition_audit; do run "analysis/stimulated-state/$s.R"; done
for t in test_e3_keys test_extensions test_closeout; do run "analysis/stimulated-state/tests/$t.R"; done
run analysis/presentation/fig_publication.R
run analysis/presentation/test_publication.R
echo "== done $(git rev-parse --short HEAD)"
