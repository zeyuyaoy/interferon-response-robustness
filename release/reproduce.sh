#!/usr/bin/env bash
set -euo pipefail
cd "${1:-.}"
if [ -n "$(git status --porcelain -- analysis release references)" ]; then echo "tracked code is modified; run from a clean checkout" >&2; exit 1; fi
run() { echo "== $(date -u +%H:%M:%S) $*"; Rscript "$@"; }
run analysis/primary-contrast/tests/test_utils.R
run analysis/primary-contrast/run_all.R
run analysis/hirisa/download.R
run analysis/hirisa/pilot.R
run analysis/hirisa/analysis.R
run analysis/hirisa/triangulation/triangulation.R
run analysis/hirisa/preparation/download.R
run analysis/hirisa/preparation/preparation.R
run analysis/hirisa/batch/download.R design
run analysis/hirisa/batch/download.R
run analysis/hirisa/batch/batch.R
run analysis/time-course/manifest.R
run analysis/time-course/download.R
run analysis/time-course/annotation.R
run analysis/time-course/tests/test_gse226572.R
run analysis/time-course/analysis.R
run analysis/time-course/annotation-validation/download_author_object.R
run analysis/time-course/annotation-validation/extract_author_metadata.R
run analysis/time-course/annotation-validation/map_author_labels.R
run analysis/time-course/annotation-validation/test_rds_stream.R
run analysis/time-course/annotation-validation/annotation_validation.R
run analysis/time-course/crossing/crossing.R
run analysis/hallmark/eligible_genes.R
run analysis/hallmark/hallmark.R
run analysis/synthesis/baseline_harmonization.R
N=cache/collectri/collectri_human.tsv; [ -f "$N" ] || { mkdir -p cache/collectri; curl -fsSL "$(awk -F'\t' '$1=="url"{print $2}' analysis/synthesis/regulators/network_source.tsv)" -o "$N"; }
run analysis/synthesis/regulators/regulators.R
PY="${PEREZ_PYTHON:-.venv-perez/bin/python}"
if [ ! -x "$PY" ]; then python3.12 -m venv .venv-perez && .venv-perez/bin/pip install -q -r analysis/synthesis/sle-bound/requirements.txt; PY=.venv-perez/bin/python; fi
echo "== $(date -u +%H:%M:%S) $PY analysis/synthesis/sle-bound/fetch.py"; "$PY" -I analysis/synthesis/sle-bound/fetch.py
run analysis/synthesis/sle-bound/sle_bound.R
python3 -I analysis/cytokine-dictionary/download.py
run analysis/count-model/tests/test_synthetic.R
run analysis/cytokine-dictionary/analysis.R
run analysis/subtypes/subtype.R
E=cache/signalling/europepmc; [ -f "$E/supp.zip" ] || { mkdir -p "$E"; curl -fsSL "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13172048/supplementaryFiles" -o "$E/supp.zip"; unzip -oq "$E/supp.zip" -d "$E/supp"; }
shasum -a 256 -c analysis/signalling/inputs.sha256
python3 -I analysis/signalling/extract.py
CM_NBOOT="${CM_NBOOT:-200}" CM_CORES="${CM_CORES:-6}" run analysis/count-model/count_model.R
if grep -rlq -- "-dirty" results --include="*.csv" --include="*.tsv" --include="*.txt" 2>/dev/null && grep -rhoE "[0-9]{8}T[0-9]{6}Z-[0-9a-f]+-dirty" results | grep -q "$(git rev-parse --short HEAD)-dirty"; then echo "a run at HEAD was marked dirty" >&2; exit 1; fi
echo "== done $(git rev-parse --short HEAD)"
