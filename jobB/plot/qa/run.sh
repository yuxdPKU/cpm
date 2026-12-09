#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

# ./run.sh [histogram bins] [input list] [output] [max DCA] [weighted] [solver] [chunk records]
histogram_bins=${1:-120}
in_list=${2:-../../list/list_run79516_CPM_data_reco_FITacts_USEMMSfalse.txt}
outfile=${3:-root/CPM_voxel_qa_run79516_FITacts_USEMMSfalse.root}
max_dca=${4:-0.2}
weight=${5:-false}
fit=${6:-helix}
chunk=${7:-500000}

if [[ ! $histogram_bins =~ ^[0-9]+$ || ! $chunk =~ ^[0-9]+$ ]] ||
   (( 10#$histogram_bins < 10 || 10#$chunk < 1 )); then
  echo "Histogram bins must be >= 10 and chunk records must be positive integers." >&2
  exit 2
fi
histogram_bins=$((10#$histogram_bins))
chunk=$((10#$chunk))
if [[ ! $max_dca =~ ^([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][-+]?[0-9]+)?$ ||
      ! $weight =~ ^(true|false)$ || ! $fit =~ ^(helix|line)$ ]]; then
  echo "Invalid DCA, weight (true/false), or solver (helix/line)." >&2
  exit 2
fi
if [[ ! -r $in_list ]]; then
  echo "Cannot read input list: $in_list" >&2
  exit 2
fi

# Initialize explicitly: Condor does not inherit the interactive shell setup.
set +u
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
set -u
command -v root >/dev/null
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

printf 'Run prepare: bins=%s, chunk records=%s; one geometry example per accepted voxel; no RSS/time cutoff\n' \
  "$histogram_bins" "$chunk"
exec python3 ./run_cpm_qa_job.py "$histogram_bins" "$in_list" "$outfile" "$max_dca" "$weight" "$fit" "$chunk"
