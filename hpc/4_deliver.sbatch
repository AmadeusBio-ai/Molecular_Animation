#!/usr/bin/env bash
#SBATCH --job-name=molanim-deliver
#SBATCH --partition=regular
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --error=logs/%x-%j.err
#SBATCH --output=logs/%x-%j.out
# Make the films again from finished frames, without a GPU: MP4, WebM and posters in delivery/<shot>/. 3_render.sbatch
# already does this at its end, so this is for a failed or repeated delivery. Takes come from shots.json.
# Submit from the repo root:
#   sbatch hpc/4_deliver.sbatch
SHOT="${SHOT:-atom}"
set -euo pipefail
source "$SLURM_SUBMIT_DIR/hpc/config.sh"
if [ -n "$MODULES" ]; then module load $MODULES; fi
CT="$(command -v apptainer || command -v singularity)"
"$CT" exec -B "$REPO_DIR" --pwd "$REPO_DIR" "$SIF" python3 pipeline.py deliver "$SHOT"
