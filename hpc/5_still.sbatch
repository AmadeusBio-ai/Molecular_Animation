#!/usr/bin/env bash
#SBATCH --job-name=molanim-still
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:P100:1
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --error=logs/%x-%j.err
#SBATCH --output=logs/%x-%j.out
# Full-quality stills of a built shot, into renders/<shot>/dev/. Submit from the repo root:
#   SHOT=<shot> FRAMES="<frame> <frame> ..." sbatch hpc/5_still.sbatch
set -euo pipefail
source "$SLURM_SUBMIT_DIR/hpc/config.sh"
if [ -n "$MODULES" ]; then module load $MODULES; fi
CT="$(command -v apptainer || command -v singularity)"
RUN() { "$CT" exec --nv -B "$REPO_DIR" --pwd "$REPO_DIR" "$SIF" "$@"; }
nvidia-smi --query-gpu=name,driver_version --format=csv
source "$SLURM_SUBMIT_DIR/hpc/gpu_check.sh"
sha256sum "$REPO_DIR/projects/$SHOT/"*.blend
for F in $FRAMES; do RUN python3 pipeline.py still "$SHOT" "$F"; done
