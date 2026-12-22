#!/usr/bin/env bash
#SBATCH --job-name=molanim-smoke
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:P100:1
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --error=logs/%x-%j.err
#SBATCH --output=logs/%x-%j.out
# Submit from the repo root:  mkdir -p logs && sbatch hpc/2_smoke_test.sbatch
set -uo pipefail
source "$SLURM_SUBMIT_DIR/hpc/config.sh"
if [ -n "$MODULES" ]; then module load $MODULES; fi
CT="$(command -v apptainer || command -v singularity)"
RUN() { "$CT" exec --nv -B "$REPO_DIR" --pwd "$REPO_DIR" "$SIF" "$@"; }

echo "== node $(hostname)"; nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv
source "$SLURM_SUBMIT_DIR/hpc/gpu_check.sh"
echo "== doctor";  RUN python3 pipeline.py doctor;  echo "doctor exit $?"
echo "== pytest";  RUN python3 -m pytest tests -q; echo "pytest exit $?"

echo "== smoke film (gfp, 1EMA)"
set -e
if [ ! -d "$REPO_DIR/projects/gfp" ]; then RUN python3 pipeline.py new gfp --pdb 1EMA --title "Smoke test"; fi
RUN python3 pipeline.py build gfp
RUN python3 pipeline.py still gfp 165 --percent 50
echo "== render --help"; RUN python3 pipeline.py render --help
echo "== stills"; ls -la "$REPO_DIR/renders/gfp/dev/"
