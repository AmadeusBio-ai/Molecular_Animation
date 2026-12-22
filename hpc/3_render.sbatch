#!/usr/bin/env bash
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=molanim-render-%x-%j.log
# FULL-QUALITY render of a built shot. Takes hours. Submit with:
#   ./submit.sh render <shot> <take-NN> [A-B] [overlay]
# Build the shot first (pipeline.py build); this job does not rebuild, because a rebuilt .blend cannot join a
# take that has started. Frames already in the take are skipped, so a timed-out job can simply be resubmitted.
# Splitting one take across several jobs with different A-B ranges works (frames are separate files), but they
# share one <take>.log.
set -euo pipefail
source "$SLURM_SUBMIT_DIR/config.sh"
if [ -n "$MODULES" ]; then module load $MODULES; fi
CT="$(command -v apptainer || command -v singularity)"
RUN() { "$CT" exec --nv -B "$REPO_DIR" --pwd "$REPO_DIR" "$SIF" "$@"; }
nvidia-smi --query-gpu=name,driver_version --format=csv
CMD=(python3 pipeline.py render "$SHOT" --take "$TAKE")
if [ -n "${FRAMES:-}" ]; then CMD+=(--frames "$FRAMES"); fi
if [ "${OVERLAY:-}" = "overlay" ]; then CMD+=(--overlay); fi
echo "== ${CMD[*]}"; RUN "${CMD[@]}"
