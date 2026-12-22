#!/usr/bin/env bash
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=molanim-deliver-%x-%j.log
# Encode a finished take to MP4, WebM and posters in delivery/<shot>/. CPU only. Submit with:
#   ./submit.sh deliver <shot> <take-NN>
# The label folder comes from shots.json (overlay > take); its frames must be in renders/<shot>/ too.
set -euo pipefail
source "$SLURM_SUBMIT_DIR/config.sh"
if [ -n "$MODULES" ]; then module load $MODULES; fi
CT="$(command -v apptainer || command -v singularity)"
"$CT" exec -B "$REPO_DIR" --pwd "$REPO_DIR" "$SIF" python3 pipeline.py deliver "$SHOT" --take "$TAKE"
