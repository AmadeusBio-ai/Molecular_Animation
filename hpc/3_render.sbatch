#!/usr/bin/env bash
#SBATCH --job-name=molanim-render
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:P100:1
#SBATCH --array=1-22%4
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --error=logs/%x-%A_%a.err
#SBATCH --output=logs/%x-%A_%a.out
# The whole film: full-quality frames, then their labels, then the MP4, WebM and posters in delivery/<shot>/.
# 22 tasks of 40 frames cover ATOM's 852, on at most 4 GPUs at once (%4). The task that finishes the last chunk
# makes the films. The take numbers come from the shot's shots.json (`take` and `overlay.take`).
# Submit from the repo root:
#   sbatch hpc/3_render.sbatch                                             the whole film
#   sbatch --array=7 hpc/3_render.sbatch                                   task 7 again
#   TAKE=take-90 FRAMES=700-702 sbatch --array=1 hpc/3_render.sbatch       a few frames, as a test: no films made
# Frames already in the take are skipped, so resubmitting resumes it. Never rebuild the scene during a take:
# after a rebuild, put new take numbers in shots.json.
SHOT="${SHOT:-atom}"
CHUNK=40    # frames per task

set -euo pipefail
source "$SLURM_SUBMIT_DIR/hpc/config.sh"
if [ -n "$MODULES" ]; then module load $MODULES; fi
CT="$(command -v apptainer || command -v singularity)"
RUN() { "$CT" exec --nv -B "$REPO_DIR" --pwd "$REPO_DIR" "$SIF" "$@"; }

read -r LAST FILM_TAKE LABEL_TAKE <<< "$(RUN python3 -c "import sys, pipeline
s = pipeline.shot(sys.argv[1])
print(s['render'].split('-')[1], s['take'], s['overlay']['take'])" "$SHOT")"
if [ -n "${FRAMES:-}" ]; then
  : "${TAKE:?FRAMES is for tests: set TAKE too, to a take that is not the film, e.g. take-90}"
  if [ "$TAKE" = "$FILM_TAKE" ]; then echo "$TAKE is the film: test in another take, e.g. take-90"; exit 1; fi
  if [ "$SLURM_ARRAY_TASK_COUNT" -gt 1 ]; then echo "FRAMES is set: add --array=1, or every task renders the same frames"; exit 1; fi
  FILM_TAKE="$TAKE" LABEL_TAKE="${TAKE/take/labels}"
else
  FROM=$(( (SLURM_ARRAY_TASK_ID - 1) * CHUNK + 1 )); TO=$(( FROM + CHUNK - 1 ))
  if [ "$TO" -gt "$LAST" ]; then TO="$LAST"; fi
  if [ "$FROM" -gt "$LAST" ]; then echo "task $SLURM_ARRAY_TASK_ID starts after the last frame, $LAST: nothing to do"; exit 0; fi
fi
RANGE="${FRAMES:-${FROM:-}-${TO:-}}"

nvidia-smi --query-gpu=name,driver_version --format=csv
source "$SLURM_SUBMIT_DIR/hpc/gpu_check.sh"
sha256sum "$REPO_DIR/projects/$SHOT/"*.blend    # every task of a take must log the same scene
echo "== film $FILM_TAKE, frames $RANGE";    RUN python3 pipeline.py render "$SHOT" --take "$FILM_TAKE" --frames "$RANGE"
echo "== labels $LABEL_TAKE, frames $RANGE"; RUN python3 pipeline.py render "$SHOT" --take "$LABEL_TAKE" --frames "$RANGE" --overlay
if [ -n "${FRAMES:-}" ]; then exit 0; fi

# Each task leaves a mark when its frames are complete. mkdir succeeds for one task only, so the films are made once.
DONE="$REPO_DIR/renders/$SHOT/$FILM_TAKE.done"
mkdir -p "$DONE"; touch "$DONE/chunk-$SLURM_ARRAY_TASK_ID"
FINISHED="$(find "$DONE" -name 'chunk-*' | wc -l)"; CHUNKS=$(( (LAST + CHUNK - 1) / CHUNK ))
echo "== $FINISHED of $CHUNKS chunks finished"
if [ "$FINISHED" -eq "$CHUNKS" ] && mkdir "$DONE/deliver"; then
  echo "== deliver"
  RUN python3 pipeline.py deliver "$SHOT" || { rmdir "$DONE/deliver"; echo "deliver failed: sbatch hpc/4_deliver.sbatch"; exit 1; }
  echo "== films are in delivery/$SHOT"
fi
