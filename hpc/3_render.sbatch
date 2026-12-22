#!/usr/bin/env bash
#SBATCH --job-name=molanim-render
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:P100:1
#SBATCH --array=1-22%8
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --mail-type=END,FAIL
#SBATCH --error=logs/%x-%A_%a.err
#SBATCH --output=logs/%x-%A_%a.out

# The whole film: full-quality frames, then their labels, then the MP4, WebM and posters in delivery/<shot>/.
# 22 tasks of 40 frames cover ATOM's 852, on at most 8 GPUs at once (%8). The task that finishes the last chunk
# makes the films. The take numbers come from the shot's shots.json (`take` and `overlay.take`).
# Submit from the repo root:
#   sbatch hpc/3_render.sbatch                                             the whole film
#   sbatch --array=7 hpc/3_render.sbatch                                   task 7 again
#   TAKE=take-90 FRAMES=700-702 sbatch --array=1 hpc/3_render.sbatch       a few frames, as a test: no films made
# Frames already in the take are skipped, so resubmitting resumes it. Never rebuild the scene during a take:
# after a rebuild, put new take numbers in shots.json.
# =============================================================================
# STEP 1: SETUP
# =============================================================================

# The film to render (its folder in projects/), and how many frames each task takes.
SHOT="${SHOT:-atom}"
CHUNK=40

# Stop at the first error, so a failed render is never followed by a delivery.
set -euo pipefail

# Load the cluster settings and Apptainer. RUN executes a command inside the Blender container, with the GPU visible.
source "$SLURM_SUBMIT_DIR/hpc/config.sh"
if [ -n "$MODULES" ]; then module load $MODULES; fi
CT="$(command -v apptainer || command -v singularity)"
RUN() { "$CT" exec --nv -B "$REPO_DIR" --pwd "$REPO_DIR" "$SIF" "$@"; }

# Read the last frame number, the two take numbers (film and labels) and the scene's folder from the shot's shots.json.
read -r LAST FILM_TAKE LABEL_TAKE SCENE_DIR <<< "$(RUN python3 -c "import sys, pipeline
s = pipeline.shot(sys.argv[1])
print(s['render'].split('-')[1], s['take'], s['overlay']['take'], s['blend'].parent)" "$SHOT")"

# Choose this task's frames.
if [ -n "${FRAMES:-}" ]; then
  # A test: render the frames given in FRAMES, in a take of its own so that it cannot mix with the film.
  : "${TAKE:?FRAMES is for tests: set TAKE too, to a take that is not the film, e.g. take-90}"
  if [ "$TAKE" = "$FILM_TAKE" ] || [ "${TAKE/take/labels}" = "$LABEL_TAKE" ]; then
    echo "$TAKE would mix with the film ($FILM_TAKE, $LABEL_TAKE): test in another take, e.g. take-90"; exit 1
  fi
  if [ "$SLURM_ARRAY_TASK_COUNT" -gt 1 ]; then echo "FRAMES is set: add --array=1, or every task renders the same frames"; exit 1; fi
  FILM_TAKE="$TAKE" LABEL_TAKE="${TAKE/take/labels}" RANGE="$FRAMES"
else
  if [ -n "${TAKE:-}" ]; then echo "TAKE is only for tests, with FRAMES: the film's take is set in shots.json"; exit 1; fi
  # The film: task 1 takes frames 1-40, task 2 takes 41-80, and so on. The last task stops at the last frame.
  FROM=$(( (SLURM_ARRAY_TASK_ID - 1) * CHUNK + 1 )); TO=$(( FROM + CHUNK - 1 ))
  if [ "$TO" -gt "$LAST" ]; then TO="$LAST"; fi
  if [ "$FROM" -gt "$LAST" ]; then echo "task $SLURM_ARRAY_TASK_ID starts after the last frame, $LAST: nothing to do"; exit 0; fi
  RANGE="$FROM-$TO"
fi

# Check the GPU, and stop if Blender cannot use it: it would otherwise render on the CPU, very slowly.
nvidia-smi --query-gpu=name,driver_version --format=csv
source "$SLURM_SUBMIT_DIR/hpc/gpu_check.sh"
# Log which scene is rendered. Every task of a take must show the same checksums.
sha256sum "$SCENE_DIR/"*.blend

# =============================================================================
# STEP 2: RENDER
# =============================================================================

# Both commands write one PNG per frame and skip frames that already exist, so a rerun continues where it stopped.
# The film: Cycles, full size and quality, into renders/<shot>/take-NN/.
echo "== film $FILM_TAKE, frames $RANGE";    RUN python3 pipeline.py render "$SHOT" --take "$FILM_TAKE" --frames "$RANGE"

# The labels alone, on a transparent background: EEVEE, into renders/<shot>/labels-NN/.
echo "== labels $LABEL_TAKE, frames $RANGE"; RUN python3 pipeline.py render "$SHOT" --take "$LABEL_TAKE" --frames "$RANGE" --overlay

# A test ends here, without making films.
if [ -n "${FRAMES:-}" ]; then exit 0; fi

# =============================================================================
# STEP 3: DELIVER (only the task that finishes last does this)
# =============================================================================

# Leave a marker file to say that this task's frames are complete, then count the markers from all tasks.
DONE="$REPO_DIR/renders/$SHOT/$FILM_TAKE.done"
mkdir -p "$DONE"; touch "$DONE/chunk-$SLURM_ARRAY_TASK_ID"
FINISHED="$(find "$DONE" -name 'chunk-*' | wc -l)"; CHUNKS=$(( (LAST + CHUNK - 1) / CHUNK ))
echo "== $FINISHED of $CHUNKS chunks finished"

# When every chunk is finished, make the films: the frames become MP4, WebM and poster images in delivery/<shot>/,
# first without labels, then with the labels laid on top. If two tasks finish together, only one of them can create
# the 'deliver' folder, so the films are made once. If delivery fails, the frames are safe: run hpc/4_deliver.sbatch.
if [ "$FINISHED" -eq "$CHUNKS" ] && [ -d "$DONE/deliver" ]; then
  echo "== films already made, or being made by another task: to make them again, sbatch hpc/4_deliver.sbatch"
elif [ "$FINISHED" -eq "$CHUNKS" ] && mkdir "$DONE/deliver"; then
  echo "== deliver"
  RUN python3 pipeline.py deliver "$SHOT" || { rmdir "$DONE/deliver"; echo "deliver failed: sbatch hpc/4_deliver.sbatch"; exit 1; }
  echo "== films are in delivery/$SHOT"
fi
