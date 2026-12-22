#!/usr/bin/env bash
# Run once on a cluster LOGIN node (needs internet; compute nodes often have none).
#   1. shows which commit of the repo this is (clone it first; see README.md)
#   2. builds the Singularity image (Docker Hub + download.blender.org; checksum-verified)
#   3. checks Blender, ffmpeg and Python inside the image (CPU only here)
#   4. downloads PDB 1EMA for the smoke test
# Nothing is installed system-wide. Safe to re-run: finished steps are skipped.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ -f "$HERE/config.sh" ] || { echo "no config.sh: cp config.example.sh config.sh, then edit it"; exit 1; }
source "$HERE/config.sh"
if [ -n "$MODULES" ]; then module load $MODULES; fi
CT="$(command -v apptainer || command -v singularity || true)"
[ -n "$CT" ] || { echo "apptainer/singularity not found: set MODULES in config.sh"; exit 1; }
echo "container tool: $CT ($("$CT" --version))"

echo "== 1. repo: $REPO_DIR"
git -C "$REPO_DIR" log -1 --format='%h %ci %s'

echo "== 2. image -> $SIF"
if [ -f "$SIF" ]; then
  echo "exists"
else
  mkdir -p "$(dirname "$SIF")" "$BUILD_TMP"
  export APPTAINER_TMPDIR="$BUILD_TMP" SINGULARITY_TMPDIR="$BUILD_TMP"
  export APPTAINER_CACHEDIR="$BUILD_TMP/cache" SINGULARITY_CACHEDIR="$BUILD_TMP/cache"
  if ! "$CT" build --fakeroot "$SIF" "$HERE/blender.def"; then
    echo "!! --fakeroot build failed. See README.md, 'If the image will not build'."; exit 1
  fi
fi

echo "== 3. checks inside the image"
"$CT" exec "$SIF" blender -b --factory-startup --version | head -1
"$CT" exec "$SIF" bash -c 'ffmpeg -hide_banner -encoders | grep -E " libx264 | libvpx-vp9 "; python3 -c "import sys, numpy, PIL; print(\"python\", sys.version.split()[0], \"numpy\", numpy.__version__, \"Pillow\", PIL.__version__)"'

echo "== 4. PDB 1EMA"
"$CT" exec -B "$REPO_DIR" --pwd "$REPO_DIR" "$SIF" python3 pipeline.py pdb 1EMA

echo; echo "done. Next: from the repo root, sbatch hpc/2_smoke_test.sbatch"
