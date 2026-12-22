#!/usr/bin/env bash
# Submit jobs with the partition, GPU and account from config.sh.
#   ./submit.sh smoke                                  doctor, pytest, then the low-res GFP smoke test (~10-20 min)
#   ./submit.sh render <shot> <take-NN> [A-B] [overlay]  FULL render (hours). Only when you mean it.
#   ./submit.sh deliver <shot> <take-NN>              encode the finished take (CPU only)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ -f "$HERE/config.sh" ] || { echo "no config.sh: cp config.example.sh config.sh, then edit it"; exit 1; }
source "$HERE/config.sh"
if [ "${1:-}" = deliver ]; then ARGS=(-p "$SLURM_CPU_PARTITION"); else ARGS=(-p "$SLURM_PARTITION" --gres="$SLURM_GRES"); fi
if [ -n "$SLURM_ACCOUNT" ]; then ARGS+=(-A "$SLURM_ACCOUNT"); fi
if [ -n "$SLURM_EXTRA" ]; then read -r -a EXTRA <<< "$SLURM_EXTRA"; ARGS+=("${EXTRA[@]}"); fi
cd "$HERE"
case "${1:-}" in
  smoke)
    sbatch "${ARGS[@]}" 2_smoke_test.sbatch ;;
  render)
    [ $# -ge 3 ] || { echo "usage: ./submit.sh render <shot> <take-NN> [A-B] [overlay]"; exit 1; }
    sbatch "${ARGS[@]}" --job-name="molanim-$2-$3" \
      --export=ALL,SHOT="$2",TAKE="$3",FRAMES="${4:-}",OVERLAY="${5:-}" 3_render.sbatch ;;
  deliver)
    [ $# -eq 3 ] || { echo "usage: ./submit.sh deliver <shot> <take-NN>"; exit 1; }
    sbatch "${ARGS[@]}" --job-name="$2-$3" --export=ALL,SHOT="$2",TAKE="$3" 4_deliver.sbatch ;;
  *)
    sed -n 2,5p "$0"; exit 1 ;;
esac
