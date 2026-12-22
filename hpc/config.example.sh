# Cluster settings for the HPC scripts. On the cluster: cp config.example.sh config.sh, then edit the values
# marked EDIT in config.sh. Git ignores config.sh, so your cluster details stay out of the public repo.

# The repo on the cluster: the clone this folder is in. Use project or scratch space, not a small home quota.
REPO_DIR="${REPO_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

# Where the Singularity image goes (about 1.5 GB). Kept outside the repo so git stays clean.
BLENDER_VERSION="5.3.1"                                       # the version that saves the .blend files on the Mac
SIF="${SIF:-$(dirname "$REPO_DIR")/containers/molanim-blender-${BLENDER_VERSION}.sif}"

# Scratch for building the image; /tmp on login nodes is often small.
BUILD_TMP="${BUILD_TMP:-$(dirname "$REPO_DIR")/containers/tmp}"

# Environment modules to load before using Singularity/Apptainer, if your cluster needs one.
MODULES=""                                                    # EDIT, e.g. "singularity" or "apptainer"

# Slurm: how your cluster asks for one A30. Check your HPC docs or `sinfo -o "%P %G"`.
SLURM_PARTITION="gpuq"                                        # EDIT
SLURM_GRES="gpu:A30:1"                                        # EDIT
SLURM_CPU_PARTITION="regular"                                 # EDIT: a partition without GPUs, for deliver
SLURM_ACCOUNT=""                                              # EDIT if your cluster needs -A
SLURM_EXTRA=""                                                # e.g. "--qos=normal"
