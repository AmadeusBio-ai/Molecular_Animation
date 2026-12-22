# Rendering on the HPC (Slurm, Apptainer/Singularity)

Blender 5.3.1, ffmpeg and Python live in one container image, so nothing is installed system-wide. The image matches
the Blender that saves the `.blend` files on the Mac, not the repo's 5.2 pin, so `doctor` warns about the version.

Run every command below from the repo root. Logs go to `logs/`, one `.out` and one `.err` per job.

| File | What it does |
| --- | --- |
| `1_setup_login_node.sh` | builds the image; run once |
| `2_smoke_test.sbatch` | checks the GPU, the tests, a build and one small still (about 2 minutes) |
| `3_render.sbatch` | **the whole film**: frames, labels, then MP4, WebM and posters |
| `4_deliver.sbatch` | makes the films again from finished frames, without a GPU |
| `5_still.sbatch` | a few full-quality stills, to check a scene before rendering it |
| `config.sh` | your cluster's paths and modules, made from `config.example.sh`; git ignores it |
| `gpu_check.sh` | used by the GPU jobs: stops them if Blender finds no GPU |

The GPU, partition, time and memory are the `#SBATCH` lines at the top of each script. They ask for one P100 per job;
for another GPU, add for example `--gres=gpu:A30:1` after `sbatch`. Use one GPU type for a whole take.

## 1. Set up (once)
    git clone -b films https://github.com/dvbrown/Molecular_Animation.git
    cd Molecular_Animation
    cp hpc/config.example.sh hpc/config.sh      # then edit the lines marked EDIT
    mkdir -p logs                               # Slurm does not create it, and a job without it fails
    hpc/1_setup_login_node.sh
    sbatch hpc/2_smoke_test.sbatch

## 2. Get the scene
Git ignores `.blend` files. Either copy them from the Mac (run this there):

    rsync -av projects/<name>/*.blend <you>@<cluster>:<repo>/projects/<name>/

or build them here with `pipeline.py build <name>` inside the image. Never replace them partway through a take.

## 3. Check a few stills
    SHOT=atom FRAMES="379 395 450" sbatch hpc/5_still.sbatch

They are written to `renders/<shot>/dev/`.

## 4. Render the film
Set new numbers for `take` and `overlay.take` in the shot's `shots.json`, then:

    sbatch hpc/3_render.sbatch

This is an array of 22 tasks, 40 frames each, on at most 4 GPUs at once. Each task renders its frames and their labels,
and the last one to finish makes the films in `delivery/<shot>/`. For another shot, put `SHOT=<name>` in front; if it is
not 852 frames long, also change `--array` to one task per 40 frames.

- **A task failed or timed out:** `sbatch --array=7 hpc/3_render.sbatch` runs task 7 again. Finished frames are skipped.
- **Only the films failed:** `sbatch hpc/4_deliver.sbatch`.
- **Time a few frames first:** `TAKE=take-90 FRAMES=700-702 sbatch --array=1 hpc/3_render.sbatch`.
- **The labels fail** (EEVEE may not start on a headless node): render them on the Mac, copy `renders/<shot>/labels-NN/`
  here, then run `4_deliver.sbatch`.

Each `.out` file names the GPU in `GPU_CHECK` and lists the scene's checksums, which must be the same in every task.

## 5. Copy the films back (on the Mac)
    rsync -av <you>@<cluster>:<repo>/delivery/<shot>/ delivery/<shot>/

## If the image will not build
- `--fakeroot` not allowed: ask your HPC team to enable it, or build on any Linux machine where you have root
  (`sudo singularity build molanim-blender-5.3.1.sif hpc/blender.def`) and copy the .sif to the path in config.sh.
- A library missing at the `blender --version` step: add the Ubuntu package named in the error to blender.def.
- `doctor` shows CUDA but not OPTIX: the host driver's OptiX library is not passed through by --nv. Renders
  still run on CUDA (slower); ask your HPC team about libnvoptix in Singularity's nvliblist.conf.
