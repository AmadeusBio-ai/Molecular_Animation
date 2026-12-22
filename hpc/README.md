# Final renders on the HPC (A30, Slurm, Singularity)

Blender 5.3.1, ffmpeg and Python live in one Singularity image, so nothing is installed system-wide. The image
matches the Blender that saves the `.blend` files on the Mac, not the repo's 5.2 pin, so `doctor` warns about the
version. Untested on the cluster: expect to adjust config.sh and possibly the library list in blender.def.

`<repo>` is the clone's full path on the cluster. Put it in project or scratch space.

## 1. Clone and configure (login node, once)
    git clone -b films https://github.com/dvbrown/Molecular_Animation.git <repo>
    cd <repo>/hpc
    cp config.example.sh config.sh
    sinfo -o "%P %G"                  # partitions and GPU names
Edit the values marked EDIT in config.sh. Git ignores config.sh and the job logs.

## 2. Build the image (login node, once)
    ./1_setup_login_node.sh
Builds the image (about 1.5 GB) in `containers/` beside the repo, checks it, and downloads PDB 1EMA.

## 3. Smoke test (GPU node, low resolution)
    ./submit.sh smoke
    squeue --me
    less molanim-smoke-<jobid>.log    # doctor, pytest, build, still, render --help
Note: this rebuilds gfp.blend on the cluster.

## 4. Copy the scene (on the Mac)
Commit and push, then `git pull` on the cluster. Git ignores `.blend` files, so copy the approved one yourself:
    rsync -av ~/Animations/Molecular_Animation/projects/<name>/<name>.blend <you>@<cluster>:<repo>/projects/<name>/
Never replace it partway through a take.

## 5. Render (from <repo>/hpc)
    ./submit.sh render <shot> take-90 700-702       # test: a few full-quality frames, to check and time
    ./submit.sh render <shot> take-NN               # the whole shot (hours); resubmit to resume
    ./submit.sh render <shot> take-NN 1-120         # or a frame range
In molanim-render-*.log, RENDER_DEVICE should say OPTIX and name the A30. If it names no GPU, cancel the job.

## 6. Labels and delivery: on either machine
The labelled film needs a label pass (labels-NN). Set `take` and `overlay.take` in shots.json on the machine
that delivers. Never mix Mac and HPC frames in one take; a label pass from the other machine is fine.

**On the Mac.** Copy the take back, then render the labels and deliver as for a Mac take:
    rsync -av <you>@<cluster>:<repo>/renders/<shot>/take-NN/ ~/Animations/Molecular_Animation/renders/<shot>/take-NN/

**On the HPC.** Copy <name>-labels.blend across as in step 4, then:
    ./submit.sh render <shot> labels-90 700-702 overlay   # test: EEVEE may not start on a headless node
    ./submit.sh render <shot> labels-NN "" overlay
    ./submit.sh deliver <shot> take-NN                    # after both render jobs have finished
If EEVEE fails, render the labels on the Mac and copy renders/<shot>/labels-NN/ to the cluster. Copy the films back:
    rsync -av <you>@<cluster>:<repo>/delivery/<shot>/ ~/Animations/Molecular_Animation/delivery/<shot>/

## If the image will not build
- `--fakeroot` not allowed: ask your HPC team to enable it, or build on any Linux machine where you have root
  (`sudo singularity build molanim-blender-5.3.1.sif blender.def`) and copy the .sif to the path in config.sh.
- A library missing at the `blender --version` step: add the Ubuntu package named in the error to blender.def.
- `doctor` shows CUDA but not OPTIX: the host driver's OptiX library is not passed through by --nv. Renders
  still run on CUDA (slower); ask your HPC team about libnvoptix in Singularity's nvliblist.conf.
