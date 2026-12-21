# ATOM biosensor turn-on (y-ATOM^RAS): production record · 2026-12-17

**Status:** delivered 2026-12-18 to `delivery/atom/` from take-02 and labels-01, with one known label error (the `cp linker` pointer, see Known limits) awaiting a decision. take-01 (2026-12-17, no apo disorder) is superseded and kept for comparison only.

A 26 s narrative one-shot (1920×1080, 24 fps, 624 frames) explaining the ATOM mechanism of Sekhon et al. 2023 with y-ATOM^RAS as the worked example. A circularly permuted monobody (NS1, permuted at MB2) sits in a surface loop of a fluorescent-protein barrel and holds it out of shape. H-Ras binds, the receptor folds, the barrel settles and the chromophore matures green. The look is a dark field with cartoon ribbons, and the chromophore alone is drawn ball-and-stick. Brief and choices: `brief.md`. Sources and the facts taken from them: `sources/provenance.md` (the papers themselves are not in the repo).

## What was built

| File | Role |
| --- | --- |
| `atom.py` | Shot script. Rebuilds scene `Atom` into `atom.blend` and the label scene `Atom_Labels` into `atom-labels.blend`. Beats, camera keys, palette, strain, motion and label text are constants at the top. |
| `chimera.py` | ATOM-specific science, pure numpy (tested in `tests/test_atom.py`): interface and cp-site distances, the linker rule, receptor placement outside the barrel loop, the junction envelope, strain-mode selection (with the zero-eigenvalue guard), `relax_strain`, bond-strain measurement, linker paths and the ligand approach track. |
| `molanim/` | Structure reading, cartoon geometry, ANM thermal motion and rigid-body Brownian motion (`dynamics`), timeline and labels. |
| `assets/pdb/5E95.cif`, `1EMA.cif` | H-Ras·NS1 monobody complex (1.4 Å) and GFP S65T (stand-in barrel and chromophore), from RCSB. |

## Structural basis (checked numerically at build, `renders/atom/build-result.json`)

- **Interface.** Monobody NS1 contacts H-Ras through residues 30, 31, 33, 49, 75, 77, 80–84 (5E95 chain B).
- **Permutation sites lie away from the interface.** MB1 (cut 40/41): closest atom to H-Ras 14.9 Å. MB2 (cut 64/65): 27.1 Å. The film uses MB2, as y-ATOM^RAS does.
- **Linker rule.** The protocol's rule (N-to-C distance ÷ 1.5 Å per residue) gives 27.9 Å → 18.6 residues, which reproduces its own 18-residue monobody linker.
- **Chromophore** (1EMA CRO 66) sits 2.3 Å from the barrel's CA centroid.
- **Placement.** The receptor sits 3.6 Å clear of the barrel, its termini 7.1 Å from the insertion loop (1EMA 171–175), its interface facing outward (0.94). Junction gaps are 10.2 Å (N) and 8.5 Å (C), drawn as modelled connections; the cp linker spans 27.9 Å.
- **Dark state** (modelled, proposed). ANM soft modes weighted toward the junction, scaled to a receptor RMSD of 2.47 Å (target 2.5 Å); barrel RMSD 0.95 Å; largest atom move 6.0 Å. Maximum bond strain 0.669 Å before relaxation, 0.069 Å after `relax_strain`. Softest network eigenvalues 0.0075, 0.0081, 0.0113, 0.177 (none at round-off).

## Motion and evidence levels

Beats are editorial time. Only the thermal and Brownian motion run on the film's clock (1 s of film ≈ 1 ns).

| Screen time | Frames | What moves | Evidence level (on-screen tag) |
| --- | --- | --- | --- |
| 0–6 s | 1–144 | The strained, dark sensor; thermal motion | Proposed: `PROPOSED MECHANISM · SEKHON ET AL. 2023 FIG. 1c`; the strain geometry is illustrative |
| 6–11 s | 145–264 | H-Ras diffuses in and binds (seated at 258) | Binding pose experimental (5E95); approach illustrative, from measured rates |
| 11–18 s | 265–432 | Strain resolves; receptor folds, barrel settles | Illustrative (endpoints: 5E95 and 1EMA folds) |
| 18–23 s | 433–552 | Chromophore matures and lights | Outcome experimental; timing compressed (on screen: "Maturation takes hours (t½ ≈ 7 h)") |
| 23–26 s | 553–624 | Bright, bound sensor holds | Experimental folds and pose; turn-on 23× in cells, >100× in vitro (paper) |

- **Thermal motion.** ANM on 317 nodes (15 Å cutoff), 20 modes, scaled to 0.8 Å node RMSF with the softest mode relaxing in 50 ns, plus side-chain turns; exposure 2 frames.
- **Apo disorder** (`APO_DISORDER`, illustrative of the proposed partly unfolded binder, Sekhon 2023 Fig. 1c). The sensor's mode amplitudes and side-chain turns are multiplied by 2.5 until H-Ras is seated (frame 258), easing (smoothstep) to 1 by frame 432, so the apo sensor looks floppy and the holo sensor ordered. Added after take-01 at the requester's direction; take-01 has no apo disorder.

  | Window | Gain | Backbone RMSF | Median step | Bond strain p99 / max | Bonds > 0.2 Å |
  | --- | --- | --- | --- | --- | --- |
  | Apo, frames 1–144 | 2.5 | 0.45 Å | 0.095 Å/frame | 0.44 / 1.31 Å | 35 of 2,533 |
  | Holo, frames 553–624 | 1.0 | 0.11 Å | 0.038 Å/frame | 0.12 / 0.59 Å | 12 of 2,533 |

  Over the whole film: backbone RMSF 0.55 Å, side chain 0.93 Å; bond strain median 0.018 Å, p99 0.39 Å, max 1.21 Å. Normal modes keep bond lengths only to first order, so the apo strain is the visible cost of the larger amplitude; the cartoon ribbons show no kinks or tears in take-02 frames 100 and 200 (full resolution, cropped to the sensor, at full apo gain).
- **Ligand.** Rigid-body Brownian motion from Perrin friction (hydrodynamic radius 22.5 Å; D_t 14.6 Å²/ns, D_r 0.022 rad²/ns), tethered, from 150 Å out; 16-frame triangle exposure. Once bound, H-Ras rides on the receptor's binding face (Kabsch fit each frame), so the deposited pose is unchanged. A steering correction keeps it clear of the jiggling sensor: 10 passes per frame over atoms within 13 Å of the interface, triangle-smoothed over 7 frames, then re-checked and topped up for up to 8 rounds (the apo loops swing in for only a few frames, which smoothing alone gave back: without the re-check the gap fell to 0.47 Å). Swept on every frame from 145 to 624: worst gap 2.98 Å (frame 271), 3.05 Å at landing, 3.15 Å at the end, against the deposited complex's own closest contact of 2.72 Å. Step median 0.35 Å/frame, max 1.62 Å (free approach); after docking max 1.16 Å, largest change of step 0.63 Å, as it rides the floppier receptor.

## Reproduce

```
python pipeline.py build atom                                # both scenes
python pipeline.py render atom --take take-02                # 144.5 min on the Apple M2 GPU (Metal)
python pipeline.py render atom --overlay --take labels-01    # 3.6 min (EEVEE text pass)
python pipeline.py deliver atom
```

On the Apple M2 Mac used here, run `bash ~/Animations/tools/mac-pipeline.sh <command>` (see `CLAUDE.local.md`), with render, still, preview and check run outside Claude Code's sandbox (Metal GPU).

## Checks

- **Science.** Every number above comes from `chimera.py` at build and is covered by `tests/test_atom.py` (suite: 123 passed, 1 skipped).
- **Stills.** Look-dev stills at 960×540 (`renders/atom/dev/`) at frames 1, 60, 144, 200, 258, 300, 360, 432, 480, 517, 552 and 624, plus label stills at 60 and 480. The label pass was checked as a manual composite of two stills.
- **Preview.** `preview-01`: 156 frames (every 4th, 480×270) with contact sheet. `pipeline.py motion`: step median 1.83, max 2.94, none above 2× its local median. Consecutive-frame runs at 960×540 on the two busiest moves: docking 238–292 (`preview-02`) max step 0.89; glow onset 428–482 (`preview-03`) max step 0.94.
- **Playback preview.** `preview-04`: all 624 frames at 960×540, 16 samples, from the apo-disorder build. `pipeline.py motion`: step median 0.74, p95 1.31, max 1.81 at frame 305, none above 2× its local median. The requester browsed its frames and approved the motion before take-02.
- **Final render.** take-02: Cycles, 128 samples, 1920×1080, Metal on the Apple M2 (`RENDER_DEVICE METAL` in `renders/atom/take-02.log`), 624/624 frames, none missing or truncated. labels-01: 624 RGBA frames, Metal. Apo frames 100 and 200 inspected at full resolution for ribbon kinks (none).
- **Delivery** (`delivery/atom/`, checked by `tools/encode.py` with ffprobe):

  | File | Codec | Frames | Duration | Size |
  | --- | --- | --- | --- | --- |
  | `atom.mp4` (labelled) | H.264, CRF 16 | 624 | 26.0 s | 9.56 MB |
  | `atom.webm` (labelled) | VP9, CRF 24 | 624 | 26.0 s | 7.60 MB |
  | `atom-clean.mp4` | H.264, CRF 16 | 624 | 26.0 s | 9.18 MB |
  | `atom-clean.webm` | VP9, CRF 24 | 624 | 26.0 s | 7.07 MB |

  All 1920×1080 at 24 fps. Posters (clean, from take-02): `atom-poster.png` (frame 600), `atom-poster-dark.png` (frame 60).
- **Decoded frames.** Frames 60, 258, 460 and 624 decoded from both MP4s. Clean vs take-02 PNGs: PSNR 45.5, 44.8, 43.7, 41.0 dB. Labelled vs an alpha composite of take-02 and labels-01 computed independently: 45.1, 44.4, 43.5, 40.9 dB, so the delivery overlay is correct. Viewed: light ink with a dark halo reads on the dark field; the evidence tag reads PROPOSED at 60 and 258 and X-RAY at 460; pointers on cp-monobody, H-Ras and the chromophore sit on their targets. At frame 60 the tag line crosses the out-of-focus, approaching H-Ras but stays legible. Frame 624 has no labels: every label element fades out over the 8 frames before its end (`labels.py`), and the last caption ends at 624.
- **Review method.** Reviewed from stills, contact sheets, motion statistics, the requester's browse of the every-frame preview PNGs, and decoded frames of the delivered films. The delivered films themselves have not been watched as continuous playback.

## Known differences and limits

- **Label error, open.** The `cp linker` pointer (frames 60–144) lands on the monobody's strands about 80 px from the red linker, and its text overlaps the barrel. Its anchor is the midpoint of the straight line between the linker's two ends (`atom.py`, `anchors['linker']`), which for a U-shaped linker lies in the mouth of the U. Fix: anchor on the middle sample of the linker path and move `PTR_LINKER`; then re-render the label pass only and redeliver.

- **No ATOM structure exists.** The chimera's geometry (receptor placement, junctions, dark-state strain) is modelled here, not measured. The whole dark state is tagged `PROPOSED MECHANISM · SEKHON ET AL. 2023 FIG. 1c` on screen.
- **1EMA is a stand-in.** The paper's sensor uses a circularly permuted YFP/Clover (FP2, inserted at β8–β9), which has no suitable deposited structure. GFP S65T stands in as a generic barrel, so the YFP's own permutation is not depicted.
- **No linker in the real chimera.** The real sensor joins FP and binder directly. Rigid domain placement here leaves 8.5–10.2 Å junction gaps, which are drawn as modelled connections. The red 27.9 Å cp linker is the monobody's own (18 residues in the protocol).
- **The dark state has no chromophore** (Sekhon 2023 Fig. 3a: neither the 514 nm nor the 400 nm species). The film shows the deposited, matured CRO geometry coloured neutral, because a protein-scale film cannot show an absent molecule; the caption carries the point.
- **Maturation is compressed.** It really takes hours (t½ ≈ 7 h; k 0.094 h⁻¹). The beat lasts 5 s, and the on-screen timescale line says so. The folding beat is likewise not on the nanosecond clock.
- **Strain is illustrative.** Its shape comes from soft ANM modes weighted toward the junction and its size is chosen (2.5 Å receptor RMSD), not measured.
