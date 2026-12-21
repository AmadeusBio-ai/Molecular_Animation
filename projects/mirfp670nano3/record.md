# miRFP670nano3: biliverdin in its pocket: production record

**Status (2026-12-17):** the scene is built and reviewed (stills, labelled stills, stepped preview, consecutive run of the zoom). **No final take yet:** this Mac does no full-quality renders, so take-01, labels-01 and delivery are for the HPC.

## What was built

| File | Role |
| --- | --- |
| `mirfp670nano3.py` | Shot script: rebuilds scene `Mirfp670nano3` into `mirfp670nano3.blend` (+ the label scene, `mirfp670nano3-labels.blend`) |
| `pocket.py` | Project science (pure numpy): the facts below and the pocket's most open side; tested by `tests/test_mirfp670nano3.py` |

- **Protein:** a dark-red cartoon from the deposited secondary structure (64 helix and 39 strand residues, one segment, 14,102 vertices).
- **Biliverdin and Cys86:** pink biliverdin, and Cys86 CA–CB–SG, in ball-and-stick (46 atoms, 49 bonds, including the SG–CAC bond).
- **The fade:** a camera-aimed funnel toward the biliverdin fades the cartoon to 10 % opacity (frames 80–112). It is a geometry-node group in the script, with a numpy twin for the checks.

## Structural basis (checked numerically at build)

- **Structure:** PDB 7LSC, X-ray 1.8 Å; four chains, with the deposited assembly an author-defined tetramer.
- **Chain B, as asked for one chain:** residues 1–147, no gaps, no alt-locs. Chain A has tag residues −13…0 and an alt-loc at residue 51.
- **Biliverdin:** deposited as component JRA (residue 900, 43 atoms), covalently bonded to Cys86. The SG – CAC distance is 1.70 Å.
- **Open side:** the chromophore's most open side has 2 atoms within 4 Å of the line of sight, against a median of 27 over 2,000 directions. The stage turns this side toward the camera's azimuth 0.

## Motion and evidence levels

| Screen time | What moves | Evidence level (also the on-screen tag) |
| --- | --- | --- |
| 0–3 s | Camera turns slowly round the whole chain | coordinates experimental; camera editorial |
| 3–5 s | Camera zooms to the biliverdin; cartoon in front fades | coordinates experimental; fade editorial |
| 5–8 s | Camera orbits the biliverdin (azimuth −12° → 18°) | experimental |
| throughout | Thermal motion: 30 elastic-network modes, node RMSF 0.8 Å, τ 50 ns; biliverdin rides rigidly on Cys86 | illustrative, from measured rates ("MOTION ILLUSTRATIVE"; 1 s of film ≈ 1 ns) |

## Reproduce

```
python pipeline.py build mirfp670nano3
python pipeline.py render mirfp670nano3 --take take-01
python pipeline.py render mirfp670nano3 --overlay --take labels-01
python pipeline.py deliver mirfp670nano3
```

## Checks

- **Build:**
  - The `RESULT` facts match the numbers above.
  - Backbone RMSF over the film is 0.16 Å.
  - The biliverdin–Cys86 bonds never stretch (max strain 0.000 Å; it rides as one rigid unit).
  - The line of sight from the camera to every biliverdin atom crosses no opaque ribbon at frames 72, 120 and 192, by the numpy twin of the fade.
  - The build was run headless 6 times. Idempotency in a live session was not checked.
- **Stills** (50 %, 32 samples; viewed):
  - Frames 1, 72, 100, 120, 136 and 192.
  - The labels over frames 40, 136 and 192, composited over the picture.
  - Fixes made from these: deeper depth of field (aperture ratio 0.016 → 0.008), tighter wide framing, labels held to the last frame, and pointers moved into open background.
- **Preview:**
  - `preview-01` is every 4th frame (25 %, 16 samples); its contact sheet was reviewed. `pipeline.py motion` found no step above 2× its local median; the largest is at frame 105, mid-zoom.
  - `preview-02` is frames 90–116, consecutive, at 50 %. Steps are 21–27 (median 21.5), with no outliers.
- **Draft GIFs (2026-12-17):** `preview-03` (all 192 frames, 50 %, 32 samples, Metal, 8.8 min) plus the label pass `labels-90` (50 %, 0.5 min) were encoded with ffmpeg (12 fps, 720 px, two-pass palette) to `delivery/mirfp670nano3/mirfp670nano3-draft.gif` (labelled, 8.3 MB) and `mirfp670nano3-clean-draft.gif` (8.1 MB). Both decode as 96 frames, 8.0 s. Three frames decoded from the labelled GIF (10, 50, 84) were viewed. At 720 px the evidence tag and subtitles are too small to read comfortably. So 1080 px versions were made (`*-draft-1080.gif`, 1080×608, 17 MB each, 96 frames, 8.0 s). The picture is `preview-03` scaled up from 960 px. The labels are a full-resolution pass, `labels-91` (100 %, 0.8 min, Metal), laid over it at 1920 px and then scaled down. Decoded frames 10 and 84 were viewed: every label reads clearly. The evidence tag is weakest where it crosses the red ribbon in the close-up. Then the labelled 1080 GIF was remade with text **twice that size**. It uses a GIF-only label pass: `GIF_LAYOUT` and `GIF_PTR_*` in the script, built into `mirfp670nano3-labels-gif.blend` and rendered as shot `mirfp670nano3-gif`, take `labels-02` (100 %, 0.9 min, Metal). At double size the close-up caption's title ("Biliverdin") ran into the Cys86 sulfur and repeated the pointer label, so the GIF pass drops that title and keeps its subtitle. `labels-01` of that shot still has the title; it is superseded. The film's own labels are unchanged. Decoded frames 10, 62, 70 and 95 were viewed: no label collides with another, but the subtitle still crossed the Cys86 CA atom. So the GIF pass moves the close-up caption to the bottom right (new `captions_right_from` option in `molanim.blender.labels`), take `labels-03` (0.9 min, Metal). Decoded frames 62, 70, 80 and 95 were viewed: Cys86 is clear of all text. The subtitle now lies over red ribbon, where its halo keeps it readable. The clean 1080 GIF is unchanged.
- **Delivery:** the MP4/WebM delivery is not done yet.
- **Review method:** stills, contact sheets and motion statistics. The film has not been watched as playback.

## Known differences and limits

- **No final take or delivery yet** (HPC).
- **Thermal motion:** illustrative, not simulated. The biliverdin moves rigidly with Cys86, so it does not flex.
- **The fade is editorial.** At its edge, the translucent ribbon looks pale and frosted rather than dark red.
- **Labels:** in the close-up, the caption's subtitle slightly overlaps the Cys86 CA atom, and the evidence tag sits over the red ribbon at the top right (it stays readable through its halo).
- **Blender version:** built with Blender 5.3.1, not the pinned 5.2. Two deprecation notes (`Scene.compositing_node_group`) are in shared `molanim` code.
