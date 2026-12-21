# ATOM biosensor turn-on (y-ATOM_RAS)

<!-- One page, written before building and updated if the brief changes (docs/workflow.md, step 1). -->

## Request (Dan Brown, 2026-12-17)

> "explain the atom system from sekton et al., in the papers folder"

followed, over two rounds of clarifying questions, by these choices:

> Focus: **mechanism only** — cp binder in an FP loop → FP held dark → target binds → both fold →
> chromophore matures → green. Worked example: **y-ATOM_RAS**. Chromophore: **simple glow**, stay at
> protein scale. Length: **not a loop, 20–30 s one-shot**. Dark state: **mutual strain**, labelled
> illustrative. Versions: **labelled + clean**. Project: **new `projects/atom/`**.
> "I have now added the 2023 paper" … "yes use stand in generic beta barrel"

- **Source documents:** the two papers are the requester's own PDF copies in `../resources/papers/`,
  outside this repo. They are **not** committed to `sources/` — the 2023 Nature Methods paper is not
  open access and the 2025 Bio-protocol is CC BY-NC. `sources/provenance.md` records the citations
  and the facts taken from each.
- **References:** none. The papers' own figures informed only the linker colour (red, as in Fig. 1).

## Interpretation

- **The one idea:** a circularly permuted binding domain, seated in a surface loop of a fluorescent
  protein, holds the barrel out of shape so its chromophore never forms — until the target binds,
  folds the binder, lets the barrel settle, and the chromophore matures green, for good.
- **Shot built first, and why:** the only shot. The brief asks for the mechanism, and the mechanism
  is one continuous causal chain, so it is staged as a single unbroken 26 s take rather than cuts.
- **Subject and structures:**

  | PDB | What it is | State | Used for | Evidence level |
  | --- | --- | --- | --- | --- |
  | 5E95 | H-Ras (chain A) + monobody NS1 (chain B), 1.4 Å | GDP-bound, complexed | the receptor fold, the target fold, the binding pose, GDP/Mg | experimental |
  | 1EMA | GFP S65T, 1.9 Å | matured chromophore | a **stand-in** generic β-barrel and its chromophore geometry | experimental (as a stand-in) |
  | — | the ATOM chimera | dark, unliganded | modelled in `chimera.py`: receptor placed outside the FP loop, linkers drawn, strain from ANM modes | proposed / illustrative |

- **Claims to verify numerically** (all measured in `chimera.py`, tested in `tests/test_atom.py`):
  - both published cp sites lie away from the H-Ras interface (MB1 40/41 → 14.9 Å, MB2 64/65 → 27.1 Å;
    the film uses MB2, as y-ATOM_RAS does);
  - the protocol's linker rule (N-to-C distance ÷ 1.5 Å) reproduces its own 18-residue monobody
    linker: 27.9 Å → 18.6 residues;
  - the chromophore sits at the barrel's centre (2.3 Å from the CA centroid);
  - the modelled dark state keeps covalent geometry (max bond strain 0.069 Å after relaxation);
  - the bound ligand never interpenetrates the sensor (worst gap 2.29 Å vs the deposited
    complex's own closest contact, 2.72 Å).

- **Beats:** editorial timing, not molecular time.

  | Screen time | Beat | Evidence level |
  | --- | --- | --- |
  | 0–6 s | the strained, dark sensor | proposed (Sekhon 2023 Fig. 1c); the strain itself illustrative |
  | 6–11 s | H-Ras diffuses in and binds | experimental pose; approach illustrative |
  | 11–18 s | the strain resolves, both domains settle | illustrative |
  | 18–23 s | the chromophore matures and lights | experimental outcome; the timing compressed |
  | 23–26 s | the bright, bound sensor holds | experimental |

- **Motion:** one clock, 1 s of film ≈ 1 ns, with a 2-frame exposure blur. Thermal motion is ANM
  normal modes scaled to 0.8 Å node RMSF (measured backbone RMSF 0.29 Å, side chain 0.50 Å), and
  H-Ras approaches by rigid-body Brownian diffusion from Perrin prolate-spheroid friction
  (D_t 14.6 Å²/ns, D_r 0.022 rad²/ns), tethered. See `docs/motion.md`. The folding and maturation
  beats are **not** on that clock — maturation really takes hours (t½ ≈ 7 h) — and the on-screen
  timescale line says so at each beat.
- **Look:** dark field (near-black blue-grey), so the film's single brightness change reads. Slate
  teal barrel, blue-grey monobody, plum H-Ras, red linkers (as in the papers' figures), gold GDP/Mg.
  Cartoon ribbons throughout; the chromophore alone is ball-and-stick, colourless before maturation
  and green after, with a point light and bloom for the glow.

## Deliverables

- **Format:** 1920×1080, 24 fps, 624 frames (26 s), narrative one-shot (not a loop: turn-on is irreversible).
- **Versions:** labelled and clean.
- **Files:** MP4 (H.264) + WebM (VP9) + poster PNGs, in `delivery/atom/`.

## Constraints, assumptions and open questions

- **No ATOM structure exists.** The chimera's geometry is a model built here, not a measurement.
  Everything about the dark state is labelled `PROPOSED MECHANISM · SEKHON ET AL. 2023 FIG. 1c` on screen.
- **1EMA stands in** for the paper's circularly permuted YFP/Clover (FP2, β8–β9), which has no suitable
  deposited structure. The YFP's own permutation is therefore not depicted.
- **The real chimera has no peptide linker between FP and binder.** Rigid domain placement leaves
  8.5–10.2 Å junction gaps, drawn as modelled connections.
- **The dark state has no chromophore at all** (Sekhon 2023 Fig. 3a: neither the 514 nm nor the
  400 nm species). The film shows the deposited matured CRO geometry coloured neutral, because a
  protein-scale film cannot show an absent molecule; the caption carries the point instead.
- Binding affinity Kd 3.96 µM and maturation k_on 0.094 h⁻¹ are the paper's; turn-on is
  22.9 ± 4.4× in cells and >100× in vitro.
