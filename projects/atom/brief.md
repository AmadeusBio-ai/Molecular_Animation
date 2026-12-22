# ATOM biosensor: building a TEM-1 switch (Mb27 / MLKL)

<!-- One page, written before building and updated if the brief changes (docs/workflow.md, step 1). -->

> Cast: **Mb27 + MLKL + TEM-1**. Payoff: **substrate cleaved at the active site**.
> Scope: **build, then bind, then cleave** — one film, roughly 30–35 s. Honesty: the cut and the
> insertion are **illustrative** — a design schematic, not a physical event. Every beat's evidence
> level is recorded in `record.md` and in the shot script, and **not** shown on screen (see
> "On-screen labelling" below).

## Interpretation

- **The one idea:** a monobody is cut open at a loop, its original ends joined by a new linker, and
  the re-made protein dropped into a loop of an enzyme — so that the enzyme only works when the
  monobody's target arrives.
- **Shot built first, and why:** the only shot. The construction is one continuous causal chain, so
  it is staged as a single unbroken take rather than cuts.
- **Subject and structures:**

  | PDB | What it is | Used for | Evidence level |
  | --- | --- | --- | --- |
  | 7JW7 | Mb27 monobody (chain B) bound to MLKL (chain A), 2.63 Å | the monobody fold, the binding pose, the epitope, and **MLKL's pseudokinase domain as crystallised** (residues 191–470; no other MLKL domain appears) | experimental |
  | 1BTL | TEM-1 β-lactamase, 1.8 Å | the host fold, the Ambler 197 insertion loop, the S70 active site | experimental |
  | — | CENTA, the lysate assay's substrate (PubChem CID 133358, 35 heavy atoms) | the **substrate's identity**: its atoms and bonds | experimental (chemical structure) |
  | 2ZQ9 | Toho-1 (class A, E166A/R274N/R276N) acylated by cephalothin, 1.07 Å | the **cut state**: the 22-atom fragment that CENTA and cephalothin share once the ring is open and the leaving group gone, carried onto 1BTL by superposition | experimental (in a TEM-1 relative) |
  | 5HLD | *E. coli* PBP1b acylated by CENTA itself, 2.31 Å | evidence only: CENTA loses its leaving group and leaves this same fragment on the serine | experimental (not drawn) |
  | `sources/models/s1_apo_tem1_a197_cpmb27_g71_guo_model_0.pdb` | the T1 chimera, **apo**, one chain of 376 residues, from the requester's Boltz-2 run | **the film's chimera geometry**: domain placement and both junctions | computational model |
  | — | intact CENTA in the site, and its leaving group (13 atoms) | the 2ZQ9 fragment with its C8–N5 bond re-formed, and the nitrothiobenzoate group built on at C3′ | illustrative |

- **Claims verified numerically** (measured here from the coordinates; to be re-measured at build and
  covered by `tests/test_atom.py`):

  | Claim | Measured |
  | --- | --- |
  | The G71 cut site is `SP*GV` | S69-P70-G71-V72 ✓ |
  | The G47 cut site is `TG*GN` | T45-G46-G47-N48 ✓ |
  | Mb27's epitope for MLKL | 32, 34, 36, 37, 39 · 55, 56, 57 · 81, 83–87 ✓ (BC, DE and FG loops; matches the round-2 design) |
  | G71 lies away from the epitope | 25.1 Å from MLKL, against G47's 12.0 Å — the reason the film uses G71 |
  | The linker rule reproduces the 18-residue linker | N-to-C 25.9 Å ÷ 1.5 = 17.3 residues ✓ |
  | Ambler 197 is the insertion residue | E197, in the `…LTGE | LLT…` loop ✓ |
  | The catalytic nucleophile | S70, with K73, S130 and E166 ✓ |
  | The insertion site is not the active site | 197 is 25.4 Å from S70 — far enough to stage both in one frame |

- **Beats:** editorial timing, not molecular time. About 35.5 s at 24 fps (852 frames).

  | Screen time | Beat | Evidence level |
  | --- | --- | --- |
  | 0–4 s | Mb27 alone, turning, as one unbroken chain whose only free ends are its N- and C-termini; its loops named | experimental (7JW7) |
  | 4–9 s | the cut at G71: the loop, closed until now, breaks at 70/71 and the two new ends draw apart | **illustrative — a design step, not a physical event** |
  | 9–14 s | the red 18-residue linker joins the original termini | illustrative |
  | 14–20 s | TEM-1 appears with its 197 loop closed; the loop opens as E197 is removed, and the permuted monobody is carried into it | illustrative; the TEM-1 fold experimental |
  | 20–26 s | MLKL drifts into frame and binds the epitope; the chimera holds still | binding pose experimental (7JW7); approach from measured diffusion rates |
  | 26–35.5 s | the camera pushes into the active site; whole CENTA reaches S70 and is held; S70 bonds to it as the β-lactam ring opens; the second bond breaks and the leaving group drifts out | catalytic residues experimental (1BTL); the cut fragment experimental (2ZQ9, superposed); the intact state, the path between and the release **illustrative** |

- **On-screen labelling.** The labelled version carries **a one-line caption per beat, the two
  timescale labels, and six pointers** — and nothing else. There is no header and there are **no
  evidence tags**: the director decided on 2026-12-22 that the tags crowded the frame, and that the
  evidence levels belong in `record.md` and in the shot script's header, where they are stated in
  full. This is a departure from `AGENTS.md`, which asks for the evidence level on screen when a film
  is labelled; the trade is recorded here and repeated in `record.md` so no reader of either document
  is left thinking the film labels its own evidence. The captions, in order: *Mb27 — active MLKL
  monobody* · *Cut the monobody for circular permutation* · *Join the old ends* · *Insert the monobody
  into allosteric TEM-1* · *MLKL binding* · *TEM-1 turns on*. The pointers name the BC · DE · FG
  loops, G71, the 18-residue cp linker, MLKL's pseudokinase domain, the substrate (labelled
  *Substrate*, not CENTA; the director's choice) and Ser70.
- **Motion:** one clock for the thermal and diffusive motion, 1 s of film ≈ 1 ns, with exposure blur,
  as in the previous film (`docs/motion.md`). The cut, the linker and the insertion are **not** on
  that clock and are not physical motions at all. The timescale label is therefore shown only over
  the first beat and from the binding beat to the cut in the substrate, and is absent across the three
  construction beats and the chemistry —
  that absence is now the only on-screen signal that those beats are not on the clock, so the record
  carries the claim in words.
- **Representation.** Every protein is a **cartoon ribbon** throughout — Mb27, TEM-1 and MLKL alike.
  Two exceptions, both at the final push-in: the **β-lactam substrate is ball-and-stick** from the
  moment it appears, and the **four catalytic residues (S70, K73, S130, E166) show their side chains
  as sticks**, and only they. No other side chain is ever drawn, and the rest of TEM-1 stays a ribbon
  behind them, so the active site is the only place in the film with atomic detail.
- **The monobody turns to present the join.** At the bench pose the old termini, and the arc that joins
  them, face away from the lens (measured: the arc's outward normal dots −0.8 with the direction to the
  camera), so the first cut drew the linker hidden behind the barrel. The monobody now turns to bring the
  join to the camera (dot +1.0) while the linker is drawn, and turns back before it travels. The turn is
  presentation, not motion of the molecule, and `record.md` says so.
- **Loop motion: floppy apo, settled holo.** Mb27's three binding loops — BC (32, 34, 36, 37, 39),
  DE (55, 56, 57) and FG (81, 83–87) — carry raised thermal amplitude for the whole film until MLKL
  seats, then ease down to **the same amplitude as the rest of the fold**: they stop standing out,
  but still breathe with everything else. They are not frozen; a frozen loop beside a moving fold
  reads as a rendering fault rather than a result, and the apo/holo contrast is already carried by
  the drop in amplitude. This is the mechanism's visual argument — the loops quieten because the
  target holds them. Same `APO_DISORDER` device as the previous film, applied to the named epitope
  loops rather than the whole domain, and illustrative (stated in `record.md`). The record reports measured loop
  RMSF in both windows, as the previous film did.
- **The insertion is shown by matching colours and a close-up** (the director's choice, 2026-12-22). The two
  ends that will join share a colour: TEM-1's 196 with Mb27's 71 in violet, Mb27's 70 with TEM-1's 198 in pale
  yellow, four residues on each side and the junction glycine between them. Mb27's ends take their colour at
  the cut and TEM-1's as it appears. The camera closes on the 197 loop while the junctions knit, then pulls
  back for MLKL as the colours drain to orange and blue. The colours are unlit and are a reading aid, not a
  property of the residues; `record.md` says so.
- **The 197 loop starts closed, as the G71 loop does** (the director's choice, 2026-12-22). TEM-1 appears as one
  unbroken chain through E197, drawn at its 1BTL position. Once TEM-1 is fully visible both links to E197 break
  and it goes, because Guo's rule deletes it. Only E197 is removed: the rest of the fold does not open or move.
  Like the cut in Mb27, this is a change of DNA sequence drawn as a move.
- **How MLKL enters.** Its seated position is fixed by the superposition; the approach runs that
  backwards. MLKL starts ~150 Å out along the binding direction, off frame, and comes in on a
  smootherstep track carrying **full rigid-body Brownian motion** from its own Perrin friction, as
  the previous film's ligand did — tethered so it stays in the composition, and seated a few frames
  before the beat ends. **The chimera does not move to meet it**: it is the stage anchor, the camera
  never recentres on MLKL, and only MLKL travels.
- **Nothing interpenetrates.** Once seated, MLKL's binding face carries the monobody's own motion,
  fading into MLKL's own away from the interface, so the two faces move as one and the deposited contacts
  hold while both proteins breathe (two independently moving faces collided); a steering correction keeps
  a minimum gap on the way in. The gap is swept on **every** frame from the
  start of the approach to the end of the film and reported against the deposited complex's own
  closest contact, as the previous film did.
- **Look:** carried over from the delivered ATOM film — dark field (near-black blue-grey), cartoon
  ribbons, shallow depth of field — with the two domain colours replaced:

  | Element | Colour |
  | --- | --- |
  | Monobody (Mb27, and its permuted form) | **Prussian blue, lifted** — `#1F567C` to `#68A4CC`. Literal Prussian blue (`#003153`) was tried and rejected: on this backdrop its unlit half is the backdrop, and the fold loses its edges |
  | TEM-1 β-lactamase | **orange** — `#D67626` to `#F6B066` |
  | The cp linker | red, `#BA483E` to `#E07466`, as in the papers' figures. The 197 junctions are single glycines, not linkers, and are not coloured red |
  | MLKL | **teal** — `#1E7A74` to `#6FC6BE`. Chosen from five cool candidates as the furthest from the monobody blue; sea green was rejected because green becomes the meaning of "cleaved" at the glow beat |
  | The paired ends at the insertion | **violet** `#9E5CEC` (196 and 71) and **pale yellow** `#FFE880` (70 and 198), unlit, from the cut until the close-up ends |
  | CENTA, before cleavage | **dull green** — `#4E7A52` to `#7D9E80`: desaturated and unlit, so it sits quietly in the active site with no emission |
  | Both cut pieces | **lime, lit**, spreading outward from the cut — `#4ACD48`, with emission, a lime point light and bloom. The first cut (2026-12-22) kept one hue for both states, so the product only lit up; on the frames the director found it read as off-white, because `attr_material` tints emission 40 per cent toward warm white and the pale base pinned the green channel. The product now **changes colour as well as lighting up**: a project-local material pulls the base to lime as the emission rises. This is a departure from "one hue, two states" and `record.md` must say so |
  | S70, K73, S130, E166 | picked out of the orange ribbon at the push-in |

## Deliverables

- **Format:** 1920×1080, 24 fps, 852 frames (35.5 s), narrative one-shot (not a loop).
- **Versions:** labelled and clean.
- **Files:** MP4 (H.264) + WebM (VP9) + poster PNGs, in `delivery/atom/`.

## Constraints and assumptions

- **The substrate is CENTA** (the director's choice, 2026-12-22, replacing the trimmed penicillin core of
  1FQG). It is the chromogenic substrate of the lysate assay, and as a cephalosporin with a leaving group it
  separates into **two pieces**, which a penicillin does not. CCF4-AM (live cell) is cut at the same bond, but
  its two dyes would crowd the frame and no deposited complex was found.
- **What is cut, and what falls off.** The enzyme cuts **one** bond, the β-lactam C8–N5, and S70 becomes bonded
  to C8. The C3′–S bond then breaks by electron rearrangement, not by the enzyme, and releases the
  nitrothiobenzoate group. The film shows the ring opening first and the release second. That order is reported
  for related enzymes; no source was found that settles it for TEM-1, and `record.md` must say so.
- **The cut state is a crystal structure, moved.** 2ZQ9 superposes on 1BTL over 206 of 259 residues at 0.93 Å,
  which puts C8 1.8 Å from S70's OG: a little long for a bond, so it is adjusted slightly at build and the
  adjustment is reported. 2ZQ9 carries E166A, R274N and R276N; only its ligand is used, and the TEM-1 on screen
  is wild-type 1BTL.
- **The intact state is a reconstruction.** C8–N5 is re-formed (2.55 Å open, to about 1.35 Å), the molecule is
  lifted off S70, and the leaving group is built on at C3′ and placed clear of TEM-1. It is not a deposited
  Michaelis complex. The beat runs from a modelled start to a measured end, and the exit path is modelled.
- **1FQG is no longer drawn.** Its ligand only marks where the pocket opens when the stage is posed, so the
  approved framing of the earlier beats is unchanged.
- **The film stops at the acyl-enzyme.** The larger piece stays on S70. The water step that frees it is not shown.
- **The cleavage is the payoff, so the camera goes to it.** The film ends on a close-up here, turned and
  held 56–58 Å back so that both pieces of the substrate stay in frame after the cut: the
  last beat leaves the whole-complex framing and moves into the active site, so the ring opening is
  the largest thing on screen rather than a few atoms moving inside an orange ribbon. **The product glows
  once the bond breaks** — emission and bloom on the cut fragments, carrying the film's single
  brightness change, as the chromophore did in the previous film. Before this beat, both domains stay in
  frame except in the short close-up on the 197 loop.
- **The glow is a reading convention, not the assay's photophysics.** It says "this bond is now cut",
  which is what the film is about. CENTA is
  chromogenic: its released group is **yellow** (read at 405 nm) and emits no light. Nor does the lime stand
  for CCF4-AM, whose cleavage shifts emission from green to blue. Nothing on screen says so — the
  film carries no evidence tags — so `record.md` must state plainly that the product's light is a
  reading convention and not a measured spectrum.
- **What the cleavage beat does and does not claim.** It claims that the enzyme's active site cuts a
  β-lactam ring, which is what TEM-1 does, and that the catalytic residues are where 1BTL puts them.
  The substrate is a real one and the cut fragment's pose comes from a crystal of a related enzyme. It does
  not depict a measured trajectory or a measured TEM-1–CENTA complex, and `record.md` says so.
- **No experimental structure of this chimera exists.** The chimera on screen is the requester's
  **Boltz-2 prediction**, a computational model and not a measurement, labelled as such throughout.
  Checked on arrival and consistent with the design in every respect: cassette at model residues
  173–284 (112 aa), the 18-residue GS linker at 201–218, Guo-exact single-glycine junctions at
  172/173 and 284/285, and S70, K73, S130 and E166 landing on the right residues (model 45, 48,
  105, 141).
- **Model confidence is uneven, and the film should respect it.** Mean pLDDT is 97 across TEM-1,
  74.8 across the monobody cassette and **47.2 across the cp linker** — the linker's path is close
  to a guess, which is what a flexible GS linker should look like. The film therefore draws the cp
  linker as a loose, mobile connection rather than a defined path, and says in the record that its
  conformation carries no confidence.
- **The model is apo; MLKL comes from the crystal structure.** The supplied prediction has no
  ligand. The binding beat therefore superposes **7JW7's Mb27 onto the model's cassette** and
  carries **MLKL's crystal coordinates** across with that fit, so the Mb27–MLKL interface on screen
  is the deposited one, atom for atom, and only its placement in the chimera is modelled. The fit's
  RMSD is measured at build and reported. No holo prediction is used.
- **The cut and the permutation are schematic.** No protein cuts itself and re-joins its ends. These
  beats depict a change of DNA sequence, drawn as a move so the viewer can follow it. **Nothing on
  screen says so**, now that the evidence tags are gone: the caption *Cut the monobody for circular
  permutation* names the design step but does not mark it as a schematic. `record.md` must therefore
  state it as a known limit, and anyone quoting a frame from these beats needs that caveat with it.
- **Mb27 residues 1–9 are unlocated in 7JW7** (REMARK 465), and residues 1–5 are a crystallisation
  leader that the wet-lab cassette drops. The film shows residues 10–98.
- **The junctions are one glycine each, not linkers — and they are drawn.** Guo's rule deletes E197
  and puts a single glycine on each side, and the Boltz-2 model builds exactly that (model 172/173 and
  284/285), so the chain is continuous and no gap has to be bridged. The first cut drew nothing there, and
  the cassette read as a domain parked beside the enzyme rather than inserted into it. Each junction is now
  a short tube, knitted in as the cassette seats, coloured **from the host's orange to the monobody's blue
  along its length** — never the linker's red, because calling them linkers would misstate the construct.
  Measured at build: 4.3 Å and 5.5 Å between the CA atoms they join, both inside one glycine's 7.6 Å reach.
- **MLKL's pseudokinase domain alone cannot execute necroptosis** — the film shows a binding event,
  not a cell-death event, and should not imply one.
- Mb27's *K*d for MLKL is 75 ± 14 nM, measured on the **unpermuted** monobody; permutation and
  insertion cost affinity (the published ATOM range is 3.8× to 240×). If the film quotes a number,
  it quotes that one with that caveat.
