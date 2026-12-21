# miRFP670nano3: biliverdin in its pocket

## Request (the user, in a Claude Code session, 2026-12-17)

> "I want a movie of mirfp670nano3 pdb 7LSC
> show only a single chain.
> after 3 seconds zoom in on the biliverdin molecule
> colour the protein chain dark red. protein in cartoon view
> colour the biliverdin pink in atom view
>
> ask me any clarifying questions"

Answers to the clarifying questions (same session):
- **Length:** 8 s: 0–3 s the whole chain turning slowly, 3–5 s zoom in, 5–8 s hold on the biliverdin with a slow orbit.
- **Biliverdin:** pink ball-and-stick (every atom pink).
- **Occlusion:** the cartoon in front of the biliverdin fades as the camera closes in.
- **Extras:** labelled and clean versions; Cys86 drawn as ball-and-stick, showing the covalent attachment; gentle thermal motion.

- **Source documents:** none beyond the request. **References:** none.

## Interpretation

- **The one idea:** a near-infrared fluorescent protein carries its chromophore, biliverdin, covalently bound inside its fold.
- **Shot:** the single shot that was asked for.
- **Subject and structures:**

  | PDB | What it is | State | Used for | Evidence level |
  | --- | --- | --- | --- | --- |
  | 7LSC | miRFP670nano3, X-ray 1.8 Å, four chains (A–D) | biliverdin-bound (component JRA) | chain B: cartoon, biliverdin, Cys86 | experimental |

  - **Why chain B:** it is complete (residues 1–147, no gaps) with no alt-locs. Chain A carries extra tag residues (−13…0) and an alt-loc at residue 51.
  - **The deposited assembly:** an author-defined tetramer. The film shows one chain, as asked, and makes no claim about the oligomeric state.
- **Claims verified numerically** (`pocket.py`, `tests/test_mirfp670nano3.py`):
  - Biliverdin has 43 atoms (JRA 900).
  - The thioether bond Cys86 SG – biliverdin CAC is 1.70 Å.
  - Chain B has no gaps.
  - The pocket has an open side: from it, 2 atoms lie on the line of sight to the biliverdin, against a median of 27 over all directions.
- **Beats:**

  | Screen time | Beat | Evidence level |
  | --- | --- | --- |
  | 0–3 s (frames 1–72) | Whole chain, slow turn; title | experimental coordinates, editorial camera |
  | 3–5 s (72–120) | Zoom to the biliverdin; the cartoon in front fades (frames 80–112) | experimental; the fade is editorial |
  | 5–8 s (120–192) | Slow orbit around the biliverdin and Cys86; labels | experimental |

- **Motion:** 1 s of film = 1 ns. Elastic-network normal modes calibrated to a 0.8 Å node RMSF, with the biliverdin riding rigidly on Cys86. Illustrative, from measured rates (`docs/motion.md`), and tagged on screen.
- **Look:**
  - the template's pale studio backdrop;
  - the protein as a dark-red cartoon (sRGB 104,14,22 → 142,26,34) from the deposited secondary structure;
  - biliverdin as pink ball-and-stick (238,112,168 → 252,156,198);
  - Cys86 (CA–CB–SG) in ball-and-stick, with lighter-red carbons and a yellow sulfur.

## Deliverables

- **Format:** 1920×1080, 24 fps, 8 s (192 frames), narrative (not a loop).
- **Versions:** labelled and clean.
- **Files:** MP4 (H.264) + WebM (VP9) + a poster PNG, in `delivery/mirfp670nano3/`.

## Constraints, assumptions and open questions

- **This Mac:** no full-quality renders locally (`CLAUDE.local.md`). The final take is for the HPC; local work stops at previews.
