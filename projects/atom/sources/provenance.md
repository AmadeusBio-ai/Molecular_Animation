# Sources

The two papers this film is built from are **not committed here**. They are the requester's own PDF
copies, held outside the repository in `../resources/papers/`. The 2023 Nature Methods paper is not
open access; the 2025 Bio-protocol paper is CC BY-NC. Neither licence covers redistribution in a
public repository, so only the citations and the extracted facts are recorded.

## 1. Sekhon N., Ha S.J., Loh S.N. (2023)
**"Adaptable, turn-on maturation (ATOM) fluorescent biosensors for multiplexed detection in cells."**
*Nature Methods* **20**, 1920–1929. The primary source for the mechanism.

Facts used:
- y-ATOM_RAS = monobody MB2_RAS inserted at FP loop FP2 (β8–β9) of a YFP-family barrel (Table 1).
  The other loops tried were FP1 (β7–β8) and FP3 (β10–β11).
- Turn-on 22.9 ± 4.4-fold in cells, >100-fold in vitro.
- Kd 3.96 µM for the H-Ras target.
- Maturation rate k_on 0.094 h⁻¹, i.e. t½ ≈ 7 h.
- The dark state has **no chromophore at all**: neither the 514 nm matured species nor the 400 nm
  protonated intermediate is detectable (Fig. 3a).
- Turn-on is **irreversible**: excess competitor does not dim a matured sensor (Supp. Fig. 5).
  This is why the film is a one-shot and not a loop.
- Fig. 1c gives the mechanism the film depicts. The paper presents it as a **proposed** model, not a
  measurement, and the Discussion speculates about a loop-closure entropy contribution. The film
  tags this beat `PROPOSED MECHANISM` on screen.

## 2. Sekhon N., Ha S.J., Loh S.N. (2025)
**"Construction and characterization of adaptable turn-on maturation biosensors."**
*Bio-protocol* **15**(6), e5239. CC BY-NC. The source for the design rules.

Facts used:
- Circular permutation sites are chosen at the sequence patterns `TG*GN` (MB1, residues 40/41) and
  `KP*GV` (MB2, residues 64/65) of the monobody.
- Linker length is set by the native N-to-C terminal distance divided by 1.5 Å per residue.
- Monobodies use an 18-residue GS linker joining the native termini.
- There is **no peptide linker** between the fluorescent protein and the binding domain: the binder's
  new termini are fused straight into the FP loop.

## Structures

Fetched with `python pipeline.py pdb`, checksums in `assets/pdb/SHA256SUMS`. PDB data are CC0.

| PDB | Citation | Role |
| --- | --- | --- |
| 5E95 | Spencer-Smith et al. (2017) *Nat. Chem. Biol.* **13**, 62–68 | H-Ras (chain A, GDP/Mg) with monobody NS1 (chain B), 1.4 Å |
| 1EMA | Ormö et al. (1996) *Science* **273**, 1392–1395 | GFP S65T, 1.9 Å; a stand-in generic β-barrel with a matured chromophore |

No structure of an ATOM sensor has been deposited. The chimera in this film is modelled in
`chimera.py` and is labelled as such.

## Substrate (2026-12-22)

- `centa-cid133358-3d.sdf`: CENTA, PubChem CID 133358, computed 3D conformer, downloaded unchanged from PubChem
  (<https://pubchem.ncbi.nlm.nih.gov/compound/133358>). Used for atoms, bonds and bond lengths, not for the pose.
- 2ZQ9: Toho-1 E166A/R274N/R276N acylated by cephalothin, 1.07 Å. The cut fragment's pose.
- 5HLD: *E. coli* PBP1b with acyl-CENTA, 2.31 Å. Evidence only; not in `assets/pdb/`.
