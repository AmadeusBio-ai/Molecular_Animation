"""The science of the ATOM T1 construction shot, in pure numpy (tests/test_atom.py).

The film builds one molecule on screen: the monobody **Mb27** (7JW7 chain B) is cut at G71, its original
termini are joined by an 18-residue linker, and the permuted cassette is dropped into **TEM-1**
beta-lactamase (1BTL) at Ambler 197 -- the ATOM design rule of Guo et al., as realised in the requester's
Boltz-2 model of the T1 construct. **MLKL** (7JW7 chain A) then binds the monobody's epitope, and a
beta-lactam (the 1FQG `PNM` ligand, de-benzylated) is cut open at S70.

Everything drawn is deposited coordinates. The model supplies only *placement*:

1. `cassette_map`   finds, by sequence, where Mb27's two permuted halves and the GS linker sit in the model,
   and checks the design: the cut motif, the 18-residue linker, the single-glycine junctions at 197.
2. `tem_map`        maps 1BTL's Ambler numbering onto the model's TEM-1 residues, skipping the two junction
   glycines, so the catalytic tetrad can be found in both.
3. `fit`            Kabsch transforms: 7JW7's Mb27 onto the model's cassette (which carries MLKL's crystal
   coordinates across unchanged, so the interface on screen is the deposited one), 1BTL onto the model's
   TEM-1, and 1FQG onto 1BTL (the ligand's pose only; 1FQG's host is the E166N mutant and is not used).
4. `intact_lactam`  reconstructs the **before** state. 1FQG is the acyl-enzyme: C7-N4 is already open at
   2.27 A and C7 sits 1.38 A from S70's OG. Re-forming C7-N4 and lifting the core off S70 is a position-based
   constraint solve on the deposited core, and is tagged illustrative.
5. `linker_arc`, `cut_offsets`, `approach_track`, `docking_path`  the drawn parts: a loose arc for the cp linker (the model's
   own linker path carries pLDDT 47, i.e. no confidence), the schematic opening at the cut, and MLKL's
   approach.
6. `shared_face`, `clear_path`, `least_shift`  what keeps the docked interface intact while both proteins breathe.
"""
import numpy as np

# --- structures
MB_PDB, MB_CHAIN = '7JW7', 'B'                  # Mb27 monobody, 2.63 A
MLKL_CHAIN = 'A'                                # MLKL pseudokinase domain, 191-470, same entry
TEM_PDB, TEM_CHAIN = '1BTL', 'A'                # TEM-1 beta-lactamase, wild type, 1.8 A
ACYL_PDB, ACYL_CHAIN = '1FQG', 'A'              # TEM-1 E166N acyl-enzyme: the ligand's pose only
SUBSTRATE = 'PNM'                               # benzylpenicillin, open-ring, covalent on S70
MODEL_PDB = 'sources/models/s1_apo_tem1_a197_cpmb27_g71_guo_model_0.pdb'   # Boltz-2, apo T1 construct

# --- the design (brief.md; every number here is re-measured at build)
MB_RANGE = (10, 98)                             # 7JW7 locates 10-98; 1-9 are unlocated, 1-5 a leader
CUT_AFTER = 70                                  # cut between P70 and G71: the motif S69-P70-G71-V72
CUT_MOTIF = 'SPGV'
ALT_CUT_AFTER = 46                              # the other motif, T45-G46-G47-N48: rejected, it is too close
ALT_CUT_MOTIF = 'TGGN'
EPITOPE = {'BC': (32, 34, 36, 37, 39), 'DE': (55, 56, 57), 'FG': (81, 83, 84, 85, 86, 87)}
LINKER_RULE_A_PER_RES = 1.5                     # protocol: linker residues = N-to-C distance / 1.5 A
CP_LINKER_RESIDUES = 18
INSERTION_RESIDUE = 197                         # Ambler: E197 is deleted, one glycine on each side
GLYCINE_REACH_A = 7.6                           # two CA-CA steps: how far one glycine can bridge
CATALYTIC = {'S70': 70, 'K73': 73, 'S130': 130, 'E166': 166}
NUCLEOPHILE = 70
IFACE_CUTOFF = 4.5                              # A, heavy-atom contact defining an interface

# The de-benzylated core: the fused beta-lactam + thiazolidine of PNM, with its benzyl side chain removed.
BENZYL = ('N14', 'C15', 'O16', 'C17', 'C18', 'C19', 'C20', 'C21', 'C22', 'C23')
LACTAM_BOND = ('C7', 'N4')                      # the bond that is open in 1FQG and cut in the film
LACTAM_BOND_A = 1.40                            # the intact amide C-N length
MICHAELIS_LIFT_A = 3.2                          # C7 to S70 OG before attack: close, not bonded

AA3 = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G',
       'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S',
       'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}


# ----------------------------------------------------------------------------- reading a predicted model

def read_pdb(path, hydrogens=False):
    """A PDB file as an atom table (the columns `molanim.structure` uses, plus `bfactor`).

    `molanim.structure` reads mmCIF; the requester's Boltz-2 model is a plain PDB, so this is the project's
    own reader. Boltz writes the per-residue pLDDT in the B-factor column, which `model_confidence` reads.
    """
    cols = {k: [] for k in ('chain', 'resi', 'resn', 'name', 'alt', 'element', 'occupancy', 'model', 'bfactor')}
    xyz = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(('ATOM  ', 'HETATM')):
                continue
            element = (line[76:78].strip() or line[12:16].strip()[:1]).upper()
            if not hydrogens and element in ('H', 'D'):
                continue
            cols['chain'].append(line[21])
            cols['resi'].append(int(line[22:26]))
            cols['resn'].append(line[17:20].strip())
            cols['name'].append(line[12:16].strip())
            cols['alt'].append(line[16].strip() or '.')
            cols['element'].append(element)
            cols['occupancy'].append(float(line[54:60] or 1.0))
            cols['model'].append(1)
            cols['bfactor'].append(float(line[60:66] or 0.0))
            xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    table = {k: np.array(v) for k, v in cols.items()}
    table['resi'] = table['resi'].astype(int)
    table['model'] = table['model'].astype(int)
    for k in ('occupancy', 'bfactor'):
        table[k] = table[k].astype(float)
    table['xyz'] = np.asarray(xyz, float).reshape(-1, 3)
    return table


def ca_map(table):
    """{residue number: CA position} of one chain."""
    m = table['name'] == 'CA'
    return {int(r): x for r, x in zip(table['resi'][m], table['xyz'][m])}


def sequence(table):
    """(residue numbers, one-letter sequence) of one chain, in residue order, from its CA atoms."""
    m = table['name'] == 'CA'
    resi, resn = table['resi'][m], table['resn'][m]
    order = np.argsort(resi)
    return [int(r) for r in resi[order]], ''.join(AA3.get(str(n), 'X') for n in resn[order])


def model_confidence(table, residues):
    """Mean pLDDT (Boltz writes it per residue in the B-factor column) over `residues`."""
    m = table['name'] == 'CA'
    per_res = {int(r): float(b) for r, b in zip(table['resi'][m], table['bfactor'][m])}
    vals = [per_res[r] for r in residues if r in per_res]
    return round(float(np.mean(vals)), 1) if vals else float('nan')


# ----------------------------------------------------------------------------- the design, read off the model

def cassette_map(model, monobody, cut_after=CUT_AFTER, mb_range=MB_RANGE):
    """Where the permuted monobody sits in the chimera model, found by sequence, not by assumption.

    The cassette is `cut_after`+1..C-terminus, then the cp linker, then the native N-terminus..`cut_after`.
    Returns a report with the two halves' model spans, the implied linker span, the full cassette span, and
    `pairs`: [(monobody residue, model residue), ...] for every residue the two share, for the Kabsch fit.
    """
    mres, mseq = sequence(model)
    bres, bseq = sequence(monobody)
    lo, hi = mb_range
    i_lo, i_hi, i_cut = bres.index(lo), bres.index(hi), bres.index(cut_after)
    head, tail = bseq[i_cut + 1:i_hi + 1], bseq[i_lo:i_cut + 1]        # after the cut, then before it
    i_head, i_tail = mseq.find(head), mseq.find(tail)
    if i_head < 0 or i_tail < 0 or i_tail <= i_head:
        raise ValueError('the permuted monobody was not found in the model sequence')
    pairs = ([(bres[i_cut + 1 + k], mres[i_head + k]) for k in range(len(head))]
             + [(bres[i_lo + k], mres[i_tail + k]) for k in range(len(tail))])
    linker = (mres[i_head + len(head)], mres[i_tail] - 1)
    return {
        'head_residues': [cut_after + 1, hi], 'head_model': [mres[i_head], mres[i_head + len(head) - 1]],
        'tail_residues': [lo, cut_after], 'tail_model': [mres[i_tail], mres[i_tail + len(tail) - 1]],
        'between_model': list(linker), 'between_length': linker[1] - linker[0] + 1,
        'between_sequence': mseq[i_head + len(head):i_tail],
        'cassette_model': [mres[i_head], mres[i_tail + len(tail) - 1]],
        'cassette_length': mres[i_tail + len(tail) - 1] - mres[i_head] + 1,
        'pairs': pairs,
    }


def tem_map(model, host, cassette_model):
    """{Ambler residue of `host` (1BTL): model residue}.

    The model keeps the host's order but renumbers from 1 and inserts the cassette plus one glycine on each
    side of it, so the two are matched by walking in order and stepping over the junction glycines. Ambler
    numbering omits 239 and 253, which is why this cannot be an arithmetic offset.
    """
    mres, _ = sequence(model)
    hres, _ = sequence(host)
    lo, hi = cassette_model
    before = [r for r in mres if r < lo]
    after = [r for r in mres if r > hi]
    n_before = len(before)
    if len(hres) < n_before:
        raise ValueError('the model holds fewer host residues before the cassette than the host has')
    out = {r: before[k] for k, r in enumerate(hres[:n_before])}
    # Guo's rule deletes the insertion residue and puts a glycine on each side: `before` ends on the first
    # junction glycine (it takes the deleted residue's slot) and `after` starts on the second.
    out.update({r: after[k + 1] for k, r in enumerate(hres[n_before:]) if k + 1 < len(after)})
    return out


def motif_at(table, cut_after, flank=2):
    """The `flank`x2 residues straddling the cut, as one-letter codes: the sequence motif the design names."""
    res, seq = sequence(table)
    i = res.index(cut_after)
    return seq[i - flank + 1:i + flank + 1]


def residue_min_distance(table, resi, other_xyz):
    """Closest heavy-atom approach (A) of one residue of `table` to `other_xyz`."""
    sel = table['xyz'][table['resi'] == resi]
    if not len(sel):
        raise ValueError(f'residue {resi} is not in this table')
    return float(np.linalg.norm(sel[:, None] - np.asarray(other_xyz, float)[None], axis=2).min())


def interface_residues(table, other_xyz, cutoff=IFACE_CUTOFF):
    """Residue numbers of `table` with any heavy atom within `cutoff` of `other_xyz`."""
    d = np.linalg.norm(table['xyz'][:, None] - np.asarray(other_xyz, float)[None], axis=2).min(1)
    return sorted({int(r) for r in table['resi'][d < cutoff]})


def design_facts(monobody, mlkl_xyz):
    """The design claims the film rests on, measured on 7JW7: the two cut motifs, how far each cut site lies
    from MLKL, the epitope, and the linker length the native N-to-C distance implies."""
    ca = ca_map(monobody)
    lo, hi = MB_RANGE
    nc = float(np.linalg.norm(ca[lo] - ca[hi]))
    sites = {}
    for name, after, motif in (('G71', CUT_AFTER, CUT_MOTIF), ('G47', ALT_CUT_AFTER, ALT_CUT_MOTIF)):
        sites[name] = {'cut_after': after, 'motif': motif_at(monobody, after), 'motif_expected': motif,
                       'new_terminus': after + 1,
                       'to_mlkl_A': round(residue_min_distance(monobody, after + 1, mlkl_xyz), 1),
                       'ca_ca_A': round(float(np.linalg.norm(ca[after] - ca[after + 1])), 2)}
    epitope = sum((list(v) for v in EPITOPE.values()), [])
    return {
        'cut_sites': sites, 'used_site': 'G71',
        'epitope_declared': epitope,
        'epitope_measured': interface_residues(monobody, mlkl_xyz),
        'termini': [lo, hi], 'n_to_c_A': round(nc, 1),
        'linker_residues_by_rule': round(nc / LINKER_RULE_A_PER_RES, 1),
        'linker_residues_used': CP_LINKER_RESIDUES,
    }


# ----------------------------------------------------------------------------- fitting

def fit(src_xyz, dst_xyz):
    """A 4x4 transform taking `src_xyz` onto `dst_xyz` (matched point for point), and the RMSD it achieves."""
    from molanim.structure import kabsch
    src, dst = np.asarray(src_xyz, float), np.asarray(dst_xyz, float)
    R, t = kabsch(src, dst)
    T = np.eye(4)
    T[:3, :3], T[:3, 3] = R, t
    return T, round(float(np.sqrt(((src @ R.T + t - dst) ** 2).sum(1).mean())), 2)


def sequence_pairs(a, b):
    """Residue pairs [(resi in a, resi in b)] matched by sequence, not by number. 1FQG is numbered straight
    through while 1BTL follows Ambler, which skips 239 and 253, so equal numbers are different residues from
    239 on; pairing by number costs 2.4 A of false RMSD and tilts the ligand."""
    from difflib import SequenceMatcher
    (ra, sa), (rb, sb) = sequence(a), sequence(b)
    blocks = SequenceMatcher(None, sa, sb, autojunk=False).get_matching_blocks()
    return [(ra[m.a + k], rb[m.b + k]) for m in blocks if m.size >= 4 for k in range(m.size)]


def _unit(v):
    v = np.asarray(v, float)
    n = np.linalg.norm(v)
    return v / n if n > 1e-12 else np.array([0.0, 0.0, 1.0])


def _rotation_between(a, b):
    """Rotation matrix taking unit vector `a` to unit vector `b`."""
    a, b = _unit(a), _unit(b)
    v, c = np.cross(a, b), float(a @ b)
    if np.linalg.norm(v) < 1e-9:
        if c > 0:
            return np.eye(3)
        other = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        k = _unit(np.cross(a, other))
        return 2 * np.outer(k, k) - np.eye(3)
    k = _unit(v)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    s = float(np.linalg.norm(v))
    return np.eye(3) + s * K + (1 - c) * K @ K


def _axis_rotation(axis, angle):
    k = _unit(axis)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K


# ----------------------------------------------------------------------------- the substrate's before state

def project_distances(xyz, pairs, targets, iterations=400, rate=0.9):
    """Move `xyz` until every pair in `pairs` is at its target distance, sharing each correction between the
    two atoms. The position-based projection `molanim.morph` uses, with explicit targets."""
    x = np.asarray(xyz, float).copy()
    pairs = np.asarray(pairs, int).reshape(-1, 2)
    if not len(pairs):
        return x
    i, j, target = pairs[:, 0], pairs[:, 1], np.asarray(targets, float)
    for _ in range(iterations):
        d = x[j] - x[i]
        length = np.linalg.norm(d, axis=1) + 1e-12
        corr = d * ((length - target) / length / 2.0)[:, None]
        acc, cnt = np.zeros_like(x), np.zeros(len(x))
        np.add.at(acc, i, corr)
        np.add.at(acc, j, -corr)
        np.add.at(cnt, i, 1.0)
        np.add.at(cnt, j, 1.0)
        x = x + acc / np.maximum(cnt, 1)[:, None] * rate
    return x


def relax_strain(folded, strained, edges, iterations=150, rate=0.9):
    """Pull `strained` back onto the covalent geometry of `folded` (every 1-2 and 1-3 distance) while leaving
    its overall shape: a local constraint cannot undo a global bend."""
    from molanim.structure import angle_pairs
    folded = np.asarray(folded, float)
    pairs = np.vstack([np.asarray(edges, int).reshape(-1, 2), angle_pairs(edges, len(folded))]).astype(int)
    if not len(pairs):
        return np.asarray(strained, float).copy()
    target = np.linalg.norm(folded[pairs[:, 0]] - folded[pairs[:, 1]], axis=1)
    return project_distances(strained, pairs, target, iterations=iterations, rate=rate)


def max_bond_strain(xyz, disp, edges):
    """Worst change in a bond length (A) caused by `disp`."""
    edges = np.asarray(edges, int).reshape(-1, 2)
    if not len(edges):
        return 0.0
    a = np.linalg.norm(xyz[edges[:, 0]] - xyz[edges[:, 1]], axis=1)
    P = np.asarray(xyz, float) + np.asarray(disp, float)
    b = np.linalg.norm(P[edges[:, 0]] - P[edges[:, 1]], axis=1)
    return float(np.abs(b - a).max())


def intact_lactam(names, xyz, edges, nucleophile_xyz, bond=LACTAM_BOND, length=LACTAM_BOND_A,
                  lift=MICHAELIS_LIFT_A, priority=8):
    """The substrate **before** cleavage, reconstructed from the deposited **after** state.

    1FQG holds the acyl-enzyme: the beta-lactam C7-N4 is already open (2.27 A) and C7 is covalently joined to
    S70's OG (1.38 A). Re-forming the ring is a position-based solve on the deposited core -- every 1-2 and
    1-3 distance keeps its measured value, except C7-N4, which is driven to `length`, so the strain is shared
    around the ring rather than put into one dihedral. The core is then translated along OG->C7 until C7 sits
    `lift` A from OG: close, and no longer bonded.

    Returns (intact coordinates, report). Illustrative: this is a reconstruction, not a Michaelis complex.
    """
    from molanim.structure import angle_pairs
    names = np.asarray(names)
    xyz = np.asarray(xyz, float)
    edges = np.asarray(edges, int).reshape(-1, 2)
    i_c, i_n = int(np.nonzero(names == bond[0])[0][0]), int(np.nonzero(names == bond[1])[0][0])
    pairs = np.vstack([edges, angle_pairs(edges, len(xyz))]).astype(int)
    target = np.linalg.norm(xyz[pairs[:, 0]] - xyz[pairs[:, 1]], axis=1)
    hit = ((pairs[:, 0] == i_c) & (pairs[:, 1] == i_n)) | ((pairs[:, 0] == i_n) & (pairs[:, 1] == i_c))
    pairs, target = pairs[~hit], target[~hit]      # the open bond keeps no deposited target: it is the change
    other = len(pairs)
    # The ring closes against every other 1-2 and 1-3 distance at once. Repeating the bond `priority` times
    # gives it that much more of each pass, so the reconstruction reaches the amide length instead of
    # settling short, and the rest of the strain is still shared around the ring rather than put in one place.
    pairs = np.vstack([pairs] + [[[i_c, i_n]]] * priority)
    target = np.concatenate([target, np.full(priority, float(length))])
    closed = project_distances(xyz, pairs, target)
    og = np.asarray(nucleophile_xyz, float)
    out = _unit(closed[i_c] - og)
    closed = closed + out * (lift - float(np.linalg.norm(closed[i_c] - og)))
    kept = np.linalg.norm(closed[pairs[:other][:, 0]] - closed[pairs[:other][:, 1]], axis=1)
    return closed, {
        'ring_bond_before_A': round(float(np.linalg.norm(xyz[i_c] - xyz[i_n])), 2),
        'ring_bond_after_A': round(float(np.linalg.norm(closed[i_c] - closed[i_n])), 2),
        'ring_bond_target_A': length,
        'nucleophile_before_A': round(float(np.linalg.norm(xyz[i_c] - og)), 2),
        'nucleophile_after_A': round(float(np.linalg.norm(closed[i_c] - og)), 2),
        'other_distances_max_change_A': round(float(np.abs(kept - target[:other]).max()), 3),
        'atoms': int(len(xyz)),
    }


# ----------------------------------------------------------------------------- the drawn parts

def linker_arc(start, end, away_from, samples=28, bulge=0.22):
    """Control points for the cp linker: an arc from `start` to `end` bowing away from `away_from`.

    The model's own linker path carries a mean pLDDT of 47, i.e. no confidence, so the film draws a loose
    connection rather than that path. Returns (points (samples, 3), s (samples,)) with s from 0 to 1.
    """
    start, end = np.asarray(start, float), np.asarray(end, float)
    mid = 0.5 * (start + end)
    span = float(np.linalg.norm(end - start))
    chord = (end - start) / max(span, 1e-9)
    out = mid - np.asarray(away_from, float)
    out = out - chord * (out @ chord)
    n = np.linalg.norm(out)
    out = out / n if n > 1e-9 else np.array([0.0, 0.0, 1.0])
    s = np.linspace(0.0, 1.0, samples)
    arc = start[None] + (end - start)[None] * s[:, None]
    return arc + out[None] * (bulge * span * np.sin(np.pi * s))[:, None], s


def chain_gaps(table, first=None, last=None, bonded=4.1):
    """Every break in the backbone between residues `first` and `last`: [(residue, next residue, CA-CA A)]
    where the two are not consecutive or sit further apart than `bonded`.

    A circular permutation is only a permutation if the new linker really closes the old termini. The film
    claims the chain runs head -> linker -> tail without a break, so that claim is measured on the model's
    own coordinates rather than assumed from its residue numbering.
    """
    ca = ca_map(table)
    res = sorted(r for r in ca if (first is None or r >= first) and (last is None or r <= last))
    out = []
    for a, b in zip(res, res[1:]):
        d = float(np.linalg.norm(ca[b] - ca[a]))
        if b != a + 1 or d > bonded:
            out.append((a, b, round(d, 2)))
    return out


def contour_length(points):
    """Length along a polyline (A). For the cp linker: contour / 1.5 A per residue is the number of residues
    the drawn arc would need, which must not exceed the 18 the design uses."""
    return float(np.linalg.norm(np.diff(np.asarray(points, float), axis=0), axis=1).sum())


def cut_offsets(resi, xyz, cut_after, centre, amplitude=7.0, decay=9.0, outward=0.35):
    """Per-atom displacement that opens the chain at the cut: the two new ends draw apart along the chain and
    lift away from `centre`, with a Gaussian falloff of `decay` residues, so the fold itself is not disturbed.

    Schematic. No protein cuts itself: this beat depicts a change of DNA sequence, drawn as a move.
    """
    resi = np.asarray(resi)
    xyz = np.asarray(xyz, float)
    before = resi <= cut_after
    w = np.exp(-((resi.astype(float) - (cut_after + 0.5)) / decay) ** 2)
    along = _unit(xyz[~before].mean(0) - xyz[before].mean(0)) if (~before).any() and before.any() else np.zeros(3)
    out = _unit(xyz.mean(0) - np.asarray(centre, float)) if np.linalg.norm(xyz.mean(0) - centre) > 1e-6 else np.zeros(3)
    direction = _unit(along + outward * out) if np.linalg.norm(along) > 1e-9 else out
    sign = np.where(before, -0.5, 0.5)[:, None]
    return sign * direction[None] * (amplitude * w)[:, None]


def end_marks(resi, low_end, high_end, low_rgb, high_rgb, count=4):
    """Marks for the two chain ends at a break: per-atom weight (n,), 1 on the `count` residues nearest each end and
    0 elsewhere, and per-atom colour (n, 3), `low_rgb` up to `low_end` and `high_rgb` from there on. Used to pair
    each end of the host's open loop with the cassette end it will join."""
    resi = np.asarray(resi)
    low = resi <= low_end
    weight = np.where(low, resi > low_end - count, (resi >= high_end) & (resi < high_end + count)).astype(float)
    return weight, np.where(low[:, None], np.asarray(low_rgb, float), np.asarray(high_rgb, float))


def approach_track(start, end, frames, hold_from, leave=1):
    """A rigid approach: waiting at `start` until frame `leave`, docked at `end` from frame `hold_from` on.
    Smootherstep, so it neither starts nor stops abruptly. Returns (track (frames, 3), progress (frames,))."""
    f = np.arange(1, frames + 1, dtype=float)
    u = np.clip((f - leave) / max(hold_from - leave, 1e-9), 0, 1)
    u = u * u * u * (u * (6 * u - 15) + 10)
    return np.asarray(start, float)[None] * (1 - u)[:, None] + np.asarray(end, float)[None] * u[:, None], u


def disorder_envelope(frames, gain, settle_from, settled):
    """Per-frame multiplier on the epitope loops' extra thermal amplitude: `gain` through frame `settle_from`
    (1-based), easing (smoothstep) to 0 at `settled` and staying there. The loops quieten because the target
    holds them; they are never frozen -- the base amplitude of the whole fold stays."""
    f = np.arange(1, frames + 1, dtype=float)
    u = np.clip((f - settle_from) / max(settled - settle_from, 1), 0.0, 1.0)
    return gain * (1.0 - u * u * (3 - 2 * u))


def loop_weights(resi, residues, falloff=2.0):
    """Per-atom weight: 1 on the named residues, easing to 0 over `falloff` residues on each side, so the extra
    loop motion joins the rest of the fold smoothly instead of stepping at the loop's edge."""
    resi = np.asarray(resi).astype(float)
    want = np.asarray(sorted(residues), float)
    d = np.abs(resi[:, None] - want[None]).min(1)
    return np.clip(1.0 - d / max(falloff, 1e-9), 0.0, 1.0) ** 2


# ----------------------------------------------------------------------------- directions and clearances

def _sphere(n=1500):
    """`n` unit vectors spread evenly over the sphere (a Fibonacci lattice)."""
    i = np.arange(n) + 0.5
    ph, th = np.arccos(1 - 2 * i / n), np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)], 1)


def pair_distances(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.sqrt(np.maximum((a * a).sum(1)[:, None] + (b * b).sum(1)[None] - 2 * a @ b.T, 0.0))


def open_direction(point, obstacle):
    """The way out of a pocket: the unit vector from `point` along which the nearest atom of `obstacle` stays
    farthest from the ray. Returns (direction, that clearance in A)."""
    r, N = np.asarray(obstacle, float) - np.asarray(point, float), _sphere()
    along = r @ N.T
    off = np.sqrt(np.maximum((r * r).sum(1)[:, None] - along ** 2, 0.0))
    clear = np.where(along > 0, off, np.linalg.norm(r, axis=1)[:, None]).min(0)
    k = int(clear.argmax())
    return N[k], float(clear[k])


def lift_direction(moving, fixed, toward, max_angle=45.0, reach=14.0):
    """The direction `moving` can be withdrawn from `fixed` with the widest clearance, within `max_angle` (deg)
    of `toward`. An interlocked face cannot slide off along the line of centres. Returns (direction, closest
    contact on the way in A)."""
    r = np.asarray(moving, float)[:, None] - np.asarray(fixed, float)[None]
    r = r[(r ** 2).sum(2) < reach ** 2]
    N = _sphere()
    N = N[N @ _unit(toward) > np.cos(np.radians(max_angle))]
    along, full = r @ N.T, np.linalg.norm(r, axis=1)[:, None]
    clear = np.where(along < 0, np.sqrt(np.maximum(full ** 2 - along ** 2, 0.0)), full).min(0)
    k = int(clear.argmax())
    return N[k], float(clear[k])


def shared_face(moving, fixed, shapes, core=4.0, falloff=6.0, blend=3.0):
    """Let a docked body's face move with the surface it sits on. Returns (weight, carried): `weight` is 1 for
    atoms of `moving` within `core` A of `fixed` and fades over `falloff`; `carried` is the mode shapes of
    `fixed` (atoms, 3, modes) averaged onto `moving` from its neighbours and multiplied by that weight. Two
    faces that deform independently collide by an angstrom or more; a shared one keeps its contacts."""
    d = pair_distances(moving, fixed)
    weight = np.exp(-(np.maximum(d.min(1) - core, 0.0) / falloff) ** 2)
    W = np.exp(-(d / blend) ** 2) + 1e-12 * np.exp(-d / 5.0)
    W /= W.sum(1, keepdims=True)
    return weight, np.einsum('ij,jck->ick', W, shapes) * weight[:, None, None]


def least_shift(moving, fixed, gap, rounds=20, sweeps=40):
    """The smallest translation of `moving` that leaves every atom at least `gap` A from `fixed`. All contacts
    are solved together (a linearised quadratic programme, Hildreth's method): pushing off only the nearest
    atom bounces between opposite walls of an interlocked face and never settles."""
    t = np.zeros(3)
    r0 = np.asarray(moving, float)[:, None] - np.asarray(fixed, float)[None]
    r0 = r0[(r0 ** 2).sum(2) < (gap + 6.0) ** 2]
    for _ in range(rounds if len(r0) else 0):
        r = r0 + t
        length = np.linalg.norm(r, axis=1)
        if length.min() >= gap - 1e-3:
            break
        on = length < gap + 1.5
        n = r[on] / np.maximum(length[on], 1e-9)[:, None]
        need = gap - length[on] + n @ t                  # each contact asks for n . t >= need
        lam, x = np.zeros(len(n)), np.zeros(3)
        for _ in range(sweeps):
            before = x
            for i in range(len(n)):
                new = max(0.0, lam[i] + need[i] - n[i] @ x)
                x = x + n[i] * (new - lam[i])
                lam[i] = new
            if np.abs(x - before).max() < 1e-4:
                break
        step = x - t
        t = t + step * min(1.0, 1.5 / max(float(np.linalg.norm(step)), 1e-9))
    return t


def docking_path(start, end, lift, progress, reach=80.0):
    """A path from `start` to `end` that arrives along `-lift`: a quadratic curve whose last stretch follows
    the clash-free direction. `progress` runs 0 to 1."""
    v = 1.0 - np.asarray(progress, float)[:, None]
    end = np.asarray(end, float)[None]
    return end + (np.asarray(start, float)[None] - end) * v ** 2 + np.asarray(lift, float)[None] * reach * 2 * v * (1 - v)


def clear_path(contacts, gap, stiff=3.0, hold=0.003, rounds=120):
    """The smoothest per-frame shift (frames, 3) that keeps every contact at least `gap` A apart, solved for
    all frames together so the body steers early instead of jumping. `contacts[f]` holds the vectors
    fixed -> moving of the pairs near enough to matter on frame f. Gauss-Newton on: squared acceleration of
    the shift + `hold` x its square + a penalty on every shortfall that stiffens until the gap holds."""
    n = len(contacts)
    second = np.zeros((max(n - 2, 0), n))
    for i in range(n - 2):
        second[i, i:i + 3] = 1.0, -2.0, 1.0
    smooth = np.kron(stiff * second.T @ second + hold * np.eye(n), np.eye(3))
    t = np.zeros((n, 3))
    for k in range(rounds):
        weight = min(0.5 * 1.15 ** k, 3000.0)
        A, b, worst = smooth.copy(), np.zeros(3 * n), 0.0
        for f, r0 in enumerate(contacts):
            if not len(r0):
                continue
            r = r0 + t[f]
            length = np.linalg.norm(r, axis=1)
            on = length < gap
            if not on.any():
                continue
            worst = max(worst, gap - float(length.min()))
            u = r[on] / np.maximum(length[on], 1e-9)[:, None]
            j = slice(3 * f, 3 * f + 3)
            A[j, j] += weight * u.T @ u
            b[j] += weight * u.T @ (gap - length[on] + u @ t[f])
        if worst < 0.01 and k:
            break
        step = np.linalg.solve(A, b).reshape(n, 3) - t
        t = t + step * min(1.0, 1.0 / max(float(np.abs(step).max()), 1e-9))
    return t
