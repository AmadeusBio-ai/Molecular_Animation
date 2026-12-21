"""The science of the y-ATOM_RAS shot, in pure numpy (tests/test_atom.py).

An ATOM biosensor is a circularly permuted monobody inserted into a surface loop of a fluorescent protein
(Sekhon et al. 2023, Nat Methods 20:1920; protocol: Sekhon, Ha & Loh 2025, Bio-protocol e5239). y-ATOM_RAS uses
the monobody permuted at its MB2 loop, inserted into the FP2 loop (beta8-beta9) of a yellow Clover variant.

This module does three things, each measurable:

1. `receptor_facts`  checks the design claims the film rests on against the deposited coordinates: that the
   permutation sites lie away from the ligand interface, and that the monobody's N-to-C distance implies the
   18-residue linker the protocol prescribes.
2. `place_receptor`  puts the permuted monobody outside the barrel's insertion loop, with its binding face
   pointing away from the barrel, at a chosen clearance. The ligand rides on the same transform, so the
   ligand-receptor geometry stays exactly as deposited. The chimera's own geometry is illustrative: no
   structure of an ATOM sensor exists.
3. `strain_field`  the dark state. The sensor is drawn deformed along the softest collective modes of its own
   elastic network, concentrated at the junction between the domains, which is where the paper's model puts the
   disorder. The amplitude is editorial; the shape is not arbitrary, and `max_bond_strain` reports what the
   deformation does to covalent geometry.
"""
import numpy as np

# Structures.
BARREL_PDB, BARREL_CHAIN = '1EMA', 'A'          # GFP: a generic beta-barrel stand-in for the paper's YFP
COMPLEX_PDB = '5E95'                            # Mb(NS1) monobody bound to H-Ras
RECEPTOR_CHAIN, LIGAND_CHAIN = 'B', 'A'
CHROMOPHORE = 'CRO'                             # 1EMA residue 66: the matured chromophore
NUCLEOTIDE = ('GDP', 'MG')                      # H-Ras keeps the nucleotide it was crystallised with

# The design, from the papers.
CUT_SITES = {'MB1': (40, 41), 'MB2': (64, 65)}  # circular-permutation sites; y-ATOM_RAS uses MB2
CUT_SITE = 'MB2'
FP_LOOPS = {'FP1': (153, 159), 'FP2': (171, 175), 'FP3': (208, 219)}   # 1EMA numbering of the three FP loops
FP_LOOP = 'FP2'                                 # y-ATOM_RAS inserts here (beta8-beta9)
LINKER_RULE_A_PER_RES = 1.5                     # protocol: linker residues = N-to-C distance / 1.5 A
MB_LINKER_RESIDUES = 18                         # the linker the protocol uses for monobodies
IFACE_CUTOFF = 4.5                              # A, heavy-atom contact defining the binding interface


def interface_residues(receptor, ligand, cutoff=IFACE_CUTOFF):
    """Residue numbers of `receptor` with any atom within `cutoff` of `ligand` (both atom tables)."""
    d = np.linalg.norm(receptor['xyz'][:, None] - ligand['xyz'][None], axis=2).min(1)
    return sorted({int(r) for r in receptor['resi'][d < cutoff]})


def ca_map(table):
    """{residue number: CA position} of one chain."""
    m = table['name'] == 'CA'
    return {int(r): x for r, x in zip(table['resi'][m], table['xyz'][m])}


def receptor_facts(receptor, ligand):
    """The design claims, measured: where the permutation sites sit relative to the binding interface, and the
    linker length the monobody's N-to-C distance implies."""
    ca = ca_map(receptor)
    iface = interface_residues(receptor, ligand)
    icen = np.mean([ca[r] for r in iface if r in ca], axis=0)
    dmin = np.linalg.norm(receptor['xyz'][:, None] - ligand['xyz'][None], axis=2).min(1)
    sites = {}
    for name, (a, b) in CUT_SITES.items():
        at = np.isin(receptor['resi'], [a, b])
        sites[name] = {
            'cut_between': [a, b],
            'ca_ca_A': round(float(np.linalg.norm(ca[a] - ca[b])), 2),
            'closest_atom_to_ligand_A': round(float(dmin[at].min()), 1),
            'ca_to_interface_centroid_A': round(float(np.linalg.norm(ca[a] - icen)), 1),
        }
    first, last = min(ca), max(ca)
    nc = float(np.linalg.norm(ca[first] - ca[last]))
    return {
        'interface_residues': iface,
        'permutation_sites': sites,
        'used_site': CUT_SITE,
        'termini': [first, last],
        'n_to_c_A': round(nc, 1),
        'linker_residues_by_rule': round(nc / LINKER_RULE_A_PER_RES, 1),
        'linker_residues_used_by_protocol': MB_LINKER_RESIDUES,
    }


def _unit(v):
    return np.asarray(v, float) / np.linalg.norm(v)


def _rotation_between(a, b):
    """Rotation matrix taking unit vector `a` to unit vector `b`."""
    a, b = _unit(a), _unit(b)
    v, c = np.cross(a, b), float(a @ b)
    if np.linalg.norm(v) < 1e-9:
        if c > 0:
            return np.eye(3)
        # Antiparallel: a half turn about any axis perpendicular to a.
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


def _clearing_offset(P0, barrel, loop, out, clearance, lo, hi):
    """The smallest offset d in [lo, hi] along `out` at which no point of `P0 + loop + out*d` lies within
    `clearance` of `barrel`, or None. Exact: a pair forbids d only while |Q - out*d| < clearance, where
    Q = barrel - P0 - loop, and that is the interval along +- sqrt(clearance^2 - perp^2) about along = Q . out.
    One pass over the pairs, instead of a distance matrix per trial offset."""
    Q = barrel[None, :, :] - (P0 + loop)[:, None, :]
    along = Q @ out
    perp2 = (Q * Q).sum(2) - along * along
    hit = perp2 < clearance * clearance
    if not hit.any():
        return lo
    s = np.sqrt(np.maximum(clearance * clearance - perp2[hit], 0.0))
    a, b = along[hit] - s, along[hit] + s                      # forbidden intervals
    order = np.argsort(a)
    a, b = a[order], b[order]
    d = lo
    for start, end in zip(a, b):
        if start > d:
            break                                              # a gap before this interval: d is free
        d = max(d, end)
        if d > hi:
            return None
    return d if d <= hi else None


def place_receptor(barrel_xyz, loop_xyz, receptor_xyz, termini_xyz, iface_xyz, clearance=3.6,
                   spins=36, reach=(2.0, 40.0)):
    """A 4x4 transform placing the permuted receptor outside the barrel's insertion loop.

    The receptor's new termini face the loop (so the two junction linkers are short), its binding face points
    away from the barrel (so the ligand docks in open space), and no receptor atom comes closer than
    `clearance` A to the barrel. Among the spins about the outward axis that satisfy this, the one whose
    termini end up closest to the loop wins, which keeps the modelled linkers as short as the clash allows.

    Returns (T, report). Illustrative: no ATOM sensor structure exists.
    """
    barrel_xyz, receptor_xyz = np.asarray(barrel_xyz, float), np.asarray(receptor_xyz, float)
    centre, loop = barrel_xyz.mean(0), np.asarray(loop_xyz, float).mean(0)
    out = _unit(loop - centre)                                 # outward, through the insertion loop
    rc, term = receptor_xyz.mean(0), np.asarray(termini_xyz, float).mean(0)
    R0 = _rotation_between(term - rc, -out)                    # termini point back at the barrel

    best = None
    for spin in np.linspace(0, 2 * np.pi, spins, endpoint=False):
        R = _axis_rotation(out, spin) @ R0
        P0 = (receptor_xyz - rc) @ R.T
        iface_dir = _unit(((np.asarray(iface_xyz, float).mean(0) - rc) @ R.T))
        if iface_dir @ out < 0.2:                              # binding face must look away from the barrel
            continue
        d = _clearing_offset(P0, barrel_xyz, loop, out, clearance, *reach)
        if d is None:
            continue
        P = P0 + loop + out * d
        gap = float(np.linalg.norm(P[:, None] - barrel_xyz[None], axis=2).min())
        span = float(np.linalg.norm((term - rc) @ R.T + out * d))   # new termini to the loop they join
        if best is None or span < best[0]:
            best = (span, R, loop + out * d - R @ rc, gap, float(np.degrees(spin)), float(iface_dir @ out))

    if best is None:
        raise RuntimeError('no placement of the receptor clears the barrel')
    span, R, t, gap, spin, facing = best
    T = np.eye(4)
    T[:3, :3], T[:3, 3] = R, t
    return T, {'clearance_A': round(gap, 2), 'termini_to_loop_A': round(span, 1), 'spin_deg': round(spin, 1),
               'interface_faces_outward': round(facing, 2), 'outward_axis': [round(float(x), 3) for x in out]}


def junction_envelope(nodes_xyz, junction_xyz, length=18.0, floor=0.08):
    """Weight per network node: 1 at the junction between the domains, falling off over `length` A, never below
    `floor`. The dark state's deformation is strongest where the paper's model puts the disorder."""
    d = np.linalg.norm(np.asarray(nodes_xyz, float)[:, None] - np.asarray(junction_xyz, float)[None], axis=2).min(1)
    return floor + (1 - floor) * np.exp(-(d / length) ** 2)


def strain_modes(eigvals, eigvecs, weight, n_modes=8):
    """Coefficients over the softest modes for the dark state: a mode counts for how soft it is and for how much
    of its motion lands at the junction. Returns the (n_modes,) coefficients, largest first in softness order."""
    vec = np.asarray(eigvecs, float)[:, :, :n_modes]
    lam = np.asarray(eigvals, float)[:n_modes]
    per_node = (vec ** 2).sum(1)                                # (nodes, modes)
    local = (per_node * np.asarray(weight, float)[:, None]).sum(0) / np.maximum(per_node.sum(0), 1e-12)
    # A numerically zero eigenvalue is a rigid-body mode the network did not separate (a collinear chain keeps
    # one): it deforms nothing, so it gets no weight.
    good = lam > max(1e-9, 1e-6 * float(np.max(lam)))
    c = np.where(good, local / np.sqrt(np.where(good, lam, 1.0)), 0.0)
    norm = float(np.linalg.norm(c))
    return c / norm if norm > 1e-12 else c


def strain_field(node_shapes, coeffs, weight, atom_shapes_fn, target_rmsd, subset):
    """Per-atom displacement of the dark state, scaled so that `subset` (a mask, e.g. the receptor) moves by
    `target_rmsd` A RMS. `atom_shapes_fn` spreads node displacements onto atoms (dynamics.atom_shapes), so the
    atoms between two nodes interpolate and bonds keep their lengths to first order."""
    disp_nodes = (np.asarray(node_shapes, float) * np.asarray(coeffs, float)).sum(2) * np.asarray(weight, float)[:, None]
    disp = atom_shapes_fn(disp_nodes)
    rms = float(np.sqrt((disp[subset] ** 2).sum(1).mean()))
    return disp * (target_rmsd / rms if rms > 1e-9 else 0.0)


def relax_strain(folded, strained, edges, iterations=150, rate=0.9):
    """Pull `strained` back onto the covalent geometry of `folded` while leaving its overall shape.

    Normal modes keep bond lengths only to first order, so a deformation several times larger than a thermal
    one stretches bonds visibly. This is the same position-based projection `molanim.morph` uses between two
    experimental endpoints, but with one target: every 1-2 and 1-3 distance returns to its folded value. A
    local constraint cannot undo a global bend, so the domains stay where the modes put them.
    """
    from molanim.structure import angle_pairs
    folded = np.asarray(folded, float)
    pairs = np.vstack([np.asarray(edges, int).reshape(-1, 2), angle_pairs(edges, len(folded))]).astype(int)
    if not len(pairs):
        return np.asarray(strained, float).copy()
    i, j = pairs[:, 0], pairs[:, 1]
    target = np.linalg.norm(folded[i] - folded[j], axis=1)
    x = np.asarray(strained, float).copy()
    for _ in range(iterations):
        d = x[j] - x[i]
        length = np.linalg.norm(d, axis=1) + 1e-9
        corr = d * ((length - target) / length / 2.0)[:, None]
        acc, cnt = np.zeros_like(x), np.zeros(len(x))
        np.add.at(acc, i, corr)
        np.add.at(acc, j, -corr)
        np.add.at(cnt, i, 1.0)
        np.add.at(cnt, j, 1.0)
        x = x + acc / np.maximum(cnt, 1)[:, None] * rate
    return x


def max_bond_strain(xyz, disp, edges):
    """Worst change in a bond length (A) caused by `disp`: what the illustrative deformation costs covalent
    geometry."""
    if not len(edges):
        return 0.0
    edges = np.asarray(edges, int)
    a = np.linalg.norm(xyz[edges[:, 0]] - xyz[edges[:, 1]], axis=1)
    P = np.asarray(xyz, float) + np.asarray(disp, float)
    b = np.linalg.norm(P[edges[:, 0]] - P[edges[:, 1]], axis=1)
    return float(np.abs(b - a).max())


def linker_path(start, end, away_from, samples=24, bulge=0.45):
    """Control points for a modelled linker: an arc from `start` to `end` that bows away from `away_from` (the
    body it must not cut through). The real linker's path is unknown; this is a drawn connection, labelled so.

    Returns (points (samples, 3), s (samples,)), with s running 0 to 1 along the arc, for attributes that
    follow the two ends (so the linker moves with the domains it joins).
    """
    start, end = np.asarray(start, float), np.asarray(end, float)
    mid = 0.5 * (start + end)
    out = mid - np.asarray(away_from, float)
    span = float(np.linalg.norm(end - start))
    chord = (end - start) / max(span, 1e-9)
    out = out - chord * (out @ chord)                       # bow sideways, not along the chord
    n = np.linalg.norm(out)
    out = out / n if n > 1e-9 else np.array([0.0, 0.0, 1.0])
    s = np.linspace(0.0, 1.0, samples)
    arc = start[None] + (end - start)[None] * s[:, None]
    return arc + out[None] * (bulge * span * np.sin(np.pi * s))[:, None], s


def approach_track(start, end, frames, hold_from):
    """The ligand's rigid approach: it drifts in from `start` to `end` and is docked from `hold_from` on.
    Smootherstep, so it neither starts nor stops abruptly."""
    f = np.arange(1, frames + 1, dtype=float)
    u = np.clip((f - 1) / max(hold_from - 1, 1e-9), 0, 1)
    u = u * u * u * (u * (6 * u - 15) + 10)
    return np.asarray(start, float)[None] * (1 - u)[:, None] + np.asarray(end, float)[None] * u[:, None], u
