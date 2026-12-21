"""The y-ATOM_RAS shot's science (projects/atom/chimera.py)."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'projects' / 'atom')]

import chimera as Ch  # noqa: E402
from molanim import dynamics as D  # noqa: E402
from molanim import structure as St  # noqa: E402

PDB = ROOT / 'assets' / 'pdb'
needs_pdb = pytest.mark.skipif(not (PDB / '5E95.cif').exists() or not (PDB / '1EMA.cif').exists(),
                               reason='run: python pipeline.py pdb 5E95 1EMA')


@pytest.fixture(scope='module')
def parts():
    t, _ = St.read_mmcif(PDB / '5E95.cif')
    t = St.first_conformer(St.select(t, t['model'] == t['model'].min()))
    receptor = St.select(t, t['chain'] == Ch.RECEPTOR_CHAIN)
    ligand = St.select(t, (t['chain'] == Ch.LIGAND_CHAIN) & ~np.isin(t['resn'], Ch.NUCLEOTIDE))
    b, blines = St.read_mmcif(PDB / '1EMA.cif')
    barrel = St.first_conformer(St.select(b, (b['model'] == b['model'].min()) & (b['chain'] == Ch.BARREL_CHAIN)))
    return receptor, ligand, barrel, blines


# --- rotations

def test_rotation_between_handles_parallel_and_antiparallel():
    a = Ch._unit([0.3, -0.5, 0.8])
    assert np.allclose(Ch._rotation_between(a, a), np.eye(3), atol=1e-9)
    R = Ch._rotation_between(a, -a)
    assert np.allclose(R @ a, -a, atol=1e-9)
    assert np.allclose(R @ R.T, np.eye(3), atol=1e-9)
    assert np.isclose(np.linalg.det(R), 1.0)


def test_rotation_between_is_a_rotation():
    rng = np.random.default_rng(0)
    for _ in range(20):
        a, b = Ch._unit(rng.normal(size=3)), Ch._unit(rng.normal(size=3))
        R = Ch._rotation_between(a, b)
        assert np.allclose(R @ a, b, atol=1e-9)
        assert np.isclose(np.linalg.det(R), 1.0, atol=1e-9)


def test_axis_rotation_preserves_its_axis():
    axis = Ch._unit([0.0, 0.0, 1.0])
    R = Ch._axis_rotation(axis, 0.7)
    assert np.allclose(R @ axis, axis, atol=1e-12)
    assert np.isclose(np.linalg.det(R), 1.0)


# --- the design claims the film rests on

@needs_pdb
def test_permutation_sites_lie_away_from_the_binding_interface(parts):
    receptor, ligand, _, _ = parts
    facts = Ch.receptor_facts(receptor, ligand)
    # The paper picks loops "on the side of the proteins opposite to the ligand binding interface".
    for name, site in facts['permutation_sites'].items():
        assert site['closest_atom_to_ligand_A'] > 10.0, name
    # MB2, the site y-ATOM_RAS uses, is the further of the two.
    assert (facts['permutation_sites']['MB2']['closest_atom_to_ligand_A']
            > facts['permutation_sites']['MB1']['closest_atom_to_ligand_A'])
    # A cut site is between consecutive residues: their CAs are one peptide bond apart.
    for site in facts['permutation_sites'].values():
        assert 3.7 <= site['ca_ca_A'] <= 4.0


@needs_pdb
def test_n_to_c_distance_implies_the_protocols_linker(parts):
    receptor, ligand, _, _ = parts
    facts = Ch.receptor_facts(receptor, ligand)
    # The protocol's rule (N-to-C distance / 1.5 A per residue) should land on the 18-residue linker it uses.
    assert abs(facts['linker_residues_by_rule'] - Ch.MB_LINKER_RESIDUES) <= 2.0


@needs_pdb
def test_interface_is_the_binding_loops_not_the_whole_domain(parts):
    receptor, ligand, _, _ = parts
    iface = Ch.interface_residues(receptor, ligand)
    n_res = len({int(r) for r in receptor['resi']})
    assert 5 <= len(iface) <= n_res // 3


@needs_pdb
def test_chromophore_sits_at_the_centre_of_the_barrel(parts):
    _, _, barrel, _ = parts
    cro = St.select(barrel, barrel['resn'] == Ch.CHROMOPHORE)
    ca = barrel['xyz'][barrel['name'] == 'CA']
    assert len(cro['name']) > 10
    assert np.linalg.norm(cro['xyz'].mean(0) - ca.mean(0)) < 5.0


# --- placing the receptor on the barrel

@needs_pdb
def test_place_receptor_clears_the_barrel_and_faces_outward(parts):
    receptor, ligand, barrel, _ = parts
    ca = Ch.ca_map(receptor)
    a, b = Ch.CUT_SITES[Ch.CUT_SITE]
    lo, hi = Ch.FP_LOOPS[Ch.FP_LOOP]
    gca = Ch.ca_map(barrel)
    loop = np.array([gca[r] for r in range(lo, hi + 1) if r in gca])
    iface = np.array([ca[r] for r in Ch.interface_residues(receptor, ligand) if r in ca])
    clearance = 3.6
    T, report = Ch.place_receptor(barrel['xyz'], loop, receptor['xyz'], np.array([ca[a], ca[b]]), iface,
                                  clearance=clearance)
    P = St.transform(receptor['xyz'], T)
    gap = np.linalg.norm(P[:, None] - barrel['xyz'][None], axis=2).min()
    assert gap >= clearance - 1e-3
    assert report['interface_faces_outward'] >= 0.2
    # The receptor ends up outside the barrel, not on top of it.
    assert np.linalg.norm(P.mean(0) - barrel['xyz'].mean(0)) > np.ptp(barrel['xyz'], axis=0).max() / 2


@needs_pdb
def test_placement_is_rigid_so_the_deposited_complex_is_untouched(parts):
    receptor, ligand, barrel, _ = parts
    ca = Ch.ca_map(receptor)
    a, b = Ch.CUT_SITES[Ch.CUT_SITE]
    lo, hi = Ch.FP_LOOPS[Ch.FP_LOOP]
    gca = Ch.ca_map(barrel)
    loop = np.array([gca[r] for r in range(lo, hi + 1) if r in gca])
    iface = np.array([ca[r] for r in Ch.interface_residues(receptor, ligand) if r in ca])
    T, _ = Ch.place_receptor(barrel['xyz'], loop, receptor['xyz'], np.array([ca[a], ca[b]]), iface)
    # The ligand rides on the receptor's transform: every receptor-ligand distance is preserved exactly.
    before = np.linalg.norm(receptor['xyz'][::7, None] - ligand['xyz'][None, ::7], axis=2)
    after = np.linalg.norm(St.transform(receptor['xyz'], T)[::7, None]
                           - St.transform(ligand['xyz'], T)[None, ::7], axis=2)
    assert np.abs(after - before).max() < 1e-6
    assert np.isclose(np.linalg.det(T[:3, :3]), 1.0, atol=1e-9)


# --- the dark state

def test_junction_envelope_peaks_at_the_junction_and_has_a_floor():
    nodes = np.stack([np.linspace(0, 100, 50), np.zeros(50), np.zeros(50)], 1)
    w = Ch.junction_envelope(nodes, np.array([[0.0, 0, 0]]), length=18.0, floor=0.08)
    assert np.isclose(w[0], 1.0, atol=1e-6)
    assert np.all(np.diff(w) < 0)
    assert w.min() >= 0.08


def test_strain_modes_prefer_soft_modes_that_move_the_junction():
    nodes, modes = 12, 4
    vec = np.zeros((nodes, 3, modes))
    vec[0, 0, 0] = 1.0            # mode 0: only the junction node moves
    vec[-1, 0, 1] = 1.0           # mode 1: only the far node moves
    vec[0, 0, 2] = 1.0
    vec[-1, 0, 3] = 1.0
    lam = np.array([1.0, 1.0, 4.0, 4.0])
    weight = np.zeros(nodes)
    weight[0] = 1.0
    c = Ch.strain_modes(lam, vec, weight, n_modes=modes)
    assert abs(c[0]) > abs(c[1])          # junction-local beats far, at equal softness
    assert abs(c[0]) > abs(c[2])          # soft beats stiff, at equal locality
    assert np.isclose(np.linalg.norm(c), 1.0)


def test_strain_modes_ignores_a_numerically_zero_eigenvalue():
    # A rigid-body mode the network failed to separate deforms nothing and must not blow the weights up.
    vec = np.zeros((4, 3, 3))
    vec[0, 0, 0] = vec[1, 1, 1] = vec[2, 2, 2] = 1.0
    lam = np.array([0.0, 1.0, 2.0])
    c = Ch.strain_modes(lam, vec, np.ones(4), n_modes=3)
    assert np.isfinite(c).all()
    assert c[0] == 0.0
    assert np.isclose(np.linalg.norm(c), 1.0)


def test_strain_field_hits_its_target_rmsd():
    rng = np.random.default_rng(3)
    nodes, modes, atoms = 20, 5, 60
    node_shapes = rng.normal(size=(nodes, 3, modes))
    coeffs = rng.normal(size=modes)
    weight = rng.uniform(0.2, 1.0, nodes)
    node_of = np.repeat(np.arange(nodes), atoms // nodes)

    def spread(disp_nodes):
        return disp_nodes[node_of]

    subset = np.zeros(atoms, bool)
    subset[: atoms // 2] = True
    disp = Ch.strain_field(node_shapes, coeffs, weight, spread, target_rmsd=2.5, subset=subset)
    assert np.isclose(np.sqrt((disp[subset] ** 2).sum(1).mean()), 2.5)


def test_strain_field_of_zero_motion_is_zero():
    node_of = np.repeat(np.arange(4), 3)
    disp = Ch.strain_field(np.zeros((4, 3, 2)), np.ones(2), np.ones(4), lambda d: d[node_of],
                           target_rmsd=2.0, subset=np.ones(12, bool))
    assert np.allclose(disp, 0.0)


def test_relax_strain_restores_bond_lengths_but_keeps_the_shape():
    rng = np.random.default_rng(5)
    n = 40
    folded = np.stack([3.8 * np.arange(n), 1.2 * np.sin(np.arange(n) * 0.6), 1.2 * np.cos(np.arange(n) * 0.6)], 1)
    edges = np.stack([np.arange(n - 1), np.arange(1, n)], 1)
    # A smooth global bend: bonds stretch because the field is linear, not rigid.
    bend = np.zeros((n, 3))
    bend[:, 2] += 0.004 * (np.arange(n) ** 2)
    strained = folded + bend
    before = Ch.max_bond_strain(folded, bend, edges)
    relaxed = Ch.relax_strain(folded, strained, edges)
    after = Ch.max_bond_strain(folded, relaxed - folded, edges)
    assert before > 0.05
    assert after < before / 5
    # The bend survives: the far end is still displaced, and in the same direction.
    assert np.linalg.norm(relaxed[-1] - folded[-1]) > 0.6 * np.linalg.norm(bend[-1])
    assert (relaxed[-1] - folded[-1])[2] > 0


def test_relax_strain_leaves_a_folded_state_alone():
    n = 20
    folded = np.stack([3.8 * np.arange(n), np.zeros(n), np.linspace(0, 4, n)], 1)
    edges = np.stack([np.arange(n - 1), np.arange(1, n)], 1)
    relaxed = Ch.relax_strain(folded, folded.copy(), edges, iterations=50)
    assert np.allclose(relaxed, folded, atol=1e-6)   # projection converges, it does not stop exactly


def test_relax_strain_leaves_a_rigid_motion_alone():
    n = 15
    folded = np.stack([3.8 * np.arange(n), np.sin(np.arange(n)), np.cos(np.arange(n))], 1)
    edges = np.stack([np.arange(n - 1), np.arange(1, n)], 1)
    R = Ch._axis_rotation([0.3, 0.5, 0.8], 0.4)
    moved = folded @ R.T + np.array([5.0, -2.0, 1.0])
    relaxed = Ch.relax_strain(folded, moved, edges, iterations=50)
    assert np.allclose(relaxed, moved, atol=1e-6)      # nothing to fix: a rigid motion strains no bond


def test_relax_strain_without_bonds_is_a_no_op():
    x = np.ones((4, 3))
    assert np.allclose(Ch.relax_strain(np.zeros((4, 3)), x, np.zeros((0, 2), int)), x)


def test_max_bond_strain_measures_the_worst_bond():
    xyz = np.array([[0.0, 0, 0], [1.5, 0, 0], [3.0, 0, 0]])
    edges = np.array([[0, 1], [1, 2]])
    disp = np.array([[0.0, 0, 0], [0.0, 0, 0], [0.4, 0, 0]])
    assert np.isclose(Ch.max_bond_strain(xyz, disp, edges), 0.4)
    assert Ch.max_bond_strain(xyz, np.zeros_like(xyz), edges) == 0.0
    # A rigid translation strains nothing.
    assert Ch.max_bond_strain(xyz, np.tile([2.0, -1.0, 3.0], (3, 1)), edges) < 1e-12


def test_max_bond_strain_with_no_bonds_is_zero():
    assert Ch.max_bond_strain(np.zeros((3, 3)), np.ones((3, 3)), np.zeros((0, 2), int)) == 0.0


# --- the ligand's approach

def test_linker_path_joins_its_ends_and_bows_away():
    start, end = np.array([0.0, 0, 0]), np.array([10.0, 0, 0])
    body = np.array([5.0, 0.0, -20.0])
    pts, s = Ch.linker_path(start, end, body, samples=21, bulge=0.4)
    assert np.allclose(pts[0], start)
    assert np.allclose(pts[-1], end)
    assert np.isclose(s[0], 0.0) and np.isclose(s[-1], 1.0)
    # It bows away from the body (+z here), and the bulge is in the middle.
    assert pts[10, 2] > 0
    assert pts[10, 2] == pytest.approx(0.4 * 10.0, rel=1e-6)
    assert np.linalg.norm(pts[10] - body) > np.linalg.norm(start - body)
    # Long enough to be an arc, not a straight line.
    assert np.linalg.norm(np.diff(pts, axis=0), axis=1).sum() > np.linalg.norm(end - start)


def test_linker_path_handles_a_body_on_the_chord():
    # The bow direction is undefined if the body lies on the line; it must still return a usable path.
    pts, _ = Ch.linker_path(np.zeros(3), np.array([10.0, 0, 0]), np.array([5.0, 0, 0]))
    assert np.isfinite(pts).all()
    assert np.allclose(pts[0], np.zeros(3))
    assert np.allclose(pts[-1], [10.0, 0, 0])


def test_approach_track_starts_away_and_docks_then_holds():
    start, end = np.array([100.0, 0, 0]), np.array([10.0, 0, 0])
    track, u = Ch.approach_track(start, end, frames=100, hold_from=60)
    assert np.allclose(track[0], start)
    assert np.allclose(track[59], end)
    assert np.allclose(track[99], end)            # docked, and it stays docked
    steps = np.linalg.norm(np.diff(track[:60], axis=0), axis=1)
    assert steps[0] < steps.max() / 5             # eases in
    assert steps[-1] < steps.max() / 5            # and out
    assert np.all(np.diff(u[:60]) >= -1e-12)      # monotonic


def test_approach_track_matches_the_elastic_network_helpers_used_in_the_shot():
    # strain_field is fed by dynamics.anm/atom_shapes; check the pieces fit together on a toy chain.
    # A helix, so the network is genuinely three-dimensional: a collinear chain has a seventh zero mode (spin
    # about its own axis) and a planar one has a zero mode per node (out-of-plane motion costs nothing to
    # first order), which would leave strain_modes with no mode to use.
    n = 10
    turn = np.arange(n) * 1.75
    X = np.stack([2.3 * np.cos(turn), 2.3 * np.sin(turn), np.arange(n) * 1.5], 1)
    resi, name = np.arange(1, n + 1), np.array(['CA'] * n)
    nodes, node_of = D.residue_nodes(resi, name)
    pairs = D.sequence_pairs(X, nodes)
    lam, vec = D.anm(X[nodes], cutoff=15.0, modes=4, bonded=pairs)
    weight = Ch.junction_envelope(X[nodes], X[:1], length=10.0)
    coeffs = Ch.strain_modes(lam, vec, weight, n_modes=4)
    disp = Ch.strain_field(vec[:, :, :4], coeffs, weight,
                           lambda dn: D.atom_shapes(X, dn[:, :, None], nodes, node_of, pairs)[:, :, 0],
                           target_rmsd=1.0, subset=np.ones(n, bool))
    assert disp.shape == (n, 3)
    assert np.isclose(np.sqrt((disp ** 2).sum(1).mean()), 1.0)
    # The junction end moves more than the far end.
    assert np.linalg.norm(disp[0]) > np.linalg.norm(disp[-1])
