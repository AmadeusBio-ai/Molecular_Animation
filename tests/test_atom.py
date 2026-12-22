"""The ATOM construction shot's science (projects/atom/chimera.py)."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'projects' / 'atom')]

import chimera as Ch  # noqa: E402
from molanim import structure as St  # noqa: E402

PDB = ROOT / 'assets' / 'pdb'
PROJECT = ROOT / 'projects' / 'atom'
WANTED = (f'{Ch.MB_PDB}.cif', f'{Ch.TEM_PDB}.cif', f'{Ch.ACYL_PDB}.cif')
needs_pdb = pytest.mark.skipif(not all((PDB / f).exists() for f in WANTED),
                               reason=f'run: python pipeline.py pdb {Ch.MB_PDB} {Ch.TEM_PDB} {Ch.ACYL_PDB}')
needs_model = pytest.mark.skipif(not (PROJECT / Ch.MODEL_PDB).exists(),
                                 reason='the requester\'s Boltz-2 model is not in sources/models/')


@pytest.fixture(scope='module')
def parts():
    cx, cx_lines = St.read_mmcif(PDB / f'{Ch.MB_PDB}.cif')
    cx = St.first_conformer(St.select(cx, cx['model'] == cx['model'].min()))
    mb = St.select(cx, cx['chain'] == Ch.MB_CHAIN)
    mlkl = St.select(cx, cx['chain'] == Ch.MLKL_CHAIN)
    hx, _ = St.read_mmcif(PDB / f'{Ch.TEM_PDB}.cif')
    host = St.first_conformer(St.select(hx, (hx['model'] == hx['model'].min()) & (hx['chain'] == Ch.TEM_CHAIN)))
    ax, _ = St.read_mmcif(PDB / f'{Ch.ACYL_PDB}.cif')
    acyl = St.first_conformer(St.select(ax, ax['model'] == ax['model'].min()))
    return mb, mlkl, host, acyl


@pytest.fixture(scope='module')
def model():
    return Ch.read_pdb(PROJECT / Ch.MODEL_PDB)


# --- rotations and fitting

def test_rotation_between_handles_parallel_and_antiparallel():
    a = Ch._unit([0.3, -0.5, 0.8])
    assert np.allclose(Ch._rotation_between(a, a), np.eye(3), atol=1e-9)
    R = Ch._rotation_between(a, -a)
    assert np.allclose(R @ a, -a, atol=1e-9)
    assert np.isclose(np.linalg.det(R), 1.0)


def test_rotation_between_is_a_rotation():
    rng = np.random.default_rng(0)
    for _ in range(20):
        a, b = Ch._unit(rng.normal(size=3)), Ch._unit(rng.normal(size=3))
        R = Ch._rotation_between(a, b)
        assert np.allclose(R @ a, b, atol=1e-9)
        assert np.isclose(np.linalg.det(R), 1.0, atol=1e-9)


def test_axis_rotation_preserves_its_axis():
    axis = Ch._unit([0.2, -0.3, 1.0])
    R = Ch._axis_rotation(axis, 0.7)
    assert np.allclose(R @ axis, axis, atol=1e-12)
    assert np.isclose(np.linalg.det(R), 1.0)


def test_fit_recovers_a_rigid_motion_exactly():
    rng = np.random.default_rng(4)
    src = rng.normal(size=(40, 3)) * 10
    R = Ch._axis_rotation([0.3, 0.5, 0.8], 0.9)
    dst = src @ R.T + np.array([4.0, -7.0, 2.0])
    T, rmsd = Ch.fit(src, dst)
    assert rmsd == 0.0
    assert np.allclose(St.transform(src, T), dst, atol=1e-9)
    assert np.isclose(np.linalg.det(T[:3, :3]), 1.0, atol=1e-9)


# --- the design claims the film rests on

@needs_pdb
def test_the_cut_motifs_are_the_ones_the_design_names(parts):
    mb, mlkl, _, _ = parts
    facts = Ch.design_facts(mb, mlkl['xyz'])
    for site in facts['cut_sites'].values():
        assert site['motif'] == site['motif_expected']
        assert 3.7 <= site['ca_ca_A'] <= 4.0        # consecutive residues: one peptide bond apart


@needs_pdb
def test_g71_is_the_cut_site_because_it_is_far_from_the_target(parts):
    mb, mlkl, _, _ = parts
    sites = Ch.design_facts(mb, mlkl['xyz'])['cut_sites']
    # The film's whole reason for cutting at G71 rather than G47: it is twice as far from MLKL.
    assert sites['G71']['to_mlkl_A'] > 20.0
    assert sites['G47']['to_mlkl_A'] < 15.0
    assert sites['G71']['to_mlkl_A'] > 2 * sites['G47']['to_mlkl_A'] - 5.0


@needs_pdb
def test_the_measured_epitope_is_the_one_the_design_declares(parts):
    mb, mlkl, _, _ = parts
    facts = Ch.design_facts(mb, mlkl['xyz'])
    assert facts['epitope_measured'] == sorted(facts['epitope_declared'])


@needs_pdb
def test_the_span_rule_reproduces_the_eighteen_residue_linker(parts):
    mb, mlkl, _, _ = parts
    facts = Ch.design_facts(mb, mlkl['xyz'])
    assert abs(facts['linker_residues_by_rule'] - Ch.CP_LINKER_RESIDUES) <= 1.0


# --- the model, and what it is allowed to say

@needs_model
@needs_pdb
def test_the_model_holds_the_cassette_the_design_describes(parts, model):
    mb = parts[0]
    cas = Ch.cassette_map(model, mb)
    assert cas['head_residues'] == [Ch.CUT_AFTER + 1, Ch.MB_RANGE[1]]
    assert cas['tail_residues'] == [Ch.MB_RANGE[0], Ch.CUT_AFTER]
    # The GS linker the design prescribes sits between the two halves. The model also builds the monobody's
    # own unobserved N-terminal residues, which 7JW7 does not locate, so the gap is 18 residues or a little more.
    assert cas['between_length'] >= Ch.CP_LINKER_RESIDUES
    assert set(cas['between_sequence'][:Ch.CP_LINKER_RESIDUES]) <= set('GSAT')
    assert cas['cassette_length'] == (cas['cassette_model'][1] - cas['cassette_model'][0] + 1)


@needs_model
@needs_pdb
def test_the_catalytic_tetrad_lands_on_the_right_residues_in_the_model(parts, model):
    _, _, host, _ = parts
    cas = Ch.cassette_map(model, parts[0])
    tem_of = Ch.tem_map(model, host, cas['cassette_model'])
    names = {int(r): str(n) for r, n in zip(model['resi'][model['name'] == 'CA'],
                                            model['resn'][model['name'] == 'CA'])}
    expected = {'S70': 'SER', 'K73': 'LYS', 'S130': 'SER', 'E166': 'GLU'}
    for label, resi in Ch.CATALYTIC.items():
        assert names[tem_of[resi]] == expected[label], label
    # Guo's rule replaces E197 with a glycine on each side of the cassette.
    assert names[tem_of[Ch.INSERTION_RESIDUE]] == 'GLY'      # E197 is deleted; a glycine takes its slot
    assert names[cas['cassette_model'][1] + 1] == 'GLY'


@needs_model
@needs_pdb
def test_the_fits_are_tight_enough_to_place_one_fold_inside_another(parts, model):
    mb, _, host, _ = parts
    cas = Ch.cassette_map(model, mb)
    tem_of = Ch.tem_map(model, host, cas['cassette_model'])
    mca, bca, hca = Ch.ca_map(model), Ch.ca_map(mb), Ch.ca_map(host)
    _, rmsd_mb = Ch.fit([bca[a] for a, _ in cas['pairs']], [mca[b] for _, b in cas['pairs']])
    res = sorted(r for r in hca if r in tem_of)
    _, rmsd_tem = Ch.fit([hca[r] for r in res], [mca[tem_of[r]] for r in res])
    assert rmsd_mb < 2.5            # the predicted cassette is the crystal fold, within its own confidence
    assert rmsd_tem < 1.5           # the predicted host is the crystal fold


@needs_model
def test_model_confidence_reads_the_per_residue_plddt(model):
    assert 'bfactor' in model
    res = sorted({int(r) for r in model['resi']})
    whole = Ch.model_confidence(model, res)
    assert 0.0 <= whole <= 100.0
    assert np.isnan(Ch.model_confidence(model, [10_000]))


# --- the substrate's before state

def test_project_distances_reaches_its_targets():
    rng = np.random.default_rng(2)
    x = rng.normal(size=(6, 3))
    pairs = np.array([[0, 1], [1, 2], [2, 3], [3, 4], [4, 5]])
    targets = np.full(len(pairs), 1.5)
    out = Ch.project_distances(x, pairs, targets)
    got = np.linalg.norm(out[pairs[:, 0]] - out[pairs[:, 1]], axis=1)
    assert np.allclose(got, 1.5, atol=1e-3)


def test_project_distances_leaves_a_satisfied_set_alone():
    x = np.array([[0.0, 0, 0], [1.5, 0, 0], [3.0, 0, 0]])
    pairs = np.array([[0, 1], [1, 2]])
    out = Ch.project_distances(x, pairs, np.array([1.5, 1.5]))
    assert np.allclose(out, x, atol=1e-9)


def test_relax_strain_restores_bond_lengths_but_keeps_the_shape():
    n = 40
    folded = np.stack([3.8 * np.arange(n), 1.2 * np.sin(np.arange(n) * 0.6), 1.2 * np.cos(np.arange(n) * 0.6)], 1)
    edges = np.stack([np.arange(n - 1), np.arange(1, n)], 1)
    bend = np.zeros((n, 3))
    bend[:, 2] += 0.004 * (np.arange(n) ** 2)
    before = Ch.max_bond_strain(folded, bend, edges)
    relaxed = Ch.relax_strain(folded, folded + bend, edges)
    after = Ch.max_bond_strain(folded, relaxed - folded, edges)
    assert before > 0.05
    assert after < before / 5
    assert np.linalg.norm(relaxed[-1] - folded[-1]) > 0.6 * np.linalg.norm(bend[-1])


def test_max_bond_strain_measures_the_worst_bond():
    xyz = np.array([[0.0, 0, 0], [1.5, 0, 0], [3.0, 0, 0]])
    edges = np.array([[0, 1], [1, 2]])
    assert np.isclose(Ch.max_bond_strain(xyz, np.array([[0.0, 0, 0], [0, 0, 0], [0.4, 0, 0]]), edges), 0.4)
    assert Ch.max_bond_strain(xyz, np.tile([2.0, -1.0, 3.0], (3, 1)), edges) < 1e-12
    assert Ch.max_bond_strain(xyz, np.ones((3, 3)), np.zeros((0, 2), int)) == 0.0


@needs_pdb
def test_the_deposited_ligand_is_the_cleaved_state(parts):
    _, _, host, acyl = parts
    pnm = St.select(acyl, acyl['resn'] == Ch.SUBSTRATE)
    names = list(pnm['name'])
    c7, n4 = pnm['xyz'][names.index('C7')], pnm['xyz'][names.index('N4')]
    og = acyl['xyz'][(acyl['resi'] == Ch.NUCLEOPHILE) & (acyl['name'] == 'OG')][0]
    # The ring is open (an amide C-N is ~1.4 A) and C7 is covalently joined to the nucleophile.
    assert np.linalg.norm(c7 - n4) > 2.0
    assert np.linalg.norm(c7 - og) < 1.7


@needs_pdb
def test_intact_lactam_closes_the_ring_and_lifts_it_off_the_nucleophile(parts):
    _, _, host, acyl = parts
    pnm = St.select(acyl, acyl['resn'] == Ch.SUBSTRATE)
    core = St.select(pnm, ~np.isin(pnm['name'], Ch.BENZYL))
    edges = St.bonds(core, core['xyz'])
    og = acyl['xyz'][(acyl['resi'] == Ch.NUCLEOPHILE) & (acyl['name'] == 'OG')][0]
    intact, report = Ch.intact_lactam(core['name'], core['xyz'], edges, og)
    assert report['ring_bond_before_A'] > 2.0
    assert abs(report['ring_bond_after_A'] - Ch.LACTAM_BOND_A) < 0.15
    assert abs(report['nucleophile_after_A'] - Ch.MICHAELIS_LIFT_A) < 1e-6
    # The rest of the molecule is the deposited one: the reconstruction is local to the ring.
    assert report['other_distances_max_change_A'] < 0.25
    assert np.linalg.norm(core['xyz'] - intact, axis=1).max() < 3.0
    # The benzyl side chain really is gone, and the fused core is what is left.
    assert set(Ch.BENZYL).isdisjoint(set(core['name']))
    assert {'C7', 'N4', 'C5', 'C6', 'S1'} <= set(core['name'])


# --- the drawn parts

def test_linker_arc_joins_its_ends_and_bows_away():
    start, end = np.array([0.0, 0, 0]), np.array([10.0, 0, 0])
    body = np.array([5.0, 0.0, -20.0])
    pts, s = Ch.linker_arc(start, end, body, samples=21, bulge=0.4)
    assert np.allclose(pts[0], start)
    assert np.allclose(pts[-1], end)
    assert np.isclose(s[0], 0.0) and np.isclose(s[-1], 1.0)
    assert pts[10, 2] == pytest.approx(0.4 * 10.0, rel=1e-6)
    assert Ch.contour_length(pts) > np.linalg.norm(end - start)


def test_linker_arc_handles_a_body_on_the_chord():
    pts, _ = Ch.linker_arc(np.zeros(3), np.array([10.0, 0, 0]), np.array([5.0, 0, 0]))
    assert np.isfinite(pts).all()
    assert np.allclose(pts[0], np.zeros(3))


@needs_pdb
def test_the_drawn_linker_is_within_eighteen_residues_reach(parts):
    mb = parts[0]
    ca = Ch.ca_map(mb)
    lo, hi = Ch.MB_RANGE
    arc, _ = Ch.linker_arc(ca[hi], ca[lo], mb['xyz'].mean(0), bulge=0.30)
    # Span: what the design's own rule budgets. Contour: what 18 residues can physically reach (<= 3.5 A each).
    assert np.linalg.norm(arc[-1] - arc[0]) <= Ch.CP_LINKER_RESIDUES * Ch.LINKER_RULE_A_PER_RES + 1.0
    assert Ch.contour_length(arc) < Ch.CP_LINKER_RESIDUES * 3.5
    # And it clears the fold it bows over, so the drawn loop does not pass through the monobody.
    body = mb['xyz'][~np.isin(mb['resi'], list(range(lo, lo + 4)) + list(range(hi - 3, hi + 1)))]
    assert np.linalg.norm(arc[4:-4][:, None] - body[None], axis=2).min() > 3.0


@needs_pdb
def test_cut_offsets_open_the_chain_only_at_the_cut(parts):
    mb = parts[0]
    off = Ch.cut_offsets(mb['resi'], mb['xyz'], Ch.CUT_AFTER, mb['xyz'].mean(0), **{
        'amplitude': 7.0, 'decay': 9.0, 'outward': 0.35})
    ca = mb['name'] == 'CA'
    i = np.nonzero((mb['resi'] == Ch.CUT_AFTER) & ca)[0][0]
    j = np.nonzero((mb['resi'] == Ch.CUT_AFTER + 1) & ca)[0][0]
    moved = mb['xyz'] + off
    assert np.linalg.norm(moved[i] - moved[j]) > 2 * np.linalg.norm(mb['xyz'][i] - mb['xyz'][j])
    # Far from the cut, the fold is left alone: this is a cut, not an unfolding.
    far = np.abs(mb['resi'] - (Ch.CUT_AFTER + 0.5)) > 25
    assert np.linalg.norm(off[far], axis=1).max() < 0.2
    # Every bond except the one being cut keeps its length to within a fraction of an Angstrom.
    edges = St.bonds(mb, mb['xyz'])
    at_cut = np.array([{int(mb['resi'][a]), int(mb['resi'][b])} == {Ch.CUT_AFTER, Ch.CUT_AFTER + 1}
                       for a, b in edges])
    assert at_cut.any()
    assert Ch.max_bond_strain(mb['xyz'], off, edges[~at_cut]) < 0.4


def test_cut_offsets_pull_the_two_halves_apart_not_together():
    resi = np.repeat(np.arange(1, 21), 2)
    xyz = np.stack([3.8 * resi.astype(float), np.zeros(len(resi)), np.zeros(len(resi))], 1)
    off = Ch.cut_offsets(resi, xyz, 10, np.array([0.0, 0.0, -50.0]), amplitude=6.0, decay=5.0, outward=0.0)
    assert off[resi <= 10, 0].min() < 0
    assert off[resi > 10, 0].max() > 0
    assert np.isclose(np.abs(off).max(), 3.0, atol=0.3)      # amplitude is the gap, shared between the halves


# --- the approach and the loops

def test_approach_track_starts_away_and_docks_then_holds():
    start, end = np.array([100.0, 0, 0]), np.array([10.0, 0, 0])
    tr, u = Ch.approach_track(start, end, frames=100, hold_from=60)
    assert np.allclose(tr[0], start)
    assert np.allclose(tr[59], end)
    assert np.allclose(tr[99], end)
    steps = np.linalg.norm(np.diff(tr[:60], axis=0), axis=1)
    assert steps[0] < steps.max() / 5
    assert steps[-1] < steps.max() / 5
    assert np.all(np.diff(u[:60]) >= -1e-12)


def test_disorder_envelope_holds_then_eases_to_zero():
    e = Ch.disorder_envelope(100, gain=1.8, settle_from=50, settled=80)
    assert np.isclose(e[0], 1.8)
    assert np.isclose(e[49], 1.8)
    assert np.isclose(e[79], 0.0, atol=1e-9)
    assert np.isclose(e[99], 0.0, atol=1e-9)
    assert np.all(np.diff(e) <= 1e-12)          # it only ever quietens


def test_loop_weights_are_one_on_the_loops_and_fade_at_their_edges():
    resi = np.arange(1, 21)
    w = Ch.loop_weights(resi, [10, 11], falloff=2.0)
    assert np.isclose(w[resi == 10], 1.0)
    assert np.isclose(w[resi == 11], 1.0)
    assert 0.0 < w[resi == 12][0] < 1.0
    assert np.isclose(w[resi == 14][0], 0.0)
    assert w.min() >= 0.0


def test_approach_track_waits_until_it_leaves():
    tr, u = Ch.approach_track([100.0, 0, 0], [10.0, 0, 0], frames=100, hold_from=80, leave=40)
    assert np.all(u[:40] == 0) and np.allclose(tr[:40], [100.0, 0, 0])
    assert np.isclose(u[79], 1.0)


# --- pairing, directions and clearances

@needs_pdb
def test_the_acyl_enzyme_is_paired_by_sequence_not_by_number(parts):
    _, _, host, acyl = parts
    own = St.select(acyl, acyl['resn'] != Ch.SUBSTRATE)
    pairs = Ch.sequence_pairs(own, host)
    assert any(a != b for a, b in pairs)        # 1FQG does not skip Ambler 239 and 253
    a, h = Ch.ca_map(own), Ch.ca_map(host)
    assert Ch.fit([a[i] for i, _ in pairs], [h[j] for _, j in pairs])[1] < 1.0
    assert (Ch.NUCLEOPHILE, Ch.NUCLEOPHILE) in pairs


def _bowl():
    v = Ch._sphere(400)
    return 10.0 * v[v[:, 2] < 0.6]              # a shell open toward +z


def test_open_direction_finds_the_mouth_of_a_pocket():
    n, clear = Ch.open_direction(np.zeros(3), _bowl())
    assert n[2] > 0.95 and clear > 5.0


def test_lift_direction_leaves_a_socket_by_its_open_side():
    n, clear = Ch.lift_direction(np.zeros((1, 3)), _bowl(), [0.5, 0.0, 1.0])
    assert n[2] > 0.95 and clear > 5.0


def test_shared_face_carries_the_surface_motion_only_near_the_surface():
    fixed = np.array([[0.0, 0, 0], [4.0, 0, 0]])
    shapes = np.tile(np.array([0.0, 0.0, 1.0])[None, :, None], (2, 1, 1))
    w, carried = Ch.shared_face(np.array([[0.0, 0, 3.0], [0.0, 0, 60.0]]), fixed, shapes)
    assert np.isclose(w[0], 1.0) and w[1] < 1e-6
    assert np.allclose(carried[0, :, 0], [0, 0, 1]) and np.allclose(carried[1], 0, atol=1e-6)


def test_end_marks_pair_each_host_end_with_the_cassette_end_it_joins():
    a, b = (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)
    host, cassette = np.arange(190, 206), np.arange(64, 78)
    host = host[host != Ch.INSERTION_RESIDUE]
    hw, hc = Ch.end_marks(host, Ch.INSERTION_RESIDUE - 1, Ch.INSERTION_RESIDUE + 1, a, b)
    cw, cc = Ch.end_marks(cassette, Ch.CUT_AFTER, Ch.CUT_AFTER + 1, b, a)
    assert host[hw > 0].tolist() == [193, 194, 195, 196, 198, 199, 200, 201]
    assert cassette[cw > 0].tolist() == [67, 68, 69, 70, 71, 72, 73, 74]
    # the chain runs 196 -> 71 and 70 -> 198: each pair shares one colour, and the pairs differ
    assert np.array_equal(hc[host == 196], cc[cassette == 71])
    assert np.array_equal(hc[host == 198], cc[cassette == 70])
    assert not np.array_equal(hc[host == 196], hc[host == 198])


def test_least_shift_satisfies_opposing_walls_together():
    walls = np.array([[-3.0, 0, 0], [3.0, 0, 0], [0, 0, -1.0]])
    t = Ch.least_shift(np.zeros((1, 3)) + [1.0, 0, 0], walls, 2.5)
    assert Ch.pair_distances(np.array([[1.0, 0, 0]]) + t, walls).min() > 2.49


def test_clear_path_steers_round_an_obstacle_without_a_jump():
    x = np.linspace(-20, 20, 81)
    contacts = [np.array([[v, 0.3, 0.0]]) for v in x]
    t = Ch.clear_path(contacts, 3.0)
    assert min(np.linalg.norm(c[0] + s) for c, s in zip(contacts, t)) > 2.95
    assert np.linalg.norm(np.diff(t, axis=0), axis=1).max() < 1.0


def test_docking_path_arrives_along_the_lift_direction():
    u = np.linspace(0, 1, 101)
    p = Ch.docking_path([100.0, 0, 0], [0.0, 0, 0], [0.0, 0, 1.0], u)
    assert np.allclose(p[0], [100, 0, 0]) and np.allclose(p[-1], 0)
    last = p[-2] - p[-1]
    assert last[2] / np.linalg.norm(last) > 0.95


@needs_pdb
@needs_model
def test_one_glycine_bridges_each_insertion_junction(parts, model):
    """The cassette is joined to its host by a single glycine on each side (Guo's rule deletes E197), so the
    chain on screen is continuous. Both gaps must be within one glycine's reach, or drawing them would
    claim a bond that the geometry cannot make."""
    mb, _, host, _ = parts
    cas = Ch.cassette_map(model, mb)
    mca, bca, hca = Ch.ca_map(model), Ch.ca_map(mb), Ch.ca_map(host)
    T_mb, _ = Ch.fit([bca[a] for a, _ in cas['pairs']], [mca[b] for _, b in cas['pairs']])
    tem_of = Ch.tem_map(model, host, cas['cassette_model'])
    res = sorted(r for r in hca if r in tem_of)
    T_tem, _ = Ch.fit([hca[r] for r in res], [mca[tem_of[r]] for r in res])
    b = {r: St.transform(x[None], T_mb)[0] for r, x in bca.items()}
    h = {r: St.transform(x[None], T_tem)[0] for r, x in hca.items()}
    head = np.linalg.norm(h[Ch.INSERTION_RESIDUE - 1] - b[Ch.CUT_AFTER + 1])
    tail = np.linalg.norm(b[Ch.CUT_AFTER] - h[Ch.INSERTION_RESIDUE + 1])
    assert head < Ch.GLYCINE_REACH_A and tail < Ch.GLYCINE_REACH_A
    # The permuted ends, not the original ones, are what meet the host.
    assert np.linalg.norm(h[Ch.INSERTION_RESIDUE - 1] - b[Ch.MB_RANGE[0]]) > head * 3


@needs_model
def test_the_model_closes_the_old_termini_without_a_break(model):
    """The permuted chain must actually be one chain: head, linker and tail joined. Measured on the model's
    coordinates, not inferred from its numbering."""
    cas_lo, cas_hi = 173, 284
    assert Ch.chain_gaps(model, cas_lo, cas_hi) == []
    ca = Ch.ca_map(model)
    steps = [np.linalg.norm(ca[r + 1] - ca[r]) for r in range(200, 224)]   # across the cp linker
    assert max(steps) < 4.1 and min(steps) > 2.5
    assert Ch.chain_gaps(model) == []                                      # and the whole construct


def test_chain_gaps_finds_a_break_and_a_missing_residue():
    table = {'name': np.array(['CA'] * 4), 'resi': np.array([1, 2, 3, 5]),
             'xyz': np.array([[0.0, 0, 0], [3.8, 0, 0], [40.0, 0, 0], [43.8, 0, 0]])}
    gaps = Ch.chain_gaps(table)
    assert [g[:2] for g in gaps] == [(2, 3), (3, 5)]        # too far apart, then a missing residue
    assert Ch.chain_gaps(table, first=3, last=3) == []

