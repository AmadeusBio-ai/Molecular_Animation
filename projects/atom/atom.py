"""ATOM biosensor turn-on: a 26 s shot of y-ATOM_RAS (brief.md).

Story: a dark, strained sensor (a circularly permuted monobody seated in a loop of a fluorescent-protein
barrel) meets its target, H-Ras. Binding folds the receptor, the barrel settles, and the chromophore matures:
green, and irreversibly so.

Evidence, per beat, as the on-screen tags say:
  experimental   the three folds and the H-Ras/monobody binding pose (PDB 5E95, 1.4 A) and the barrel with its
                 matured chromophore (PDB 1EMA). The ligand rides on the receptor's rigid transform, so the
                 deposited complex is untouched.
  proposed       the dark state. Sekhon et al. 2023 (Fig. 1c) propose that the permuted binding domain is
                 partly unfolded without ligand and distorts the FP so its chromophore cannot mature. No
                 structure of an ATOM sensor exists; the chimera's geometry here is a model (chimera.py).
  illustrative   the folding motion and its timing, the linkers, and the thermal motion (docs/motion.md).

Run:  python pipeline.py build atom        or, in Blender through MCP:
    import runpy; runpy.run_path(r'<repo>/projects/atom/atom.py', run_name='__main__')['RESULT']
"""
import math
import sys
from pathlib import Path

import bpy
import numpy as np
from mathutils import Matrix

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT), str(HERE)]
import molanim  # noqa: E402

molanim.reload()
import chimera as Ch  # noqa: E402
from molanim import cartoon as Ct  # noqa: E402
from molanim import color  # noqa: E402
from molanim import dynamics as D  # noqa: E402
from molanim import structure as St  # noqa: E402
from molanim import timeline as TL  # noqa: E402
from molanim.blender import groups, labels, look, mesh, rig  # noqa: E402
from molanim.blender import scene as SC  # noqa: E402
from molanim.blender.nodes import new_group, set_modifier_inputs  # noqa: E402

NAME, SCENE_NAME, PREFIX = 'atom', 'Atom', 'AT_'
PDB = ROOT / 'assets' / 'pdb'
BLEND_PATH, LABEL_BLEND = HERE / f'{NAME}.blend', HERE / f'{NAME}-labels.blend'
FPS, FRAMES, RES = 24, 624, (1920, 1080)          # 26 s, narrative (not a loop: maturation is irreversible)
SAMPLES = 128

# --- storyboard: beats in frames (editorial time, not molecular time)
DARK = (1, 144)                 # 0-6 s    the strained, dark sensor
DOCK = (145, 264)               # 6-11 s   H-Ras arrives and binds
FOLD = (265, 432)               # 11-18 s  the strain resolves
MATURE = (433, 552)             # 18-23 s  the chromophore matures and lights
HOLD = (553, 624)               # 23-26 s  the bright, bound sensor
DOCK_LANDS = 258                # the ligand is seated here, a few frames before the beat ends
GLOW_LIGHT = (2.0e5, 'energy at full brightness, W')

# Camera keys: (frame, aim, distance, azimuth deg, elevation deg, lens mm). Aims: 'centre', 'barrel', 'chromo'.
# Distance in A, or 'fit' / ('fit', k).
# The aim stays on the whole complex: the payoff is "bound AND green", so the target must stay in frame.
# A push-in to 0.80 is as close as the diagonal allows before the receptor leaves the top-right corner.
CAMERA = [
    (1, 'centre', ('fit', 1.00), -30, 11, 50),
    (DARK[1], 'centre', ('fit', 0.96), -21, 10, 50),
    (DOCK[1], 'centre', ('fit', 0.90), -8, 8, 50),
    (FOLD[1], 'centre', ('fit', 0.84), 4, 6, 50),
    (MATURE[1], 'centre', ('fit', 0.80), 14, 5, 50),
    (FRAMES, 'centre', ('fit', 0.80), 22, 6, 50),
]
APERTURE_RATIO = 0.009          # shallow, but receptor and ligand stay sharp together
STAGE_TILT_DEG = 38             # the barrel-to-receptor axis runs diagonally across a 16:9 frame

# --- look (sRGB 0-255)
# A dark field: the whole film is one brightness change, and on a pale backdrop a green
# emitter reads as white. Dark also lets the bloom carry the turn-on.
BACKDROP_TOP, BACKDROP_BOTTOM = (26, 31, 40), (11, 13, 18)
AMBIENT_RGB, AMBIENT_STRENGTH = (72, 86, 104), 0.25
BARREL_RGB = ((60, 112, 126), (132, 186, 198))        # the fluorescent-protein barrel: slate teal
RECEPTOR_RGB = ((104, 122, 156), (168, 186, 212))     # the permuted monobody: blue-grey
LIGAND_RGB = ((144, 104, 146), (200, 164, 202))       # H-Ras: plum
LINKER_RGB = ((186, 72, 62), (224, 116, 102))         # linkers, red as in the papers' figures
CHROMO_DARK = ((128, 132, 118), (162, 166, 152))      # the site before maturation: colourless
CHROMO_LIT = ((104, 224, 112), (176, 248, 168))       # matured: green
NUCLEOTIDE_RGB = ((198, 158, 72), (226, 196, 124))    # GDP and Mg, as deposited
GLOW_RGB = (150, 255, 150)
PROTEIN_SCALE, BALL_SCALE, STICK_RADIUS = 0.30, 0.30, 0.15   # chromophore: size barely changes as it matures
LINKER_RADIUS = 0.75
KEY_DIR, KEY_STRENGTH, RIM_DIR, RIM_STRENGTH = (-0.55, -0.75, 0.9), 4.2, (0.6, 1.0, 0.5), 2.4
BLOOM = {'threshold': 1.0, 'strength': 0.5, 'size': 0.6}

# --- the dark state (proposed; chimera.py measures what it costs covalent geometry)
CLEARANCE = 3.6                 # A between receptor and barrel in the model
STRAIN = {'rmsd': 2.5, 'length': 18.0, 'floor': 0.15, 'modes': 8, 'network_modes': 12}

# --- thermal motion (docs/motion.md; illustrative, from measured rates). 1 s of film = CLOCK_NS ns.
CLOCK_NS, EXPOSURE = 1.0, 2.0
MOTION = {'rmsf': 0.8, 'tau': 50.0, 'cutoff': 15.0, 'modes': 20, 'chi_sd': (8.0, 18.0), 'chi_tau': (1.5, 0.3)}
# Apo disorder (illustrative of the proposed partly unfolded binder, Sekhon 2023 Fig. 1c): the sensor's thermal
# amplitudes (modes and side-chain turns) are multiplied by `gain` until the ligand is seated, then ease back to
# 1 (the ordered holo state, as MOTION gives it) by `settled`.
APO_DISORDER = {'gain': 2.5, 'settle_from': DOCK_LANDS, 'settled': FOLD[1]}
# tether_t (A) and tether_r (rad) are the RMS wander the ligand is held within, so it stays in the composition.
LIGAND_MOTION = {'tether_t': 7.0, 'tether_r': 0.26, 'bound_fraction': 0.12, 'exposure_frames': 16.0,
                 'min_gap': 2.7,          # A: the deposited complex's own closest contact, kept as a floor
                 'margin': 0.45,          # A: aimed past the floor, since smoothing returns some of the push
                 'smooth_frames': 7,      # triangle window on the steering correction, so velocity stays smooth
                 'check_within': 13.0,    # A: atoms near enough at the deposited pose to ever meet (apo loops reach far)
                 'iterations': 10,        # steering passes per frame
                 'refine_rounds': 8}      # re-checks of the smoothed track
APPROACH_A = 150.0              # how far out the ligand starts, along the receptor's binding direction

# --- labels
TITLE, SUBTITLE = 'ATOM biosensor', 'Turn-on by chromophore maturation  ·  y-ATOM^RAS'
TAG_EXPERIMENTAL = 'X-RAY STRUCTURES · PDB 5E95 1.4 Å · PDB 1EMA · CHIMERA MODELLED'
TAG_PROPOSED = 'PROPOSED MECHANISM · SEKHON ET AL. 2023 FIG. 1c · MOTION ILLUSTRATIVE'
CAPTIONS = [
    (16, DARK[1], 'Dark, and held that way',
     'A circularly permuted monobody, seated in a loop of the barrel'),
    (DOCK[0] + 10, DOCK[1], 'The target arrives', 'H-Ras binds the receptor’s loops, away from the junction'),
    (FOLD[0] + 10, FOLD[1], 'Binding settles the sensor', 'The receptor folds; the barrel returns to its shape'),
    (MATURE[0] + 10, MATURE[1] + 30, 'The chromophore matures', 'Green, and it cannot go back'),
    (HOLD[0] + 40, FRAMES, 'One sensor, one target', '≈23× brighter in cells; >100× in vitro'),
]
TIMES = [(16, FOLD[1], f'1 s of film ≈ {CLOCK_NS:g} ns'),
         (MATURE[0], FRAMES, 'Maturation takes hours (t½ ≈ 7 h)')]
PTR_RECEPTOR, PTR_LIGAND, PTR_CHROMO, PTR_LINKER = (250, 150), (240, -60), (-250, -150), (-240, 330)
INK = {'dark': (30, 42, 52), 'light': (248, 250, 252)}
HALO = {'dark': (236, 240, 244), 'light': (8, 20, 28)}


def disorder_envelope(frames, gain, settle_from, settled):
    """Per-frame (0-based) multiplier on the thermal amplitudes: `gain` through frame `settle_from` (1-based),
    easing (smoothstep) to 1 at frame `settled` and staying there."""
    f = np.arange(1, frames + 1, dtype=float)
    u = np.clip((f - settle_from) / max(settled - settle_from, 1), 0.0, 1.0)
    return gain + (1.0 - gain) * u * u * (3 - 2 * u)


def stage_matrix(axis, roll_ref, tilt_deg=STAGE_TILT_DEG):
    """Assembly -> stage: `axis` (barrel to receptor) tilted `tilt_deg` above the horizontal so the assembly
    runs diagonally across the frame, then spun about it to bring `roll_ref` toward the camera (-Y)."""
    want = np.array([math.cos(math.radians(tilt_deg)), 0.0, math.sin(math.radians(tilt_deg))])
    R1 = Ch._rotation_between(axis, want)
    v = R1 @ roll_ref
    v = v - want * (v @ want)                       # the part across the axis
    if np.linalg.norm(v) < 1e-6:
        return R1
    v = v / np.linalg.norm(v)
    target = np.array([0.0, -1.0, 0.0])
    target = target - want * (target @ want)
    target = target / np.linalg.norm(target)
    cos = float(np.clip(v @ target, -1, 1))
    sign = 1.0 if float(np.cross(v, target) @ want) >= 0 else -1.0
    return Ch._axis_rotation(want, sign * math.acos(cos)) @ R1


def tube_mesh(points, radius):
    """A round tube along `points`, and the path parameter of each vertex, so attributes can follow the two
    ends and the linker stays attached to the domains it joins. Frames as molanim.cartoon.sticks builds them:
    a guide vector made perpendicular to the tangent."""
    path = np.asarray(points, float)
    tangent = np.gradient(path, axis=0)
    tangent = tangent / np.maximum(np.linalg.norm(tangent, axis=1, keepdims=True), 1e-9)
    guide = np.tile(np.cross(path[-1] - path[0], [0.31, 0.57, 0.76]), (len(path), 1))
    w = guide - (guide * tangent).sum(1, keepdims=True) * tangent
    bad = np.linalg.norm(w, axis=1) < 1e-6
    if bad.any():
        w[bad] = np.cross(tangent[bad], [0.0, 0.0, 1.0])
    w = w / np.maximum(np.linalg.norm(w, axis=1, keepdims=True), 1e-9)
    v, f = Ct.sweep(path, w, np.cross(tangent, w), [(radius, radius, 2.0)] * len(path))
    # sweep() lays out one ring of Ct.SIDES vertices per path sample, then the two cap centres.
    s = np.concatenate([np.repeat(np.linspace(0.0, 1.0, len(path)), Ct.SIDES), [0.0, 1.0]])
    assert len(s) == len(v), (len(s), len(v))
    return v, f, s


def build():
    scene = SC.reset_scene(SCENE_NAME, PREFIX)
    col_main, col_rig = SC.collection(scene, PREFIX + 'Main'), SC.collection(scene, PREFIX + 'Rig')
    rng = np.random.default_rng(1)

    # ------------------------------------------------------------------ structures
    cx, cx_lines = St.read_mmcif(PDB / f'{Ch.COMPLEX_PDB}.cif')
    cx = St.first_conformer(St.select(cx, cx['model'] == cx['model'].min()))
    receptor = St.select(cx, cx['chain'] == Ch.RECEPTOR_CHAIN)
    ligand = St.select(cx, (cx['chain'] == Ch.LIGAND_CHAIN) & ~np.isin(cx['resn'], Ch.NUCLEOTIDE))
    nucleotide = St.select(cx, (cx['chain'] == Ch.LIGAND_CHAIN) & np.isin(cx['resn'], Ch.NUCLEOTIDE))
    bar, bar_lines = St.read_mmcif(PDB / f'{Ch.BARREL_PDB}.cif')
    barrel = St.first_conformer(St.select(bar, (bar['model'] == bar['model'].min())
                                          & (bar['chain'] == Ch.BARREL_CHAIN)))

    facts = Ch.receptor_facts(receptor, ligand)
    rca, bca = Ch.ca_map(receptor), Ch.ca_map(barrel)
    cut_a, cut_b = Ch.CUT_SITES[Ch.CUT_SITE]
    loop_lo, loop_hi = Ch.FP_LOOPS[Ch.FP_LOOP]
    loop_xyz = np.array([bca[r] for r in range(loop_lo, loop_hi + 1) if r in bca])
    iface_xyz = np.array([rca[r] for r in facts['interface_residues'] if r in rca])

    # ------------------------------------------------------------------ the chimera, built once
    T_place, place = Ch.place_receptor(barrel['xyz'], loop_xyz, receptor['xyz'],
                                       np.array([rca[cut_a], rca[cut_b]]), iface_xyz, clearance=CLEARANCE)
    receptor = {**receptor, 'xyz': St.transform(receptor['xyz'], T_place)}
    ligand = {**ligand, 'xyz': St.transform(ligand['xyz'], T_place)}
    nucleotide = {**nucleotide, 'xyz': St.transform(nucleotide['xyz'], T_place)}
    rca = Ch.ca_map(receptor)

    # Stage: the barrel-to-receptor axis across the frame; the cp linker turned toward the camera.
    axis = receptor['xyz'].mean(0) - barrel['xyz'].mean(0)
    cp_mid = 0.5 * (rca[min(rca)] + rca[max(rca)])
    assembly = np.vstack([barrel['xyz'], receptor['xyz'], ligand['xyz'], nucleotide['xyz']])
    centre = assembly.mean(0)
    R_stage = stage_matrix(axis, cp_mid - centre)
    Tm = np.eye(4)
    Tm[:3, :3], Tm[:3, 3] = R_stage, -R_stage @ centre
    barrel = {**barrel, 'xyz': St.transform(barrel['xyz'], Tm)}
    receptor = {**receptor, 'xyz': St.transform(receptor['xyz'], Tm)}
    ligand = {**ligand, 'xyz': St.transform(ligand['xyz'], Tm)}
    nucleotide = {**nucleotide, 'xyz': St.transform(nucleotide['xyz'], Tm)}
    rca, bca = Ch.ca_map(receptor), Ch.ca_map(barrel)

    # One table for the sensor (barrel + receptor): one strain field, one thermal motion, one cartoon.
    n_bar, n_rec = len(barrel['name']), len(receptor['name'])
    sensor = {k: np.concatenate([barrel[k], receptor[k]]) for k in barrel if k != 'xyz'}
    sensor['xyz'] = np.vstack([barrel['xyz'], receptor['xyz']])
    sensor['chain'] = np.concatenate([np.full(n_bar, 'F'), np.full(n_rec, 'R')])   # distinct chains for the network
    is_receptor = np.concatenate([np.zeros(n_bar, bool), np.ones(n_rec, bool)])
    X = sensor['xyz']

    # ------------------------------------------------------------------ the dark state (proposed)
    nodes, node_of = D.residue_nodes(sensor['resi'], sensor['name'], sensor['chain'])
    pairs = D.sequence_pairs(X, nodes)
    eigvals, eigvecs = D.anm(X[nodes], cutoff=MOTION['cutoff'], modes=STRAIN['network_modes'], bonded=pairs)
    junction = np.array([rca[cut_a], rca[cut_b], bca[loop_lo], bca[loop_hi]])
    weight = Ch.junction_envelope(X[nodes], junction, length=STRAIN['length'], floor=STRAIN['floor'])
    coeffs = Ch.strain_modes(eigvals, eigvecs, weight, n_modes=STRAIN['modes'])
    raw = Ch.strain_field(eigvecs[:, :, :STRAIN['modes']], coeffs, weight,
                          lambda dn: D.atom_shapes(X, dn[:, :, None], nodes, node_of, pairs)[:, :, 0],
                          target_rmsd=STRAIN['rmsd'], subset=is_receptor)
    sensor_edges = St.bonds(sensor, X)
    strain = Ch.relax_strain(X, X + raw, sensor_edges) - X          # covalent geometry restored

    # ------------------------------------------------------------------ thermal motion
    times, rate = D.clock(FRAMES, CLOCK_NS / FPS)
    motion = D.protein_motion(np.random.default_rng(7), X, sensor['resn'], sensor['resi'], sensor['name'],
                              sensor['chain'], times, rate * EXPOSURE, **MOTION)
    disorder = disorder_envelope(FRAMES, **APO_DISORDER)
    motion['q'] = motion['q'] * disorder[:, None]
    motion['chi'] = motion['chi'] * disorder[:, None, None]
    n_modes = motion['q'].shape[1]
    modes_tab, chi_tab, rows = mesh.dynamics_tables(PREFIX, motion, col_rig)
    dyn = groups.dynamics(PREFIX, modes_tab, rows, n_modes, chi_tab, motion['topo']['residues'])
    dyn_modes = groups.dynamics(PREFIX, modes_tab, rows, n_modes, None, name='DynamicsModes')   # for meshes

    # ------------------------------------------------------------------ controllers and camera
    camera = bpy.data.objects.new(PREFIX + 'Camera', bpy.data.cameras.new(PREFIX + 'Camera'))
    col_rig.objects.link(camera)
    scene.camera = camera
    aim = SC.empty(PREFIX + 'Aim', col_rig)
    chromo_mask = sensor['resn'] == Ch.CHROMOPHORE
    chromo_centre = X[chromo_mask].mean(0)
    barrel_centre = barrel['xyz'].mean(0)
    target = SC.empty(PREFIX + 'Target', col_rig, chromo_centre)
    ctl_strain = SC.empty(PREFIX + 'Ctl_Strain', col_rig)     # y: the dark state's deformation, 1 -> 0
    ctl_look = SC.empty(PREFIX + 'Ctl_Look', col_rig)         # x: chromophore colour, y: its emission
    ctl_cut = SC.empty(PREFIX + 'Ctl_Cut', col_rig)

    radius = float(np.percentile(np.linalg.norm(np.vstack([X, ligand['xyz']]), axis=1), 98))
    fit = radius / math.tan(math.atan(0.5 * 36.0 * RES[1] / RES[0] / 50.0)) * 1.15

    def dist(v):
        return fit if v == 'fit' else fit * v[1] if isinstance(v, tuple) else float(v)
    points = {'centre': np.zeros(3), 'barrel': barrel_centre, 'chromo': chromo_centre}
    path = TL.camera_path([(f, a, dist(d), az, el, lens) for f, a, d, az, el, lens in CAMERA], points, FRAMES)
    rig.bake_camera(camera, aim, path, APERTURE_RATIO, clip=(0.5, 20 * fit))

    # ------------------------------------------------------------------ the sensor as a cartoon
    ss = np.concatenate([Ct.secondary_structure(bar_lines, barrel), Ct.secondary_structure(cx_lines, receptor)])
    col = np.zeros((len(X), 3))
    col[~is_receptor] = color.shade(rng, BARREL_RGB, n_bar, 0.18, 1.0)
    col[is_receptor] = color.shade(rng, RECEPTOR_RGB, n_rec, 0.18, 1.0)
    shapes = motion['shapes']
    per_atom = {'col': col, 'dil': strain, **{f'm{k}': shapes[:, :, k] for k in range(n_modes)}}
    verts, faces, attrs, segs = Ct.cartoon(sensor, ss, per_atom=per_atom)
    ribbon_attrs = {'col': attrs['col'], 'dilate': ('FLOAT_VECTOR', attrs['dil']),
                    **{f'm{k}': ('FLOAT_VECTOR', attrs[f'm{k}']) for k in range(n_modes)}}
    ribbon = mesh.surface_mesh(PREFIX + 'Sensor', verts, faces, ribbon_attrs, col_main)
    ribbon.data.materials.append(look.ribbon_material(PREFIX + 'Ribbon'))
    offset_ng = groups.offset_by(PREFIX, 'dilate')          # shared by the ribbon and the linkers
    for mod_name, ng, inputs in (('Strain', offset_ng, {'Control': ctl_strain}), ('Motion', dyn_modes, {})):
        md = ribbon.modifiers.new(mod_name, 'NODES')
        md.node_group = ng
        if inputs:
            set_modifier_inputs(md, inputs)

    # ------------------------------------------------------------------ the chromophore, ball-and-stick
    sel = np.nonzero(chromo_mask)[0]
    sub = {k: v[sel] for k, v in sensor.items()}
    chromo_edges = St.bonds(sub, sub['xyz'])
    m = len(sel)
    one, zero = np.ones(m), np.zeros(m)
    chromo_ng = groups.molecule(PREFIX, None, PROTEIN_SCALE, BALL_SCALE, STICK_RADIUS,
                                thermal_group=dyn, name='Chromophore')
    chromo_mat = look.attr_material(PREFIX + 'Chromo', roughness=0.38, specular=0.5, sheen=0.1)
    chromo_attrs = {
        'vdw': ('FLOAT', St.radii(sub['element'])), 'role': ('FLOAT', 2 * one), 'ball': ('FLOAT', one),
        'stick_w': ('FLOAT', one), 'dilate': ('FLOAT_VECTOR', strain[sel]),
        'g0': ('FLOAT', zero), 'g1': ('FLOAT', one), 'g2': ('FLOAT', zero),
        'col_ctx': ('FLOAT_COLOR', color.shade(rng, CHROMO_DARK, m, 0.25, 1.0)),
        'col_hi': ('FLOAT_COLOR', color.shade(rng, CHROMO_LIT, m, 0.25, 1.0)),
        'emit_w': ('FLOAT', 2.2 * one), 'glow_w': ('FLOAT', zero),
        **mesh.dynamics_attrs(motion, idx=sel, turns=False)}
    chromo = mesh.points_mesh(PREFIX + 'Chromophore', sub['xyz'], chromo_edges, chromo_attrs, col_main)
    md = chromo.modifiers.new('Atoms', 'NODES')
    md.node_group = chromo_ng
    set_modifier_inputs(md, {'Material': chromo_mat, 'Camera': camera, 'Target': target, 'Slab': target,
                             'Cut': ctl_cut, 'Look': ctl_look, 'Path Control': ctl_strain, 'Cut Enable': 0.0})

    # ------------------------------------------------------------------ linkers (modelled)
    link_specs = [
        ('CpLinker', rca[max(rca)], rca[min(rca)], receptor['xyz'].mean(0),
         int(np.nonzero(is_receptor & (sensor['resi'] == max(rca)) & (sensor['name'] == 'CA'))[0][0]),
         int(np.nonzero(is_receptor & (sensor['resi'] == min(rca)) & (sensor['name'] == 'CA'))[0][0])),
        ('JunctionN', bca[loop_lo], rca[cut_b], 0.5 * (barrel_centre + receptor['xyz'].mean(0)),
         int(np.nonzero(~is_receptor & (sensor['resi'] == loop_lo) & (sensor['name'] == 'CA'))[0][0]),
         int(np.nonzero(is_receptor & (sensor['resi'] == cut_b) & (sensor['name'] == 'CA'))[0][0])),
        ('JunctionC', rca[cut_a], bca[loop_hi], 0.5 * (barrel_centre + receptor['xyz'].mean(0)),
         int(np.nonzero(is_receptor & (sensor['resi'] == cut_a) & (sensor['name'] == 'CA'))[0][0]),
         int(np.nonzero(~is_receptor & (sensor['resi'] == loop_hi) & (sensor['name'] == 'CA'))[0][0])),
    ]
    link_parts, link_report = [], {}
    for nm, start, end, away, i0, i1 in link_specs:
        pts, s = Ch.linker_path(start, end, away)
        v, f, u = tube_mesh(pts, LINKER_RADIUS)
        a = {'col': np.tile(np.array(color.lin(LINKER_RGB[0])), (len(v), 1)),
             'dil': strain[i0][None] * (1 - u)[:, None] + strain[i1][None] * u[:, None]}
        for k in range(n_modes):
            a[f'm{k}'] = shapes[i0, :, k][None] * (1 - u)[:, None] + shapes[i1, :, k][None] * u[:, None]
        link_parts.append((v, f, a))
        link_report[nm] = round(float(np.linalg.norm(end - start)), 1)
    lv, lf, la = Ct.combine(link_parts)
    linker_attrs = {'col': la['col'], 'dilate': ('FLOAT_VECTOR', la['dil']),
                    **{f'm{k}': ('FLOAT_VECTOR', la[f'm{k}']) for k in range(n_modes)}}
    linkers = mesh.surface_mesh(PREFIX + 'Linkers', lv, lf, linker_attrs, col_main)
    linkers.data.materials.append(look.ribbon_material(PREFIX + 'Linker'))
    for mod_name, ng, inputs in (('Strain', offset_ng, {'Control': ctl_strain}), ('Motion', dyn_modes, {})):
        md = linkers.modifiers.new(mod_name, 'NODES')
        md.node_group = ng
        if inputs:
            set_modifier_inputs(md, inputs)

    # ------------------------------------------------------------------ the ligand: H-Ras, as one rigid body
    lig_centre = ligand['xyz'].mean(0)
    bind_dir = Ch._unit(lig_centre - receptor['xyz'].mean(0))
    start = lig_centre + bind_dir * APPROACH_A
    track, progress = Ch.approach_track(start, lig_centre, FRAMES, DOCK_LANDS)
    # Diffusion from the molecule's own shape: a Perrin prolate spheroid (docs/motion.md), at 37 C.
    _, semi = D.ellipsoid(ligand['xyz'] - lig_centre)
    r_h = D.hydrodynamic_radius(ligand['xyz'])
    D_t, D_r_axes = D.perrin(semi, 310.0)
    D_r = float(np.mean(D_r_axes))
    shift, turn = D.rigid_brownian(np.random.default_rng(11), times, rate * LIGAND_MOTION['exposure_frames'],
                                   D_t, D_r, LIGAND_MOTION['tether_t'], LIGAND_MOTION['tether_r'],
                                   shutter='triangle')
    # Once bound, the ligand is part of the complex: it rides on the receptor's own motion rather than
    # diffusing through it. Each frame, the receptor's binding face is Kabsch-fitted to its folded reference
    # and the ligand takes that rigid transform; a small residual of its free motion stays, so nothing stops
    # dead at the moment of binding.
    face = np.nonzero(is_receptor)[0][np.isin(receptor['resi'], facts['interface_residues'])]
    ref_face = X[face]
    ref_c = ref_face.mean(0)
    damp = (1 - progress) + LIGAND_MOTION['bound_fraction'] * progress
    # The receptor's internal modes still deform its binding face under the ligand, which a rigid ride cannot
    # follow. Steer the ligand to keep a minimum gap, as molanim.particles.keep_clear does for ions, and report
    # the smallest gap it achieves. Only the atoms that meet need checking.
    contact = np.linalg.norm(ligand['xyz'][:, None] - X[None], axis=2)
    near_lig = np.nonzero(contact.min(1) < LIGAND_MOTION['check_within'])[0]
    near_sen = np.nonzero(contact.min(0) < LIGAND_MOTION['check_within'])[0]
    local_lig = ligand['xyz'][near_lig] - lig_centre

    base_loc, lig_quat, fix = np.zeros((FRAMES, 3)), [], np.zeros((FRAMES, 3))
    sensor_frames = []
    for f in range(FRAMES):
        strain_f = strain * float(np.interp(f + 1, [FOLD[0], FOLD[1]], [1.0, 0.0]))
        moved = X + strain_f + D.displacement(motion, X, f)
        sensor_frames.append(moved[near_sen])
        R_ride, _ = St.kabsch(ref_face, moved[face])
        ride_loc = R_ride @ (lig_centre - ref_c) + moved[face].mean(0)
        u = float(progress[f])
        base_loc[f] = (track[f] + shift[f]) * (1 - u) + ride_loc * u
        q_free = Matrix(D.rotation_matrix(turn[f] * damp[f]).tolist()).to_quaternion()
        quat = q_free.slerp(Matrix(R_ride.tolist()).to_quaternion(), u)
        lig_quat.append(quat)
        rot = np.array(quat.to_matrix())
        loc = base_loc[f].copy()
        for _ in range(LIGAND_MOTION['iterations']):      # aim past the floor: smoothing gives some of it back
            d = np.linalg.norm((local_lig @ rot.T + loc)[:, None] - sensor_frames[f][None], axis=2)
            i, j = np.unravel_index(np.argmin(d), d.shape)
            deficit = LIGAND_MOTION['min_gap'] + LIGAND_MOTION['margin'] - d[i, j]
            if deficit <= 0:
                break
            away = (local_lig[i] @ rot.T + loc) - sensor_frames[f][j]
            loc = loc + away / max(np.linalg.norm(away), 1e-9) * deficit
        fix[f] = loc - base_loc[f]
    # A correction computed frame by frame jumps whenever the closest pair changes. Smoothing it with a
    # triangle window keeps the ligand's velocity continuous, as docs/motion.md asks of free motion.
    win = LIGAND_MOTION['smooth_frames']
    kern = np.concatenate([np.arange(1, win + 1), np.arange(win - 1, 0, -1)]).astype(float)
    kern /= kern.sum()
    pad = len(kern) // 2

    def smooth(v):
        return np.stack([np.convolve(np.pad(v[:, c], pad, mode='edge'), kern, mode='valid') for c in range(3)], 1)
    lig_loc = base_loc + smooth(fix)
    # Smoothing gives back part of any short spike in the correction (a floppy apo loop swinging in for a few
    # frames), so re-check the smoothed track and add the remaining correction, smoothed, until it holds.
    for _ in range(LIGAND_MOTION['refine_rounds']):
        extra = np.zeros((FRAMES, 3))
        for f in range(FRAMES):
            rot = np.array(lig_quat[f].to_matrix())
            loc = lig_loc[f].copy()
            for _ in range(LIGAND_MOTION['iterations']):
                d = np.linalg.norm((local_lig @ rot.T + loc)[:, None] - sensor_frames[f][None], axis=2)
                i, j = np.unravel_index(np.argmin(d), d.shape)
                deficit = LIGAND_MOTION['min_gap'] + LIGAND_MOTION['margin'] - d[i, j]
                if deficit <= 0:
                    break
                away = (local_lig[i] @ rot.T + loc) - sensor_frames[f][j]
                loc = loc + away / max(np.linalg.norm(away), 1e-9) * deficit
            extra[f] = loc - lig_loc[f]
        if not np.abs(extra).max() > 1e-6:
            break
        lig_loc = lig_loc + smooth(extra) * 1.5      # overshoot slightly: the next round sees what remains

    lig_ss = Ct.secondary_structure(cx_lines, ligand)
    lig_col = color.shade(rng, LIGAND_RGB, len(ligand['name']), 0.18, 1.0)
    lv2, lf2, la2, lig_segs = Ct.cartoon({**ligand, 'xyz': ligand['xyz'] - lig_centre}, lig_ss,
                                         per_atom={'col': lig_col})
    lig_obj = mesh.surface_mesh(PREFIX + 'Ligand', lv2, lf2, {'col': la2['col']}, col_main)
    lig_obj.data.materials.append(look.ribbon_material(PREFIX + 'LigandMat'))
    lig_obj.rotation_mode = 'QUATERNION'
    for f in range(1, FRAMES + 1):
        lig_obj.location = lig_loc[f - 1]
        lig_obj.rotation_quaternion = lig_quat[f - 1]
        lig_obj.keyframe_insert('location', frame=f)
        lig_obj.keyframe_insert('rotation_quaternion', frame=f)
    SC.set_linear(lig_obj)

    # GDP and Mg ride with H-Ras, as deposited.
    nuc_ng = groups.molecule(PREFIX, None, 0.32, 0.32, STICK_RADIUS, name='Nucleotide')
    nuc_n = len(nucleotide['name'])
    nuc_edges = St.bonds(nucleotide, nucleotide['xyz'])
    nuc_col = color.shade(rng, NUCLEOTIDE_RGB, nuc_n, 0.25, 1.0)
    nuc_one, nuc_zero = np.ones(nuc_n), np.zeros(nuc_n)
    nuc_obj = mesh.points_mesh(PREFIX + 'Nucleotide', nucleotide['xyz'] - lig_centre, nuc_edges, {
        'vdw': ('FLOAT', St.radii(nucleotide['element'])), 'role': ('FLOAT', 2 * nuc_one),
        'ball': ('FLOAT', nuc_one), 'stick_w': ('FLOAT', nuc_one),
        'dilate': ('FLOAT_VECTOR', np.zeros((nuc_n, 3))), 'g0': ('FLOAT', nuc_one), 'g1': ('FLOAT', nuc_zero),
        'g2': ('FLOAT', nuc_zero), 'col_ctx': ('FLOAT_COLOR', nuc_col), 'col_hi': ('FLOAT_COLOR', nuc_col),
        'emit_w': ('FLOAT', nuc_zero), 'glow_w': ('FLOAT', nuc_zero)}, col_main)
    md = nuc_obj.modifiers.new('Atoms', 'NODES')
    md.node_group = nuc_ng
    set_modifier_inputs(md, {'Material': chromo_mat, 'Camera': camera, 'Target': target, 'Slab': target,
                             'Cut': ctl_cut, 'Look': ctl_look, 'Path Control': ctl_cut, 'Cut Enable': 0.0})
    nuc_obj.parent = lig_obj

    # ------------------------------------------------------------------ choreography
    SC.keys(ctl_strain, 'location', [(1, 1.0), (FOLD[0], 1.0), (FOLD[1], 0.0), (FRAMES, 0.0)], 1)
    SC.keys(ctl_look, 'location', [(1, 0.0), (MATURE[0], 0.0), (MATURE[1], 1.0), (FRAMES, 1.0)], 0)
    SC.keys(ctl_look, 'location', [(1, 0.0), (MATURE[0] + 8, 0.0), (MATURE[1], 1.0), (FRAMES, 1.0)], 1)

    glow = bpy.data.objects.new(PREFIX + 'Glow', bpy.data.lights.new(PREFIX + 'Glow', 'POINT'))
    glow.data.color, glow.data.shadow_soft_size = color.lin(GLOW_RGB), 6.0
    glow.location = chromo_centre
    col_rig.objects.link(glow)
    SC.keys(glow.data, 'energy', [(1, 0.0), (MATURE[0] + 8, 0.0), (MATURE[1], GLOW_LIGHT[0]),
                                  (FRAMES, GLOW_LIGHT[0])])

    # ------------------------------------------------------------------ world, lights, render settings
    world, _, _ = look.gradient_world(PREFIX + 'World', BACKDROP_TOP, BACKDROP_BOTTOM, AMBIENT_RGB, AMBIENT_STRENGTH)
    scene.world = world
    SC.sun(PREFIX + 'Key', KEY_DIR, KEY_STRENGTH, 28, col_rig, distance=3 * fit)
    SC.sun(PREFIX + 'Rim', RIM_DIR, RIM_STRENGTH, 18, col_rig, distance=3 * fit)
    SC.cycles_settings(scene, RES, FRAMES, FPS, samples=SAMPLES)
    look.bloom(scene, PREFIX + 'Bloom', **BLOOM)
    scene.frame_set(1)
    SC.save_scene(scene, BLEND_PATH)

    # ------------------------------------------------------------------ labels
    anchors = {'receptor': receptor['xyz'].mean(0), 'chromo': chromo_centre,
               'linker': 0.5 * (rca[min(rca)] + rca[max(rca)]), 'ligand': lig_centre}
    spec = {'ink': INK, 'halo': HALO, 'shot_ink': [(1, 'light')],          # the picture is dark from frame 1 to the end
            'captions': list(CAPTIONS),
            'tags': [(16, FOLD[0], TAG_PROPOSED), (FOLD[0], FRAMES, TAG_EXPERIMENTAL)],
            'times': list(TIMES),
            'pointers': [(40, DARK[1], 'receptor', 'cp-monobody', PTR_RECEPTOR),
                         (60, DARK[1], 'linker', 'cp linker', PTR_LINKER),
                         (DOCK[0] + 20, DOCK[1], 'ligand', 'H-Ras', PTR_LIGAND),
                         (MATURE[0] + 20, FRAMES, 'chromo', 'Chromophore', PTR_CHROMO)]}
    label_result = labels.label_pass(SCENE_NAME + '_Labels', PREFIX + 'L_', spec, path, anchors, RES, FRAMES,
                                     FPS, LABEL_BLEND)
    SC.show(scene)

    # ------------------------------------------------------------------ checks
    disp = np.stack([D.displacement(motion, X, f) for f in range(0, FRAMES, 12)])
    rmsf = np.sqrt(((disp - disp.mean(0)) ** 2).sum(2).mean(0))
    back = np.isin(sensor['name'], ['N', 'CA', 'C', 'O'])
    P = X + disp
    # Normal modes keep bond lengths only to first order, so report the distribution, not just the worst bond:
    # a handful of flexible loop residues dominate the maximum (docs/motion.md quotes p99 for the same reason).
    worst_bond = np.abs(np.linalg.norm(P[:, sensor_edges[:, 0]] - P[:, sensor_edges[:, 1]], axis=2)
                        - np.linalg.norm(X[sensor_edges[:, 0]] - X[sensor_edges[:, 1]], axis=1)).max(0)
    thermal_strain = {'median_A': round(float(np.median(worst_bond)), 3),
                      'p99_A': round(float(np.percentile(worst_bond, 99)), 3),
                      'max_A': round(float(worst_bond.max()), 3),
                      'bonds_over_0.2A': int((worst_bond > 0.2).sum()), 'bonds': len(sensor_edges)}
    step = float(np.median(np.linalg.norm(D.displacement(motion, X, 1) - D.displacement(motion, X, 0), axis=1)))

    def window_motion(a, b):
        """Backbone RMSF, median per-frame atom step and bond strain (p99, max) over frames a..b (1-based)."""
        fr = range(a - 1, b)
        d = np.stack([D.displacement(motion, X, f) for f in fr])
        r = np.sqrt(((d - d.mean(0)) ** 2).sum(2).mean(0))
        st = np.median(np.linalg.norm(np.diff(d[::1], axis=0), axis=2))
        Pw = X + d
        wb = np.abs(np.linalg.norm(Pw[:, sensor_edges[:, 0]] - Pw[:, sensor_edges[:, 1]], axis=2)
                    - np.linalg.norm(X[sensor_edges[:, 0]] - X[sensor_edges[:, 1]], axis=1)).max(0)
        return {'gain': round(float(disorder[a - 1:b].mean()), 2), 'rmsf_backbone_A': round(float(np.median(r[back])), 2),
                'step_A': round(float(st), 3), 'bond_strain_p99_A': round(float(np.percentile(wb, 99)), 3),
                'bond_strain_max_A': round(float(wb.max()), 3), 'bonds_over_0.2A': int((wb > 0.2).sum())}
    apo_holo = {'apo': window_motion(*DARK), 'holo': window_motion(*HOLD)}

    # Does the ligand stay clear of the sensor as both move? Measured where it matters: once it is seated.
    def gap_at(f):
        rot = np.array(lig_quat[f - 1].to_matrix())
        lig_f = (ligand['xyz'] - lig_centre) @ rot.T + lig_loc[f - 1]
        strain_f = strain * float(np.interp(f, [FOLD[0], FOLD[1]], [1.0, 0.0]))
        sens_f = X + strain_f + D.displacement(motion, X, f - 1)
        return float(np.linalg.norm(lig_f[:, None] - sens_f[None], axis=2).min())
    # Steering must not make the ligand lurch: check its per-frame step, once docked and over the whole film.
    steps = np.linalg.norm(np.diff(lig_loc, axis=0), axis=1)
    lig_step = {'median_A': round(float(np.median(steps)), 3),
                'max_A': round(float(steps.max()), 3),            # during the free approach, as expected
                'max_after_docking_A': round(float(steps[DOCK_LANDS:].max()), 3),
                'max_change_after_docking_A': round(float(np.abs(np.diff(steps[DOCK_LANDS:])).max()), 3)}

    # Sweep the film, not a few chosen frames: a clash lasting a few frames is still a clash.
    swept = {f: gap_at(f) for f in range(DOCK[0], FRAMES + 1)}
    worst_f = min(swept, key=swept.get)
    gaps = {'worst_A': round(swept[worst_f], 2), 'worst_frame': worst_f,
            'at_landing_A': round(gap_at(DOCK_LANDS), 2), 'at_end_A': round(gap_at(FRAMES), 2),
            'deposited_contact_A': round(float(np.linalg.norm(
                ligand['xyz'][:, None] - X[is_receptor][None], axis=2).min()), 2)}

    return {
        'blender': bpy.app.version_string, 'scene': scene.name, 'frames': FRAMES, 'fps': FPS,
        'structures': {Ch.COMPLEX_PDB: {'method': St.method(cx_lines),
                                        'resolution_A': St.item(cx_lines, '_refine.ls_d_res_high'),
                                        'receptor_atoms': n_rec, 'ligand_atoms': len(ligand['name']),
                                        'nucleotide_atoms': nuc_n},
                       Ch.BARREL_PDB: {'method': St.method(bar_lines), 'atoms': n_bar,
                                       'chromophore_atoms': int(chromo_mask.sum())}},
        'design': facts,
        'placement': {**place, 'insertion_loop': [loop_lo, loop_hi], 'cut_between': [cut_a, cut_b],
                      'linker_spans_A': link_report},
        'dark_state': {'target_receptor_rmsd_A': STRAIN['rmsd'],
                       'receptor_rmsd_A': round(float(np.sqrt((strain[is_receptor] ** 2).sum(1).mean())), 2),
                       'barrel_rmsd_A': round(float(np.sqrt((strain[~is_receptor] ** 2).sum(1).mean())), 2),
                       'max_atom_move_A': round(float(np.linalg.norm(strain, axis=1).max()), 1),
                       'bond_strain_before_relax_A': round(Ch.max_bond_strain(X, raw, sensor_edges), 3),
                       'bond_strain_A': round(Ch.max_bond_strain(X, strain, sensor_edges), 3),
                       'network_eigenvalues': [round(float(v), 4) for v in eigvals[:4]]},
        'cartoon': {'sensor_vertices': len(verts), 'sensor_segments': len(segs),
                    'ligand_vertices': len(lv2), 'ligand_segments': len(lig_segs), 'linker_vertices': len(lv)},
        'ligand_motion': {'hydrodynamic_radius_A': round(float(r_h), 1),
                          'D_t_A2_per_ns': round(float(D_t), 3), 'D_r_rad2_per_ns': round(float(D_r), 5),
                          'approach_A': APPROACH_A, 'docked_frame': DOCK_LANDS,
                          'min_gap_to_sensor_A': gaps, 'step_A': lig_step},
        'motion': {**motion['report'],
                   'clock_ns_per_s': CLOCK_NS, 'exposure_frames': EXPOSURE,
                   'rmsf_backbone_A': round(float(np.median(rmsf[back])), 2),
                   'rmsf_side_chain_A': round(float(np.median(rmsf[~back])), 2),
                   'thermal_bond_strain': thermal_strain, 'step_A': round(step, 3),
                   'apo_disorder': APO_DISORDER, 'apo_vs_holo': apo_holo},
        'camera': {'radius_A': round(radius, 1), 'fit_distance_A': round(fit, 1)},
        'blend': str(BLEND_PATH), 'labels': label_result,
    }


RESULT = build()
