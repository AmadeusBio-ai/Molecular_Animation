"""ATOM: building a TEM-1 switch. A 32 s one-shot of the T1 construct (brief.md).

Story, in one line: Mb27 alone -> cut at G71 -> joined by the 18-residue cp linker -> inserted into TEM-1 at
Ambler 197 -> MLKL drifts in and binds -> a beta-lactam is cleaved at S70 and glows.

Evidence, per beat. The film carries no on-screen evidence tags (the director's call, 2026-12-22, recorded
in brief.md), so this list and `record.md` are where the evidence levels are stated:
  experimental   the three folds and the Mb27-MLKL binding pose (PDB 7JW7, 2.63 A), TEM-1 and its catalytic
                 tetrad (PDB 1BTL, 1.8 A), and the substrate's pose at S70 (PDB 1FQG, 1.7 A). MLKL rides on
                 the monobody's own transform, so the deposited interface is never deformed.
  computational  where the cassette sits in TEM-1. No structure of this chimera exists; the placement comes
                 from the requester's Boltz-2 model (mean pLDDT 97 for TEM-1, 74.8 for the cassette, 47.2 for
                 the cp linker, which is why the linker is drawn as a loose arc and not as that path).
  illustrative   the cut, the linker and the insertion - a change of DNA sequence drawn as a move, not a
                 physical event - the reconstructed intact substrate, the cleavage, the glow, and all thermal
                 motion (docs/motion.md).

Run:  python pipeline.py build atom        or, in Blender through MCP:
    import runpy; runpy.run_path(r'<repo>/projects/atom/atom.py', run_name='__main__')['RESULT']
"""
import math
import sys
from pathlib import Path

import bpy
import numpy as np
from mathutils import Matrix, Quaternion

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
FPS, FRAMES, RES = 24, 768, (1920, 1080)          # 32 s, a narrative one-shot (not a loop)
SAMPLES = 128

# --- storyboard: beats in frames (editorial time, not molecular time)
MONO = (1, 96)                  # 0-4 s    Mb27 alone, turning; its loops named
CUT = (97, 216)                 # 4-9 s    the cut at G71: the chain opens
LINK = (217, 336)               # 9-14 s   the cp linker joins the original termini
INSERT = (337, 480)             # 14-20 s  the cassette is carried into TEM-1 at 197
BIND = (481, 624)               # 20-26 s  MLKL drifts in and binds
CLEAVE = (625, 768)             # 26-32 s  the push-in: a beta-lactam is cut open at S70

CUT_OPENS = (CUT[0] + 14, CUT[1] - 22)        # the two new ends draw apart
LINK_GROWS = (LINK[0] + 14, LINK[1] - 30)     # the linker is drawn in, from residue 98 toward residue 10
TEM_FADES = (INSERT[0] - 30, INSERT[0] + 42)  # TEM-1 comes up out of the dark as the camera pulls back
TRAVELS = (INSERT[0] + 20, INSERT[1] - 30)    # the cassette crosses into the 197 loop; the cut closes with it
MLKL_LANDS = BIND[1] - 20                     # seated a few frames before the beat ends
SITE_SHOWS = (CLEAVE[0] - 18, CLEAVE[0] + 42)  # the catalytic side chains and the substrate appear
SUB_LANDS = CLEAVE[0] + 66                    # the substrate reaches S70
CLEAVES = (CLEAVE[0] + 96, CLEAVE[0] + 122)   # the ring opens; the glow rises with it
GLOW_LIGHT = (1.2e5, 'energy at full brightness, W')

# Camera keys: (frame, aim, distance, azimuth deg, elevation deg, lens mm). Distance in A, or ('fit', k).
# Aims: 'bench' (the monobody on its own), 'stage' (the whole chimera), 'site' (the active site).
# The first three beats are a close, turning look at one 40 A domain; the camera then pulls back far enough
# to hold TEM-1 and MLKL together, and finally dives into the active site for the payoff.
CAMERA = [
    (1, 'bench', 74, -42, 14, 55),
    (CUT[1], 'bench', 80, 6, 16, 55),
    (LINK[1], 'bench', 88, 44, 12, 55),
    (INSERT[1], 'stage', ('fit', 1.02), 74, 8, 48),
    (BIND[1], 'stage', ('fit', 0.90), 100, 5, 48),
    (CLEAVE[0] + 60, 'stage', ('fit', 0.62), 114, 3, 48),
    (FRAMES, 'site', 30, 132, 7, 60),
]
APERTURE_RATIO = 0.009          # shallow, but both domains stay sharp together
STAGE_TILT_DEG = 32             # the TEM-1-to-MLKL axis runs diagonally across a 16:9 frame

# --- look (sRGB 0-255). Carried over from the delivered ATOM film: a dark field, so the film's one
# brightness change (the cut product lighting up) is the only bright thing in it.
BACKDROP_TOP, BACKDROP_BOTTOM = (26, 31, 40), (11, 13, 18)
AMBIENT_RGB, AMBIENT_STRENGTH = (72, 86, 104), 0.25
MONO_RGB = ((31, 86, 124), (104, 164, 204))       # Mb27: Prussian blue, lifted (#1F567C - #68A4CC)
TEM_RGB = ((214, 118, 38), (246, 176, 102))       # TEM-1 beta-lactamase: orange (#D67626 - #F6B066)
LINKER_RGB = ((186, 72, 62), (224, 116, 102))     # the cp linker: red, as in the papers' figures
MLKL_RGB = ((30, 122, 116), (111, 198, 190))      # MLKL: teal (#1E7A74 - #6FC6BE)
SUB_RGB = ((78, 122, 82), (125, 158, 128))        # the substrate: dull green, unlit (#4E7A52 - #7D9E80)
GLOW_RGB = (92, 212, 106)                         # the cut product's light (#5CD46A): one hue, two states
CATALYTIC_RGB = ((240, 206, 150), (255, 236, 205))  # S70, K73, S130, E166, picked out of the orange ribbon
BALL_SCALE, STICK_RADIUS = 0.26, 0.13
CAT_BALL, CAT_STICK = 0.20, 0.11
LINKER_RADIUS = 0.75
LINKER_BULGE = 0.30             # clears the monobody by ~4.8 A; the arc's contour is reported in RESULT
KEY_DIR, KEY_STRENGTH, RIM_DIR, RIM_STRENGTH = (-0.55, -0.75, 0.9), 4.2, (0.6, 1.0, 0.5), 2.4
BLOOM = {'threshold': 1.0, 'strength': 0.5, 'size': 0.6}

# --- the construction (illustrative: a change of DNA sequence, drawn as a move)
CUT_OPEN = {'amplitude': 7.0, 'decay': 9.0, 'outward': 0.35}   # how far, and how locally, the chain opens
BENCH_DIR = (0.10, -0.38, 1.00)   # where the monobody waits before it is inserted, in stage coordinates
BENCH_A = 58.0
BENCH_SPIN_DEG = 36.0             # it is presented turned, and rights itself as it goes in
TRAVEL_BOW = (0.0, -0.45, 0.25)   # the path bows out, so the cassette does not cross the body of TEM-1
TRAVEL_BOW_A = 14.0

# --- thermal motion (docs/motion.md; illustrative, from measured rates). 1 s of film = CLOCK_NS ns.
CLOCK_NS, EXPOSURE = 1.0, 2.0
MOTION = {'rmsf': 0.8, 'tau': 50.0, 'cutoff': 15.0, 'modes': 20, 'chi_sd': (8.0, 18.0), 'chi_tau': (1.5, 0.3)}
# The epitope loops carry extra amplitude until MLKL seats, then ease to the amplitude of the rest of the
# fold: they stop standing out but still breathe with everything else. This is the mechanism's visual
# argument - the loops quieten because the target holds them - and it is illustrative (record.md says so).
APO_DISORDER = {'gain': 1.8, 'settle_from': MLKL_LANDS, 'settled': BIND[1] + 48}
APO_MODES, APO_FALLOFF = 8, 2.0
# tether_t (A) and tether_r (rad): the RMS wander a free body is held within, so it stays in the composition.
MLKL_MOTION = {'tether_t': 7.0, 'tether_r': 0.26, 'bound_fraction': 0.12, 'exposure_frames': 16.0,
               'min_gap': 2.26,         # A: the deposited complex's own closest contact, kept as a floor
               'margin': 0.45,          # A: aimed past the floor, since smoothing returns some of the push
               'smooth_frames': 7,      # triangle window on the steering correction, so velocity stays smooth
               'check_within': 13.0,    # A: atoms near enough at the deposited pose to ever meet
               'iterations': 10, 'refine_rounds': 8}
MLKL_APPROACH_A = 150.0         # how far out MLKL starts, along the binding direction: off frame
SUB_MOTION = {'tether_t': 2.2, 'tether_r': 0.5, 'exposure_frames': 10.0, 'bound_fraction': 0.10}
SUB_APPROACH_A = 26.0           # the substrate drifts in from just outside the cleft

# --- labels
# No header and no evidence tags: the director's call, 2026-12-22, and brief.md records it. One caption line
# per beat, no subtitle, so `labels.label_pass` gets an empty subtitle and draws nothing under the title.
# The evidence levels live in record.md alone, which is the only place that now carries them.
CAPTIONS = [
    (16, MONO[1], 'Mb27 — active MLKL monobody', ''),
    (CUT[0] + 12, CUT[1], 'Cut the monobody for circular permutation', ''),
    (LINK[0] + 12, LINK[1], 'Join the old ends', ''),
    (INSERT[0] + 20, INSERT[1], 'Insert the monobody into allosteric TEM-1', ''),
    (BIND[0] + 16, BIND[1], 'MLKL binding', ''),
    (CLEAVE[0] + 20, FRAMES, 'TEM-1 turns on', ''),
]
TIMES = [(16, CUT[0], f'1 s of film ≈ {CLOCK_NS:g} ns'),
         (BIND[0], FRAMES, f'1 s of film ≈ {CLOCK_NS:g} ns')]
PTR_LOOPS, PTR_CUT, PTR_LINKER = (250, 150), (-250, -140), (-250, 300)
PTR_MLKL, PTR_SITE = (250, 170), (-240, -160)
INK = {'dark': (30, 42, 52), 'light': (248, 250, 252)}
HALO = {'dark': (236, 240, 244), 'light': (8, 20, 28)}


# ----------------------------------------------------------------------------- small helpers

def track(frames, keys):
    """Per-frame values (1-based frames) from `keys` = [(frame, value), ...], smoothstep between consecutive
    keys and held outside them. The same array is baked onto the controller and used by the numpy checks, so
    what the scene does and what RESULT measures cannot drift apart."""
    f = np.arange(1, frames + 1, dtype=float)
    out = np.full(frames, float(keys[0][1]))
    for (f0, v0), (f1, v1) in zip(keys, keys[1:]):
        u = np.clip((f - f0) / max(f1 - f0, 1e-9), 0.0, 1.0)
        out = np.where(f >= f0, v0 + (v1 - v0) * u * u * (3 - 2 * u), out)
    return out


def bake(ctl, values, index=0):
    """Key a controller channel frame by frame, so it follows `values` exactly."""
    SC.keys(ctl, 'location', [(f + 1, float(v)) for f, v in enumerate(values)], index)
    SC.set_linear(ctl)


def stage_matrix(axis, roll_ref, tilt_deg=STAGE_TILT_DEG):
    """Assembly -> stage: `axis` tilted `tilt_deg` above the horizontal so the assembly runs diagonally across
    the frame, then spun about it to bring `roll_ref` toward the camera (-Y)."""
    want = np.array([math.cos(math.radians(tilt_deg)), 0.0, math.sin(math.radians(tilt_deg))])
    R1 = Ch._rotation_between(axis, want)
    v = R1 @ roll_ref
    v = v - want * (v @ want)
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
    """A round tube along `points`, with each vertex's path parameter `u` (0-1) and the centre-line point
    `axis` it sits on, so attributes can follow the two ends and the tube can be drawn in along its path."""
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
    u = np.concatenate([np.repeat(np.linspace(0.0, 1.0, len(path)), Ct.SIDES), [0.0, 1.0]])
    axis = np.vstack([np.repeat(path, Ct.SIDES, axis=0), path[:1], path[-1:]])
    assert len(u) == len(v) == len(axis), (len(u), len(v), len(axis))
    return v, f, u, axis


def fade_group(prefix, name='Fade'):
    """Store the 'alpha' attribute from Control.x, so a ribbon material with `alpha='alpha'` can be brought up
    out of the dark on one keyed channel."""
    ng, g, gin, gout = new_group(prefix + name, [('Control', 'NodeSocketObject', None)])
    x, _, _ = g.xyz(g.loc(gin.outputs['Control']))
    g.put(g.store(gin.outputs['Geometry'], 'alpha', x), gout.inputs['Geometry'])
    return ng


def grow_group(prefix, band=0.3, name='Grow'):
    """Draw a tube in along its own path: every vertex collapses onto its centre-line point ('axis') until
    Control.x has passed its path parameter ('u'), then opens out to full radius over `band`."""
    ng, g, gin, gout = new_group(prefix + name, [('Control', 'NodeSocketObject', None)])
    I = gin.outputs
    x, _, _ = g.xyz(g.loc(I['Control']))
    shown = g.smooth(g.math('SUBTRACT', g.math('MULTIPLY', x, 1.0 + band), g.attr('u')), 0.0, band)
    pos = g.node('GeometryNodeInputPosition').outputs['Position']
    offset = g.vec('SCALE', g.vec('SUBTRACT', g.attr('axis', 'FLOAT_VECTOR'), pos),
                   scale=g.math('SUBTRACT', 1.0, shown))
    g.put(g.node('GeometryNodeSetPosition', {'Geometry': I['Geometry'], 'Offset': offset}).outputs['Geometry'],
          gout.inputs['Geometry'])
    return ng


def ribbon_object(name, table, ss, per_atom, collection, material):
    """A cartoon ribbon with per-vertex attributes, built in the table's own frame."""
    verts, faces, attrs, segs = Ct.cartoon(table, ss, per_atom=per_atom)
    spec = {'col': attrs['col']}
    for key, value in attrs.items():
        if key != 'col':
            spec[key] = ('FLOAT_VECTOR', value)
    obj = mesh.surface_mesh(name, verts, faces, spec, collection)
    obj.data.materials.append(material)
    return obj, verts, segs


def add_motion(obj, dyn_group, order=0):
    md = obj.modifiers.new(f'Motion{order or ""}', 'NODES')
    md.node_group = dyn_group
    return md


def body_motion(seed, table, xyz, times, rate):
    """`dynamics.protein_motion` for one body, in its own local frame."""
    return D.protein_motion(np.random.default_rng(seed), xyz, table['resn'], table['resi'], table['name'],
                            table['chain'], times, rate * EXPOSURE, **MOTION)


def protein_dynamics(prefix, motion, collection, atoms=False):
    """Frame tables and the node group that draws one body's motion on a cartoon (normal modes). With
    `atoms`, a second group that also turns side chains, for a ball-and-stick mesh of the same body."""
    modes_tab, chi_tab, rows = mesh.dynamics_tables(prefix, motion, collection)
    n_modes = motion['q'].shape[1]
    meshes = groups.dynamics(prefix, modes_tab, rows, n_modes, None, name='DynamicsMesh')
    atom_group = (groups.dynamics(prefix, modes_tab, rows, n_modes, chi_tab, motion['topo']['residues'],
                                  name='DynamicsAtoms') if atoms else None)
    return meshes, atom_group


def steer_clear(local, quats, base_loc, obstacle, limits):
    """Keep a rigid body clear of a moving obstacle, as molanim.particles.keep_clear does for ions: push it
    away on each frame, then smooth the correction with a triangle window so its velocity stays continuous,
    and re-check until the smoothed track holds. Returns the corrected per-frame locations."""
    frames = len(base_loc)
    win = limits['smooth_frames']
    kern = np.concatenate([np.arange(1, win + 1), np.arange(win - 1, 0, -1)]).astype(float)
    kern /= kern.sum()
    pad = len(kern) // 2

    def smooth(v):
        return np.stack([np.convolve(np.pad(v[:, c], pad, mode='edge'), kern, mode='valid') for c in range(3)], 1)

    def push(loc, f):
        rot = np.array(quats[f].to_matrix())
        out = loc.copy()
        for _ in range(limits['iterations']):
            d = np.linalg.norm((local @ rot.T + out)[:, None] - obstacle[f][None], axis=2)
            i, j = np.unravel_index(np.argmin(d), d.shape)
            deficit = limits['min_gap'] + limits['margin'] - d[i, j]
            if deficit <= 0:
                break
            away = (local[i] @ rot.T + out) - obstacle[f][j]
            out = out + away / max(np.linalg.norm(away), 1e-9) * deficit
        return out

    loc = base_loc + smooth(np.stack([push(base_loc[f], f) - base_loc[f] for f in range(frames)]))
    for _ in range(limits['refine_rounds']):
        extra = np.stack([push(loc[f], f) - loc[f] for f in range(frames)])
        if not np.abs(extra).max() > 1e-6:
            break
        loc = loc + smooth(extra) * 1.5          # overshoot slightly: the next round sees what remains
    return loc


def key_rigid(obj, locations, quats):
    obj.rotation_mode = 'QUATERNION'
    for f in range(1, len(locations) + 1):
        obj.location = locations[f - 1]
        obj.rotation_quaternion = quats[f - 1]
        obj.keyframe_insert('location', frame=f)
        obj.keyframe_insert('rotation_quaternion', frame=f)
    SC.set_linear(obj)


# ----------------------------------------------------------------------------- the shot

def build():
    scene = SC.reset_scene(SCENE_NAME, PREFIX)
    col_main, col_rig = SC.collection(scene, PREFIX + 'Main'), SC.collection(scene, PREFIX + 'Rig')
    rng = np.random.default_rng(1)

    # ------------------------------------------------------------------ structures, as deposited
    cx, cx_lines = St.read_mmcif(PDB / f'{Ch.MB_PDB}.cif')
    cx = St.first_conformer(St.select(cx, cx['model'] == cx['model'].min()))
    mb = St.select(cx, cx['chain'] == Ch.MB_CHAIN)
    mlkl = St.select(cx, cx['chain'] == Ch.MLKL_CHAIN)
    hx, hx_lines = St.read_mmcif(PDB / f'{Ch.TEM_PDB}.cif')
    host_all = St.first_conformer(St.select(hx, (hx['model'] == hx['model'].min())
                                            & (hx['chain'] == Ch.TEM_CHAIN)))
    ax, ax_lines = St.read_mmcif(PDB / f'{Ch.ACYL_PDB}.cif')
    acyl = St.first_conformer(St.select(ax, ax['model'] == ax['model'].min()))
    model = Ch.read_pdb(HERE / Ch.MODEL_PDB)

    # ------------------------------------------------------------------ the design, read off the coordinates
    facts = Ch.design_facts(mb, mlkl['xyz'])
    cassette = Ch.cassette_map(model, mb)
    # The map is made on the whole host: E197's slot in the model is the first junction glycine, which is
    # what makes the two numberings line up. Only then is 197 dropped, because Guo's rule deletes it.
    tem_of = Ch.tem_map(model, host_all, cassette['cassette_model'])
    model_res = Ch.sequence(model)[0]
    cas_lo, cas_hi = cassette['cassette_model']
    confidence = {'tem1': Ch.model_confidence(model, [r for r in model_res if not cas_lo <= r <= cas_hi]),
                  'cassette': Ch.model_confidence(model, [r for r in model_res if cas_lo <= r <= cas_hi]),
                  'cp_linker': Ch.model_confidence(model, range(cassette['between_model'][0],
                                                                cassette['between_model'][1] + 1))}

    # ------------------------------------------------------------------ placement: the model's only job
    mca, bca, hca = Ch.ca_map(model), Ch.ca_map(mb), Ch.ca_map(host_all)
    T_mb, rmsd_mb = Ch.fit([bca[a] for a, _ in cassette['pairs']], [mca[b] for _, b in cassette['pairs']])
    host_res = sorted(r for r in hca if r in tem_of)
    T_tem, rmsd_tem = Ch.fit([hca[r] for r in host_res], [mca[tem_of[r]] for r in host_res])
    fca = Ch.ca_map(St.select(acyl, acyl['resn'] != Ch.SUBSTRATE))
    lig_res = sorted(set(fca) & set(hca))
    T_lig, rmsd_lig = Ch.fit([fca[r] for r in lig_res], [hca[r] for r in lig_res])

    mb = {**mb, 'xyz': St.transform(mb['xyz'], T_mb)}
    mlkl = {**mlkl, 'xyz': St.transform(mlkl['xyz'], T_mb)}           # carried across by the same fit
    host = St.select(host_all, host_all['resi'] != Ch.INSERTION_RESIDUE)   # Guo's rule deletes E197
    host = {**host, 'xyz': St.transform(host['xyz'], T_tem)}
    pnm = St.select(acyl, acyl['resn'] == Ch.SUBSTRATE)
    core = St.select(pnm, ~np.isin(pnm['name'], Ch.BENZYL))
    core = {**core, 'xyz': St.transform(St.transform(core['xyz'], T_lig), T_tem)}

    # ------------------------------------------------------------------ stage: the assembly across the frame
    hca, bca = Ch.ca_map(host), Ch.ca_map(mb)
    site = host['xyz'][(host['resi'] == Ch.NUCLEOPHILE) & (host['name'] == 'OG')][0]
    tem_centre, mb_centre, mlkl_centre = host['xyz'].mean(0), mb['xyz'].mean(0), mlkl['xyz'].mean(0)
    assembly = np.vstack([host['xyz'], mb['xyz'], mlkl['xyz']])
    centre = assembly.mean(0)
    R_stage = stage_matrix(mlkl_centre - tem_centre, site - centre)
    Tm = np.eye(4)
    Tm[:3, :3], Tm[:3, 3] = R_stage, -R_stage @ centre
    mb = {**mb, 'xyz': St.transform(mb['xyz'], Tm)}
    mlkl = {**mlkl, 'xyz': St.transform(mlkl['xyz'], Tm)}
    host = {**host, 'xyz': St.transform(host['xyz'], Tm)}
    core = {**core, 'xyz': St.transform(core['xyz'], Tm)}
    hca, bca = Ch.ca_map(host), Ch.ca_map(mb)
    site = host['xyz'][(host['resi'] == Ch.NUCLEOPHILE) & (host['name'] == 'OG')][0]
    tem_centre, mb_centre, mlkl_centre = host['xyz'].mean(0), mb['xyz'].mean(0), mlkl['xyz'].mean(0)

    # ------------------------------------------------------------------ local frames (each body is an object)
    mb_local = mb['xyz'] - mb_centre
    tem_local = host['xyz'] - tem_centre
    mlkl_local = mlkl['xyz'] - mlkl_centre

    # ------------------------------------------------------------------ motion
    times, rate = D.clock(FRAMES, CLOCK_NS / FPS)
    # The epitope loops' extra amplitude is carried as extra mode columns on the monobody's own motion: the
    # same shapes, masked to the loops, with amplitudes that ease to zero once MLKL is seated. One group
    # draws both, so no atom is moved twice.
    loops = sorted(sum((list(v) for v in Ch.EPITOPE.values()), []))
    base = body_motion(7, mb, mb_local, times, rate)
    weight = Ch.loop_weights(mb['resi'], loops, APO_FALLOFF)
    envelope = Ch.disorder_envelope(FRAMES, **APO_DISORDER)
    motion_mb = {**base,
                 'shapes': np.concatenate([base['shapes'], base['shapes'][:, :, :APO_MODES]
                                           * weight[:, None, None]], axis=2),
                 'q': np.hstack([base['q'], base['q'][:, :APO_MODES] * envelope[:, None]])}
    motion_tem = body_motion(13, host, tem_local, times, rate)
    motion_mlkl = body_motion(29, mlkl, mlkl_local, times, rate)
    dyn_mb_mesh, _ = protein_dynamics(PREFIX + 'Mb', motion_mb, col_rig)
    dyn_tem_mesh, dyn_tem_atoms = protein_dynamics(PREFIX + 'Tem', motion_tem, col_rig, atoms=True)
    dyn_mlkl_mesh, _ = protein_dynamics(PREFIX + 'Mlkl', motion_mlkl, col_rig)

    # ------------------------------------------------------------------ controllers and camera
    camera = bpy.data.objects.new(PREFIX + 'Camera', bpy.data.cameras.new(PREFIX + 'Camera'))
    col_rig.objects.link(camera)
    scene.camera = camera
    aim = SC.empty(PREFIX + 'Aim', col_rig)
    target = SC.empty(PREFIX + 'Target', col_rig, site)
    ctl_cut = SC.empty(PREFIX + 'Ctl_Cut', col_rig)         # y: how far the chain is opened at G71
    ctl_grow = SC.empty(PREFIX + 'Ctl_Grow', col_rig)       # x: how much of the cp linker is drawn
    ctl_fade = SC.empty(PREFIX + 'Ctl_Fade', col_rig)       # x: TEM-1's opacity
    ctl_site = SC.empty(PREFIX + 'Ctl_Site', col_rig)       # x: active site revealed, y: the product's glow
    ctl_morph = SC.empty(PREFIX + 'Ctl_Morph', col_rig)     # y: intact -> cleaved
    ctl_none = SC.empty(PREFIX + 'Ctl_None', col_rig)       # held at zero: cuts this film does not use

    bench_dir = Ch._unit(BENCH_DIR)
    bench_loc = mb_centre + bench_dir * BENCH_A
    R_bench = Ch._axis_rotation(Ch._unit(np.cross(bench_dir, [1.0, 0.0, 0.0])), math.radians(BENCH_SPIN_DEG))

    wide = np.vstack([host['xyz'], mb['xyz'], mlkl['xyz']])
    radius = float(np.percentile(np.linalg.norm(wide, axis=1), 98))
    fit_d = radius / math.tan(math.atan(0.5 * 36.0 * RES[1] / RES[0] / 48.0)) * 1.15

    def dist(v):
        return fit_d if v == 'fit' else fit_d * v[1] if isinstance(v, tuple) else float(v)
    points = {'bench': bench_loc, 'stage': np.zeros(3), 'site': site}
    path = TL.camera_path([(f, a, dist(d), az, el, lens) for f, a, d, az, el, lens in CAMERA], points, FRAMES)
    rig.bake_camera(camera, aim, path, APERTURE_RATIO, clip=(0.5, 20 * fit_d))

    # ------------------------------------------------------------------ TEM-1: the stage anchor
    tem_ss = Ct.secondary_structure(hx_lines, host)
    tem_col = color.shade(rng, TEM_RGB, len(host['name']), 0.18, 1.0)
    tem_mat = look.ribbon_material(PREFIX + 'TemMat', alpha='alpha')
    tem_obj, tem_verts, tem_segs = ribbon_object(
        PREFIX + 'Tem1', {**host, 'xyz': tem_local}, tem_ss,
        {'col': tem_col, **{f'm{k}': motion_tem['shapes'][:, :, k] for k in range(motion_tem['q'].shape[1])}},
        col_main, tem_mat)
    tem_obj.location = tem_centre
    md = tem_obj.modifiers.new('Fade', 'NODES')
    md.node_group = fade_group(PREFIX)
    set_modifier_inputs(md, {'Control': ctl_fade})
    add_motion(tem_obj, dyn_tem_mesh)

    # ------------------------------------------------------------------ the monobody: cut, linked, inserted
    mb_ss = Ct.secondary_structure(cx_lines, mb)                       # from the deposited annotation first
    mb_chains = np.where(mb['resi'] <= Ch.CUT_AFTER, 'a', 'b')         # then split, so the ribbon breaks at G71
    mb_table = {**mb, 'xyz': mb_local, 'chain': mb_chains}
    cut_off = Ch.cut_offsets(mb['resi'], mb_local, Ch.CUT_AFTER, np.zeros(3), **CUT_OPEN)
    mb_col = color.shade(rng, MONO_RGB, len(mb['name']), 0.18, 1.0)
    mb_mat = look.ribbon_material(PREFIX + 'MonoMat')
    n_mb_modes = motion_mb['q'].shape[1]
    mb_obj, mb_verts, mb_segs = ribbon_object(
        PREFIX + 'Monobody', mb_table, mb_ss,
        {'col': mb_col, 'dilate': cut_off,
         **{f'm{k}': motion_mb['shapes'][:, :, k] for k in range(n_mb_modes)}},
        col_main, mb_mat)
    offset_ng = groups.offset_by(PREFIX, 'dilate')
    md = mb_obj.modifiers.new('Cut', 'NODES')
    md.node_group = offset_ng
    set_modifier_inputs(md, {'Control': ctl_cut})
    add_motion(mb_obj, dyn_mb_mesh)

    # The cp linker joins the original termini (residues 10 and 98) and rides with the cassette ever after.
    arc, _ = Ch.linker_arc(bca[Ch.MB_RANGE[1]] - mb_centre, bca[Ch.MB_RANGE[0]] - mb_centre,
                           np.zeros(3), bulge=LINKER_BULGE)
    lv, lf, lu, laxis = tube_mesh(arc, LINKER_RADIUS)
    link_obj = mesh.surface_mesh(PREFIX + 'CpLinker', lv, lf, {
        'col': np.tile(np.array(color.lin(LINKER_RGB[0])), (len(lv), 1)),
        'u': ('FLOAT', lu), 'axis': ('FLOAT_VECTOR', laxis)}, col_main)
    link_obj.data.materials.append(look.ribbon_material(PREFIX + 'LinkerMat'))
    md = link_obj.modifiers.new('Grow', 'NODES')
    md.node_group = grow_group(PREFIX)
    set_modifier_inputs(md, {'Control': ctl_grow})
    link_obj.parent = mb_obj

    # Its rigid journey: it waits on the bench, turned, then rights itself into the 197 loop along a bowed path.
    travel = track(FRAMES, [(1, 0.0), (TRAVELS[0], 0.0), (TRAVELS[1], 1.0), (FRAMES, 1.0)])
    bow = Ch._unit(np.array(TRAVEL_BOW)) * TRAVEL_BOW_A
    mb_loc = (bench_loc[None] * (1 - travel)[:, None] + mb_centre[None] * travel[:, None]
              + bow[None] * np.sin(np.pi * travel)[:, None])
    q_bench, q_home = Matrix(R_bench.tolist()).to_quaternion(), Quaternion((1.0, 0.0, 0.0, 0.0))
    mb_quat = [q_bench.slerp(q_home, float(u)) for u in travel]
    key_rigid(mb_obj, mb_loc, mb_quat)
    mb_rot = np.stack([np.array(q.to_matrix()) for q in mb_quat])

    # ------------------------------------------------------------------ MLKL: it travels, nothing else does
    cut_amount = track(FRAMES, [(1, 0.0), (CUT_OPENS[0], 0.0), (CUT_OPENS[1], 1.0),
                                (TRAVELS[0], 1.0), (TRAVELS[1], 0.0), (FRAMES, 0.0)])

    def mb_world(f):
        """Every monobody atom's world position on frame f (0-based), exactly as the scene builds it."""
        local = mb_local + cut_off * cut_amount[f] + D.displacement(motion_mb, mb_local, f)
        return local @ mb_rot[f].T + mb_loc[f]

    face = np.isin(mb['resi'], facts['epitope_measured'])
    ref_face = mb_local[face] @ mb_rot[-1].T + mb_loc[-1]
    bind_dir = Ch._unit(mlkl_centre - mb_centre)
    start = mlkl_centre + bind_dir * MLKL_APPROACH_A
    approach, progress = Ch.approach_track(start, mlkl_centre, FRAMES, MLKL_LANDS)
    _, semi = D.ellipsoid(mlkl_local)
    r_h = D.hydrodynamic_radius(mlkl_local)
    D_t, D_r_axes = D.perrin(semi, 310.0)
    D_r = float(np.mean(D_r_axes))
    shift, turn = D.rigid_brownian(np.random.default_rng(11), times, rate * MLKL_MOTION['exposure_frames'],
                                   D_t, D_r, MLKL_MOTION['tether_t'], MLKL_MOTION['tether_r'],
                                   shutter='triangle')
    damp = (1 - progress) + MLKL_MOTION['bound_fraction'] * progress

    contact = np.linalg.norm(mlkl['xyz'][:, None] - mb['xyz'][None], axis=2)
    near_mlkl = np.nonzero(contact.min(1) < MLKL_MOTION['check_within'])[0]
    near_mb = np.nonzero(contact.min(0) < MLKL_MOTION['check_within'])[0]
    local_mlkl = mlkl_local[near_mlkl]

    mb_frames, base_loc, mlkl_quat = [], np.zeros((FRAMES, 3)), []
    for f in range(FRAMES):
        moved = mb_world(f)
        mb_frames.append(moved[near_mb])
        R_ride, _t = St.kabsch(ref_face, moved[face])
        ride = R_ride @ (mlkl_centre - ref_face.mean(0)) + moved[face].mean(0)
        u = float(progress[f])
        base_loc[f] = (approach[f] + shift[f]) * (1 - u) + ride * u
        q_free = Matrix(D.rotation_matrix(turn[f] * damp[f]).tolist()).to_quaternion()
        mlkl_quat.append(q_free.slerp(Matrix(R_ride.tolist()).to_quaternion(), u))
    mlkl_loc = steer_clear(local_mlkl, mlkl_quat, base_loc, mb_frames, MLKL_MOTION)

    mlkl_ss = Ct.secondary_structure(cx_lines, mlkl)
    mlkl_col = color.shade(rng, MLKL_RGB, len(mlkl['name']), 0.18, 1.0)
    mlkl_obj, mlkl_verts, mlkl_segs = ribbon_object(
        PREFIX + 'Mlkl', {**mlkl, 'xyz': mlkl_local}, mlkl_ss,
        {'col': mlkl_col, **{f'm{k}': motion_mlkl['shapes'][:, :, k] for k in range(motion_mlkl['q'].shape[1])}},
        col_main, look.ribbon_material(PREFIX + 'MlklMat'))
    add_motion(mlkl_obj, dyn_mlkl_mesh)
    key_rigid(mlkl_obj, mlkl_loc, mlkl_quat)

    # ------------------------------------------------------------------ the active site, ball-and-stick
    cat_mask = np.isin(host['resi'], list(Ch.CATALYTIC.values()))
    cat_idx = np.nonzero(cat_mask)[0]
    cat = {k: v[cat_mask] for k, v in host.items()}
    cat_edges = St.bonds(cat, cat['xyz'])
    n_cat = len(cat['name'])
    cat_ng = groups.molecule(PREFIX, None, 0.0, CAT_BALL, CAT_STICK, thermal_group=dyn_tem_atoms,
                             name='Catalytic')
    atom_mat = look.attr_material(PREFIX + 'Atoms', roughness=0.38, specular=0.5, sheen=0.1)
    cat_colour = color.shade(rng, CATALYTIC_RGB, n_cat, 0.22, 1.0)
    cat_obj = mesh.points_mesh(PREFIX + 'Catalytic', cat['xyz'] - tem_centre, cat_edges, {
        'vdw': ('FLOAT', St.radii(cat['element'])), 'role': ('FLOAT', np.ones(n_cat)),
        'ball': ('FLOAT', np.ones(n_cat)), 'stick_w': ('FLOAT', np.ones(n_cat)),
        'dilate': ('FLOAT_VECTOR', np.zeros((n_cat, 3))),
        'g0': ('FLOAT', np.zeros(n_cat)), 'g1': ('FLOAT', np.ones(n_cat)), 'g2': ('FLOAT', np.zeros(n_cat)),
        'col_ctx': ('FLOAT_COLOR', cat_colour), 'col_hi': ('FLOAT_COLOR', cat_colour),
        'emit_w': ('FLOAT', np.zeros(n_cat)), 'glow_w': ('FLOAT', np.zeros(n_cat)),
        **mesh.dynamics_attrs(motion_tem, idx=cat_idx, turns=False)}, col_main)
    md = cat_obj.modifiers.new('Atoms', 'NODES')
    md.node_group = cat_ng
    set_modifier_inputs(md, {'Material': atom_mat, 'Camera': camera, 'Target': target, 'Slab': target,
                             'Cut': ctl_none, 'Look': ctl_site, 'Path Control': ctl_none, 'Cut Enable': 0.0})
    cat_obj.parent = tem_obj

    # The substrate: the deposited acyl-enzyme is the **after** state; the intact ring is reconstructed.
    core_edges = St.bonds(core, core['xyz'])
    intact, lactam = Ch.intact_lactam(core['name'], core['xyz'], core_edges, site)
    sub_centre = intact.mean(0)
    n_sub = len(core['name'])
    sub_colour = color.shade(rng, SUB_RGB, n_sub, 0.22, 1.0)
    sub_ng = groups.molecule(PREFIX, None, 0.0, BALL_SCALE, STICK_RADIUS, name='Substrate', space='RELATIVE')
    sub_obj = mesh.points_mesh(PREFIX + 'Substrate', intact - sub_centre, core_edges, {
        'vdw': ('FLOAT', St.radii(core['element'])), 'role': ('FLOAT', np.ones(n_sub)),
        'ball': ('FLOAT', np.ones(n_sub)), 'stick_w': ('FLOAT', np.ones(n_sub)),
        'dilate': ('FLOAT_VECTOR', core['xyz'] - intact),              # intact -> cleaved, on Path Control.y
        'g0': ('FLOAT', np.zeros(n_sub)), 'g1': ('FLOAT', np.ones(n_sub)), 'g2': ('FLOAT', np.zeros(n_sub)),
        'col_ctx': ('FLOAT_COLOR', sub_colour), 'col_hi': ('FLOAT_COLOR', sub_colour),
        'emit_w': ('FLOAT', 2.6 * np.ones(n_sub)), 'glow_w': ('FLOAT', np.zeros(n_sub))}, col_main)
    md = sub_obj.modifiers.new('Atoms', 'NODES')
    md.node_group = sub_ng
    set_modifier_inputs(md, {'Material': atom_mat, 'Camera': camera, 'Target': target, 'Slab': target,
                             'Cut': ctl_none, 'Look': ctl_site, 'Path Control': ctl_morph, 'Cut Enable': 0.0})

    sub_dir = Ch._unit(sub_centre - tem_centre)
    sub_track, sub_progress = Ch.approach_track(sub_centre + sub_dir * SUB_APPROACH_A, sub_centre,
                                                FRAMES, SUB_LANDS)
    _, sub_semi = D.ellipsoid(intact - sub_centre)
    sub_Dt, sub_Dr = D.perrin(sub_semi, 310.0)
    sub_shift, sub_turn = D.rigid_brownian(np.random.default_rng(23), times,
                                           rate * SUB_MOTION['exposure_frames'], float(sub_Dt),
                                           float(np.mean(sub_Dr)), SUB_MOTION['tether_t'],
                                           SUB_MOTION['tether_r'], shutter='triangle')
    sub_damp = (1 - sub_progress) + SUB_MOTION['bound_fraction'] * sub_progress
    sub_loc = sub_track + sub_shift * (1 - sub_progress)[:, None]
    sub_quat = [Matrix(D.rotation_matrix(sub_turn[f] * sub_damp[f]).tolist()).to_quaternion()
                for f in range(FRAMES)]
    key_rigid(sub_obj, sub_loc, sub_quat)

    # ------------------------------------------------------------------ choreography
    bake(ctl_cut, cut_amount, 1)
    bake(ctl_grow, track(FRAMES, [(1, 0.0), (LINK_GROWS[0], 0.0), (LINK_GROWS[1], 1.0), (FRAMES, 1.0)]), 0)
    bake(ctl_fade, track(FRAMES, [(1, 0.0), (TEM_FADES[0], 0.0), (TEM_FADES[1], 1.0), (FRAMES, 1.0)]), 0)
    bake(ctl_site, track(FRAMES, [(1, 0.0), (SITE_SHOWS[0], 0.0), (SITE_SHOWS[1], 1.0), (FRAMES, 1.0)]), 0)
    glow_track = track(FRAMES, [(1, 0.0), (CLEAVES[0] + 6, 0.0), (CLEAVES[1], 1.0), (FRAMES, 1.0)])
    bake(ctl_site, glow_track, 1)
    bake(ctl_morph, track(FRAMES, [(1, 0.0), (CLEAVES[0], 0.0), (CLEAVES[1], 1.0), (FRAMES, 1.0)]), 1)

    glow = bpy.data.objects.new(PREFIX + 'Glow', bpy.data.lights.new(PREFIX + 'Glow', 'POINT'))
    glow.data.color, glow.data.shadow_soft_size = color.lin(GLOW_RGB), 5.0
    glow.location = sub_centre
    col_rig.objects.link(glow)
    SC.keys(glow.data, 'energy', [(f + 1, float(v) * GLOW_LIGHT[0]) for f, v in enumerate(glow_track)])

    # ------------------------------------------------------------------ world, lights, render settings
    world, _, _ = look.gradient_world(PREFIX + 'World', BACKDROP_TOP, BACKDROP_BOTTOM, AMBIENT_RGB,
                                      AMBIENT_STRENGTH)
    scene.world = world
    SC.sun(PREFIX + 'Key', KEY_DIR, KEY_STRENGTH, 28, col_rig, distance=3 * fit_d)
    SC.sun(PREFIX + 'Rim', RIM_DIR, RIM_STRENGTH, 18, col_rig, distance=3 * fit_d)
    SC.cycles_settings(scene, RES, FRAMES, FPS, samples=SAMPLES)
    look.bloom(scene, PREFIX + 'Bloom', **BLOOM)
    scene.frame_set(1)
    SC.save_scene(scene, BLEND_PATH)

    # ------------------------------------------------------------------ labels
    cut_point = 0.5 * (bca[Ch.CUT_AFTER] + bca[Ch.CUT_AFTER + 1])
    anchors = {'loops': np.array([bca[r] for r in facts['epitope_measured']]).mean(0) - mb_centre + bench_loc,
               'cut': cut_point - mb_centre + bench_loc,
               'linker': arc[len(arc) // 2] + bench_loc,
               'mlkl': mlkl_centre, 'site': site}
    spec = {'ink': INK, 'halo': HALO, 'shot_ink': [(1, 'light')],
            'captions': list(CAPTIONS),
            'times': list(TIMES),
            'pointers': [(40, MONO[1], 'loops', 'BC · DE · FG loops', PTR_LOOPS),
                         (CUT[0] + 24, CUT[1], 'cut', 'G71', PTR_CUT),
                         (LINK[0] + 24, INSERT[0], 'linker', '18-residue cp linker', PTR_LINKER),
                         (BIND[0] + 30, BIND[1], 'mlkl', 'MLKL pseudokinase domain', PTR_MLKL),
                         (CLEAVE[0] + 54, FRAMES, 'site', 'Ser70', PTR_SITE)]}
    label_result = labels.label_pass(SCENE_NAME + '_Labels', PREFIX + 'L_', spec, path, anchors, RES, FRAMES,
                                     FPS, LABEL_BLEND)
    SC.show(scene)

    # ------------------------------------------------------------------ checks
    mb_edges = St.bonds(mb_table, mb_local)
    at_cut = np.array([{int(mb['resi'][a]), int(mb['resi'][b])} == {Ch.CUT_AFTER, Ch.CUT_AFTER + 1}
                       for a, b in mb_edges])
    back = np.isin(mb['name'], ['N', 'CA', 'C', 'O'])

    def window_motion(a, b):
        """Backbone RMSF of the epitope loops and of the rest of the fold over frames a..b (1-based)."""
        d = np.stack([D.displacement(motion_mb, mb_local, f) for f in range(a - 1, b)])
        r = np.sqrt(((d - d.mean(0)) ** 2).sum(2).mean(0))
        on = np.isin(mb['resi'], loops) & back
        return {'gain': round(float(envelope[a - 1:b].mean()), 2),
                'loops_rmsf_A': round(float(np.median(r[on])), 2),
                'fold_rmsf_A': round(float(np.median(r[~np.isin(mb['resi'], loops) & back])), 2)}

    def mlkl_gap(f):
        rot = np.array(mlkl_quat[f - 1].to_matrix())
        here = mlkl_local @ rot.T + mlkl_loc[f - 1]
        return float(np.linalg.norm(here[:, None] - mb_world(f - 1)[None], axis=2).min())

    swept = {f: mlkl_gap(f) for f in range(BIND[0], FRAMES + 1)}
    worst_f = min(swept, key=swept.get)
    steps = np.linalg.norm(np.diff(mlkl_loc, axis=0), axis=1)

    # Does the cassette cross the body of TEM-1 on its way in?
    travel_gap = min(float(np.linalg.norm(mb_world(f)[:, None] - (tem_local + tem_centre)[None], axis=2).min())
                     for f in range(TRAVELS[0] - 1, TRAVELS[1] + 1, 4))
    link_world = np.array([laxis @ mb_rot[f].T + mb_loc[f] for f in range(TRAVELS[1] - 1, FRAMES, 16)])
    thermal = np.stack([D.displacement(motion_mb, mb_local, f) for f in range(0, FRAMES, 12)])

    return {
        'blender': bpy.app.version_string, 'scene': scene.name, 'frames': FRAMES, 'fps': FPS,
        'structures': {
            Ch.MB_PDB: {'method': St.method(cx_lines), 'resolution_A': St.item(cx_lines, '_refine.ls_d_res_high'),
                        'monobody_atoms': len(mb['name']), 'mlkl_atoms': len(mlkl['name'])},
            Ch.TEM_PDB: {'method': St.method(hx_lines), 'resolution_A': St.item(hx_lines, '_refine.ls_d_res_high'),
                         'atoms': len(host['name']), 'residue_197': 'deleted (Guo rule)'},
            Ch.ACYL_PDB: {'method': St.method(ax_lines), 'resolution_A': St.item(ax_lines, '_refine.ls_d_res_high'),
                          'ligand': Ch.SUBSTRATE, 'core_atoms': n_sub, 'benzyl_removed': list(Ch.BENZYL)}},
        'design': facts,
        'chimera': {'cassette': {k: v for k, v in cassette.items() if k != 'pairs'},
                    'catalytic_in_model': {k: tem_of[v] for k, v in Ch.CATALYTIC.items()},
                    'insertion_residue_in_model': tem_of.get(Ch.INSERTION_RESIDUE),
                    'mean_plddt': confidence,
                    'fits_rmsd_A': {'mb27_onto_cassette': rmsd_mb, 'tem1_onto_model': rmsd_tem,
                                    'acyl_onto_tem1': rmsd_lig},
                    'insertion_to_nucleophile_A': round(float(np.linalg.norm(hca[196] - site)), 1)},
        'clearances_A': {
            'tem1_to_monobody': round(float(np.linalg.norm(host['xyz'][:, None] - mb['xyz'][None], axis=2).min()), 2),
            'tem1_to_mlkl': round(float(np.linalg.norm(host['xyz'][:, None] - mlkl['xyz'][None], axis=2).min()), 2),
            # Both were carried by the same rigid fit, so this must equal 7JW7's own closest contact.
            'monobody_to_mlkl': round(float(np.linalg.norm(
                mb['xyz'][:, None] - mlkl['xyz'][None], axis=2).min()), 2),
            'monobody_to_mlkl_deposited': round(float(np.linalg.norm(
                St.select(cx, cx['chain'] == Ch.MB_CHAIN)['xyz'][:, None]
                - St.select(cx, cx['chain'] == Ch.MLKL_CHAIN)['xyz'][None], axis=2).min()), 2),
            'cp_linker_to_tem1': round(float(np.linalg.norm(
                link_world.reshape(-1, 3)[:, None] - (tem_local + tem_centre)[None], axis=2).min()), 2),
            'cassette_travel_min': round(travel_gap, 2)},
        'cut': {'motif': facts['cut_sites']['G71']['motif'], 'gap_closed_A': round(float(np.linalg.norm(
            bca[Ch.CUT_AFTER] - bca[Ch.CUT_AFTER + 1])), 2),
            'gap_open_A': round(float(np.linalg.norm(
                (mb_local + cut_off)[(mb['resi'] == Ch.CUT_AFTER) & (mb['name'] == 'CA')][0]
                - (mb_local + cut_off)[(mb['resi'] == Ch.CUT_AFTER + 1) & (mb['name'] == 'CA')][0])), 2),
            'bond_strain_away_from_cut_A': round(Ch.max_bond_strain(mb_local, cut_off, mb_edges[~at_cut]), 2),
            'max_atom_move_A': round(float(np.linalg.norm(cut_off, axis=1).max()), 2)},
        'cp_linker': {'span_A': round(float(np.linalg.norm(arc[-1] - arc[0])), 1),
                      'contour_A': round(Ch.contour_length(arc), 1),
                      'residues_by_span_rule': facts['linker_residues_by_rule'],
                      'residues_used': Ch.CP_LINKER_RESIDUES,
                      'model_path_plddt': confidence['cp_linker']},
        'substrate': lactam,
        'cartoon': {'tem1_vertices': len(tem_verts), 'tem1_segments': len(tem_segs),
                    'monobody_vertices': len(mb_verts), 'monobody_segments': len(mb_segs),
                    'mlkl_vertices': len(mlkl_verts), 'mlkl_segments': len(mlkl_segs),
                    'linker_vertices': len(lv)},
        'mlkl_motion': {'hydrodynamic_radius_A': round(float(r_h), 1),
                        'D_t_A2_per_ns': round(float(D_t), 3), 'D_r_rad2_per_ns': round(float(D_r), 5),
                        'approach_A': MLKL_APPROACH_A, 'docked_frame': MLKL_LANDS,
                        'gap': {'worst_A': round(swept[worst_f], 2), 'worst_frame': worst_f,
                                'at_landing_A': round(mlkl_gap(MLKL_LANDS), 2),
                                'at_end_A': round(mlkl_gap(FRAMES), 2),
                                'floor_A': MLKL_MOTION['min_gap']},
                        'step_A': {'median': round(float(np.median(steps)), 3),
                                   'max': round(float(steps.max()), 3),
                                   'max_after_docking': round(float(steps[MLKL_LANDS:].max()), 3)}},
        'motion': {**motion_mb['report'], 'clock_ns_per_s': CLOCK_NS, 'exposure_frames': EXPOSURE,
                   'rmsf_backbone_A': round(float(np.median(np.sqrt(
                       ((thermal - thermal.mean(0)) ** 2).sum(2).mean(0))[back])), 2),
                   'apo_disorder': APO_DISORDER,
                   'epitope_loops': {'apo': window_motion(*MONO), 'holo': window_motion(CLEAVE[0], FRAMES)}},
        'camera': {'radius_A': round(radius, 1), 'fit_distance_A': round(fit_d, 1),
                   'bench_offset_A': BENCH_A},
        'blend': str(BLEND_PATH), 'labels': label_result,
    }


RESULT = build()
