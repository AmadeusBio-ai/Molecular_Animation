"""miRFP670nano3 and its biliverdin: an 8 s studio shot of one chain of PDB 7LSC (brief.md).

Story: the whole fold turns slowly (0-3 s); the camera moves in on the biliverdin chromophore (3-5 s) while the
cartoon in front of it fades; it holds on the chromophore and its Cys86 attachment with a slow orbit (5-8 s).

Look: the protein as a dark-red cartoon (deposited secondary structure); biliverdin as pink ball-and-stick; Cys86
(CA-CB-SG) in ball-and-stick, its carbons a lighter red, bonded to the biliverdin's CAC.

Evidence: coordinates, secondary structure and the Cys86 thioether bond are the deposited experimental model
(X-ray, 1.8 A). The thermal motion is illustrative but physical (docs/motion.md): elastic-network normal modes on
one clock, the biliverdin riding rigidly on Cys86. The fade and the camera are editorial.

Run:  python pipeline.py build mirfp670nano3        or, in Blender through MCP:
    import runpy; runpy.run_path(r'<repo>/projects/mirfp670nano3/mirfp670nano3.py', run_name='__main__')['RESULT']
"""
import math
import sys
from pathlib import Path

import bpy
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT), str(HERE)]
import molanim  # noqa: E402

molanim.reload()
import pocket as PK  # noqa: E402
from molanim import cartoon as Ct  # noqa: E402
from molanim import color  # noqa: E402
from molanim import dynamics as D  # noqa: E402
from molanim import structure as St  # noqa: E402
from molanim import timeline as TL  # noqa: E402
from molanim.blender import groups, labels, look, mesh, rig  # noqa: E402
from molanim.blender import scene as SC  # noqa: E402
from molanim.blender.nodes import new_group, set_modifier_inputs  # noqa: E402

NAME, SCENE_NAME, PREFIX = 'mirfp670nano3', 'Mirfp670nano3', 'MN_'
PDB_ID = '7LSC'
PDB = ROOT / 'assets' / 'pdb' / f'{PDB_ID}.cif'
BLEND_PATH = HERE / f'{NAME}.blend'
LABEL_BLEND = HERE / f'{NAME}-labels.blend'
FPS, FRAMES, RES = 24, 192, (1920, 1080)
SAMPLES = 128

# Structure: one chain (B: complete 1-147, no alt-locs; A carries a tag and an alt-loc at 51).
CHAIN, CYS = 'B', 86
CYS_ATOMS = ['CA', 'CB', 'SG']          # the attachment drawn in ball-and-stick; CA sits on the ribbon

# Timeline in frames (editorial time). 3 s = frame 72.
ZOOM = (72, 120)                        # camera moves from the whole chain to the biliverdin
FADE = (80, 112)                        # cartoon in front of the biliverdin fades
LABEL_IN = 122                          # labels for the chromophore appear once the camera arrives
LABEL_OUT = FRAMES + 12                 # labels fade out by their end frame: past the last frame, they stay to the end
# Camera keys: (frame, aim, distance, azimuth deg, elevation deg, lens mm). Aims: 'centre', 'focus' (biliverdin).
# Distance in A, or 'fit' / ('fit', k). Azimuth 0 looks along the pocket's most open direction (pocket.py).
CAMERA = [
    (1, 'centre', ('fit', 0.86), -34, 12, 50),
    (ZOOM[0], 'centre', ('fit', 0.80), -16, 9, 50),
    (ZOOM[1], 'focus', 34, -12, 6, 50),
    (FRAMES, 'focus', 31, 18, 8, 50),
]
APERTURE_RATIO = 0.008          # deep enough to keep the whole chromophore sharp

# Look (sRGB 0-255).
BACKDROP_TOP, BACKDROP_BOTTOM = (232, 234, 237), (206, 210, 216)
AMBIENT_RGB, AMBIENT_STRENGTH = (215, 218, 222), 0.45
PROTEIN_RED = ((104, 14, 22), (142, 26, 34))         # dark red, a gentle ramp along the sequence for depth
BV_PINK = ((238, 112, 168), (252, 156, 198))          # biliverdin: every atom pink
CYS_C = ((168, 44, 52), (196, 70, 76))                # Cys86 carbons: a lighter red than the ribbon
CYS_S = ((226, 186, 40), (246, 214, 90))
BALL_SCALE, STICK_RADIUS = 0.30, 0.17
# The fade: a camera-aimed funnel toward the biliverdin; ribbon inside it goes to MIN_ALPHA (Ctl_Fade.x 0 -> 1).
FADE_SHAPE = {'min_alpha': 0.10, 'funnel': 6.5, 'slope': 0.42, 'band': 2.5, 'back': 3.0}
# Thermal motion (docs/motion.md; illustrative, from measured rates, not simulated). 1 s of film = CLOCK_NS ns.
CLOCK_NS, EXPOSURE = 1.0, 2.0
MOTION = {'rmsf': 0.8, 'tau': 50.0, 'cutoff': 15.0, 'modes': 30, 'chi_sd': (8.0, 18.0), 'chi_tau': (1.5, 0.3)}
KEY_DIR, KEY_STRENGTH, RIM_DIR, RIM_STRENGTH = (-0.55, -0.75, 0.9), 3.6, (0.6, 1.0, 0.5), 1.8
BLOOM = {'threshold': 1.2, 'strength': 0.3, 'size': 0.55}

# Labels (a separate pass; deliver makes labelled and clean films).
TITLE = 'miRFP670nano3'
SUBTITLE = 'A near-infrared fluorescent protein  ·  one chain'
BV_TEXT, BV_SUB = 'Biliverdin', 'The chromophore, bonded to Cys86'
PTR_BV, PTR_CYS = (260, 300), (-260, -120)   # pointer text offsets (px at 1920x1080) into open background
# GIF labels: a second label pass (shot 'mirfp670nano3-gif' in shots.json) with text twice the film's size, so it
# reads at 1080 px wide. Sizes and offsets in px at 1920x1080 (labels.LAYOUT keys).
GIF_LABEL_BLEND = HERE / f'{NAME}-labels-gif.blend'
GIF_LAYOUT = {'header': (100, 34), 'title': (160, 84), 'subtitle': (90, 50), 'tag': (100, 34), 'time': (160, 48),
              'pointer': 54, 'region': 52, 'ring': (12.0, 4.0), 'leader': 3.6, 'halo_blur': 18.0}
GIF_PTR_BV, GIF_PTR_CYS = (260, 300), (-200, -220)
INK = {'dark': (30, 42, 52), 'light': (248, 250, 252)}
HALO = {'dark': (236, 240, 244), 'light': (8, 20, 28)}


def stage_matrix(xyz, facing):
    """Molecule -> stage: centroid at the origin, `facing` (unit) toward the camera at azimuth 0 (-Y), long axis
    as close to +Z as a turn about Y allows."""
    c = xyz.mean(0)
    v = facing / np.linalg.norm(facing)
    t = np.array([0.0, -1.0, 0.0])
    axis, cos = np.cross(v, t), float(v @ t)
    if np.linalg.norm(axis) < 1e-8:
        R1 = np.eye(3) if cos > 0 else np.diag([-1.0, -1.0, 1.0])
    else:
        k = axis / np.linalg.norm(axis)
        K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
        s = math.sqrt(max(0.0, 1 - cos * cos))
        R1 = np.eye(3) + s * K + (1 - cos) * K @ K
    P = (xyz - c) @ R1.T
    w, V = np.linalg.eigh(P.T @ P)
    a = V[:, int(np.argmax(w))]
    roll = math.atan2(-a[0], a[2])
    Ry = np.array([[math.cos(roll), 0, math.sin(roll)], [0, 1, 0], [-math.sin(roll), 0, math.cos(roll)]])
    T = np.eye(4)
    T[:3, :3] = Ry @ R1
    T[:3, 3] = -T[:3, :3] @ c
    return T


def fade_weight(pos, cam, target, s=FADE_SHAPE):
    """Numpy twin of fade_group(): 1 inside the camera-aimed funnel in front of the target, 0 outside."""
    a = (cam - target) / np.linalg.norm(cam - target)
    v = pos - target
    along = v @ a
    perp = np.linalg.norm(v - along[:, None] * a, axis=1)
    radius = s['funnel'] + s['slope'] * np.maximum(along, 0.0)

    def smooth(x, lo, hi):
        u = np.clip((x - lo) / (hi - lo), 0, 1)
        return u * u * (3 - 2 * u)
    return (1 - smooth(perp, radius - s['band'], radius + s['band'])) * smooth(along, -s['back'] - 1.0, -s['back'] + 1.0)


def fade_group(prefix, s=FADE_SHAPE, name='Fade'):
    """Stores 'alpha' on a mesh: 1 - (1 - min_alpha) x weight x Fade.x, the weight 1 inside a funnel from Target
    toward Camera (as groups.section, but fading instead of deleting), smooth across `band` A."""
    ng, g, gin, gout = new_group(prefix + name, [('Camera', 'NodeSocketObject', None), ('Target', 'NodeSocketObject', None),
                                                 ('Fade', 'NodeSocketObject', None)])
    I = gin.outputs
    pos = g.node('GeometryNodeInputPosition').outputs['Position']
    cam, tgt = g.loc(I['Camera']), g.loc(I['Target'])
    amount, _, _ = g.xyz(g.loc(I['Fade']))
    a = g.vec('NORMALIZE', g.vec('SUBTRACT', cam, tgt))
    v = g.vec('SUBTRACT', pos, tgt)
    along = g.vec('DOT_PRODUCT', v, a)
    perp = g.vec('LENGTH', g.vec('SUBTRACT', v, g.vec('SCALE', a, scale=along)))
    radius = g.math('ADD', s['funnel'], g.math('MULTIPLY', s['slope'], g.math('MAXIMUM', along, 0.0)))
    inside = g.smooth(perp, g.math('SUBTRACT', radius, s['band']), g.math('ADD', radius, s['band']), 1.0, 0.0)
    front = g.smooth(along, -s['back'] - 1.0, -s['back'] + 1.0)
    w = g.math('MULTIPLY', g.math('MULTIPLY', inside, front), amount)
    alpha = g.math('SUBTRACT', 1.0, g.math('MULTIPLY', w, 1.0 - s['min_alpha']))
    g.put(g.store(I['Geometry'], 'alpha', alpha), gout.inputs['Geometry'])
    return ng


def build():
    scene = SC.reset_scene(SCENE_NAME, PREFIX)
    col_main, col_rig = SC.collection(scene, PREFIX + 'Main'), SC.collection(scene, PREFIX + 'Rig')
    rng = np.random.default_rng(1)

    # --- structure: first model, first conformer, one chain
    t, lines = St.read_mmcif(PDB)
    t = St.select(t, t['model'] == t['model'].min())
    t = St.first_conformer(t)
    t = St.select(t, t['chain'] == CHAIN)
    n = len(t['name'])
    facts = PK.facts(t, CHAIN, CYS)
    bv = t['resn'] == PK.BV
    cys = (t['resi'] == CYS) & (t['resn'] == 'CYS') & np.isin(t['name'], CYS_ATOMS)
    focus_raw = t['xyz'][bv].mean(0)
    open_dir, open_occ, median_occ = PK.open_direction(t['xyz'][~bv], focus_raw)
    Tm = stage_matrix(t['xyz'], open_dir)
    X = St.transform(t['xyz'], Tm)
    focus = St.transform(focus_raw[None], Tm)[0]
    t_staged = {**t, 'xyz': X}

    # --- thermal motion: numpy knows every atom's displacement on every frame
    times, rate = D.clock(FRAMES, CLOCK_NS / FPS)
    motion = D.protein_motion(np.random.default_rng(7), X, t['resn'], t['resi'], t['name'], t['chain'], times,
                              rate * EXPOSURE, **MOTION)
    shapes = motion['shapes']
    n_modes = shapes.shape[2]
    modes_tab, _, rows = mesh.dynamics_tables(PREFIX, motion, col_rig)
    dyn = groups.dynamics(PREFIX, modes_tab, rows, n_modes, None, name='DynamicsModes')   # modes only: meshes are subsets

    cam = bpy.data.objects.new(PREFIX + 'Camera', bpy.data.cameras.new(PREFIX + 'Camera'))
    col_rig.objects.link(cam)
    scene.camera = cam
    aim = SC.empty(PREFIX + 'Aim', col_rig)
    target = SC.empty(PREFIX + 'Target', col_rig, focus)
    ctl_fade = SC.empty(PREFIX + 'Ctl_Fade', col_rig)          # x: cartoon fade in front of the biliverdin
    ctl_cut, ctl_look = SC.empty(PREFIX + 'Ctl_Cut', col_rig), SC.empty(PREFIX + 'Ctl_Look', col_rig)

    # --- protein: dark-red cartoon from the deposited secondary structure, fading in front of the target
    ss = Ct.secondary_structure(lines, t)
    seq_u = np.clip((t['resi'] - t['resi'].min()) / max(1, np.ptp(t['resi'])), 0, 1)
    lo, hi = np.array(color.lin(PROTEIN_RED[0])), np.array(color.lin(PROTEIN_RED[1]))
    prot_col = lo + (hi - lo) * (0.5 + 0.5 * np.sin(seq_u * 2 * np.pi * 2.5))[:, None]
    per_atom = {'col': prot_col, **{f'm{k}': shapes[:, :, k] for k in range(n_modes)}}
    v, f, a, segs = Ct.cartoon(t_staged, ss, per_atom=per_atom)
    attrs = {'col': a['col'], 'alpha': np.ones(len(v)), **{f'm{k}': ('FLOAT_VECTOR', a[f'm{k}']) for k in range(n_modes)}}
    ribbon = mesh.surface_mesh(PREFIX + 'Cartoon', v, f, attrs, col_main)
    ribbon.data.materials.append(look.ribbon_material(PREFIX + 'Ribbon', alpha='alpha'))
    for mod_name, ng, inputs in (('Fade', fade_group(PREFIX), {'Camera': cam, 'Target': target, 'Fade': ctl_fade}),
                                 ('Motion', dyn, {})):
        md = ribbon.modifiers.new(mod_name, 'NODES')
        md.node_group = ng
        if inputs:
            set_modifier_inputs(md, inputs)

    # --- biliverdin + Cys86 in ball-and-stick (groups.molecule, all atoms role 2, no cuts)
    sel = np.nonzero(bv | cys)[0]
    sub = {k: val[sel] for k, val in t_staged.items()}
    i_sg = int(np.nonzero((sub['resn'] == 'CYS') & (sub['name'] == 'SG'))[0][0])
    i_cac = int(np.nonzero((sub['resn'] == PK.BV) & (sub['name'] == PK.BV_LINK))[0][0])
    edges = St.bonds(sub, links=[(i_sg, i_cac)])
    m = len(sel)
    col = np.zeros((m, 3))
    is_bv = sub['resn'] == PK.BV
    col[is_bv] = color.shade(rng, BV_PINK, int(is_bv.sum()), 0.35, 1.0)
    for mask, tones in (((~is_bv) & (sub['element'] == 'C'), CYS_C), ((~is_bv) & (sub['element'] == 'S'), CYS_S)):
        col[mask] = color.shade(rng, tones, int(mask.sum()), 0.3, 1.0)
    ng = groups.molecule(PREFIX, None, 0.64, BALL_SCALE, STICK_RADIUS, thermal_group=dyn, name='Chromophore')
    mat = look.attr_material(PREFIX + 'Atom', roughness=0.4, specular=0.45, sheen=0.12)
    one, zero = np.ones(m), np.zeros(m)
    bs_attrs = {'vdw': ('FLOAT', St.radii(sub['element'])), 'role': ('FLOAT', 2 * one), 'ball': ('FLOAT', one),
                'stick_w': ('FLOAT', one), 'dilate': ('FLOAT_VECTOR', np.zeros((m, 3))), 'g0': ('FLOAT', one),
                'g1': ('FLOAT', zero), 'g2': ('FLOAT', zero), 'col_ctx': ('FLOAT_COLOR', col), 'col_hi': ('FLOAT_COLOR', col),
                'emit_w': ('FLOAT', zero), 'glow_w': ('FLOAT', zero), **mesh.dynamics_attrs(motion, idx=sel, turns=False)}
    chromo = mesh.points_mesh(PREFIX + 'Chromophore', sub['xyz'], edges, bs_attrs, col_main)
    mod = chromo.modifiers.new('Atoms', 'NODES')
    mod.node_group = ng
    set_modifier_inputs(mod, {'Material': mat, 'Camera': cam, 'Target': target, 'Slab': target, 'Cut': ctl_cut,
                              'Look': ctl_look, 'Cut Enable': 0.0})

    # --- camera
    radius = float(np.percentile(np.linalg.norm(X, axis=1), 98))
    fit = radius / math.tan(math.atan(0.5 * 36.0 * RES[1] / RES[0] / 50.0)) * 1.15   # whole chain, 50 mm lens

    def dist(d):
        return fit if d == 'fit' else fit * d[1] if isinstance(d, tuple) else float(d)
    keys = [(fr, aim_, dist(d), az, el, lens) for fr, aim_, d, az, el, lens in CAMERA]
    path = TL.camera_path(keys, {'centre': np.zeros(3), 'focus': focus}, FRAMES)
    rig.bake_camera(cam, aim, path, APERTURE_RATIO, clip=(0.5, 20 * fit))

    # --- choreography
    SC.keys(ctl_fade, 'location', [(1, 0.0), (FADE[0], 0.0), (FADE[1], 1.0)], 0)

    # --- world, lights, render settings
    world, _, _ = look.gradient_world(PREFIX + 'World', BACKDROP_TOP, BACKDROP_BOTTOM, AMBIENT_RGB, AMBIENT_STRENGTH)
    scene.world = world
    SC.sun(PREFIX + 'Key', KEY_DIR, KEY_STRENGTH, 28, col_rig, distance=3 * fit)
    SC.sun(PREFIX + 'Rim', RIM_DIR, RIM_STRENGTH, 18, col_rig, distance=3 * fit)
    SC.cycles_settings(scene, RES, FRAMES, FPS, samples=SAMPLES)
    look.bloom(scene, PREFIX + 'Bloom', **BLOOM)
    scene.frame_set(1)
    SC.save_scene(scene, BLEND_PATH)

    # --- labels
    method = St.method(lines) or 'EXPERIMENTAL STRUCTURE'
    res_A = St.item(lines, '_refine.ls_d_res_high')
    sg_xyz = sub['xyz'][i_sg]
    bv_xyz = sub['xyz'][is_bv]
    bv_anchor = bv_xyz[np.argmin(np.linalg.norm(bv_xyz - focus, axis=1))]     # the atom nearest the centroid
    spec = {'ink': INK, 'halo': HALO, 'shot_ink': [(1, 'dark')],
            'captions': [(10, ZOOM[0], TITLE, SUBTITLE),
                         (LABEL_IN, LABEL_OUT, BV_TEXT, BV_SUB)],
            'tags': [(10, LABEL_OUT, f'{method} {float(res_A):.1f} Å  ·  PDB {PDB_ID} CHAIN {CHAIN}  ·  MOTION ILLUSTRATIVE')],
            'times': [(10, LABEL_OUT, f'1 s of film ≈ {CLOCK_NS:g} ns')],
            'pointers': [(LABEL_IN + 4, LABEL_OUT, 'bv', BV_TEXT, PTR_BV),
                         (LABEL_IN + 12, LABEL_OUT, 'cys', f'Cys{CYS}', PTR_CYS)]}
    label_result = labels.label_pass(SCENE_NAME + '_Labels', PREFIX + 'L_', spec, path, {'bv': bv_anchor, 'cys': sg_xyz},
                                     RES, FRAMES, FPS, LABEL_BLEND)
    gif_spec = {**spec,      # close-up caption without its title: at double size it hits Cys86, and the pointer names it
                'captions': [(10, ZOOM[0], TITLE, SUBTITLE), (LABEL_IN, LABEL_OUT, '', BV_SUB)],
                'captions_right_from': LABEL_IN,    # Cys86 sits bottom left in the close-up
                'pointers': [(LABEL_IN + 4, LABEL_OUT, 'bv', BV_TEXT, GIF_PTR_BV),
                             (LABEL_IN + 12, LABEL_OUT, 'cys', f'Cys{CYS}', GIF_PTR_CYS)]}
    gif_label_result = labels.label_pass(SCENE_NAME + '_LabelsGIF', PREFIX + 'G_', gif_spec, path,
                                         {'bv': bv_anchor, 'cys': sg_xyz}, RES, FRAMES, FPS, GIF_LABEL_BLEND,
                                         layout=GIF_LAYOUT)
    SC.show(scene)

    # --- checks: the fade clears the view (ribbon points left opaque on the line of sight), motion, bond strain
    def view_check(fr):
        _, loc, _, _, _ = path[fr - 1]
        u = float(np.interp(fr, [1, FADE[0], FADE[1]], [0.0, 0.0, 1.0]))
        alpha = 1 - (1 - FADE_SHAPE['min_alpha']) * fade_weight(v, loc, focus) * u
        hits = 0
        for p in sub['xyz'][is_bv]:
            d = p - loc
            L = np.linalg.norm(d)
            w = v - loc
            along = w @ d / L
            perp = np.linalg.norm(w - np.outer(along, d / L), axis=1)
            hits += int(((along > 0) & (along < L - 1.5) & (perp < 1.2) & (alpha > 0.5)).any())
        return {'frame': fr, 'bv_atoms_behind_opaque_ribbon': hits, 'ribbon_faded_pct': round(100 * float((alpha < 0.5).mean()), 1)}

    disp = np.stack([D.displacement(motion, X, fr) for fr in range(0, FRAMES, 6)])
    rmsf = np.sqrt(((disp - disp.mean(0)) ** 2).sum(2).mean(0))
    P = X[sel] + disp[:, sel]
    strain = float(np.abs(np.linalg.norm(P[:, edges[:, 0]] - P[:, edges[:, 1]], axis=2)
                          - np.linalg.norm(sub['xyz'][edges[:, 0]] - sub['xyz'][edges[:, 1]], axis=1)).max())
    back = np.isin(t['name'], ['N', 'CA', 'C', 'O'])
    step = float(np.median(np.linalg.norm(D.displacement(motion, X, 1) - D.displacement(motion, X, 0), axis=1)))
    motion_result = {**{k: motion['report'][k] for k in ('modes', 'node_rmsf_A', 'tau_ns', 'riders', 'bonded_riders')},
                     'clock_ns_per_s': CLOCK_NS, 'rmsf_backbone_A': round(float(np.median(rmsf[back])), 2),
                     'max_stick_strain_A': round(strain, 3), 'step_A': round(step, 3)}

    return {
        'blender': bpy.app.version_string, 'scene': scene.name, 'pdb': PDB_ID, 'chain': CHAIN, 'method': method,
        'resolution_A': res_A, 'atoms': n, 'facts': facts,
        'open_side': {'occlusion_atoms': open_occ, 'median_occlusion_atoms': median_occ},
        'cartoon': {'segments': len(segs), 'helix_res': int((ss[t['name'] == 'CA'] == 'H').sum()),
                    'strand_res': int((ss[t['name'] == 'CA'] == 'E').sum()), 'vertices': len(v)},
        'ball_stick': {'atoms': m, 'bonds': len(edges)}, 'view': [view_check(fr) for fr in (ZOOM[0], ZOOM[1], FRAMES)],
        'radius_A': round(radius, 1), 'fit_distance_A': round(fit, 1), 'frames': FRAMES,
        'motion': motion_result, 'blend': str(BLEND_PATH), 'labels': label_result,
        'labels_gif': gif_label_result,
    }


RESULT = build()
