"""ATOM: building a TEM-1 switch. A 35.5 s one-shot of the T1 construct (brief.md).

Story, in one line: Mb27 alone -> cut at G71 -> joined by the 18-residue cp linker -> inserted into TEM-1 at
Ambler 197 -> MLKL drifts in and binds -> CENTA is cut open at S70, glows, and loses its leaving group.

Evidence, per beat. The film carries no on-screen evidence tags (the director's call, 2026-12-22, recorded
in brief.md), so this list and `record.md` are where the evidence levels are stated:
  experimental   the three folds and the Mb27-MLKL binding pose (PDB 7JW7, 2.63 A), TEM-1 and its catalytic
                 tetrad (PDB 1BTL, 1.8 A), and the cut substrate on its serine (PDB 2ZQ9, 1.07 A: a class A
                 relative of TEM-1, superposed). MLKL rides on
                 the monobody's own transform, so the deposited interface is never deformed.
  computational  where the cassette sits in TEM-1. No structure of this chimera exists; the placement comes
                 from the requester's Boltz-2 model (mean pLDDT 97 for TEM-1, 74.8 for the cassette, 47.2 for
                 the cp linker, which is why the linker is drawn as a loose arc and not as that path).
  illustrative   the cut, the linker and the insertion - a change of DNA sequence drawn as a move, not a
                 physical event - whole CENTA in the site, the path of the cleavage, the release, the glow, and all thermal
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
from molanim.blender.nodes import by_type as nodes_by_type  # noqa: E402
from molanim.blender.nodes import new_group, set_modifier_inputs  # noqa: E402

NAME, SCENE_NAME, PREFIX = 'atom', 'Atom', 'AT_'
PDB = ROOT / 'assets' / 'pdb'
BLEND_PATH, LABEL_BLEND = HERE / f'{NAME}.blend', HERE / f'{NAME}-labels.blend'
FPS, FRAMES, RES = 24, 852, (1920, 1080)          # 35.5 s, a narrative one-shot (not a loop)
SAMPLES = 128

# --- storyboard: beats in frames (editorial time, not molecular time)
MONO = (1, 96)                  # 0-4 s    Mb27 alone, turning; its loops named
CUT = (97, 216)                 # 4-9 s    the cut at G71: the chain opens
LINK = (217, 336)               # 9-14 s   the cp linker joins the original termini
INSERT = (337, 480)             # 14-20 s  the cassette is carried into TEM-1 at 197
BIND = (481, 624)               # 20-26 s  MLKL drifts in and binds
CLEAVE = (625, 852)             # 26-35.5 s  the push-in: CENTA is cut open at S70 and comes apart

CUT_OPENS = (CUT[0] + 14, CUT[1] - 22)        # the two new ends draw apart
CUT_BREAKS = (CUT_OPENS[0], CUT_OPENS[0] + 14)  # the closed loop's own 70-71 link necks and breaks
LINK_GROWS = (LINK[0] + 30, LINK[1] - 18)     # the linker is drawn in, from residue 10 toward residue 98
# The old termini sit on the far side of the barrel from the bench camera, so the monobody turns to present
# them while the linker is drawn, and turns back before it travels. Without this the join happens hidden.
SHOWS_LINKER = (LINK[0] - 6, LINK[0] + 26, TRAVELS_BACK := LINK[1] + 8, LINK[1] + 30)
JOINS = (0, 0)                                # filled from TRAVELS below: when the junctions knit together
TEM_FADES = (INSERT[0] - 30, INSERT[0] + 42)  # TEM-1 comes up out of the dark as the camera pulls back
TEM_OPENS = (TEM_FADES[1] + 6, TEM_FADES[1] + 26)  # its closed 197 loop, now fully in view, lets E197 go
TRAVELS = (INSERT[0] + 20, INSERT[1] - 30)    # the cassette crosses into the 197 loop; the cut closes with it
JOINS = (TRAVELS[1] - 16, TRAVELS[1] + 16)    # the two junction glycines knit the cassette to its host
# The ends that will join are coloured in pairs: Mb27's from the cut on, TEM-1's as it appears. The colours are
# held through the close-up and drain to the folds' own as the camera pulls back.
MARKS = (CUT_OPENS[0], CUT_OPENS[0] + 20, JOINS[1] + 24, JOINS[1] + 54)
MLKL_LEAVES = BIND[0] - 12                    # it sets off, still out of frame, as the insertion settles
MLKL_LANDS = BIND[1] - 20                     # seated a few frames before the beat ends
SITE_SHOWS = (CLEAVE[0] - 18, CLEAVE[0] + 42)  # the catalytic side chains and the substrate appear
SUB_LEAVES = SITE_SHOWS[0]                    # it is seen to drift in, not found already seated
SUB_LANDS = CLEAVE[0] + 66                    # the substrate reaches S70
SUB_FADES = (SITE_SHOWS[0], SITE_SHOWS[0] + 24)  # the substrate fades in, at full size
CLEAVES = (741, 765)            # S70 bonds to C8 as the ring's C8-N5 bond breaks
GLOWS = (749, 785)              # the lime spreads outward from the cut
RELEASES = (783, 797)           # the C3'-S bond breaks
DEPARTS = (789, 845)            # the leaving group drifts out
GLOW_LIGHT = (170.0, 'energy at full brightness, W')

# Camera keys: (frame, aim, distance, azimuth deg, elevation deg, lens mm). Distance in A, or ('fit', k).
# Aims: 'bench' (the monobody on its own), 'join' (the same, turned to show the linker), 'carry' (bench and
# TEM-1 together), 'follow' (between the two, as the cassette comes in), 'knit' (the two junctions at 197, close), 'stage' (the whole assembly), 'site' (the active
# site). AIM_SHIFT (x, y, z in A) centres each on what is drawn; only 'knit' and 'site', the two close-ups, crop a fold. One continuous sweep: three beats close on a 40 A domain, a pull back that holds
# TEM-1 and the incoming cassette, the binding seen side-on (azimuth ~0 looks across the TEM-1-to-MLKL axis),
# then a dive to the active site that arrives before the cut, turned so both breaking bonds lie across the view.
CAMERA = [
    (1, 'bench', 88, 60, 14, 55),
    (CUT[1], 'bench', 104, 30, 14, 55),
    (SHOWS_LINKER[1], 'join', 122, 24, 13, 55),
    (LINK[1] - 20, 'join', 122, 6, 12, 55),
    (INSERT[0] + 42, 'carry', ('fit', 0.98), 0, 9, 48),
    (INSERT[0] + 77, 'follow', ('fit', 0.68), -2, 9, 48),
    (JOINS[0] + 18, 'knit', 76, -5, 9, 48),
    (JOINS[1] + 22, 'knit', 70, -8, 9, 48),
    (BIND[0] + 58, 'stage', ('fit', 0.80), -12, 6, 48),
    (BIND[1], 'stage', ('fit', 0.82), -16, 5, 48),
    (CLEAVE[0] + 92, 'site', 58, -30, -6, 60),
    (FRAMES, 'site', 56, -36, -8, 60),
]
AIM_SHIFT = {'join': (2.0, 0.0, -3.3), 'carry': (0.0, 0.0, -5.0), 'follow': (0.0, 0.0, 0.5), 'knit': (3.0, 0.0, 2.0),
             'stage': (-3.0, 0.0, -3.5), 'site': (-4.6, 3.9, -3.0)}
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
GLOW_RGB = (74, 205, 72)                          # the cut product, lit: a true lime (#4ACD48)
CATALYTIC_RGB = ((240, 206, 150), (255, 236, 205))  # S70, K73, S130, E166, picked out of the orange ribbon
BALL_SCALE, STICK_RADIUS = 0.26, 0.13
CAT_BALL, CAT_STICK = 0.20, 0.11
LINKER_RADIUS = 0.75
JUNCTION_RADIUS = 0.34          # the chain's own width (coil tubes are 0.3): one glycine, not a linker
JUNCTION_BULGE = 0.14
LINKER_BULGE = 0.30             # clears the monobody by ~4.8 A; the arc's contour is reported in RESULT
# The two single-glycine junctions at Ambler 197, drawn so the inserted cassette reads as one continuous
# chain with its host. Coloured from the host's orange to the monobody's blue along their length -- never
# the linker's red, because calling them linkers would misstate the construct (brief.md).
JUNCTION_RGB = (TEM_RGB[0], MONO_RGB[1])
# The paired ends at the insertion: 196 and 71 share one colour, 70 and 198 the other. Unlit, so the cut
# product keeps the film's one brightness change.
PAIR_RGB = ((158, 92, 236), (255, 232, 128))      # violet (#9E5CEC), pale yellow (#FFE880)
KEY_DIR, KEY_STRENGTH, RIM_DIR, RIM_STRENGTH = (-0.55, -0.75, 0.9), 4.2, (0.6, 1.0, 0.5), 2.4
BLOOM = {'threshold': 1.3, 'strength': 0.35, 'size': 0.6}

# --- the construction (illustrative: a change of DNA sequence, drawn as a move)
CUT_OPEN = {'amplitude': 11.0, 'decay': 9.0, 'outward': 0.45}  # how far, and how locally, the chain opens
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
MLKL_MOTION = {'tether_t': 7.0, 'tether_r': 0.26, 'exposure_frames': 16.0,
               'min_gap': 2.26,         # A: the deposited complex's own closest contact, kept as a floor
               'margin': 0.05,          # A: aimed past the floor, since smoothing returns some of the push
               'check_within': 13.0,    # A: atoms near enough at the deposited pose to ever meet
               'reach': 14.0}           # A: pairs this close on a frame are kept in that frame's solve
MLKL_APPROACH_A = 150.0         # how far out MLKL starts, along the binding direction: off frame
SUB_MOTION = {'tether_t': 2.2, 'tether_r': 0.5, 'exposure_frames': 10.0, 'bound_fraction': 0.10}
SUB_APPROACH_A = 26.0           # the substrate drifts in from just outside the cleft
EXIT_TURN_DEG = 50              # how far the leaving group tumbles as it drifts out
EMIT, GLOW_EDGE = 0.7, 0.3      # the lit product's emission, and how soft the spreading edge is
# The film was 768 frames when its motion was approved. MLKL's tumble is drawn after its drift from one random
# stream, so a longer film would change its approach: its series is drawn at this length and held after docking.
APPROVED_FRAMES = 768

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
         (BIND[0] + 16, CLEAVES[0], f'1 s of film ≈ {CLOCK_NS:g} ns')]
PTR_LOOPS, PTR_CUT, PTR_LINKER = (250, 150), (-190, -140), (-250, 300)
PTR_MLKL, PTR_SITE, PTR_SUB = (-400, -60), (130, -215), (-190, 60)
# TEM-1 sits bottom left and MLKL enters top right, so from these beats on the text moves to clear them.
CAPTIONS_RIGHT_FROM, TIMES_LEFT_FROM = INSERT[0], BIND[0]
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


def product_material(name, rgb, tint=2.2, specular=0.5, roughness=0.38, alpha=None):
    """The cut product's material: base colour from the 'col' attribute, emission from 'emit' -- but emitting
    `rgb`, and pulling the base colour the same way as it lights up.

    `look.attr_material` tints emission 40 per cent toward warm white, which is right for a highlight and
    wrong here: it turned the cut beta-lactam off-white, so the one brightness change in the film read as a
    blown-out flare rather than as a cut bond. The product now lights up lime and stays lime.
    """
    m = look.attr_material(name, roughness=roughness, specular=specular, sheen=0.0, alpha=alpha)
    nt = m.node_tree
    p = nodes_by_type(nt, 'BSDF_PRINCIPLED')
    lit = color.lin(rgb)
    for link in list(nt.links):                       # drop the warm-white emission tint
        if link.to_socket == p.inputs['Emission Color']:  # not `is`: bpy makes a new wrapper each time
            nt.links.remove(link)
    p.inputs['Emission Color'].default_value = (*lit, 1.0)
    emit = next(n for n in nt.nodes if n.bl_idname == 'ShaderNodeAttribute' and n.attribute_name == 'emit')
    base = next(n for n in nt.nodes if n.bl_idname == 'ShaderNodeAttribute' and n.attribute_name == 'col')
    amount = nt.nodes.new('ShaderNodeMath')
    amount.operation, amount.use_clamp = 'MULTIPLY', True
    amount.inputs[1].default_value = tint
    mix = nt.nodes.new('ShaderNodeMix')
    mix.data_type = 'RGBA'
    sock = {x.identifier: x for x in mix.inputs}
    sock['B_Color'].default_value = (*lit, 1.0)
    nt.links.new(emit.outputs['Fac'], amount.inputs[0])
    nt.links.new(amount.outputs[0], sock['Factor_Float'])
    nt.links.new(base.outputs['Color'], sock['A_Color'])
    nt.links.new(next(x for x in mix.outputs if x.identifier == 'Result_Color'), p.inputs['Base Color'])
    amount.location, mix.location = (-400, 400), (-200, 300)
    return m


def ride_group(prefix, name='Ride'):
    """Carry a tube's two ends with the chains they join: vertices move by the location of Start where their
    path parameter 'u' is 0, by that of End where it is 1, and by the blend between."""
    ng, g, gin, gout = new_group(prefix + name, [('Start', 'NodeSocketObject', None), ('End', 'NodeSocketObject', None)])
    I, u = gin.outputs, g.attr('u')
    offset = g.vec('ADD', g.vec('SCALE', g.loc(I['Start']), scale=g.math('SUBTRACT', 1.0, u)),
                   g.vec('SCALE', g.loc(I['End']), scale=u))
    g.put(g.node('GeometryNodeSetPosition', {'Geometry': I['Geometry'], 'Offset': offset}).outputs['Geometry'],
          gout.inputs['Geometry'])
    return ng


def substrate_group(prefix, name, balls):
    """Draw the substrate from positions already in the mesh (one shape key a frame). With `balls`, vertices
    become balls of 'radius' and edges sticks; without, the mesh is a breaking bond and is drawn as it is.
    Control.x is the opacity. Control.y is how far the lime has spread: a point lights as it passes 'onset'."""
    ng, g, gin, gout = new_group(prefix + name, [('Material', 'NodeSocketMaterial', None),
                                                 ('Control', 'NodeSocketObject', None)])
    I = gin.outputs
    shown, spread, _ = g.xyz(g.loc(I['Control']))
    onset = g.attr('onset')
    lit = g.smooth(spread, onset, g.math('ADD', onset, GLOW_EDGE))
    geo = g.store(I['Geometry'], 'emit', g.math('MULTIPLY', lit, EMIT))
    geo = g.store(geo, 'alpha', shown)
    if balls:
        points = g.node('GeometryNodeMeshToPoints', {'Mesh': geo, 'Radius': g.attr('radius')},
                        mode='VERTICES').outputs['Points']
        curve = g.node('GeometryNodeMeshToCurve', {'Mesh': geo}, mode='EDGES').outputs['Curve']
        profile = g.node('GeometryNodeCurvePrimitiveCircle', {'Resolution': 16, 'Radius': STICK_RADIUS},
                         mode='RADIUS').outputs['Curve']
        sticks = g.node('GeometryNodeCurveToMesh', {'Curve': curve, 'Profile Curve': profile}).outputs['Mesh']
        join = g.node('GeometryNodeJoinGeometry')
        g.put(g.node('GeometryNodeSetShadeSmooth', {'Geometry': sticks}).outputs[0], join.inputs[0])
        g.put(points, join.inputs[0])
        geo = join.outputs[0]
    g.put(g.material(geo, I['Material']), gout.inputs['Geometry'])
    return ng


def play(obj, track_, first):
    """Give a mesh its vertex positions on every frame from `first` (1-based) on, as absolute shape keys."""
    key = mesh.absolute_keys(obj, track_[first - 1:])
    SC.keys(key, 'eval_time', [(f, 10.0 * (f - first)) for f in range(first, len(track_) + 1)])


def add_marks(material, frames):
    """Let a ribbon material take the colour 'mark_col' where 'mark_w' is 1, on a keyed amount: up over
    frames[0]-[1], held, gone over frames[2]-[3]. Colour only, no emission."""
    nt = material.node_tree
    p = nodes_by_type(nt, 'BSDF_PRINCIPLED')
    base = p.inputs['Base Color'].links[0].from_socket
    weight, tint = (nt.nodes.new('ShaderNodeAttribute') for _ in range(2))
    weight.attribute_name, tint.attribute_name = 'mark_w', 'mark_col'
    amount = nt.nodes.new('ShaderNodeMath')
    amount.operation, amount.use_clamp = 'MULTIPLY', True
    for f, v in zip(frames, (0.0, 1.0, 1.0, 0.0)):
        amount.inputs[1].default_value = v
        amount.inputs[1].keyframe_insert('default_value', frame=f)
    mix = nt.nodes.new('ShaderNodeMix')
    mix.data_type = 'RGBA'
    sock = {x.identifier: x for x in mix.inputs}
    nt.links.new(weight.outputs['Fac'], amount.inputs[0])
    nt.links.new(amount.outputs[0], sock['Factor_Float'])
    nt.links.new(base, sock['A_Color'])
    nt.links.new(tint.outputs['Color'], sock['B_Color'])
    nt.links.new(next(x for x in mix.outputs if x.identifier == 'Result_Color'), p.inputs['Base Color'])
    return material


def mark_attrs(resi, low_end, high_end, low_rgb, high_rgb):
    """`Ch.end_marks` as the per-atom vector attributes add_marks() reads."""
    w, c = Ch.end_marks(resi, low_end, high_end, color.lin(low_rgb), color.lin(high_rgb))
    return {'mark_w': np.repeat(w[:, None], 3, 1), 'mark_col': c}


def junction_tube(name, start, end, away_from, rgb, mark_rgb, collection, material, control):
    """One junction glycine, drawn as a short tube knitting the cassette to its host and coloured from one
    fold to the other along its length. Grown in on `control` as the cassette seats."""
    arc, _ = Ch.linker_arc(start, end, away_from, bulge=JUNCTION_BULGE)
    v, f, u, axis = tube_mesh(arc, JUNCTION_RADIUS)
    col = np.array(color.lin(rgb[0]))[None] * (1 - u)[:, None] + np.array(color.lin(rgb[1]))[None] * u[:, None]
    obj = mesh.surface_mesh(name, v, f, {
        'col': col, 'u': ('FLOAT', u), 'axis': ('FLOAT_VECTOR', axis), 'mark_w': ('FLOAT_VECTOR', np.ones((len(v), 3))),
        'mark_col': ('FLOAT_VECTOR', np.tile(color.lin(mark_rgb), (len(v), 1)))}, collection)
    obj.data.materials.append(material)
    md = obj.modifiers.new('Grow', 'NODES')
    md.node_group = grow_group(PREFIX)
    set_modifier_inputs(md, {'Control': control})
    return obj, arc


def ribbon_object(name, table, ss, per_atom, collection, material):
    """A cartoon ribbon with per-vertex attributes, built in the table's own frame.

    `Ct.cartoon` gives each cross-section its nearest residue's values. That suits a colour, but a displacement
    then steps halfway between two residues, and a sideways step shears the tube to a hairline. So the vector
    attributes (mode shapes, the cut's offset) are blended here between the two residues either side."""
    verts, faces, attrs, segs = Ct.cartoon(table, ss, per_atom=per_atom)
    for s, seg in enumerate(segs):
        on = attrs['segment'] == s
        lo = np.floor(attrs['res'][on]).astype(int)
        hi = np.minimum(lo + 1, len(seg['atoms']) - 1)
        u = (attrs['res'][on] - lo)[:, None]
        for key, values in per_atom.items():
            if key != 'col':
                at_ca = np.asarray(values)[seg['atoms']]
                attrs[key][on] = at_ca[lo] * (1 - u) + at_ca[hi] * u
    spec = {'col': attrs['col']}
    for key, value in attrs.items():
        if key != 'col':
            spec[key] = ('FLOAT_VECTOR', value)
    obj = mesh.surface_mesh(name, verts, faces, spec, collection)
    obj.data.materials.append(material)
    return obj, verts, segs


def drawn(motion, f):
    """Atom displacements on frame f (0-based) as a ribbon draws them: the normal modes alone. Side-chain turns
    (dynamics.displacement adds them) are left out, because no protein here shows its side chains."""
    return motion['shapes'] @ motion['q'][f]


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


def steer_clear(shape, base_loc, obstacle, first, limits):
    """Keep a body clear of a moving obstacle by the smoothest correction that holds the gap on every frame
    (chimera.clear_path), then close whatever hundredths remain. `shape(f)` and `obstacle(f)` give coordinates
    on frame f (0-based); frames before `first` (1-based) are left alone."""
    frames, reach = range(first - 1, len(base_loc)), limits['reach']
    near = []
    for f in frames:
        r = (shape(f) + base_loc[f])[:, None] - obstacle(f)[None]
        near.append(r[(r ** 2).sum(2) < reach ** 2])
    fix = Ch.clear_path(near, limits['min_gap'] + limits['margin'])
    loc = base_loc.copy()
    for f, t in zip(frames, fix):
        loc[f] += t
        loc[f] += Ch.least_shift(shape(f) + loc[f], obstacle(f), limits['min_gap'] + 0.005)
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
    kx, kx_lines = St.read_mmcif(PDB / f'{Ch.CUT_PDB}.cif')
    kx = St.first_conformer(kx)
    centa = Ch.read_sdf(HERE / Ch.CENTA_SDF)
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
    acyl_host = St.select(acyl, acyl['resn'] != Ch.SUBSTRATE)
    fca, lig_res = Ch.ca_map(acyl_host), Ch.sequence_pairs(acyl_host, host_all)   # by sequence: numbering differs
    T_lig, rmsd_lig = Ch.fit([fca[a] for a, _ in lig_res], [hca[b] for _, b in lig_res])

    mb = {**mb, 'xyz': St.transform(mb['xyz'], T_mb)}
    mlkl = {**mlkl, 'xyz': St.transform(mlkl['xyz'], T_mb)}           # carried across by the same fit
    host = St.select(host_all, host_all['resi'] != Ch.INSERTION_RESIDUE)   # Guo's rule deletes E197
    host = {**host, 'xyz': St.transform(host['xyz'], T_tem)}
    pnm = St.select(acyl, acyl['resn'] == Ch.SUBSTRATE)
    core = St.select(pnm, ~np.isin(pnm['name'], Ch.BENZYL))
    deleted_ca = St.transform(Ch.ca_map(host_all)[Ch.INSERTION_RESIDUE][None], T_tem)   # E197, until it goes
    core = {**core, 'xyz': St.transform(St.transform(core['xyz'], T_lig), T_tem)}    # marks the pocket; not drawn
    relative = St.select(kx, np.isin(kx['resn'], list(Ch.AA3)))
    T_cut, cut_fit = Ch.fit_by_number(Ch.ca_map(relative), Ch.ca_map(host_all))
    ceo = St.select(kx, kx['resn'] == Ch.CUT_LIGAND)
    ceo = {**ceo, 'xyz': St.transform(St.transform(ceo['xyz'], T_cut), T_tem)}

    # ------------------------------------------------------------------ stage: the assembly across the frame
    hca, bca = Ch.ca_map(host), Ch.ca_map(mb)
    site = host['xyz'][(host['resi'] == Ch.NUCLEOPHILE) & (host['name'] == 'OG')][0]
    tem_centre, mb_centre, mlkl_centre = host['xyz'].mean(0), mb['xyz'].mean(0), mlkl['xyz'].mean(0)
    assembly = np.vstack([host['xyz'], mb['xyz'], mlkl['xyz']])
    centre = assembly.mean(0)
    # The mouth of the active-site cleft is rolled toward the camera, so the push-in can look into it.
    mouth, _ = Ch.open_direction(core['xyz'].mean(0), host['xyz'])
    R_stage = stage_matrix(mlkl_centre - tem_centre, mouth)
    Tm = np.eye(4)
    Tm[:3, :3], Tm[:3, 3] = R_stage, -R_stage @ centre
    mb = {**mb, 'xyz': St.transform(mb['xyz'], Tm)}
    mlkl = {**mlkl, 'xyz': St.transform(mlkl['xyz'], Tm)}
    host = {**host, 'xyz': St.transform(host['xyz'], Tm)}
    deleted_ca = St.transform(deleted_ca, Tm)[0]
    ceo = {**ceo, 'xyz': St.transform(ceo['xyz'], Tm)}
    hca, bca = Ch.ca_map(host), Ch.ca_map(mb)
    site = host['xyz'][(host['resi'] == Ch.NUCLEOPHILE) & (host['name'] == 'OG')][0]
    tem_centre, mb_centre, mlkl_centre = host['xyz'].mean(0), mb['xyz'].mean(0), mlkl['xyz'].mean(0)
    mouth = R_stage @ mouth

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

    # ------------------------------------------------------------------ controllers and camera
    camera = bpy.data.objects.new(PREFIX + 'Camera', bpy.data.cameras.new(PREFIX + 'Camera'))
    col_rig.objects.link(camera)
    scene.camera = camera
    aim = SC.empty(PREFIX + 'Aim', col_rig)
    target = SC.empty(PREFIX + 'Target', col_rig, site)
    ctl_cut = SC.empty(PREFIX + 'Ctl_Cut', col_rig)         # y: how far the chain is opened at G71
    ctl_grow = SC.empty(PREFIX + 'Ctl_Grow', col_rig)       # x: how much of the cp linker is drawn
    ctl_fade = SC.empty(PREFIX + 'Ctl_Fade', col_rig)       # x: TEM-1's opacity
    ctl_site = SC.empty(PREFIX + 'Ctl_Site', col_rig)       # x: active site revealed
    ctl_join = SC.empty(PREFIX + 'Ctl_Join', col_rig)       # x: how much of the two junctions is drawn
    ctl_sub = SC.empty(PREFIX + 'Ctl_Sub', col_rig)         # x: the substrate's opacity, y: how far the lime has spread
    ctl_none = SC.empty(PREFIX + 'Ctl_None', col_rig)       # held at zero: cuts this film does not use

    bench_dir = Ch._unit(BENCH_DIR)
    bench_loc = mb_centre + bench_dir * BENCH_A
    R_bench = Ch._axis_rotation(Ch._unit(np.cross(bench_dir, [1.0, 0.0, 0.0])), math.radians(BENCH_SPIN_DEG))

    wide = np.vstack([host['xyz'], mb['xyz'], mlkl['xyz']])
    radius = float(np.percentile(np.linalg.norm(wide, axis=1), 98))
    fit_d = radius / math.tan(math.atan(0.5 * 36.0 * RES[1] / RES[0] / 48.0)) * 1.15

    def dist(v):
        return fit_d if v == 'fit' else fit_d * v[1] if isinstance(v, tuple) else float(v)
    points = {'bench': bench_loc, 'join': bench_loc, 'carry': 0.5 * (bench_loc + tem_centre),
              'knit': np.mean([hca[Ch.INSERTION_RESIDUE - 1], hca[Ch.INSERTION_RESIDUE + 1],
                               bca[Ch.CUT_AFTER], bca[Ch.CUT_AFTER + 1]], axis=0), 'stage': np.zeros(3), 'site': site}
    points['follow'] = 0.5 * (points['carry'] + points['knit'])
    points = {k: v + np.array(AIM_SHIFT.get(k, (0.0, 0.0, 0.0))) for k, v in points.items()}
    path = TL.camera_path([(f, a, dist(d), az, el, lens) for f, a, d, az, el, lens in CAMERA], points, FRAMES)
    rig.bake_camera(camera, aim, path, APERTURE_RATIO, clip=(0.5, 20 * fit_d))

    # ------------------------------------------------------------------ TEM-1: the stage anchor
    tem_ss = Ct.secondary_structure(hx_lines, host)
    tem_col = color.shade(rng, TEM_RGB, len(host['name']), 0.18, 1.0)
    tem_mat = add_marks(look.ribbon_material(PREFIX + 'TemMat', alpha='alpha'), MARKS)
    tem_marks = mark_attrs(host['resi'], Ch.INSERTION_RESIDUE - 1, Ch.INSERTION_RESIDUE + 1, *PAIR_RGB)
    tem_obj, tem_verts, tem_segs = ribbon_object(
        PREFIX + 'Tem1', {**host, 'xyz': tem_local}, tem_ss,
        {'col': tem_col, **tem_marks, **{f'm{k}': motion_tem['shapes'][:, :, k] for k in range(motion_tem['q'].shape[1])}},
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
    mb_mat = add_marks(look.ribbon_material(PREFIX + 'MonoMat'), MARKS)
    mb_marks = mark_attrs(mb['resi'], Ch.CUT_AFTER, Ch.CUT_AFTER + 1, *PAIR_RGB[::-1])
    n_mb_modes = motion_mb['q'].shape[1]
    mb_obj, mb_verts, mb_segs = ribbon_object(
        PREFIX + 'Monobody', mb_table, mb_ss,
        {'col': mb_col, 'dilate': cut_off, **mb_marks,
         **{f'm{k}': motion_mb['shapes'][:, :, k] for k in range(n_mb_modes)}},
        col_main, mb_mat)
    offset_ng = groups.offset_by(PREFIX, 'dilate')
    md = mb_obj.modifiers.new('Cut', 'NODES')
    md.node_group = offset_ng
    set_modifier_inputs(md, {'Control': ctl_cut})
    add_motion(mb_obj, dyn_mb_mesh)

    # The cp linker joins the original termini (residues 10 and 98) and rides with the cassette ever after.
    # It is drawn in from the old N-terminus (residue 10) to the old C-terminus (residue 98), the director's
    # call. Note that along the permuted chain the covalent direction is the other way: the construct runs
    # 71..98 -> linker -> 10..70, so the linker is synthesised from 98 to 10. Swap these two arguments to
    # draw it that way instead; nothing else depends on the direction.
    arc, _ = Ch.linker_arc(bca[Ch.MB_RANGE[0]] - mb_centre, bca[Ch.MB_RANGE[1]] - mb_centre,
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
    # Turn the barrel so the two old termini, and the arc that joins them, face the camera while the linker is
    # drawn in; then turn back before the cassette travels. Measured against the camera at mid-grow, not
    # guessed: at the bench pose the arc points away from the lens (dot +0.9) and the join happens unseen.
    show_at = (LINK_GROWS[0] + LINK_GROWS[1]) // 2
    _, eye, look_at, _, _ = path[show_at - 1]
    R_show = Ch._rotation_between(R_bench @ Ch._unit(arc[len(arc) // 2]), Ch._unit(eye - look_at))
    q_show = Matrix((R_show @ R_bench).tolist()).to_quaternion()
    present = track(FRAMES, [(1, 0.0), (SHOWS_LINKER[0], 0.0), (SHOWS_LINKER[1], 1.0),
                             (SHOWS_LINKER[2], 1.0), (SHOWS_LINKER[3], 0.0), (FRAMES, 0.0)])
    mb_quat = [q_bench.slerp(q_show, float(p)).slerp(q_home, float(u)) for p, u in zip(present, travel)]
    key_rigid(mb_obj, mb_loc, mb_quat)
    mb_rot = np.stack([np.array(q.to_matrix()) for q in mb_quat])

    # The two junction glycines: Guo's rule deletes E197 and puts one glycine on each side, so the chain runs
    # host -> cassette -> host without a break. Drawing them is what makes the insertion read as an insertion
    # rather than as a domain parked beside the enzyme. They knit together as the cassette seats, and they
    # ride on TEM-1, which never moves; by then the cassette is home too.
    join_mat = add_marks(look.ribbon_material(PREFIX + 'JoinMat'), MARKS)
    junctions, join_arcs = [], []
    for k, (a, b) in enumerate(((hca[Ch.INSERTION_RESIDUE - 1], bca[Ch.CUT_AFTER + 1]),
                                (bca[Ch.CUT_AFTER], hca[Ch.INSERTION_RESIDUE + 1]))):
        rgb = JUNCTION_RGB if k == 0 else JUNCTION_RGB[::-1]
        obj, j_arc = junction_tube(f'{PREFIX}Junction{k + 1}', a - tem_centre, b - tem_centre,
                                   -tem_centre, rgb, PAIR_RGB[k], col_main, join_mat, ctl_join)
        obj.parent = tem_obj
        junctions.append(obj)
        join_arcs.append(j_arc + tem_centre)

    # ------------------------------------------------------------------ MLKL: it travels, nothing else does
    cut_amount = track(FRAMES, [(1, 0.0), (CUT_OPENS[0], 0.0), (CUT_OPENS[1], 1.0),
                                (TRAVELS[0], 1.0), (TRAVELS[1], 0.0), (FRAMES, 0.0)])

    def mb_world(f):
        """Every monobody atom's world position on frame f (0-based), exactly as the scene builds it."""
        local = mb_local + cut_off * cut_amount[f] + drawn(motion_mb, f)
        return local @ mb_rot[f].T + mb_loc[f]

    # The ribbon is built in two pieces, split at G71, so the loop needs its own 70-71 link: Mb27 starts as one
    # closed chain, whose only free ends are its N- and C-termini, and the link is what the cut breaks.
    around = [int(np.nonzero((mb['resi'] == Ch.CUT_AFTER + k) & (mb['name'] == 'CA'))[0][0]) for k in (-1, 0, 1, 2)]
    breaking = track(FRAMES, [(1, 0.0), (CUT_BREAKS[0], 0.0), (CUT_BREAKS[1], 1.0), (FRAMES, 1.0)])
    loop_ca = np.stack([mb_world(f)[around] for f in range(CUT_BREAKS[1])])
    link_verts = np.stack([Ch.breaking_bond(c[1], c[2], Ct.COIL_SECTION[0], float(breaking[f]), rings=12,
                                            before=c[0], after=c[3]) for f, c in enumerate(loop_ca)])
    half = np.repeat([0, 1], link_verts.shape[1] // 2)
    loop_obj = mesh.surface_mesh(PREFIX + 'LoopLink', link_verts[0], Ch.breaking_bond_faces(rings=12), {
        'col': mb_col[around[1:3]][half], 'mark_w': ('FLOAT_VECTOR', mb_marks['mark_w'][around[1:3]][half]),
        'mark_col': ('FLOAT_VECTOR', mb_marks['mark_col'][around[1:3]][half])}, col_main)
    loop_obj.data.materials.append(mb_mat)
    play(loop_obj, link_verts, 1)

    # TEM-1 starts closed too: E197 is drawn where 1BTL has it, joined to 196 and 198, until both links break and it
    # goes (Guo's rule deletes it). The host's motion has no E197, so it moves with the mean of its two neighbours.
    tem_near = [int(np.nonzero((host['resi'] == Ch.INSERTION_RESIDUE + k) & (host['name'] == 'CA'))[0][0])
                for k in (-2, -1, 1, 2)]
    tem_breaking = track(FRAMES, [(1, 0.0), (TEM_OPENS[0], 0.0), (TEM_OPENS[1], 1.0), (FRAMES, 1.0)])
    tem_moves = np.stack([drawn(motion_tem, f)[tem_near] for f in range(TEM_OPENS[1])])
    tem_ca = np.insert(host['xyz'][tem_near] + tem_moves, 2, deleted_ca + tem_moves[:, 1:3].mean(1), axis=1)
    tem_link_verts = np.stack([Ch.removed_residue(c, Ct.COIL_SECTION[0], float(tem_breaking[f]))
                               for f, c in enumerate(tem_ca)])
    quarter = np.repeat([1, 1, 1, 2], tem_link_verts.shape[1] // 4)      # 196, E197 twice (in 196's orange), 198
    marked = np.repeat([1.0, 0.0, 0.0, 1.0], tem_link_verts.shape[1] // 4)[:, None]    # E197 keeps the fold's colour
    tem_loop = mesh.surface_mesh(PREFIX + 'TemLoop', tem_link_verts[0], Ch.removed_residue_faces(), {
        'col': tem_col[tem_near][quarter],
        'mark_w': ('FLOAT_VECTOR', tem_marks['mark_w'][tem_near][quarter] * marked),
        'mark_col': ('FLOAT_VECTOR', tem_marks['mark_col'][tem_near][quarter])}, col_main)
    tem_loop.data.materials.append(tem_mat)
    play(tem_loop, tem_link_verts, TEM_FADES[0])
    md = tem_loop.modifiers.new('Fade', 'NODES')
    md.node_group = fade_group(PREFIX)
    set_modifier_inputs(md, {'Control': ctl_fade})

    # Both folds breathe, so each junction's ends follow the two CA atoms they are attached to; a tube fixed in
    # the deposited position would leave visible gaps in the close-up.
    ride_ng = ride_group(PREFIX)
    ca_of = lambda t, r: int(np.nonzero((t['resi'] == r) & (t['name'] == 'CA'))[0][0])
    tem_ends = {r: ca_of(host, r) for r in (Ch.INSERTION_RESIDUE - 1, Ch.INSERTION_RESIDUE + 1)}
    mb_ends = {r: ca_of(mb, r) for r in (Ch.CUT_AFTER, Ch.CUT_AFTER + 1)}
    end_shift = {('tem', r): np.stack([drawn(motion_tem, f)[i] for f in range(FRAMES)]) for r, i in tem_ends.items()}
    mb_track = {r: np.stack([mb_world(f)[i] for f in range(FRAMES)]) for r, i in mb_ends.items()}
    end_shift.update({('mb', r): mb_track[r] - bca[r] for r in mb_ends})
    end_ctl = {}
    for (body, r), shift_ in end_shift.items():
        end_ctl[body, r] = SC.empty(f'{PREFIX}Ctl_End_{body}{r}', col_rig)
        for axis in range(3):
            bake(end_ctl[body, r], shift_[:, axis], axis)
    for obj, start_end in zip(junctions, ((('tem', Ch.INSERTION_RESIDUE - 1), ('mb', Ch.CUT_AFTER + 1)),
                                          (('mb', Ch.CUT_AFTER), ('tem', Ch.INSERTION_RESIDUE + 1)))):
        md = obj.modifiers.new('Ride', 'NODES')
        md.node_group = ride_ng
        set_modifier_inputs(md, {'Start': end_ctl[start_end[0]], 'End': end_ctl[start_end[1]]})
    junction_span = [np.linalg.norm(mb_track[m][JOINS[1]:] - (hca[t] + end_shift['tem', t][JOINS[1]:]), axis=1)
                     for t, m in ((Ch.INSERTION_RESIDUE - 1, Ch.CUT_AFTER + 1),
                                  (Ch.INSERTION_RESIDUE + 1, Ch.CUT_AFTER))]

    bind_dir = Ch._unit(mlkl_centre - mb_centre)
    lift, lift_gap = Ch.lift_direction(mlkl['xyz'], mb['xyz'], bind_dir)
    start = mlkl_centre + bind_dir * MLKL_APPROACH_A
    _, progress = Ch.approach_track(start, mlkl_centre, FRAMES, MLKL_LANDS, MLKL_LEAVES)
    approach = Ch.docking_path(start, mlkl_centre, lift, progress)
    _, semi = D.ellipsoid(mlkl_local)
    r_h = D.hydrodynamic_radius(mlkl_local)
    D_t, D_r_axes = D.perrin(semi, 310.0)
    D_r = float(np.mean(D_r_axes))
    shift, turn = D.rigid_brownian(np.random.default_rng(11), times[:APPROVED_FRAMES],
                                   rate[:APPROVED_FRAMES] * MLKL_MOTION['exposure_frames'], D_t, D_r, MLKL_MOTION['tether_t'], MLKL_MOTION['tether_r'],
                                   shutter='triangle')
    shift, turn = (np.pad(x, ((0, FRAMES - APPROVED_FRAMES), (0, 0)), mode='edge') for x in (shift, turn))

    # Once seated, MLKL's binding face moves with the monobody's: it carries the monobody's own mode shapes,
    # fading into MLKL's own modes away from the interface, so the deposited contacts hold as both breathe.
    weight_face, carried = Ch.shared_face(mlkl['xyz'], mb['xyz'], motion_mb['shapes'])
    held = np.clip((progress - 0.8) / 0.2, 0.0, 1.0)
    held = held * held * (3 - 2 * held)
    motion_mlkl = {**motion_mlkl,
                   'shapes': np.concatenate([motion_mlkl['shapes'] * (1 - weight_face)[:, None, None], carried],
                                            axis=2),
                   'q': np.hstack([motion_mlkl['q'], motion_mb['q'] * held[:, None]])}
    dyn_mlkl_mesh, _ = protein_dynamics(PREFIX + 'Mlkl', motion_mlkl, col_rig)

    contact = Ch.pair_distances(mlkl['xyz'], mb['xyz'])
    near_mlkl = np.nonzero(contact.min(1) < MLKL_MOTION['check_within'])[0]
    near_mb = np.nonzero(contact.min(0) < MLKL_MOTION['check_within'])[0]
    base_loc = approach + shift * (1 - progress)[:, None]
    mlkl_quat = [Matrix(D.rotation_matrix(turn[f] * (1 - progress[f])).tolist()).to_quaternion()
                 for f in range(FRAMES)]
    mlkl_rot = np.stack([np.array(q.to_matrix()) for q in mlkl_quat])

    def mlkl_shape(f):
        """Every MLKL atom on frame f (0-based) as drawn, relative to the object's origin."""
        return (mlkl_local + drawn(motion_mlkl, f)) @ mlkl_rot[f].T

    mlkl_loc = steer_clear(lambda f: mlkl_shape(f)[near_mlkl], base_loc, lambda f: mb_world(f)[near_mb],
                           MLKL_LEAVES, MLKL_MOTION)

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

    # The substrate, CENTA. The cut fragment on S70 is deposited (2ZQ9); the whole molecule is rebuilt from it.
    _, eye_end, aim_end, _, _ = path[-1]
    whole, broken, way_out, sub_report = Ch.centa_states(
        centa, dict(zip(ceo['name'], ceo['xyz'])), site, host['xyz'], eye_end - aim_end)
    n_sub = len(centa['name'])
    at = {str(k): i for i, k in enumerate(centa['name'])}
    leaving = np.array([at[k] for k in Ch.LEAVING])
    sub_centre = whole.mean(0)

    def ramp(a, b):
        return track(FRAMES, [(1, 0.0), (a, 0.0), (b, 1.0), (FRAMES, 1.0)])
    cutting, releasing, departing = ramp(*CLEAVES), ramp(*RELEASES), ramp(*DEPARTS)

    # Every atom's place on every frame, in stage coordinates: docking and diffusion, then the cut, the release
    # and the drift, all riding on S70's own thermal motion once docked, so the new bond stays joined to it.
    sub_track, sub_progress = Ch.approach_track(sub_centre + mouth * SUB_APPROACH_A, sub_centre, FRAMES,
                                                SUB_LANDS, SUB_LEAVES)
    _, sub_semi = D.ellipsoid(whole - sub_centre)
    sub_Dt, sub_Dr = D.perrin(sub_semi, 310.0)
    sub_shift, sub_turn = D.rigid_brownian(np.random.default_rng(23), times, rate * SUB_MOTION['exposure_frames'],
                                           float(sub_Dt), float(np.mean(sub_Dr)), SUB_MOTION['tether_t'],
                                           SUB_MOTION['tether_r'], shutter='triangle')
    sub_damp = (1 - sub_progress) + SUB_MOTION['bound_fraction'] * sub_progress * (1 - cutting)
    sub_loc = sub_track + sub_shift * (1 - sub_progress)[:, None]
    og_index = int(np.nonzero((host['resi'] == Ch.NUCLEOPHILE) & (host['name'] == 'OG'))[0][0])
    og_shift = np.stack([drawn(motion_tem, f)[og_index] for f in range(FRAMES)])
    og_track = site + og_shift
    spin = Ch._unit(np.cross(way_out, eye_end - aim_end))
    atoms = np.empty((FRAMES, n_sub, 3))
    for f in range(FRAMES):
        x = whole + (broken - whole) * cutting[f]
        if departing[f] > 0:
            mid = x[leaving].mean(0)
            x[leaving] = ((x[leaving] - mid) @ Ch._axis_rotation(spin, math.radians(EXIT_TURN_DEG) * departing[f]).T
                          + mid + way_out * Ch.EXIT_A * departing[f])
        turned = (x - sub_centre) @ D.rotation_matrix(sub_turn[f] * sub_damp[f]).T
        atoms[f] = turned + sub_loc[f] + og_shift[f] * sub_progress[f]

    special = [{at[a], at[b]} for a, b in (Ch.RING_BOND, Ch.RELEASE_BOND)]
    fixed_edges = [e for e in centa['edges'].tolist() if set(e) not in special]
    onset = Ch.bond_steps(centa['edges'], n_sub, [at[k] for k in Ch.RING_BOND])
    sub_colour = color.shade(rng, SUB_RGB, n_sub, 0.22, 1.0)
    sub_mat = product_material(PREFIX + 'Product', GLOW_RGB, specular=0.28, roughness=0.5, alpha='alpha')
    first = SUB_FADES[0]
    sub_obj = mesh.points_mesh(PREFIX + 'Substrate', atoms[first - 1], fixed_edges, {
        'radius': ('FLOAT', St.radii(centa['element']) * BALL_SCALE), 'onset': ('FLOAT', onset),
        'col': ('FLOAT_COLOR', sub_colour)}, col_main)
    parts = [(sub_obj, atoms, substrate_group(PREFIX, 'Substrate', True))]
    bond_ng = substrate_group(PREFIX, 'BreakingBond', False)
    # Two bonds that break and one that forms: u is 0 for a whole bond and 1 for none.
    for label, a, b, u, lights in (
            ('RingBond', atoms[:, at['C8']], atoms[:, at['N5']], cutting, 0.0),
            ('ReleaseBond', atoms[:, at["C3'"]], atoms[:, at['SL']], releasing, onset[at['SL']]),
            ('EsterBond', og_track, atoms[:, at['C8']], 1 - cutting, 0.0)):
        verts = np.stack([Ch.breaking_bond(a[f], b[f], STICK_RADIUS, float(u[f])) for f in range(FRAMES)])
        n_v = verts.shape[1]
        obj = mesh.surface_mesh(PREFIX + label, verts[first - 1], Ch.breaking_bond_faces(), {
            'col': np.tile(sub_colour.mean(0), (n_v, 1)), 'onset': ('FLOAT', np.full(n_v, lights))}, col_main)
        parts.append((obj, verts, bond_ng))
    for obj, where, group in parts:
        play(obj, where, first)
        md = obj.modifiers.new('Draw', 'NODES')
        md.node_group = group
        set_modifier_inputs(md, {'Material': sub_mat, 'Control': ctl_sub})
        if group is bond_ng:
            obj.data.materials.append(sub_mat)

    # ------------------------------------------------------------------ choreography
    bake(ctl_cut, cut_amount, 1)
    bake(ctl_grow, track(FRAMES, [(1, 0.0), (LINK_GROWS[0], 0.0), (LINK_GROWS[1], 1.0), (FRAMES, 1.0)]), 0)
    bake(ctl_join, track(FRAMES, [(1, 0.0), (JOINS[0], 0.0), (JOINS[1], 1.0), (FRAMES, 1.0)]), 0)
    bake(ctl_fade, track(FRAMES, [(1, 0.0), (TEM_FADES[0], 0.0), (TEM_FADES[1], 1.0), (FRAMES, 1.0)]), 0)
    bake(ctl_site, track(FRAMES, [(1, 0.0), (SITE_SHOWS[0], 0.0), (SITE_SHOWS[1], 1.0), (FRAMES, 1.0)]), 0)
    glow_track = ramp(*GLOWS)
    bake(ctl_sub, ramp(*SUB_FADES), 0)
    bake(ctl_sub, glow_track * (1 + GLOW_EDGE), 1)

    glow = bpy.data.objects.new(PREFIX + 'Glow', bpy.data.lights.new(PREFIX + 'Glow', 'POINT'))
    glow.data.color, glow.data.shadow_soft_size = color.lin(GLOW_RGB), 3.0
    glow.location = broken[at['C8']]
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
    def ride(point):
        """A point of the monobody's own frame, in the world on every frame."""
        return np.einsum('fij,j->fi', mb_rot, point) + mb_loc

    # The substrate's pointer lands on its outermost ring atom, so the leader does not cross the molecule.
    across = Ch._unit(np.cross(aim_end - eye_end, [0.0, 0.0, 1.0]))
    rings = [at[k] for k in ('CL1', 'CL2', 'CL3', 'CL4', 'CL5', 'CL6')]
    sub_edge = rings[int(np.argmin(whole[rings] @ across))]
    anchors = {'loops': ride(np.array([bca[r] for r in facts['epitope_measured']]).mean(0) - mb_centre),
               'cut': ride(cut_point - mb_centre), 'linker': ride(arc[len(arc) // 2]),
               'mlkl': mlkl_loc, 'site': site, 'substrate': atoms[:, sub_edge]}
    spec = {'ink': INK, 'halo': HALO, 'shot_ink': [(1, 'light')],
            'captions': list(CAPTIONS),
            'times': list(TIMES),
            'captions_right_from': CAPTIONS_RIGHT_FROM, 'tags_left_from': TIMES_LEFT_FROM,
            'pointers': [(40, MONO[1], 'loops', 'BC · DE · FG loops', PTR_LOOPS),
                         (CUT[0] + 24, CUT[1], 'cut', 'G71', PTR_CUT),
                         (LINK[0] + 24, INSERT[0], 'linker', '18-residue cp linker', PTR_LINKER),
                         (BIND[0] + 30, BIND[1], 'mlkl', 'MLKL pseudokinase domain', PTR_MLKL),
                         (CLEAVE[0] + 54, FRAMES, 'site', 'Ser70', PTR_SITE),
                         (SUB_LANDS + 6, CLEAVES[0], 'substrate', 'Substrate', PTR_SUB)]}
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
        d = np.stack([drawn(motion_mb, f) for f in range(a - 1, b)])
        r = np.sqrt(((d - d.mean(0)) ** 2).sum(2).mean(0))
        on = np.isin(mb['resi'], loops) & back
        return {'gain': round(float(envelope[a - 1:b].mean()), 2),
                'loops_rmsf_A': round(float(np.median(r[on])), 2),
                'fold_rmsf_A': round(float(np.median(r[~np.isin(mb['resi'], loops) & back])), 2)}

    def mlkl_gap(f):
        return float(Ch.pair_distances(mlkl_shape(f - 1) + mlkl_loc[f - 1], mb_world(f - 1)).min())

    swept = {f: mlkl_gap(f) for f in range(MLKL_LEAVES, FRAMES + 1)}
    worst_f = min(swept, key=swept.get)
    steps = np.linalg.norm(np.diff(mlkl_loc, axis=0), axis=1)

    # Does the cassette cross the body of TEM-1 on its way in?
    travel_gap = min(float(Ch.pair_distances(mb_world(f), host['xyz'] + drawn(motion_tem, f)).min())
                     for f in range(TRAVELS[0] - 1, TRAVELS[1] + 1, 2))
    link_world = np.array([laxis @ mb_rot[f].T + mb_loc[f] for f in range(TRAVELS[1] - 1, FRAMES, 16)])
    # Does turning the barrel actually bring the join to the lens? -1 is straight at the camera.
    _, eye_s, look_s, _, _ = path[show_at - 1]
    to_eye = Ch._unit(eye_s - look_s)
    arc_dot_before = float(Ch._unit(R_bench @ Ch._unit(arc[len(arc) // 2])) @ to_eye)
    arc_dot_shown = float(Ch._unit(mb_rot[show_at - 1] @ Ch._unit(arc[len(arc) // 2])) @ to_eye)
    thermal = np.stack([drawn(motion_mb, f) for f in range(0, FRAMES, 12)])

    def substrate_checks():
        rest_length = np.linalg.norm(whole[[a for a, _ in fixed_edges]] - whole[[b for _, b in fixed_edges]], axis=1)
        length = np.linalg.norm(atoms[:, [a for a, _ in fixed_edges]] - atoms[:, [b for _, b in fixed_edges]], axis=2)
        away = np.linalg.norm(host['xyz'] - site, axis=1) > 2.6            # not S70's own side chain
        gaps = {f: float(Ch.pair_distances(atoms[f - 1], (host['xyz'] + drawn(motion_tem, f - 1))[away]).min())
                for f in range(SUB_FADES[0], FRAMES + 1, 3)}
        close = min(gaps, key=gaps.get)
        ends = atoms[-1]
        return {'worst_bond_strain_A': round(float(np.abs(length - rest_length).max()), 2),
                'closest_to_tem1_A': round(gaps[close], 2), 'closest_frame': close,
                'closest_once_docked_A': round(min(v for f, v in gaps.items() if f >= SUB_LANDS), 2),
                'ester_bond_end_A': round(float(np.linalg.norm(ends[at['C8']] - og_track[-1])), 2),
                'ring_gap_end_A': round(float(np.linalg.norm(ends[at['C8']] - ends[at['N5']])), 2),
                'release_gap_end_A': round(float(np.linalg.norm(ends[at["C3'"]] - ends[at['SL']])), 2)}

    return {
        'blender': bpy.app.version_string, 'scene': scene.name, 'frames': FRAMES, 'fps': FPS,
        'structures': {
            Ch.MB_PDB: {'method': St.method(cx_lines), 'resolution_A': St.item(cx_lines, '_refine.ls_d_res_high'),
                        'monobody_atoms': len(mb['name']), 'mlkl_atoms': len(mlkl['name'])},
            Ch.TEM_PDB: {'method': St.method(hx_lines), 'resolution_A': St.item(hx_lines, '_refine.ls_d_res_high'),
                         'atoms': len(host['name']), 'residue_197': 'deleted (Guo rule)'},
            Ch.ACYL_PDB: {'method': St.method(ax_lines), 'resolution_A': St.item(ax_lines, '_refine.ls_d_res_high'),
                          'used_for': 'where the pocket opens, when the stage is posed; not drawn'},
            Ch.CUT_PDB: {'method': St.method(kx_lines), 'resolution_A': St.item(kx_lines, '_refine.ls_d_res_high'),
                         'ligand': Ch.CUT_LIGAND, 'onto_1BTL': cut_fit}},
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
            'loop_closed_until_frame': CUT_BREAKS[0], 'loop_broken_by_frame': CUT_BREAKS[1],
            'closed_loop_span_max_A': round(float(np.linalg.norm(
                loop_ca[:CUT_BREAKS[0], 1] - loop_ca[:CUT_BREAKS[0], 2], axis=1).max()), 2),
            'bond_strain_away_from_cut_A': round(Ch.max_bond_strain(mb_local, cut_off, mb_edges[~at_cut]), 2),
            'max_atom_move_A': round(float(np.linalg.norm(cut_off, axis=1).max()), 2)},
        'insertion_loop': {'closed_until_frame': TEM_OPENS[0], 'open_by_frame': TEM_OPENS[1],
                           'fully_visible_from_frame': TEM_FADES[1],
                           'closed_ca_steps_max_A': np.linalg.norm(
                               np.diff(tem_ca[:TEM_OPENS[0], 1:4], axis=1), axis=2).max(0).round(2).tolist(),
                           'open_gap_A': round(float(np.linalg.norm(hca[Ch.INSERTION_RESIDUE + 1]
                                                                    - hca[Ch.INSERTION_RESIDUE - 1])), 2),
                           'cassette_still_to_travel_A': round(float(np.linalg.norm(
                               mb_loc[TEM_OPENS[1] - 1] - mb_centre)), 1)},
        'junctions_A': {'tem1_196_to_mb_71': round(float(np.linalg.norm(hca[Ch.INSERTION_RESIDUE - 1]
                                                                        - bca[Ch.CUT_AFTER + 1])), 1),
                        'mb_70_to_tem1_198': round(float(np.linalg.norm(bca[Ch.CUT_AFTER]
                                                                        - hca[Ch.INSERTION_RESIDUE + 1])), 1),
                        'moving_span_max': [round(float(d.max()), 1) for d in junction_span],
                        'one_glycine_reach_A': Ch.GLYCINE_REACH_A,
                        'drawn_from_frame': JOINS[0]},
        'presentation': {'linker_shown_frames': [SHOWS_LINKER[0], SHOWS_LINKER[3]],
                         'arc_to_camera_before': round(arc_dot_before, 2),
                         'arc_to_camera_shown': round(arc_dot_shown, 2)},
        'cp_linker': {'span_A': round(float(np.linalg.norm(arc[-1] - arc[0])), 1),
                      'drawn_from': f'residue {Ch.MB_RANGE[0]} (old N) to {Ch.MB_RANGE[1]} (old C)',
                      'drawn_over_frames': list(LINK_GROWS),
                      # The drawn arc must start and end on the termini it claims to join.
                      'start_to_resi_%d_A' % Ch.MB_RANGE[0]: round(float(np.linalg.norm(
                          arc[0] - (bca[Ch.MB_RANGE[0]] - mb_centre))), 2),
                      'end_to_resi_%d_A' % Ch.MB_RANGE[1]: round(float(np.linalg.norm(
                          arc[-1] - (bca[Ch.MB_RANGE[1]] - mb_centre))), 2),
                      # And the model it stands for must have no break across that span.
                      'model_chain_breaks': Ch.chain_gaps(model, cassette['head_model'][1],
                                                          cassette['tail_model'][0]),
                      'model_contour_A': round(sum(float(np.linalg.norm(mca[r + 1] - mca[r]))
                                                   for r in range(cassette['head_model'][1],
                                                                  cassette['tail_model'][0])), 1),
                      'contour_A': round(Ch.contour_length(arc), 1),
                      'residues_by_span_rule': facts['linker_residues_by_rule'],
                      'residues_used': Ch.CP_LINKER_RESIDUES,
                      'model_path_plddt': confidence['cp_linker']},
        'substrate': {**sub_report, **substrate_checks()},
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
                        'face_atoms_shared': int((weight_face > 0.5).sum()),
                        'lift_off': {'closest_A': round(lift_gap, 2), 'from_line_of_centres_deg': round(
                            math.degrees(math.acos(float(np.clip(lift @ bind_dir, -1, 1)))), 0)},
                        'largest_correction_A': round(float(np.linalg.norm(mlkl_loc - base_loc, axis=1).max()), 2),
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
