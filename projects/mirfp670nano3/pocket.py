"""miRFP670nano3 (PDB 7LSC) science for the shot: pure numpy, tested in tests/test_mirfp670nano3.py.

- `facts(t)`: what the film depends on, measured from the deposited model of one chain: the biliverdin (component
  JRA) atom count, its thioether link to Cys86 (SG - CAC), the chain's residue range and gaps.
- `open_direction(X, focus, blockers)`: the side from which the chromophore is least hidden by the fold, for the
  camera to look in from: directions on a sphere scored by the atoms within a cylinder along each ray.
"""
import numpy as np

BV, BV_LINK = 'JRA', 'CAC'          # biliverdin as deposited in 7LSC, and its atom bonded to Cys SG


def facts(t, chain='B', cys=86):
    """Measured facts for one chain of an atom table (first conformer)."""
    bv = (t['chain'] == chain) & (t['resn'] == BV)
    sg = (t['chain'] == chain) & (t['resi'] == cys) & (t['resn'] == 'CYS') & (t['name'] == 'SG')
    cac = bv & (t['name'] == BV_LINK)
    ca = (t['chain'] == chain) & (t['name'] == 'CA')
    resi = np.sort(np.unique(t['resi'][ca]))
    gaps = [(int(a), int(b)) for a, b in zip(resi[:-1], resi[1:]) if b - a > 1]
    link = float(np.linalg.norm(t['xyz'][sg][0] - t['xyz'][cac][0])) if sg.any() and cac.any() else None
    return {'bv_atoms': int(bv.sum()), 'bv_resi': sorted({int(r) for r in t['resi'][bv]}),
            'cys_sg_bv_cac_A': None if link is None else round(link, 3),
            'residues': int(len(resi)), 'first': int(resi[0]), 'last': int(resi[-1]), 'gaps': gaps}


def sphere_directions(n=2000):
    """Near-uniform unit vectors (Fibonacci lattice)."""
    k = np.arange(n) + 0.5
    z = 1 - 2 * k / n
    phi = np.pi * (1 + 5 ** 0.5) * k
    r = np.sqrt(1 - z * z)
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], 1)


def occlusion(X, focus, dirs, radius=4.0, start=3.0, reach=30.0):
    """For each direction, the number of atoms of X within `radius` of the ray from `focus`, between `start` and
    `reach` A along it: how much of the fold stands between a camera on that side and the chromophore."""
    v = np.asarray(X, float) - focus
    along = v @ dirs.T                                     # (atoms, dirs)
    perp2 = (v * v).sum(1)[:, None] - along ** 2
    inside = (along > start) & (along < reach) & (perp2 < radius * radius)
    return inside.sum(0)


def open_direction(X, focus, n=2000, radius=4.0, start=3.0, reach=30.0, smooth_deg=20.0):
    """The most open side: occlusion smoothed over neighbouring directions (within `smooth_deg`), so the camera
    gets a broad window rather than a pinhole. Returns (unit vector, its raw occlusion, the median occlusion)."""
    dirs = sphere_directions(n)
    occ = occlusion(X, focus, dirs, radius, start, reach).astype(float)
    near = (dirs @ dirs.T) > np.cos(np.radians(smooth_deg))
    score = (near * occ[None]).sum(1) / near.sum(1)
    best = int(np.argmin(score))
    return dirs[best], int(occ[best]), float(np.median(occ))
