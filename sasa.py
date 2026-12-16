"""Solvent-accessible surface area by the Shrake-Rupley algorithm.

Roll a water-sized probe over the molecule and measure the area its centre can
reach. The implementation is numerical integration: cover each atom's expanded
sphere with test points, and count the ones no neighbour buries.
"""
import numpy as np


# Mean residue volumes in cubic Angstrom (Zamyatnin, 1972), turned into the
# radius of a sphere of the same volume. A C-alpha-only model needs one number
# per residue, and this is the least arbitrary one.
RESIDUE_VOLUME = {
    "G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1, "P": 112.7,
    "N": 114.1, "T": 116.1, "E": 138.4, "V": 140.0, "Q": 143.8, "H": 153.2,
    "M": 162.9, "I": 166.7, "L": 166.7, "K": 168.6, "R": 173.4, "F": 189.9,
    "Y": 193.6, "W": 227.8,
}
RESIDUE_RADIUS = {aa: (3 * v / (4 * np.pi)) ** (1 / 3)
                  for aa, v in sorted(RESIDUE_VOLUME.items())}


def sphere_points(n):
    """n roughly evenly spaced points on a unit sphere, by the golden-angle
    spiral. Deterministic, which Monte-Carlo sampling is not."""
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.column_stack([np.cos(theta) * np.sin(phi),
                            np.sin(theta) * np.sin(phi),
                            np.cos(phi)])


def shrake_rupley(coords, radii, probe=1.4, n_points=240):
    """Per-atom solvent-accessible area, in square Angstrom.

    For atom i, put n_points on the sphere of radius r_i + probe. A point is
    accessible if it falls inside no neighbour's expanded sphere. The area is
    then (accessible fraction) x 4*pi*(r_i + probe)^2.
    """
    coords = np.asarray(coords, float)
    radii = np.asarray(radii, float)
    expanded = radii + probe
    unit = sphere_points(n_points)
    out = np.zeros(len(coords))
    # Only atoms whose expanded spheres could touch can bury each other.
    cutoff = 2 * expanded.max()
    for i in range(len(coords)):
        d = np.linalg.norm(coords - coords[i], axis=1)
        near = np.flatnonzero((d < cutoff) & (d > 0))
        test = coords[i] + unit * expanded[i]
        if len(near):
            dist = np.linalg.norm(test[:, None, :] - coords[near][None, :, :], axis=2)
            accessible = (dist >= expanded[near][None, :]).all(axis=1)
        else:
            accessible = np.ones(n_points, dtype=bool)
        out[i] = accessible.mean() * 4 * np.pi * expanded[i] ** 2
    return out


def neighbour_count(coords, cutoff=10.0):
    """The cheap proxy: how many residues sit within `cutoff` Angstrom."""
    coords = np.asarray(coords, float)
    d = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=2)
    return ((d < cutoff).sum(axis=1) - 1).astype(float)


def relative_sasa(sasa, radii, probe=1.4):
    """SASA as a fraction of the same sphere alone in solution. Below about
    0.25 is the usual definition of 'buried'."""
    return sasa / (4 * np.pi * (np.asarray(radii, float) + probe) ** 2)


def simulate_backbone(rng, n_residues=100, bond=3.8, persistence=0.88,
                      pull=0.02):
    """A globular C-alpha trace: fixed-length steps with directional memory and
    a gentle pull towards the centre of mass."""
    pos = np.zeros((n_residues, 3))
    direction = rng.normal(size=3)
    direction /= np.linalg.norm(direction)
    for i in range(1, n_residues):
        step = persistence * direction + (1 - persistence) * rng.normal(size=3) * 3
        step -= pull * (pos[i - 1] - pos[:i].mean(axis=0))
        step /= np.linalg.norm(step)
        pos[i] = pos[i - 1] + bond * step
        direction = step
    return pos
