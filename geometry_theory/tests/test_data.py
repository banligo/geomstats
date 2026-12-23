"""Check the CSV files against the definitions in the paper.

1. Every shape kernel f_lmgh(x) is compared with a numerical integral of F W over
   the Hessian eigenvalues and, for the Minkowski functionals, the gradient
   direction. F is built from data/angular_polynomials.csv.
2. The means of the example fields are compared with reference_values.csv, which
   was computed with 40 digits by the Wolfram Language reader.

    python test_data.py

Requires numpy and scipy.
"""

import csv
import math
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.special import eval_genlaguerre

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import geomstat_o4 as gs  # noqa: E402

ANGULAR = defaultdict(list)
with open(gs.DATA / "angular_polynomials.csv", newline="") as file:
    for line in csv.DictReader(file):
        ANGULAR[int(line["d"]), tuple(int(line[name]) for name in "mgh")].append(
            (tuple(int(line[name]) for name in ("J2", "J3", "q1", "Q2")), float(Fraction(line["coefficient"]))))


def shape_factor(d, sector, *invariants):
    """F_lmgh at unit gradient, for the invariants J2, J3, q1, Q2."""
    l, m, g, h = sector
    half = (d - 1) * (d + 2) / 4
    angular = sum(c * math.prod(x**n for x, n in zip(invariants, powers)) for powers, c in ANGULAR[d, (m, g, h)])
    return (-1) ** l * eval_genlaguerre(l, half + 3 * m + g + 2 * h - 1, half * invariants[0]) * angular


NODE, WEIGHT = np.polynomial.legendre.leggauss(40)


def piecewise(points, low, high):
    edges = np.sort(np.clip(np.stack([low, *points, high], -1), low[..., None], high[..., None]), -1)
    half = np.diff(edges)[..., None] / 2
    return ((edges[..., :-1, None] + half * (NODE + 1)).reshape(*low.shape, -1),
            (half * WEIGHT).reshape(*low.shape, -1))


def eigenvalues(d, x):
    """Traceless eigenvalues of -zeta in decreasing order and their Gaussian weight at fixed x."""
    zero = np.zeros(1)
    y, w = piecewise([abs(x) / 4 + zero, abs(x) / 2 + zero], zero, zero + 5)
    y, w = y[0], w[0]
    if d == 2:
        return np.array([y, -y]), w * 8 * y * np.exp(-4 * y**2)
    z, wz = piecewise([x / 2 + 0 * y, 3 * y - x, -x - 3 * y], -y, y)
    y, w = y[:, None], w[:, None] * wz
    weight = 9 * 5**2.5 / math.sqrt(2 * math.pi) * np.exp(-2.5 * (3 * y**2 + z**2)) * y * (y**2 - z**2)
    return np.array([(z + 3 * y) / 3, -2 * z / 3, (z - 3 * y) / 3]), w * weight


def directions(d):
    """Squared components of the unit vector n and weights of the average over n."""
    phi = 2 * math.pi * (np.arange(16) + 0.5) / 16
    if d == 2:
        return np.array([np.cos(phi) ** 2, np.sin(phi) ** 2]), np.full(16, 1 / 16)
    c, w = np.polynomial.legendre.leggauss(8)
    c, phi = np.meshgrid(c, phi, indexing="ij")
    return (np.array([(1 - c**2) * np.cos(phi) ** 2, (1 - c**2) * np.sin(phi) ** 2, c**2]).reshape(3, -1),
            np.repeat(w / 2, 16) / 16)


def kernel(observable, d, sector, x):
    traceless, weight = eigenvalues(d, x)
    lam = x / d + traceless
    J2 = d / (d - 1) * np.sum(traceless**2, 0)
    J3 = -4.5 * np.sum(traceless**3, 0) if d == 3 else 0 * J2
    if observable[0] == "V":
        n2, wn = directions(d)
        q1 = -np.tensordot(n2, traceless, (0, 0))
        Q2 = np.tensordot(n2, traceless**2, (0, 0)) - 2 * J2 / 9 if d == 3 else 0 * q1
        W = {"V0": 1, "V1": 1, "V2": 2 * x / 3 + q1,
             "V3": x / 2 + q1 if d == 2 else (x**2 - J2) / 9 + x * q1 / 3 + Q2}[observable]
        average = np.tensordot(wn, W * shape_factor(d, sector, J2, J3, q1, Q2), (0, 0))
        return np.sum(weight * average)
    if observable[0] == "r":
        # the signature counts the negative lambda, the positive eigenvalues of zeta
        W = np.abs(np.prod(lam, 0)) * (np.sum(lam < 0, 0) == int(observable[3]))
        return np.sum(weight * W * shape_factor(d, sector, J2, J3, 0 * J2, 0 * J2))
    along, across = (d - 1, slice(0, d - 1)) if observable == "L1" else (0, slice(1, d))
    W = np.abs(np.prod(lam[across], 0)) * np.all(lam[across] > 0 if observable == "L1" else lam[across] < 0, 0)
    q1 = -traceless[along]
    Q2 = q1**2 - 2 * J2 / 9 if d == 3 else 0 * q1
    return np.sum(weight * W * shape_factor(d, sector, J2, J3, q1, Q2))


def main():
    points = np.array([-2.1, -0.8, 0.5, 1.7])
    error = 0
    for observable, d, sector in gs.shape_kernels():
        integral = np.array([kernel(observable, d, sector, x) for x in points])
        difference = np.abs(gs.shape_kernel(observable, d, sector, points) - integral)
        error = max(error, np.max(difference) / max(1, np.max(np.abs(integral))))
    kernels = error < 1e-10
    print(f"{len(gs.shape_kernels())} shape kernels against their definitions: largest difference {error:.1e}")

    parameters = {d: gs.read_parameters(ROOT / "examples" / f"lognormal_{d}d.csv") for d in (2, 3)}
    error = count = 0
    with open(Path(__file__).with_name("reference_values.csv"), newline="") as table:
        for row in csv.DictReader(table):
            d = int(row["d"])
            reference = np.array([float(row[f"order{r}"]) for r in range(5)])
            value = gs.mean(row["observable"], d, float(row["nu"]), parameters[d])[:, 0]
            error = max(error, np.max(np.abs(value - reference)) / np.max(np.abs(reference)))
            count += 1
    values = error < 1e-10
    print(f"{count} reference values: largest relative difference {error:.1e}")
    print("PASSED" if kernels and values else "FAILED")
    return 0 if kernels and values else 1


if __name__ == "__main__":
    sys.exit(main())
