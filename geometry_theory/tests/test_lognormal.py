"""Compare the series with exact means of a lognormal field.

The field is alpha = [exp(t g - t^2/2) - 1]/epsilon with t^2 = ln(1 + epsilon^2),
where g is a Gaussian field with unit variance, sigma_1 = 1 and spectral ratio
gamma_g. Its cumulants follow from Wick's theorem. The exact means are

  Minkowski functionals   those of g at the mapped threshold nu_g,
  critical points         those of g at nu_g, times d nu_g/d nu,
  ridges and valleys      a numerical integral over the eigenvalues of the mapped
                          Hessian and the gradient along the line.

After the contributions of orders 0, ..., r the residual must scale as
epsilon^(r+1). The cumulants must also satisfy data/cumulant_reductions.csv.
Only the CSV files and the definitions in the paper are used.

    python test_lognormal.py                       run the test (a few seconds)
    python test_lognormal.py --parameters 0.3 0.6  write ../examples/lognormal_*.csv
                                                   for epsilon = 0.3, gamma_g = 0.6

Requires numpy, scipy and mpmath.
"""

import csv
import itertools
import math
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
from mpmath import mp, mpf

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import geomstat_o4 as gs  # noqa: E402

mp.dps = 50


def cumulants(d, epsilon, gamma_g, dependent=False):
    """sigma_0, sigma_1, sigma_2 and the generalized cumulants of epsilon*alpha.

    Only the independent cumulants are included unless `dependent` is set."""
    variance = 1 + mpf(epsilon) ** 2
    t2 = mp.log(variance)
    t = mp.sqrt(t2)
    gradient = mpf(1) / d                              # <g_i g_i>, no sum
    hessian = 1 / (mpf(gamma_g) ** 2 * d * (d + 2))    # <g_12 g_12>

    def covariance(a, b):
        if len(a) != len(b):
            return 0
        if len(a) == 1:
            return gradient * (a == b)
        (i, j), (k, l) = a, b
        return hessian * ((i == j) * (k == l) + (i == k) * (j == l) + (i == l) * (j == k))

    @lru_cache(None)
    def wick(factors):
        if not factors:
            return mpf(1)
        if len(factors) % 2:
            return mpf(0)
        return sum((covariance(factors[0], factors[n]) * wick(factors[1:n] + factors[n + 1:])
                    for n in range(1, len(factors)) if covariance(factors[0], factors[n])), mpf(0))

    @lru_cache(None)
    def moment(slots):
        """Mean of a product of derivatives of exp(t g - t^2/2).

        A slot is (), (i,) or (i, j). The exponential shifts the mean of g_ij."""
        q = len(slots)
        terms = {(): mpf(1)}
        for slot in slots:
            if slot == ():
                continue
            options = [(t, (slot,))]
            if len(slot) == 2:
                options.append((t2, ((slot[0],), (slot[1],))))
                if slot[0] == slot[1]:
                    options.append((-q * t2 * gradient, ()))
            new = {}
            for (old, value), (number, factor) in itertools.product(terms.items(), options):
                key = tuple(sorted(old + factor))
                new[key] = new.get(key, 0) + value * number
            terms = new
        return variance ** (q * (q - 1) // 2) * sum(value * wick(key) for key, value in terms.items())

    @lru_cache(None)
    def connected(slots):
        rest = slots[1:]
        value = moment(slots)
        for size in range(len(rest)):
            for chosen in itertools.combinations(range(len(rest)), size):
                block = (slots[0],) + tuple(rest[n] for n in chosen)
                other = tuple(rest[n] for n in range(len(rest)) if n not in chosen)
                value -= connected(block) * moment(other)
        return value

    def contraction(powers):
        """Connected average of f^e1 tau1^e2 tau2^e3 tau3^e4 omega0^e5 omega1^e6 omega2^e7."""
        pair = lambda i, j: (min(i, j), max(i, j))
        chains = {1: (1, lambda i: [pair(i, i)]), 2: (2, lambda i, j: [pair(i, j)] * 2),
                  3: (3, lambda i, j, k: [pair(i, j), pair(j, k), pair(k, i)]), 4: (1, lambda i: [(i,)] * 2),
                  5: (2, lambda i, j: [(i,), pair(i, j), (j,)]), 6: (3, lambda i, j, k: [(i,), pair(i, j), pair(j, k), (k,)])}
        factors = [chains[n] for n in range(1, 7) for _ in range(powers[n])]
        counts = {}
        for index in itertools.product(range(d), repeat=sum(size for size, _ in factors)):
            slots, position = [()] * powers[0], 0
            for size, chain in factors:
                slots += chain(*index[position: position + size])
                position += size
            key = tuple(sorted(slots))
            counts[key] = counts.get(key, 0) + 1
        return sum(number * connected(key) for key, number in counts.items())

    result = {"sigma0": mp.sqrt(contraction((2, 0, 0, 0, 0, 0, 0))), "sigma1": mp.sqrt(contraction((0, 0, 0, 0, 1, 0, 0))),
              "sigma2": mp.sqrt(contraction((0, 2, 0, 0, 0, 0, 0)))}
    with open(gs.DATA / "cumulants.csv", newline="") as file:
        for row in csv.DictReader(file):
            if dependent or row[f"independent_{d}d"] == "1":
                p, s = int(row["p"]), int(row["s"])
                powers = tuple(int(row[name]) for name in ("f", "tau1", "tau2", "tau3", "omega0", "omega1", "omega2"))
                result[row["name"]] = contraction(powers) / (
                    result["sigma0"] ** (2 * p - 2 - 2 * s) * result["sigma1"] ** (2 * s))
    return result


NODE, WEIGHT = np.polynomial.legendre.leggauss(28)


def piecewise(points, low, high):
    """Gauss-Legendre nodes and weights on [low, high], split at the given points."""
    edges = np.sort(np.clip(np.stack([low, *points, high], -1), low[..., None], high[..., None]), -1)
    half = np.diff(edges)[..., None] / 2
    return ((edges[..., :-1, None] + half * (NODE + 1)).reshape(*low.shape, -1),
            (half * WEIGHT).reshape(*low.shape, -1))


def line_density(observable, d, nu, t, gamma):
    """Stiff length density of exp(t g) per unit nu_g, at g = nu.

    With lambda the eigenvalues of minus the Hessian of g, the eigenvalue along
    the gradient of the mapped field is lowered by c = t gamma eta^2 relative to
    the transverse ones. Its eigenvectors turn with the transverse gradient, and
    the delta function then gives the eigenvalue gaps of the mapped Hessian.
    The valley follows from the ridge by reversing the signs of x and c."""
    width = math.sqrt(1 - gamma**2)
    node, weight = np.polynomial.legendre.leggauss(48)
    eta, weight_eta = 3.75 * (node + 1), 7.5 * weight    # even in eta
    sign = 1 if observable == "L1" else -1
    shift = sign * t * gamma * eta**2
    x, weight_x = piecewise([n * shift for n in (-2, -1, 0, 0.5, 1, 2, 3, 4)],
                            np.full_like(eta, gamma * nu - 9 * width), np.full_like(eta, gamma * nu + 9 * width))
    density = np.exp(-nu**2 / 2 - (x - gamma * nu) ** 2 / (2 * width**2)) / (2 * math.pi * width)
    c = np.broadcast_to(shift[:, None], x.shape)
    x = sign * x
    low = np.maximum(-x, -c)
    high = np.maximum(low, 0) + 7
    if d == 2:
        # s = transverse minus longitudinal eigenvalue
        s, w = piecewise([0 * x], low, high)
        inner = 2 * (s + c[..., None]) * np.exp(-s**2) * (x[..., None] + s) / 2
    else:
        # transverse eigenvalues (x+r)/3 +- q, longitudinal (x-2r)/3; the q integral is analytic
        r, w = piecewise([(x - 3 * c) / 2, -c / 2, x / 2, -x / 4, 0 * x], low, high)
        gap, total = (r + c[..., None]) ** 2, (x[..., None] + r) ** 2
        top = np.maximum(np.minimum(r + c[..., None], (x[..., None] + r) / 3), 0) ** 2
        a = 7.5

        def primitive(v):
            value, slope = (gap - v) * (total - 9 * v), -(total - 9 * v) - 9 * (gap - v)
            return -np.exp(-a * v) * (value / a + slope / a**2 + 18 / a**3) / 2

        inner = 5**2.5 / math.sqrt(2 * math.pi) * np.exp(-2.5 * r**2) * (primitive(top) - primitive(0 * r))
    kernel = np.sum(w * inner, -1)
    gaussian = (d / (2 * math.pi)) ** (d / 2) * np.exp(-d * eta**2 / 2)
    return gamma ** (1 - d) * np.sum(weight_eta * gaussian * np.sum(weight_x * density * kernel, -1))


def exact_mean(observable, d, nu, epsilon, gamma_g):
    t = math.sqrt(math.log1p(epsilon**2))
    nu_g = (math.log1p(epsilon * nu) + t**2 / 2) / t
    slope = epsilon / (t * (1 + epsilon * nu))
    if observable[0] == "L":
        return slope * line_density(observable, d, nu_g, t, gamma_g)
    gaussian = gs.mean(observable, d, nu_g, {"sigma0": 1, "sigma1": 1, "sigma2": 1 / gamma_g}, max_order=0)[0, 0]
    return gaussian if observable[0] == "V" else slope * gaussian


def reductions(d, values):
    """Number of the relations among the cumulants and their largest violation."""
    difference = {}
    with open(gs.DATA / "cumulant_reductions.csv", newline="") as file:
        for row in csv.DictReader(file):
            if int(row["d"]) == d:
                number = Fraction(row["coefficient"])
                name = row["dependent"]
                difference[name] = difference.get(name, values[name]) - values[row["independent"]] * number.numerator / number.denominator
    return len(difference), max(abs(value) for value in difference.values())


def main():
    gamma_g, steps, thresholds = 0.6, (0.02, 0.04), (-1.5, -0.5, 0.5, 1.5, 2.5)
    passed = True
    for d in (2, 3):
        count, violation = reductions(d, cumulants(d, "0.3", str(gamma_g), dependent=True))
        passed &= violation < 1e-30
        print(f"{d}D: {count} relations among the cumulants, largest violation {float(violation):.1e}")
    print("Residual relative to the exact mean at epsilon = 0.04 after orders 0-4, and its power of epsilon (expected 1-5)")
    for d in (2, 3):
        parameters = [{name: float(value) for name, value in cumulants(d, str(step), str(gamma_g)).items()} for step in steps]
        for observable in gs.OBSERVABLES[d]:
            residual = []
            for step, values in zip(steps, parameters):
                exact = np.array([exact_mean(observable, d, nu, step, gamma_g) for nu in thresholds])
                series = np.cumsum(gs.mean(observable, d, thresholds, values), axis=0)
                residual.append(np.sqrt(np.mean((series - exact) ** 2, axis=1) / np.mean(exact**2)))
            power = np.log2(residual[1] / residual[0])
            good = bool(np.all(np.abs(power - np.arange(1, 6)) < 0.5))
            passed &= good
            print(f"{d}D {observable:5s}", " ".join(f"{value:.1e}" for value in residual[1]), "  ",
                  " ".join(f"{value:.2f}" for value in power), "" if good else "  FAILED")
    print("PASSED" if passed else "FAILED")
    return 0 if passed else 1


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--parameters":
        (ROOT / "examples").mkdir(exist_ok=True)
        for dimension in (2, 3):
            with open(ROOT / "examples" / f"lognormal_{dimension}d.csv", "w", newline="") as output:
                writer = csv.writer(output, lineterminator="\n")
                writer.writerow(("name", "value"))
                writer.writerows((name, mp.nstr(value, 25)) for name, value in cumulants(dimension, *sys.argv[2:]).items())
    else:
        sys.exit(main())
