"""Reader for the analytic data in data/*.csv.

Y. He and T. Matsubara, "Higher-order one-point geometric statistics of
non-Gaussian cosmological fields: Critical points, Minkowski functionals,
stiff ridge and valley".

    import geomstat_o4 as gs
    p = gs.read_parameters("examples/lognormal_2d.csv")
    orders = gs.mean("L1", 2, [-1, 0, 1], p)     # shape (5, 3)
    prediction = orders.sum(axis=0)

Cumulants are named X_s_a, for example S_2_3 for S_3^(2); data/cumulants.csv
defines them. Requires numpy and scipy.
"""

import csv
import math
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.special import erfc

DATA = Path(__file__).resolve().parent / "data"
OBSERVABLES = {
    2: ("V0", "V1", "V3", "rho0", "rho1", "rho2", "L1", "L2"),
    3: ("V0", "V1", "V2", "V3", "rho0", "rho1", "rho2", "rho3", "L1", "L2"),
}
INDICES = ("i", "j", "k", "l", "m", "g", "h")

# Functions multiplying the polynomials of the shape kernels; a = |x|.
FUNCTIONS = {
    "1": lambda a: np.ones_like(a),
    "sqrt(pi)": lambda a: np.full_like(a, math.sqrt(math.pi)),
    "exp(-x^2)": lambda a: np.exp(-a**2),
    "sqrt(pi)*erfc(|x|)": lambda a: math.sqrt(math.pi) * erfc(a),
    "1/sqrt(10*pi)": lambda a: np.full_like(a, 1 / math.sqrt(10 * math.pi)),
    "exp(-5*x^2/2)/sqrt(10*pi)": lambda a: np.exp(-2.5 * a**2) / math.sqrt(10 * math.pi),
    "exp(-5*x^2/8)/sqrt(10*pi)": lambda a: np.exp(-0.625 * a**2) / math.sqrt(10 * math.pi),
    "erfc(sqrt(5/2)*|x|)": lambda a: erfc(math.sqrt(2.5) * a),
    "erfc(sqrt(5/8)*|x|)": lambda a: erfc(math.sqrt(0.625) * a),
    "exp(-5*x^2/8)*erfc(sqrt(15/8)*|x|)/sqrt(3)":
        lambda a: np.exp(-0.625 * a**2) * erfc(math.sqrt(1.875) * a) / math.sqrt(3),
}


def _rows(name):
    with open(DATA / f"{name}.csv", newline="") as file:
        yield from csv.DictReader(file)


@lru_cache(maxsize=None)
def coefficients(d):
    """{(order, mu): [(gamma power, {cumulant: power}, rational coefficient), ...]}"""
    table = defaultdict(list)
    for row in _rows(f"coefficients_{d}d"):
        factors = {}
        if row["cumulants"] != "1":
            for factor in row["cumulants"].split("*"):
                name, _, power = factor.partition("^")
                factors[name] = int(power or 1)
        mu = tuple(int(row[index]) for index in INDICES)
        table[int(row["order"]), mu].append((int(row["gamma_power"]), factors, Fraction(row["coefficient"])))
    return dict(table)


@lru_cache(maxsize=None)
def radial_factors():
    """{(observable, d, k, ell): (number, sigma0 power, sigma1 power, sigma2 power)}"""
    return {
        (row["observable"], int(row["d"]), int(row["k"]), int(row["ell"])):
        (float(Fraction(row["coefficient"])) * math.sqrt(int(row["sqrt"])) * math.pi ** float(row["pi_power"]),
         int(row["sigma0_power"]), int(row["sigma1_power"]), int(row["sigma2_power"]))
        for row in _rows("radial_factors")
    }


@lru_cache(maxsize=None)
def shape_kernels():
    """{(observable, d, (l, m, g, h)): {"+" or "-": {function: {power of x: rational coefficient}}}}"""
    table = {}
    for row in _rows("shape_kernels"):
        key = row["observable"], int(row["d"]), tuple(int(row[index]) for index in INDICES[3:])
        branch = table.setdefault(key, {"+": {}, "-": {}})[row["x_sign"]]
        branch.setdefault(row["function"], {})[int(row["x_power"])] = Fraction(row["coefficient"])
    return table


def shape_kernel(observable, d, sector, x):
    """Shape kernel f_lmgh(x) for sector = (l, m, g, h)."""
    x = np.asarray(x, dtype=float)
    value = np.zeros_like(x)
    branches = shape_kernels().get((observable, d, tuple(sector)))
    if branches:
        for sign, side in (("+", x >= 0), ("-", x < 0)):
            for name, polynomial in branches[sign].items():
                powers = sum(float(c) * x[side] ** n for n, c in polynomial.items())
                value[side] += powers * FUNCTIONS[name](np.abs(x[side]))
    return value


def read_parameters(file):
    """Read the parameters of `mean` from a table with the columns name and value."""
    with open(file, newline="") as table:
        return {row["name"]: float(row["value"]) for row in csv.DictReader(table)}


def _hermite(n_max, x):
    """Probabilists' Hermite polynomials He_0, ..., He_n_max."""
    values = [np.ones_like(x), x]
    for n in range(1, n_max):
        values.append(x * values[n] - n * values[n - 1])
    return np.array(values[: n_max + 1])


def mean(observable, d, nu, parameters, max_order=4, nodes=96):
    """Contributions of orders 0, ..., max_order to the mean at the thresholds nu.

    The result has the shape (max_order + 1, len(nu)) and includes sigma0**order.
    `parameters` holds sigma0, sigma1, sigma2 and the independent cumulants that
    enter up to max_order.
    """
    if observable not in OBSERVABLES[d]:
        raise ValueError(f"{observable} is not defined for d = {d}")
    sigma = [float(parameters[f"sigma{n}"]) for n in range(3)]
    gamma = sigma[1] ** 2 / (sigma[0] * sigma[2])
    width = math.sqrt(1 - gamma**2)
    sectors = sorted({key[2] for key in shape_kernels() if key[:2] == (observable, d)})

    # c_mu U_mu for the nonvanishing responses
    terms = []
    for (order, mu), monomials in coefficients(d).items():
        i, j, k, *sector = mu
        radial = radial_factors().get((observable, d, k, 2 * (sector[2] + sector[3])))
        if order > max_order or tuple(sector) not in sectors or radial is None:
            continue
        if observable == "V0" and j > 0:
            continue
        c = sum(float(number) * gamma**power * math.prod(float(parameters[name]) ** n for name, n in factors.items())
                for power, factors, number in monomials)
        scale = radial[0] * sigma[0] ** (radial[1] + order) * sigma[1] ** radial[2] * sigma[2] ** radial[3]
        terms.append((order, i, j, sectors.index(tuple(sector)), c * scale))

    result = np.zeros((max_order + 1, np.size(nu)))
    abscissa, weight = np.polynomial.legendre.leggauss(nodes)
    for column, threshold in enumerate(np.ravel(nu).astype(float)):
        height = math.exp(-threshold**2 / 2) / math.sqrt(2 * math.pi)
        he_nu = _hermite(3 * max_order + 1, threshold)
        if observable == "V0":
            for order, i, _, _, c in terms:
                result[order, column] += c * (height * he_nu[i - 1] if i else erfc(threshold / math.sqrt(2)) / 2)
            continue
        # x = gamma nu + width y, integrated on both sides of x = 0
        middle = min(max(-gamma * threshold / width, -12.0), 12.0)
        edges = [(low, high) for low, high in ((-12.0, middle), (middle, 12.0)) if high > low]
        y = np.concatenate([(high + low + (high - low) * abscissa) / 2 for low, high in edges])
        w = np.concatenate([(high - low) / 2 * weight for low, high in edges])
        w *= height * np.exp(-(y**2) / 2) / math.sqrt(2 * math.pi)
        he_y = _hermite(3 * max_order + 1, y)
        kernels = np.array([shape_kernel(observable, d, sector, gamma * threshold + width * y) for sector in sectors])
        moments = np.einsum("sy,ny,y->sn", kernels, he_y, w)
        for order, i, j, sector, c in terms:
            result[order, column] += c * sum(
                math.comb(i, a) * (-gamma) ** a / width ** (j + a) * he_nu[i - a] * moments[sector, j + a]
                for a in range(i + 1))
    return result
