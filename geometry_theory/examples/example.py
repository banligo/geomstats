"""Ridge length density of the lognormal example fields, order by order.

    python example.py
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import geomstat_o4 as gs  # noqa: E402

thresholds = [-2, -1, 0, 1, 2, 3]
for d in (2, 3):
    parameters = gs.read_parameters(ROOT / "examples" / f"lognormal_{d}d.csv")
    orders = gs.mean("L1", d, thresholds, parameters)  # orders 0 to 4, including sigma0**r
    print(f"L1 in {d} dimensions\n    nu " + "".join(f"{nu:11d}" for nu in thresholds))
    for r, contribution in enumerate(orders):
        print(f"order {r}" + "".join(f"{value:11.6f}" for value in contribution))
    print("sum    " + "".join(f"{value:11.6f}" for value in orders.sum(axis=0)) + "\n")

# Exact coefficient of sigma0 G_1001000 in three dimensions:
# a list of (power of gamma, {cumulant: power}, rational number)
print("c_1001000 =", gs.coefficients(3)[1, (1, 0, 0, 1, 0, 0, 0)])

# Shape kernel f_0000(x) of the three-dimensional ridges
print("f_0000(-1, 0, 1) =", gs.shape_kernel("L1", 3, (0, 0, 0, 0), [-1, 0, 1]))
