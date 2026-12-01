"""Analytic cross-check independent of the Heston oracle: P(a)=(a0,a1)."""

import sys
from pathlib import Path
from types import SimpleNamespace
from flint import arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
import higher_order as tube

ctx.dps = 40
old = tube.jets


def linear(a, c, m, degree, tol):
    return [
        {
            (i, n - i): (
                a[k]
                if n == 0
                else (
                    arb(1)
                    if n == 1 and (i, n - i) == ((1, 0) if k == 0 else (0, 1))
                    else arb(0)
                )
            )
            for n in range(degree + 1)
            for i in range(n + 1)
        }
        for k in range(2)
    ]


tube.jets = linear
for subdivisions in [1, 2]:
    z = tube.certify(
        [0.04, 0.05],
        [0.04, 0.05],
        [0.001, 0.002],
        SimpleNamespace(K=[1, 2]),
        {},
        subdivisions=subdivisions,
    )
    assert z["certified"]
    assert z["q"]["mid"] == 0
    assert all(v["mid"] == 0 for v in z["eta"])
    assert [[x["mid"] for x in r] for r in z["M"]] == [[1.0, 0.0], [0.0, 1.0]]
try:
    tube.certify(
        [0.04, 0.05], [0.04, 0.05], [-0.001, 0.002], SimpleNamespace(K=[1, 2]), {}
    )
    raise AssertionError("negative uncertainty accepted")
except ValueError:
    pass
tube.jets = old
print(
    "9 analytic assertions passed: exact moving solution, tiled cover, invalid uncertainty rejection"
)
