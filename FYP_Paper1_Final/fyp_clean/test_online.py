from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
from flint import arb, ctx
import higher_order, online
from types import SimpleNamespace
import numpy as np
from scipy.optimize import root

ctx.dps = 40


def poly(a, c, m, degree, tol):
    x, z = a
    values = [
        {
            (0, 0): x + z * z,
            (1, 0): arb(1),
            (0, 1): 2 * z,
            (2, 0): arb(0),
            (1, 1): arb(0),
            (0, 2): arb(2),
        },
        {
            (0, 0): 2 * z + x * z,
            (1, 0): z,
            (0, 1): 2 + x,
            (2, 0): arb(0),
            (1, 1): arb(1),
            (0, 2): arb(0),
        },
    ]
    return [
        {
            (i, n - i): v.get((i, n - i), arb(0))
            for n in range(degree + 1)
            for i in range(n + 1)
        }
        for v in values
    ]


higher_order.jets = poly
rec = higher_order.certify(
    [0.04, 0.05],
    [0.0425, 0.102],
    [0.001, 0.001],
    SimpleNamespace(K=[1, 2]),
    {},
    subdivisions=2,
)
out = {"center_jets": rec["center_jets"], "box_jets": rec["box_jets"]}
rng = np.random.default_rng(9235)
checks = 0
for n in range(100):
    y = np.array([0.0425, 0.102]) + rng.uniform(-0.00099, 0.00099, 2)
    z = online.certify_update(rec, y, out)
    assert z["certified"]
    checks += 1
    f = root(
        lambda a: np.array([a[0] + a[1] ** 2, 2 * a[1] + a[0] * a[1]]) - y, [0.04, 0.05]
    )
    assert f.success
    checks += 1
    assert all(
        abs(v - w) <= e["mid"] for v, w, e in zip(z["a"], f.x, z["parameter_error"])
    )
    checks += 1
    assert all(
        abs(v - w) <= e["mid"] for v, w, e in zip(z["prices"], y, z["price_errors"])
    )
    checks += 1
assert not online.certify_update(rec, [0.5, 0.5], out)["certified"]
checks += 1
print(checks, "online nonlinear diagnostic checks passed")
