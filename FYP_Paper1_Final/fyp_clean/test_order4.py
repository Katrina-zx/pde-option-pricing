"""Nonlinear polynomial oracle checks for tensor and mixed quote terms."""

from pathlib import Path
from types import SimpleNamespace
import sys
import numpy as np
from flint import arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
import higher_order4 as tube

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


tube.jets = poly
center = np.array([0.04, 0.05])
y = np.array([0.0425, 0.102])
delta = np.array([0.001, 0.001])
c = SimpleNamespace(K=[1, 2])
z = tube.certify(center, y, delta, c, {}, subdivisions=2)
assert z["certified"]
A = lambda v: arb(v["ball"])
M = [[A(v) for v in r] for r in z["M"]]
R = [[A(v) for v in r] for r in z["R"]]
E = [[A(v) for v in r] for r in z["E"]]
eta = list(map(A, z["eta"]))
b = [A(x) + A(v) for x, v in zip(z["d"], z["e"])]
rng = np.random.default_rng(98314)
checks = 1
for n in range(500):
    u = list(map(arb, rng.uniform(-1, 1, 2) * delta))
    yy = [arb(v) + d for v, d in zip(y, u)]
    p = [arb(v) + tube.dot(r, u) for v, r in zip(center, M)]
    jets = poly(p, c, {}, 2, "")
    g = [
        sum(((tube.D(j) - v) * tube.D(j, k) for j, v in zip(jets, yy)), arb(0))
        for k in range(2)
    ]
    for k in range(2):
        assert abs(tube.dot(R[k], g)) <= eta[k]
        checks += 1
    a = [
        arb(v) + arb(float(t)) * w for v, t, w in zip(center, rng.uniform(-1, 1, 2), b)
    ]
    jets = poly(a, c, {}, 2, "")
    H = [
        [
            sum(
                (
                    tube.D(j, k) * tube.D(j, l) + (tube.D(j) - v) * tube.D(j, k, l)
                    for j, v in zip(jets, yy)
                ),
                arb(0),
            )
            for l in range(2)
        ]
        for k in range(2)
    ]
    RH = tube.mm(R, H)
    for k in range(2):
        for l in range(2):
            assert abs(arb(k == l) - RH[k][l]) <= E[k][l]
            checks += 1
print(
    checks, "polynomial consistency assertions passed; sampling is a test, not a proof"
)
