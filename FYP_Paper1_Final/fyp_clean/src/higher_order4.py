"""Centered fourth-order gradient enclosure; fixed unweighted 2D calibration."""

import itertools, time, math
import numpy as np
from flint import arb
from interval_utils import A, D, jets, dot, mm, upper, zero
from interval_utils import export
from parallel_tiles import compute_tiles

WORKERS = 1


def objective_derivative(js, ys, R, indices, k):
    # Differentiate (P-y) P_s once for every index; repeated indices retain multiplicities.
    n = len(indices)
    v = zero()
    for p, y in zip(js, ys):
        for mask in range(1 << n):
            left = tuple(indices[t] for t in range(n) if mask >> t & 1)
            right = tuple(indices[t] for t in range(n) if not (mask >> t & 1))
            L = D(p, *left) if left else D(p) - y
            v += L * sum((R[k][s] * D(p, s, *right) for s in range(2)), zero())
    return v


def certify(center, y, delta, c, model, factor=0.25, tol="1e-9", subdivisions=1):
    """Build a uniform quote-box certificate or return a failed inequality record.
    Input/model/integration failures raise exceptions for the runner to record.
    `factor` scales the remainder radius, never the quote halfwidth `delta`.
    """
    tic = time.perf_counter()
    center = list(map(A, center))
    y = list(map(A, y))
    delta = list(map(A, delta))
    if len(center) != 2 or len(y) != len(delta) or len(y) != len(c.K) or not y:
        raise ValueError("dimensions")
    if any(not x.is_finite() for x in center + y + delta) or any(
        not x >= 0 for x in delta
    ):
        raise ValueError("finite inputs and nonnegative radii required")
    if factor <= 0 or not isinstance(subdivisions, int) or subdivisions < 1:
        raise ValueError("positive factor/subdivision count required")
    jc = jets(center, c, model, 4, "1e-14")
    H = [
        [
            sum(
                (D(p, k) * D(p, j) + (D(p) - v) * D(p, k, j) for p, v in zip(jc, y)),
                zero(),
            )
            for j in range(2)
        ]
        for k in range(2)
    ]
    hf = np.array([[float(x.mid()) for x in row] for row in H])
    rf = np.linalg.inv(hf)
    rf = (rf + rf.T) / 2
    R = [[A(x) for x in row] for row in rf]
    if not (R[0][0] > 0 and R[0][0] * R[1][1] - R[0][1] ** 2 > 0):
        raise ValueError("R not SPD")
    J = [[D(p, k) for p in jc] for k in range(2)]
    RJ = mm(R, J)
    M = [[A(float(x.mid())) for x in row] for row in RJ]
    RH = mm(R, H)
    d = [sum((upper(v) * dd for v, dd in zip(row, delta)), zero()).upper() for row in M]
    e = [(A(factor) * x + A("0.000002")).upper() for x in d]
    b = [(v + w).upper() for v, w in zip(d, e)]
    if not all(v - w > A(".005") and v + w < A(".2") for v, w in zip(center, b)):
        raise ValueError("housing outside domain")
    tile_boxes = []
    for ij in itertools.product(range(subdivisions), repeat=2):
        box = [
            center[k]
            - b[k]
            + (2 * ij[k] + 1) * b[k] / subdivisions
            + arb(0, (b[k] / subdivisions).upper())
            for k in range(2)
        ]
        tile_boxes.append(box)
    tiles = (
        [jets(box, c, model, 5, tol) for box in tile_boxes]
        if WORKERS == 1
        else compute_tiles(tile_boxes, c, model, 5, tol, workers=WORKERS)
    )
    Tc = [
        [
            [objective_derivative(jc, y, R, (j, l), k) for l in range(2)]
            for j in range(2)
        ]
        for k in range(2)
    ]
    Q = {
        (k, j, l, m): objective_derivative(jc, y, R, (j, l, m), k)
        for k, j, l, m in itertools.product(range(2), repeat=4)
    }
    U = {
        (k, j, l, m, n): max(
            upper(objective_derivative(jb, y, R, (j, l, m, n), k)) for jb in tiles
        )
        for k, j, l, m, n in itertools.product(range(2), repeat=5)
    }
    C = {
        (k, i, j): sum((R[k][s] * D(p, s, j) for s in range(2)), zero())
        for k in range(2)
        for i, p in enumerate(jc)
        for j in range(2)
    }
    C3 = {
        (k, i, j, l): sum((R[k][s] * D(p, s, j, l) for s in range(2)), zero())
        for k in range(2)
        for i, p in enumerate(jc)
        for j, l in itertools.product(range(2), repeat=2)
    }
    V = {
        (k, i, j, l, m): max(
            upper(sum((R[k][s] * D(jb[i], s, j, l, m) for s in range(2)), zero()))
            for jb in tiles
        )
        for k in range(2)
        for i in range(len(y))
        for j, l, m in itertools.product(range(2), repeat=3)
    }
    E = []
    for k in range(2):
        row = []
        for j in range(2):
            v = upper(A(k == j) - RH[k][j]) + sum(
                (upper(Tc[k][j][l]) * b[l] for l in range(2)), zero()
            )
            v += sum(
                (
                    upper(Q[k, j, l, m]) * b[l] * b[m] / 2
                    for l, m in itertools.product(range(2), repeat=2)
                ),
                zero(),
            )
            v += sum(
                (
                    U[k, j, l, m, n] * b[l] * b[m] * b[n] / 6
                    for l, m, n in itertools.product(range(2), repeat=3)
                ),
                zero(),
            )
            v += sum(
                (
                    dd
                    * (
                        upper(C[k, i, j])
                        + sum((upper(C3[k, i, j, l]) * b[l] for l in range(2)), zero())
                        + sum(
                            (
                                V[k, i, j, l, m] * b[l] * b[m] / 2
                                for l, m in itertools.product(range(2), repeat=2)
                            ),
                            zero(),
                        )
                    )
                    for i, dd in enumerate(delta)
                ),
                zero(),
            )
            row.append(v.upper())
        E.append(row)
    gc = [sum(((D(p) - v) * D(p, k) for p, v in zip(jc, y)), zero()) for k in range(2)]
    RHM = mm(RH, M)
    eta = []
    for k in range(2):
        v = upper(dot(R[k], gc)) + sum(
            (upper(a - z) * dd for a, z, dd in zip(RHM[k], RJ[k], delta)), zero()
        )
        v += sum(
            (
                upper(Tc[k][j][l]) * d[j] * d[l] / 2
                for j, l in itertools.product(range(2), repeat=2)
            ),
            zero(),
        )
        v += sum(
            (
                upper(Q[k, j, l, m]) * d[j] * d[l] * d[m] / 6
                for j, l, m in itertools.product(range(2), repeat=3)
            ),
            zero(),
        )
        v += sum(
            (
                U[k, j, l, m, n] * d[j] * d[l] * d[m] * d[n] / 24
                for j, l, m, n in itertools.product(range(2), repeat=4)
            ),
            zero(),
        )
        v += sum(
            (
                dd
                * (
                    sum((upper(C[k, i, j]) * d[j] for j in range(2)), zero())
                    + sum(
                        (
                            upper(C3[k, i, j, l]) * d[j] * d[l] / 2
                            for j, l in itertools.product(range(2), repeat=2)
                        ),
                        zero(),
                    )
                    + sum(
                        (
                            V[k, i, j, l, m] * d[j] * d[l] * d[m] / 6
                            for j, l, m in itertools.product(range(2), repeat=3)
                        ),
                        zero(),
                    )
                )
                for i, dd in enumerate(delta)
            ),
            zero(),
        )
        eta.append(v.upper())
    Ee = [dot(row, e) for row in E]
    q = max((v / x).upper() for v, x in zip(Ee, e))
    margin = [x - v - w for x, v, w in zip(e, eta, Ee)]
    passed = bool(q < 1 and all(x > 0 for x in margin))
    enc = lambda a: [export(x) for x in a]
    return dict(
        order=4,
        certified=passed,
        center=enc(center),
        y=enc(y),
        delta=enc(delta),
        R=[enc(r) for r in R],
        M=[enc(r) for r in M],
        E=[enc(r) for r in E],
        eta=enc(eta),
        d=enc(d),
        e=enc(e),
        q=export(q),
        margin=enc(margin),
        factor=factor,
        subdivisions=subdivisions,
        model=model,
        center_jets=[{str(o): export(v) for o, v in p.items()} for p in jc],
        box_jets=[
            [{str(o): export(v) for o, v in p.items()} for p in jb] for jb in tiles
        ],
        seconds=time.perf_counter() - tic,
    )
