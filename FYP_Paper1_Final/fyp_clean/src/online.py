"""Online parameter and price errors from saved derivative enclosures."""

import ast, math, itertools
import numpy as np
from flint import arb
from interval_utils import A, D, upper, zero, jets, dot
from interval_utils import export


def decode(js):
    return [{ast.literal_eval(k): A(v["ball"]) for k, v in p.items()} for p in js]


def prepare_output(rec, contracts):
    c = [A(v["ball"]) for v in rec["center"]]
    b = [A(v["ball"]) + A(w["ball"]) for v, w in zip(rec["d"], rec["e"])]
    jc = jets(c, contracts, rec["model"], 3, "1e-14")
    jb = jets(
        [v + arb(0, w.upper()) for v, w in zip(c, b)],
        contracts,
        rec["model"],
        4,
        "1e-9",
    )
    enc = lambda j: [{str(o): export(v) for o, v in p.items()} for p in j]
    return dict(center_jets=enc(jc), box_jets=[enc(jb)])


def taylor(center, boxes, h, derivative=(0, 0)):
    degree = 3 - sum(derivative)
    out = zero()
    for n in range(degree + 1):
        for i in range(n + 1):
            j = n - i
            out += (
                center[(i + derivative[0], j + derivative[1])]
                * h[0] ** i
                * h[1] ** j
                / (math.factorial(i) * math.factorial(j))
            )
    rem = zero()
    n = degree + 1
    for i in range(n + 1):
        j = n - i
        bound = max(upper(p[(i + derivative[0], j + derivative[1])]) for p in boxes)
        rem += (
            bound
            * abs(h[0]) ** i
            * abs(h[1]) ** j
            / (math.factorial(i) * math.factorial(j))
        )
    return out + arb(0, rem.upper())


def certify_update(rec, quote, outputs=None, candidate=None, returned_prices=None):
    """Enclose one update. `certified` validates bounds, not an accuracy threshold.
    Optional candidate/returned_prices let the same theorem check a comparator.
    The experiment runners apply parameter and RMS-price tolerances separately.
    """
    if not rec["certified"]:
        return {"certified": False, "reason": "family_unresolved"}
    c = [A(v["ball"]) for v in rec["center"]]
    yc = [A(v["ball"]) for v in rec["y"]]
    delta = [A(v["ball"]) for v in rec["delta"]]
    y = list(map(A, quote))
    if len(y) != len(yc) or any(not v.is_finite() for v in y):
        raise ValueError("quote dimensions/finite values")
    if any(not abs(v - w) <= d for v, w, d in zip(y, yc, delta)):
        return {"certified": False, "reason": "quote_outside_certified_box"}
    M = [[A(v["ball"]) for v in row] for row in rec["M"]]
    R = [[A(v["ball"]) for v in row] for row in rec["R"]]
    E = [[A(v["ball"]) for v in row] for row in rec["E"]]
    # Returned binary candidate is checked against the housing explicitly.
    candidate = (
        [
            A(float((v + dot(row, [x - w for x, w in zip(y, yc)])).mid()))
            for v, row in zip(c, M)
        ]
        if candidate is None
        else list(map(A, candidate))
    )
    if len(candidate) != 2 or any(not v.is_finite() for v in candidate):
        raise ValueError("invalid candidate")
    h = [a - v for a, v in zip(candidate, c)]
    b = [A(v["ball"]) + A(w["ball"]) for v, w in zip(rec["d"], rec["e"])]
    if any(not abs(v) <= w for v, w in zip(h, b)):
        return {"certified": False, "reason": "candidate_outside_housing"}
    jc = decode(rec["center_jets"])
    tiles = [decode(j) for j in rec["box_jets"]]
    g = [zero(), zero()]
    for i, (p, v) in enumerate(zip(jc, y)):
        boxes = [tile[i] for tile in tiles]
        price = taylor(p, boxes, h)
        gradient = [taylor(p, boxes, h, (1, 0)), taylor(p, boxes, h, (0, 1))]
        for k in range(2):
            g[k] += (price - v) * dot(R[k], gradient)
    residual = list(map(upper, g))
    det = (1 - E[0][0]) * (1 - E[1][1]) - E[0][1] * E[1][0]
    if not det > 0:
        raise ArithmeticError("inverse not verified")
    z = [
        ((1 - E[1][1]) * residual[0] + E[0][1] * residual[1]) / det,
        (E[1][0] * residual[0] + (1 - E[0][0]) * residual[1]) / det,
    ]
    result = dict(
        certified=True,
        a=[float(v) for v in candidate],
        parameter_error=[export(v.upper()) for v in z],
        prices=[],
        price_errors=[],
    )
    if outputs is not None:
        oj = decode(outputs["center_jets"])
        ob = [decode(j) for j in outputs["box_jets"]]
        if returned_prices is not None and (
            len(returned_prices) != len(oj)
            or any(not A(v).is_finite() for v in returned_prices)
        ):
            raise ValueError(
                "Finite returned prices with one value per output contract required"
            )
        for i, p in enumerate(oj):
            boxes = [tile[i] for tile in ob]
            price = taylor(p, boxes, h)
            returned = (
                float(price.mid())
                if returned_prices is None
                else float(returned_prices[i])
            )
            eps = upper(A(returned) - price)
            L = [max(upper(D(pp, k)) for pp in boxes) for k in range(2)]
            err = (eps + dot(L, z)).upper()
            result["prices"].append(returned)
            result["price_errors"].append(export(err))
    return result
