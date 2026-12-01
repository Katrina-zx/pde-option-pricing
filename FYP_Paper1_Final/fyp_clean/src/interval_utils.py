"""Exploratory moving-box certification for two calibrated Heston parameters.
All decisive arithmetic uses Arb enclosures. No global-optimality claim.
"""

import itertools, time
import numpy as np
from flint import arb
from validated_fourier import A, price_ball


def zero():
    return arb(0)


def upper(x):
    return abs(x).upper()


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), zero())


def mm(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def jets(a, c, m, degree, tol):
    orders = [(i, n - i) for n in range(degree + 1) for i in range(n + 1)]
    return [
        {
            o: price_ball(
                a,
                K,
                T,
                r,
                m,
                orders=o,
                tol="1e-10",
                integration_tol=tol,
                eval_limit=6000,
            )[0]
            for o in orders
        }
        for K, T, r in zip(c.K, c.T, c.r)
    ]


def D(p, *indices):
    return p[(indices.count(0), indices.count(1))]


def _decimal_dyadic(pair):
    m, e = map(int, pair)
    if e >= 0:
        return str(m * 2**e)
    sign = "-" if m < 0 else ""
    digits = str(abs(m) * 5 ** (-e)).zfill(-e + 1)
    return sign + digits[:e] + "." + digits[e:]


def export(b):
    if not b.is_finite():
        return {"ball": str(b), "mid": float(b.mid()), "radius": float(b.rad())}
    ball = (
        "["
        + _decimal_dyadic(b.mid().man_exp())
        + " +/- "
        + _decimal_dyadic(b.rad().man_exp())
        + "]"
    )
    return {"ball": ball, "mid": float(b.mid()), "radius": float(b.rad())}
