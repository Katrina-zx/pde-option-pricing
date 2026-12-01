"""Nonuniform log-price/variance CN engine. Not intrinsically certified.
Grid idea: in 't Hout & Foulon (2010), R20; no Feller-based theorem imported.
Accuracy is externally checked by validated Fourier balls.
"""

from dataclasses import dataclass, asdict
import time
import numpy as np
from scipy.sparse import diags, kron, eye, lil_matrix
from scipy.sparse.linalg import splu
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
from core import DEFAULT, BOUNDS, rms


@dataclass(frozen=True)
class Grid:
    nx: int = 96
    nv: int = 48
    nt: int = 64
    L: float = 4.0
    vmax: float = 5.0
    xscale: float = 0.05
    vscale: float = 0.02

    def refined(self):
        return Grid(
            self.nx * 2,
            self.nv * 2,
            self.nt * 2,
            self.L,
            self.vmax,
            self.xscale,
            self.vscale,
        )


def differentiation(x):
    n = len(x)
    D = lil_matrix((n, n))
    D2 = lil_matrix((n, n))
    for i in range(1, n - 1):
        l = x[i] - x[i - 1]
        r = x[i + 1] - x[i]
        D[i, i - 1] = -r / (l * (l + r))
        D[i, i] = (r - l) / (l * r)
        D[i, i + 1] = l / (r * (l + r))
        D2[i, i - 1] = 2 / (l * (l + r))
        D2[i, i] = -2 / (l * r)
        D2[i, i + 1] = 2 / (r * (l + r))
    return D.tocsc(), D2.tocsc()


def surface(theta, T, r, g, model):
    x = g.xscale * np.sinh(
        np.linspace(-np.arcsinh(g.L / g.xscale), np.arcsinh(g.L / g.xscale), g.nx + 1)
    )
    v = g.vscale * np.sinh(np.linspace(0, np.arcsinh(g.vmax / g.vscale), g.nv + 1))
    dx, dxx = differentiation(x)
    dv, dvv = differentiation(v)
    dv = dv.tolil()
    dv[0, 0] = -1 / v[1]
    dv[0, 1] = 1 / v[1]
    dv = dv.tocsc()
    ix = eye(len(x))
    iv = eye(len(v))
    VV = diags(v)
    N = len(x) * len(v)
    A = (
        kron(VV / 2, dxx)
        + kron(diags(r - v / 2), dx)
        + kron(model["rho"] * model["xi"] * VV @ dv, dx)
        + kron(
            0.5 * model["xi"] ** 2 * VV @ dvv + diags(model["k"] * (theta - v)) @ dv, ix
        )
        - r * eye(N)
    )
    A = A.tolil()
    boundary_ids = np.unique(
        np.r_[
            np.arange(0, N, len(x)),
            np.arange(len(x) - 1, N, len(x)),
            np.arange(g.nv * len(x), N),
        ]
    )
    for ind in boundary_ids:
        A.rows[ind] = []
        A.data[ind] = []
    A = A.tocsc()
    dt = T / g.nt
    I = eye(N, format="csc")
    lu = splu(I - 0.5 * dt * A)
    B = I + 0.5 * dt * A
    # Average over the nonuniform dual cell around each x node.
    edges = (x[1:] + x[:-1]) / 2
    left = np.r_[x[0] - (x[1] - x[0]) / 2, edges]
    right = np.r_[edges, x[-1] + (x[-1] - x[-2]) / 2]
    b = np.maximum(left, np.minimum(right, 0))
    payoff = (b - left - np.exp(b) + np.exp(left)) / (right - left)
    u = np.tile(payoff, len(v))
    times = [dt / 2, dt, 1.5 * dt, 2 * dt] + [j * dt for j in range(3, g.nt + 1)]
    for j, t in enumerate(times):
        rhs = u.copy() if j < 4 else B @ u
        rhs[:: len(x)] = max(np.exp(-r * t) - np.exp(x[0]), 0)
        rhs[len(x) - 1 :: len(x)] = 0
        rhs[g.nv * len(x) :] = np.exp(-r * t)
        rhs[-1] = 0
        rhs[g.nv * len(x)] = max(np.exp(-r * t) - np.exp(x[0]), 0)
        u = lu.solve(rhs)
    return x, v, u.reshape(len(v), len(x))


class PDE:
    def __init__(self, c, g=Grid(), model=DEFAULT):
        self.c = c
        self.grid = g
        self.model = model
        self.cache = {}
        self.solves = 0

    def price(self, a):
        theta = float(a[1])
        c = self.c
        if theta not in self.cache:
            out = []
            for T, r in sorted(set(zip(c.T, c.r))):
                ids = (c.T == T) & (c.r == r)
                xx = np.log(100 / c.K[ids])
                x, v, u = surface(theta, T, r, self.grid, self.model)
                self.solves += 1
                if max(abs(xx)) >= self.grid.L or not 0 <= a[0] <= self.grid.vmax:
                    raise ValueError("outside grid")
                out.append(
                    (
                        ids,
                        CubicSpline(
                            v, CubicSpline(x, u, axis=1)(xx) * c.K[ids][None, :], axis=0
                        ),
                    )
                )
            if len(self.cache) > 8:
                self.cache.pop(next(iter(self.cache)))
            self.cache[theta] = out
        p = np.empty(len(c.K))
        for ids, s in self.cache[theta]:
            p[ids] = s(float(a[0]))
        if not np.all(np.isfinite(p)):
            raise FloatingPointError("PDE failure")
        return p

    def jac(self, a):
        self.price(a)
        j = np.empty((len(self.c.K), 2))
        for ids, s in self.cache[float(a[1])]:
            j[ids, 0] = s(float(a[0]), 1)
        d = np.array([0, 1e-5])
        j[:, 1] = (self.price(a + d) - self.price(a - d)) / (2e-5)
        return j


def fit(y, c, g, start=(0.04, 0.04), model=DEFAULT):
    t = time.perf_counter()
    p = PDE(c, g, model)
    f = least_squares(
        lambda a: p.price(a) - y,
        start,
        jac=p.jac,
        bounds=BOUNDS,
        x_scale=[0.04, 0.04],
        ftol=1e-10,
        xtol=1e-10,
        gtol=1e-8,
        max_nfev=35,
    )
    return {
        "a": f.x.tolist(),
        "success": bool(f.success),
        "active": f.active_mask.tolist(),
        "seconds": time.perf_counter() - t,
        "grid": asdict(g),
        "train_rms": rms(f.fun),
        "nfev": f.nfev,
    }, p
