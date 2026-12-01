"""Floating Heston baseline and optimizer, not a certified reference."""

from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy.special import ndtr
from scipy.optimize import least_squares
from numpy.polynomial.legendre import leggauss

DEFAULT = dict(k=2.0, xi=0.3, rho=-0.7)
BOUNDS = (np.array([0.005, 0.005]), np.array([0.20, 0.20]))


@dataclass
class Contracts:
    K: np.ndarray
    T: np.ndarray
    r: np.ndarray

    def __post_init__(self):
        self.K = np.asarray(self.K, float)
        self.T = np.asarray(self.T, float)
        self.r = np.broadcast_to(np.asarray(self.r, float), self.T.shape).copy()
        if not (
            self.K.shape == self.T.shape == self.r.shape
            and np.all(self.K > 0)
            and np.all(self.T > 0)
            and self.K.ndim == 1
            and self.K.size > 0
            and np.all(np.isfinite(self.K))
            and np.all(np.isfinite(self.T))
            and np.all(np.isfinite(self.r))
        ):
            raise ValueError(
                "Finite, positive K/T vectors and matching finite rates required"
            )

    def subset(self, mask):
        return Contracts(self.K[mask], self.T[mask], self.r[mask])

    @classmethod
    def product(cls, K, T, r=0.02):
        kk, tt = np.meshgrid(K, T)
        return cls(kk.ravel(), tt.ravel(), r)


def rms(x):
    return float(np.sqrt(np.mean(np.asarray(x) ** 2)))


def bs_put(K, T, vol, r, S=100.0):
    K = np.asarray(K)
    T = np.asarray(T)
    vol = np.asarray(vol)
    d1 = (np.log(S / K) + (r + 0.5 * vol**2) * T) / (vol * np.sqrt(T))
    d2 = d1 - vol * np.sqrt(T)
    return K * np.exp(-r * T) * ndtr(-d2) - S * ndtr(-d1)


@lru_cache(maxsize=8)
def quadrature(n=768, limit=600.0):
    z, w = leggauss(n)
    return (z + 1) * limit / 2, w * limit / 2


def characteristic(u, T, a, model=DEFAULT, r=0.02):
    v0, theta = a
    k, xi, rho = [model[n] for n in ("k", "xi", "rho")]
    b = k - rho * xi * 1j * u
    d = np.sqrt(b * b + xi * xi * (u * u + 1j * u))
    g = (b - d) / (b + d)
    ed = np.exp(-d * T)
    C = k * theta / xi**2 * ((b - d) * T - 2 * np.log((1 - g * ed) / (1 - g)))
    D = (b - d) / xi**2 * (1 - ed) / (1 - g * ed)
    return np.exp(1j * u * r * T + C + D * v0)


def fourier(a, c, model=DEFAULT, order=(768, 600.0)):
    """Lewis contour inversion with Heston CF [1,2]; no PDE dependency."""
    u, w = quadrature(*order)
    ans = np.empty(len(c.K))
    for T, r in sorted(set(zip(c.T, c.r))):
        ids = (c.T == T) & (c.r == r)
        K = c.K[ids]
        z = (
            np.exp(1j * u[:, None] * np.log(100 / K))
            * characteristic(u - 0.5j, T, a, model, r)[:, None]
        )
        ans[ids] = K * np.exp(-r * T) - np.sqrt(100 * K) * np.exp(
            -r * T
        ) / np.pi * np.sum((w / (u * u + 0.25))[:, None] * z.real, axis=0)
    return ans


def central_jac(fun, a, h=1e-5):
    a = np.asarray(a, float)
    cols = []
    for i in range(len(a)):
        d = np.zeros_like(a)
        d[i] = h
        cols.append((fun(a + d) - fun(a - d)) / (2 * h))
    return np.stack(cols, axis=1)


def fit_float(y, c, start=(0.04, 0.04), model=DEFAULT, weights=None):
    """Floating local least-squares comparator; solver success is not a proof."""
    w = np.ones(len(y)) if weights is None else weights
    f = lambda a: w * (fourier(a, c, model) - y)
    res = least_squares(
        f,
        start,
        jac=lambda a: central_jac(f, a),
        bounds=BOUNDS,
        x_scale=[0.04, 0.04],
        ftol=1e-12,
        xtol=1e-12,
        gtol=1e-10,
        max_nfev=100,
    )
    return res
