"""Model defaults and option contracts for the basic PDE example."""
from dataclasses import dataclass
import numpy as np

DEFAULT = dict(k=2.0, xi=0.3, rho=-0.7)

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


