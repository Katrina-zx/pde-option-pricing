"""Price three European puts with fixed Heston parameters."""
import numpy as np
from core import Contracts
from nonuniform_pde import Grid, PDE

if __name__ == "__main__":
    contracts = Contracts(K=[90, 100, 110], T=[1, 1, 1], r=0.02)
    parameters = np.array([0.04, 0.04])  # initial variance, long-run variance
    engine = PDE(contracts, Grid(nx=96, nv=48, nt=64))
    prices = engine.price(parameters)
    for strike, price in zip(contracts.K, prices):
        print(f"K={strike:.0f}, T=1, put={price:.6f}")
