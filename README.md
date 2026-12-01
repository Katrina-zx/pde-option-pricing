# Basic Heston PDE option pricing

A basic PDE option-pricing learning project covering European put pricing with fixed model parameters, a nonuniform grid, and Crank–Nicolson time stepping.

## Run

```bash
python -m pip install -r requirements.txt
python example.py
```

Spot is fixed at 100, with no dividends. The example uses initial variance v0=0.04, long-run variance theta=0.04, mean reversion kappa=2, volatility of variance xi=0.3 and correlation rho=-0.7.

## Files

- `core.py`: model defaults and contract inputs.
- `nonuniform_pde.py`: log-price/variance finite differences, boundary conditions, time stepping and price interpolation.
- `example.py`: a small pricing example.
- `requirements.txt`: NumPy and SciPy dependencies.

## Method and scope

The payoff is max(K-S, 0). The solver evolves the Heston pricing PDE on a finite log-price/variance domain, using initial implicit half steps followed by Crank–Nicolson steps. Prices are interpolated at the initial spot and variance.

This is a numerical pricing example. Grid resolution, domain truncation and boundary treatment affect the error. This version covers basic pricing only.

Adapted from the pricing component in the supplied project archive, with calibration and research infrastructure removed. The nonuniform grid follows the idea of in 't Hout & Foulon (2010), *ADI finite difference schemes for option pricing in the Heston model with correlation*. Code preparation used AI assistance.
