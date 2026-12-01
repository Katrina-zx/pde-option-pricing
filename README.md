# Basic Heston PDE option pricing

基础 PDE 期权定价学习项目。保留固定参数下的欧式看跌期权定价、非均匀网格和 Crank–Nicolson 时间推进。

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

这是数值定价示例；网格密度、截断域和边界处理会影响误差。此版本仅涵盖基础定价。

Adapted from the pricing component in the supplied project archive, with calibration and research infrastructure removed. The nonuniform grid follows the idea of in 't Hout & Foulon (2010), *ADI finite difference schemes for option pricing in the Heston model with correlation*. Code preparation used AI assistance.
