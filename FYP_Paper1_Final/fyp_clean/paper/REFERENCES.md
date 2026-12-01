# References

[1] Heston, S. L. (1993). A closed-form solution for options with stochastic volatility with applications to bond and currency options. *Review of Financial Studies*, 6, 327–343. https://doi.org/10.1093/rfs/6.2.327

[2] Lewis, A. L. (2001). A simple option formula for general jump-diffusion and other exponential Levy processes. https://doi.org/10.2139/ssrn.282110 . The inversion identity used here is derived in Appendix A rather than assumed from a Levy-model result.

[3] Ponleitner, B. and Schichl, H. (2021). Exclusion regions for parameter-dependent systems of equations. *Journal of Global Optimization*, 81, 621–644. https://doi.org/10.1007/s10898-021-01082-3

[4] Rump, S. M. (2010). Verification methods: rigorous results using floating-point arithmetic. *Acta Numerica*, 19, 287–449. https://doi.org/10.1017/S096249291000005X

[5] Johansson, F. (2018). Numerical integration in arbitrary-precision ball arithmetic. https://arxiv.org/abs/1802.07942

[6] FLINT contributors. Rigorous numerical integration documentation. https://flintlib.org/doc/acb_calc/integrate.html . Python bindings documentation: https://python-flint.readthedocs.io/en/latest/acb.html . Accessed 21 November 2026; experiments pin python-flint 0.9.0.

[7] Revuz, D. and Yor, M. (1999). *Continuous Martingales and Brownian Motion*, third edition. Springer. https://doi.org/10.1007/978-3-662-06400-9 . Background for Ito calculus and continuous martingale inequalities.

[8] Cboe DataShop. Option Quotes product and official sample files. https://datashop.cboe.com/option-quote-intervals ; https://datashop.cboe.com/download/sample/215 ; https://datashop.cboe.com/download/sample/217 . Exact downloaded-byte hashes are supplied with the code.

[9] in 't Hout, K. J. and Foulon, S. (2010). ADI finite difference schemes for option pricing in the Heston model with correlation. *International Journal of Numerical Analysis and Modeling*, 7, 303–320. This is background for nonuniform Heston grids; the included full-matrix Crank–Nicolson code is not an implementation or performance reproduction of their ADI algorithms.

[10] Cui, Y., del Bano Rollin, S. and Germano, G. (2017). Full and fast calibration of the Heston stochastic volatility model. *European Journal of Operational Research*, 263, 625–638. https://arxiv.org/abs/1511.08718 . Calibration background; the numerical refit baseline here uses SciPy least_squares and is not a reproduction of the paper's complete implementation.
