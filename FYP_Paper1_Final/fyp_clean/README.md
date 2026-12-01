# Heston certified calibration: clean research release

Start with **paper/FYP_Clean_Report.pdf**, **FYP_Clean_Status_ZH.md**, and **FYP_Clean_Learning.ipynb**. This is a reproducible, scoped research release. It is not a claim that every original research ambition is solved.

## Reproduce

Python 3.12 was used. Run `python -m pip install -r requirements.txt`, then:

```bash
python test_analytic.py
python test_nonlinear.py
python test_order4.py
python test_online.py
python test_data_reproduction.py
python run_market.py
python run_simulation.py 0
python run_simulation.py 1
python run_order4.py
python run_final_refinement.py
python run_online.py
python run_sim_online.py
python audit_comparators.py
python run_grids.py
python verify.py
python build_report.py
```

Finished case files are reused; the final 8x8 refinement also caches each independent interval tile and uses four worker processes. Each cache key includes exact serialized input balls, precision, oracle-source hash and python-flint version. Removing cache/ forces its recomputation.

Move `results/` to a backup and create an empty `results/` to recompute all numerical results. Never delete the raw data or baseline inputs when doing this. The two simulation commands may run independently; all other dependencies follow the order above. `run_order4.py` is exploratory and requires the completed simulation records.

`paper/render.py` additionally needs the packages in `paper/requirements-render.txt`, Node.js, and `mathjax-full` version 3.2.2 (`npm install --prefix paper mathjax-full@3.2.2`). Rendering is optional for numerical reproduction.

## Code map

- `src/core.py`: explicitly floating (uncertified) prices and `fit_float` comparator.
- `src/validated_fourier.py`: Heston prices and arbitrary (v0, theta) derivatives with finite-integration and analytic-tail enclosures.
- `src/interval_utils.py`: exact ball serialization and derivative-jet utilities.
- `src/higher_order.py`: third-order gradient expansion, using price derivatives through four.
- `src/higher_order4.py`: exploratory fourth-order gradient expansion, using price derivatives through five.
- `src/online.py`: candidate, parameter-error and output-price certificates from saved enclosures; out-of-box quotes are refused.
- `src/nonuniform_pde.py`: numerical Crank–Nicolson PDE candidate generator. Its output is checked separately; no unproved intrinsic uniform-convergence theorem is assumed.
- `verify.py`: full certificate-arithmetic replay from saved derivative enclosures and market update replay; raw-data hash checks.
- `audit_comparators.py`: diagnoses the error from treating floating refits as exact references, with direct interval-integral spot checks.

## Data and study boundaries

Official Cboe sample ZIPs and SHA-256 hashes are in `data/`. `prepare_market.py` rebuilds the three curated snapshots from the saved raw samples. Only two historical dates are represented. The 181 selected put records comprise 95 training and 86 held-out records. Carry is estimated from training call-put pairs and fixed. Fixed nuisance parameters and initial calibration centers are supplied in `data/baseline_v4/`; this release does not independently certify their five-dimensional global optimality.

All quotation and numerical tolerances use normalized S0=100 price units; parameter tolerances apply to variance parameters, not implied volatility. Simulation output certificates concern the same contracts used in calibration; only the market study uses held-out contracts.

All failed attempts remain in results and logs. A refusal is a meaningful algorithm output, not evidence that no solution exists. Timings from concurrent jobs are descriptive and are not controlled performance benchmarks. No cloud Colab execution is claimed solely from local notebook validation.
