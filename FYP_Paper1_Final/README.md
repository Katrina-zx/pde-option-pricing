# Paper 1 final research package

Read documents/Paper1.pdf for the manuscript and documents/Thesis.pdf for the expanded thesis. Editable Markdown, HTML with embedded equations, numerical code, raw Cboe samples, cached enclosures, results and the learning notebook are included.

## Run

Install fyp_clean/requirements.txt. Follow fyp_clean/README.md for the baseline; then run the three fyp_step1 scripts in order: quote_polynomial.py, validate.py, fallback.py. Run python reproduce_checks.py for the fast checks. logs/release_checks.txt records checks actually executed for this delivery.

Results in fyp_clean/results and fyp_step1/*.json retain exact serialized balls and failed attempts. The baseline is a dated intermediate release. Final counts and interpretation are in documents/Paper1.md and documents/Thesis.md. Numerical experiments use fixed nuisance parameters and a two-dimensional local calibration problem.
