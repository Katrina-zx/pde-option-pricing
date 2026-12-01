# Mathematical assumptions mapped to checks

| Obligation | Implementation check | Consequence of failure |
|---|---|---|
| Positive maturity/strike and finite rates | Contracts plus validated Fourier oracle | Invalid input / refusal |
| Positive variance/model parameters, abs(rho)<1, beta>0 | tail_bound checks with Arb comparisons | Refusal |
| Decaying analytic tail, alpha>0 | Cutoff doubling, then bounded cutoff budget | Refusal; never use requested tolerance as an achieved bound |
| Analytic finite integration | Branch-aware acb sqrt/log, finite returned enclosure | Refusal on nonfinite enclosure |
| Exact-model objective, including residual Hessian terms | Product-rule subset formula | No Gauss–Newton substitution in the proof |
| Fixed symmetric positive definite preconditioner | Binary R after symmetrization; 2D Sylvester check in Arb | Refusal |
| Parameter housing inside declared feasible set | Strict componentwise checks against .005 and .2 | Refusal |
| Uniform derivative enclosures on housing | Cover by interval tiles; maximum absolute derivative bounds | Enclosure overestimation may refuse; tiles do not shrink quote set |
| Self-map and contraction | eta+Ee<e and q<1 with outward bounds | Family unresolved |
| Particular input lies in certified quote box | Arb membership in online.py | Update refused |
| Returned binary candidate lies in housing | Arb membership after binary conversion | Update refused |
| Neumann inverse error propagation | E bound and positive verified determinant of I-E | Refusal on indeterminate inverse |
| Output price error | Taylor enclosure plus gradient times parameter bound | Bounds returned even if too large; acceptance threshold remains separate |
| Numerical comparison is not an exact reference | Separate refit error allowance; direct integral spot checks | Original apparent exceedances retained and reinterpreted with two-sided bounds |
| PDE grid accuracy | Triangle bound against the model-calibrated target | Candidate refused; next finite grid tried |
| Continuous residual / growing-domain convergence | NOT checked by discrete grid code | Uniform convergence of that code remains unproved |

The experiments use European puts. No early-exercise/American-option certificate is asserted. The simulation and market losses are unweighted in the certified two-parameter problem; changing the weighting, nuisance estimates, or carry requires new certificates.

The mathematical code relies on correct FLINT/Arb arithmetic and the cited Heston transform identity. Complete formal verification of those dependencies is outside this release. The theorem proofs are supplied for human review; test counts are not a proof of absence of bugs.
