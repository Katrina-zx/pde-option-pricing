# Claim-to-evidence ledger

| Claim | Exact scope | Proof or evidence | Status |
|---|---|---|---|
| Heston prices and parameter derivatives are enclosed | Positive v0, theta, kappa, xi, T, K; abs(rho)<1; kappa-rho*xi/2>0; successful interval evaluation | Fourier appendix A1-A3; validated_fourier.py | Conditional on the stated model identity and arithmetic contract |
| Every quote in a box has a unique regional minimizer | Two calibrated parameters, fixed nuisance and carry, eta+Ee<e | Theory Lemmas 1-2 and Theorem 3 | Proved under explicit conditions; checked in accepted families |
| Individual parameter and output-price errors | Quote and candidate membership plus valid derivative enclosures | Theory Theorem 4; online.py | Proved and implemented |
| Full observed half-spread covered in three snapshots | Three fixed historical snapshots, not all markets | market_*.json; online_*.json | Verified locally |
| PDE grid chosen automatically | First accepted grid in a finite ordered list; evaluated output contracts only | Theorem 5; grids.json | Implemented and checked in six cases |
| Mesh-only convergence on a fixed domain with wrong boundary data | Closed domain containing the wrong boundary | Domain proposition D3 | Disproved |
| Domain-expansion convergence via residual control | Growing domains, verified continuous residual and terminal errors tending to zero, and boundary error times exit probability tending to zero | Domain propositions D1-D2 | Conditional theorem proved; reconstruction hypotheses NOT implemented for the PDE code |
| Five-dimensional global minimizer | Full Heston calibration parameter domain | No global exclusion proof or complete branch-and-bound certificate | Unresolved |
| Uncertainty in carry and nuisance estimates | Joint data/model uncertainty | Not included in the input uncertainty box | Unresolved |
| Every tested or future family must certify | All inputs and work budgets | Finite policies can refuse | Not claimed |
| Total-time speedup at the tested update count | Includes all offline attempts and output preparation | Report timing table | Not demonstrated at 100 updates per snapshot |
| New foundational interval theorem or top-journal readiness | Originality, external benchmarks, independent review | Existing parametric-interval prior art is cited | Not established |

The release resolves implementation, validation and statement errors within its declared local-certification scope. It is not a proof that all broader research objectives have been solved. Increasing the simulation count alone cannot establish those missing theorems.
