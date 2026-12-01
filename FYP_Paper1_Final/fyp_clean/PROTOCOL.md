# Execution protocol

The initial full-spread market pilot is exploratory. Three fixed historical snapshots, the same unweighted objective and the same fixed nuisance parameters as v4 are used. Test (tiles per axis, remainder factor) in order (1,.1),(1,.25),(2,.1),(2,.25),(4,.25), stopping at the first sound certificate. Record every refusal. No quote shrinkage or regularization is permitted.

The simulation extension was fixed before its results: truths (.02,.03),(.04,.04),(.08,.06),(.025,.08),(.06,.025),(.12,.10); maturity profiles (.05,.1,.2) and (.25,1,2); strikes 90,100,110; absolute quote halfwidths .001,.01,.02. Fixed kappa=2, xi=.3, rho=-.7, rates=.02. This yields 36 cases. The finite attempt policy is (1,.25),(2,.25),(2,.5). Execution may be split into even/odd truth indices; no agent delegation is used. This is a small structured stress study, not broad market validation or a statistically representative population.

Online evaluation: for every accepted market family, use 100 quote updates with fixed random seed 20261121, including sign-pattern perturbations and interior uniforms, and all held-out contracts. Rounded quote samples are moved inward when necessary to meet exact binary membership. For simulation families, use 25 updates each. Floating refits are diagnostics only. Use both parameter and output-price error checks; do not omit failed tolerances. Holdout quotes are never used to select certification settings.

A clean package retains failures in machine-readable results, while separating them from the API and tutorial. It does not label unresolved mathematical or empirical objectives as complete.

After the primary study, order-four gradient enclosures (price derivatives through five) were tested on the four unresolved families at 2x2 and 4x4 tiles. The remaining case, truth (.02,.03), short maturities, quote halfwidth .02, receives an additional exploratory finite policy: 8x8 tiles with remainder factors .25 then .4, stopping on certification. Its original failed records remain unchanged. This rescue policy is not a new blinded experiment.

Comparator correction: initial one-sided comparisons against floating refits are retained. Each refit receives its own interval error allowance before interpreting any apparent exceedance; one affected update per affected family is independently re-integrated at the refit point. This change corrects the validation method, not the requested certificate tolerance.

The last 8x8/factor-.4 attempt was interrupted before a result was written, then resumed as a four-process tiled calculation with exact-ball checkpoints. There is no result attributed to the interrupted invocation. Process transport serializes exact dyadic enclosures and reparses outward, so any extra rounding widens the enclosure rather than tightening it.

Final recorded outcome: both 8x8 attempts remained unresolved. For factor .25, q=0.626632 and the two self-map margins are approximately -0.000124406 and -0.000956351. For factor .4, q=0.871203 and the margins are -0.000177739 and -0.001378502. Contraction alone therefore does not establish the required self-map inclusion. These are failed sufficient conditions, not a nonexistence result.
