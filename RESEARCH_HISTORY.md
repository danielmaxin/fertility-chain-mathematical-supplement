# Selected mathematical milestones

This is a curated chronology, not a transcript or exhaustive search log. Experiment numbers retain their original meaning. Historical partial results are superseded by the final theorem where applicable.

| Stage | Discovery | Status |
|---|---|---|
| Initial work | Scalar equilibrium reduction; sharp 2n−1 positive-equilibrium and n-sink bounds for prescribed positive participation weights; fertility floor for uniqueness. | Analytic results; Sections 3–5. |
| 005 (21 Nov 2026) | A 61-grade downward-slope unstable equilibrium, constructed near two active reproductive grades (40 and 60), using equal transition rates and a Rouché comparison. | Historical exact certificate; see discovery/test_experiment_005.py and the note below. |
| 006 (21 Nov 2026) | Three/four-grade stability and a 32-grade rational counterexample with activity concentrated at grades 21 and 31. | Analytic low-dimensional results and exact Routh certificate; discovery/test_experiment_006_final.py. |
| 007 (21 Nov 2026) | Unequal transition rates and a three-support search compressed the counterexample to fifteen grades. | Exact rational physical example; discovery/test_experiment_007.py and verify_witness.py. |
| 008–011 | Searches below fifteen did not yield a certified smaller example. Five- and six-grade analytical stability arguments followed. | Failed searches were not exclusion proofs; subsequent general theorem supersedes these partial bounds. |
| 012–020 | Structural reductions to imaginary crossings and signed polynomials; independent seven-grade stability argument. | Historical analytic progress; superseded by general theorem. |
| 023 (3 Dec 2026) | Angular pair averaging gave a sharp threshold for first/penultimate/last feedback supports. | Restricted-family theorem, not a universal exclusion. |
| 024 (3 Dec 2026) | Strict ordering of complex-product ratios up to thirteen factors; two degree-24 discriminant certificates; extension to all normalized one-sign-change feedback vectors through fourteen grades. | Universal analytical theorem with exact finite arithmetic checks. Together with the physical fifteen-grade example, establishes the exact minimum dimension 15. |
| 3 Dec revision | Separately prompted adversarial AI reviews of the earlier manuscript; extended checks of the actual ODE Jacobian, scaled numerator and Sturm counts. | Review of earlier draft, not a peer-review claim or certification of the final text. |

## Historical 61-grade witness

Take r=1, mu=1/2, b=1, all 60 transition rates 100, q=100/101, epsilon=10^-8, z_i=q^(i-1)/101 (i<61), z_61=q^60; p_40=q^20/3, p_60=1, and all other p_i=epsilon. Set f_i=1-(i-1)epsilon for i<=40, f_i=(62-i)epsilon for i>=41; beta=V/U^2. The limiting characteristic expression is F=1-(7/4)x^40+(3/4)x^60, x=101/(101+lambda); 4F=(y-1)(3y+2)(y-2), y=x^20. The root y=-2/3 gives an unstable pair. The historical proof used circles of radius 0.1, lower bound 15037/408040 on the comparison expression, and an exact coefficient perturbation bound below 0.001. The test verifies the rational estimates; consult the paper's final fifteen-grade proof for the main result. No periodic orbit is implied.

## Why the chronology matters

The constructive upper bound on the minimum instability dimension preceded the lower-bound theorem. The key breakthrough was changing the question from finding a smaller numerical counterexample to proving an ordering inequality for complex products. The ordering failure at fourteen factors alone is not a physical instability example; the separate fifteen-grade rational witness supplies that step. The full analytical argument is in the monograph. No biological calibration, global attractivity, or nonlinear periodic-orbit claim is made.
