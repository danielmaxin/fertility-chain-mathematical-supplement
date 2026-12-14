# Audit guide

The reference is Daniel Maxin, *Fertility-Structured Population Models*, manuscript v10 (December 2026). Appendix labels and section numbers refer to that manuscript. The manuscript is under author review; the companion does not purport to be a peer-reviewed publication.

| Claim | Executable check | Generated record |
|---|---|---|
| Theorem 6.2 / A.6: two degree-24 integer positivity transforms and exact 14-factor ordering failure | verify_ordered_filter.py | ordered_filter_certificate.json (extended script) |
| A.6: independent Sturm variation counts 9 to 9 | verify_exact_certificates.py | ordered_filter_certificate.json |
| Theorem 7.1 / A.7: physical admissibility, equilibrium, negative slope, positive coefficients and two RHP roots by Routh | verify_witness.py | exact_15_certificate.json |
| A.7: independently formed full ODE Jacobian, radial factorization, printed numerator and direct derivative | verify_exact_certificates.py | exact_15_certificate.json |
| Section 10 / A.2: five exact rational brackets and degree-five Sturm count; three sinks by the paper's theorem | verify_exact_certificates.py | exact_3_certificate.json |
| Section 9: numerical equilibria, trace/determinant and trajectory, unequal-participation contrast | reproduce_pest_example.py | pest_example.json, pest_trajectory.csv |
| Section 10: numerical curve and root locations | reproduce_three_grade.py | three_grade_curve.csv, three_grade_roots.csv |
| Historical discovery checks (A.1, A.4) | python -m unittest discover -s discovery -p 'test_*.py' | console output |

The first two verifiers reproduce the code printed in A.6 and A.7. The extended verifier uses exact SymPy rational polynomials and matrices. The full analytic arguments (including the coverage of continuous parameter domains and the stability homotopy) must be read in the paper: running a finite check is not a substitute for reviewing the proofs. Generated CSV/JSON numerical examples use floating-point computations and are not proofs or fitted data. Historical tests are selected checks, not exhaustive reruns of exploratory searches. If the local v10 TeX file is supplied next to the scripts, the numerical scripts also check its embedded curve coordinates. No full manuscript or raw AI discussions are needed to run the exact checks.
