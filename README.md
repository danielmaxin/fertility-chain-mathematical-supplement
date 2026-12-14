# Fertility-Structured Population Models — mathematical supplement

Daniel Maxin, December 2026. This public companion contains selected research milestones and reproducible mathematical certificates for the monograph. The full private development history and unrelated investigations are not part of this release.

## Start here

Python 3.11 or later is recommended. From the repository root:

```sh
python -m pip install -r requirements.txt
python run_all.py
```

Do not use Python's -O flag (the certificates depend on assertions). The two basic scripts, verify_witness.py and verify_ordered_filter.py, use only the standard library. The permanent [certificates/](certificates/) directory contains the three verified exact JSON records. The extended script regenerates them in the repository directory; numerical scripts generate CSV/JSON data for the two examples. The optional historical checks use unittest. The Actions workflow independently runs the suite and makes the generated files available as a downloadable workflow artifact when successful.

Read [AUDIT_GUIDE.md](AUDIT_GUIDE.md) for the correspondence between manuscript claims and code, and [RESEARCH_HISTORY.md](RESEARCH_HISTORY.md) for the major discoveries. [PROVENANCE.json](PROVENANCE.json) records the source-blob identifiers of the selected archived scripts. This is a curated reproducibility package, not a log of every trial. No AI service is needed to reproduce the computations.

The exact minimum instability dimension is 15 for the specified model. The main proof combines an analytic universal theorem through fourteen grades with a strictly admissible rational fifteen-grade counterexample. Numerical illustrations are not empirical fits. The author retains responsibility for the mathematical arguments. Independently prompted AI audits of an earlier version are not human peer review. Cite the monograph and the relevant immutable GitHub commit.
