# Collision-constrained occupancy extrema

Research drafts by Christopher D. Long. Revision: 26 November 2026.

Fix a population-size bound `N`, nonnegative sampling probabilities summing to one, and collision probability `c = sum(p_i^2)`. These manuscripts reduce several sharp discovery-probability bounds to a finite set of populations with at most two distinct positive probability values.

| Objective | Status in this repository |
|---|---|
| Every individual Poissonized occupancy tail, minimum and maximum | Analytic proof supplied and internally audited |
| Fixed-sample minimum of any nondecreasing reward of the discovery count | Analytic proof supplied and internally audited |
| Fixed-sample maximum, `m <= k+3` | Proved in the draft |
| Fixed-sample maximum, `k=2` or `k=N`, any sample size | Proved in the draft |
| Fixed-sample maximum, `k=3, m<=8` | Proved using explicit exact polynomial certificates |
| General fixed-sample maximum | **Open**; first remaining case is `(N,m,k)=(5,8,4)` |

The statements assert existence of a two-level extremizer. They do not say every extremizer is two-level, that the same population optimizes every threshold, or that the theorem solves inference with unknown `N` or uncertain `c`.

## Manuscripts and audit

- [Poissonized theorem: PDF](paper/poissonized.pdf) and [TeX](paper/poissonized.tex), 11 pages.
- [Fixed-sample results: PDF](paper/fixed_sample.pdf) and [TeX](paper/fixed_sample.tex), 9 pages.
- [Independent audit and scope](audit/AUDIT.md), [claim/dependency ledger](audit/CLAIMS.tsv), and [source provenance](PROVENANCE.md).
- [Unmodified recovered source manuscripts](source-originals/).

The original source bundles were recovered, not reconstructed from summaries. This release includes a new internal audit and reproducible calculations. It is not an external peer review, formal proof certificate, journal acceptance, or a claim of bibliographic priority.

## Reproduce

Python 3.11 or later is required. Create an environment and install `requirements.txt`, for example:

```sh
uv venv .venv
uv pip install --python .venv/bin/python -r requirements.txt
make audit PYTHON=.venv/bin/python
make search PYTHON=.venv/bin/python
```

`make audit` reruns all three recovered checkers and the two fresh checkers. The exact checker also verifies every integer printed in the fixed-sample manuscript's two appendix tables. `make search` performs a deterministic-seed floating-point search, including 64 constrained optimizations of the first open case. Logs and machine-readable results are written to `results/`.

With a TeX installation containing the packages imported by the manuscripts:

```sh
make papers
```

The build runs LaTeX twice and places PDFs in `paper/`; auxiliary files stay in `build/`.

## Reference calculations

`scripts/occupancy.py` contains positive recurrences for generic occupancy distributions, the two-group fixed-sample distribution, and the finite candidate family. Its `finite_bounds` function returns `maximum=None` when the fixed-sample maximum reduction is not proved. In that case `candidate_maximum` is only a lower bound on the true maximum.

```python
import sys
sys.path.insert(0, "scripts")
from occupancy import finite_bounds

print(finite_bounds(5, 0.3, time=4.0, threshold=4))
print(finite_bounds(5, 0.3, draws=8, threshold=4))  # maximum remains None
```

The reference implementation uses floating-point arithmetic for candidate roots and numerical bounds. It is not an interval-arithmetic certificate. The exact algebraic checks use `Fraction` and SymPy separately.

## Verification recorded for this revision

All 260 original Poisson checks, 3,167 recovered Poisson audit checks, and 2,113 recovered fixed-sample exact checks passed on replay. Fresh checks cover the curvature identities, both derivative sign certificates for each degree through five, printed certificate entries, and 32 explicitly constructed three-level stationary populations. Fresh numerical searches tested 200 populations and 18,480 inequalities, with only roundoff-scale discrepancies, and found no counterexample in 64 optimizations of `(5,8,4)`. None of these finite searches closes the open maximum problem.

[November exploratory code, original manuscript and audit history](research/2026-11/).
