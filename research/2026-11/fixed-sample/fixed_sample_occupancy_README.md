# Fixed-sample occupancy investigation

This bundle contains a self-contained research note and reproducible checks.

## Proven in the note
- Every nondecreasing reward E phi(K_m), in particular each individual tail,
  has a two-level global minimum under fixed sum p_i and sum p_i^2.
- Both extrema of an individual tail have two-level representatives when
  m <= k+3.
- Maximum results also cover k=2, completion k=N, and k=3 with m<=8.
- Consequently every threshold is resolved for m<=7.

## Not proved
The general fixed-sample maximum assertion. The first sample-size/threshold
pair left by these results is m=8, k=4, for N>=5. No counterexample was found.
No external-referee or proof-assistant certification is claimed.

## Exact verification
Run:
    python verify_fixed_sample_occupancy.py
Requires Python 3.10+ and SymPy. All 2,113 checks use exact rational or symbolic
arithmetic. The analytic proof, not finitely many test points, establishes
the general theorems. The d=4,5 positive coefficient arrays are exact finite
algebraic certificates and are printed in the manuscript appendix.

## Exploratory numerical work
The exploratory folder requires NumPy, SciPy and Numba. Run the scripts from
that folder (optimize_fixed.py imports search_fixed.py):
    python search_fixed.py
    python optimize_fixed.py
    python stratum_search.py
The recorded runs cover 122,500 populations, 1,984 optimization attempts, and
1,080 repeated-middle stratum scans (85 grid points each), respectively.
These are not exhaustive. Subset inclusion-exclusion can lose precision near
zero or one; the random search did not flag any gap above 1e-7, while the
optimization search used a 2e-8 threshold and feasibility checks. The stratum
search uses a positive grouped-occupancy recurrence.
