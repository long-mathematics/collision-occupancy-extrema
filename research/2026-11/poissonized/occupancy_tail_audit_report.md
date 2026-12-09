# Audit report: collision-constrained Poissonized occupancy tails

**Audit disposition: PASS.** No substantive mathematical error or unresolved logical gap was found in the all-tail two-level theorem. The consolidated proof preserves its original scope and makes the previously compressed differential and boundary arguments explicit. This is an analytic audit with independent computational cross-checks, not an external referee report or a proof-assistant formalization.

## Precise result

For every integer N >= 1, t > 0, 1/N <= c <= 1, and 1 <= k <= N, both extrema of

    P_p(K(t) >= k),  sum p_i = 1,  sum p_i^2 = c,  p_i >= 0,

admit vectors with at most two distinct positive coordinate values. Here the discovery indicators are independent Bernoulli variables with probabilities 1-exp(-t p_i).

On a positive face of size n, for 3 <= k < n, stationary points have at most three positive levels, and every three-level stationary point has both positive and negative constrained second variations. For 2 <= k <= n, every relative local extremum on the positive face has at most two levels. All-equal singular points are already one-level.

## Mathematical audit findings

| Component | Disposition | Consolidation |
|---|---|---|
| Three-coordinate conditional expansion | Valid | Fixed-sum extension lemma explicitly permits freezing the block sum and explains the first-moment multiplier shift. |
| Negative constrained direction | Valid | Replaced reliance on a compressed confluent-difference citation by the full degree-five Hermite interpolation calculation and repeated Rolle's theorem. |
| Exponential ratio endpoint monotonicity | Valid | Included explicit formulas for phi', phi'', 1+R, 1-R, and the positive divided-difference numerators. |
| Four-coordinate response | Valid | Recomputed the three four-coordinate tail polynomials. Verified w3>0 even at n=4, k=3 and verified the endpoint zero conventions. |
| Exclusion of four stationary levels | Valid | Uses the same outside law for two triples, strict endpoint monotonicity of M, and nondecreasing H. Strict log-concavity is not needed. |
| Repeated-outer splitting | Valid | Froze S, P and the multipliers while differentiating the scalar divided difference; displayed the correct positive scaling w3/P back to the original objective. No assumption beta >= 0 is used. |
| Repeated-middle stratum | Valid | Expanded the exact chain rule and explained why the moving outside binomial distribution is not accidentally held fixed along the entire curve. At stationarity the derivative of C drops out because J=0. |
| Tangent directions versus feasible paths | Valid, formerly implicit | Added an explicit circle preserving both moments and proved the Lagrangian second-variation identity. An opposite split alone is not an exactly feasible straight line. |
| Boundaries and global extrema | Valid | Separated k=1, k=2, k=n, n<k, N=1, c=1, and uniform active faces. Only existence of a two-level representative is asserted on flat faces. |
| Finite candidates | Valid | Recorded the exact feasibility criterion 1/r <= c <= 1/h, uniform/singleton endpoints and duplicate candidates. |

The earlier TeX's malformed `text{constant}` fragment was also corrected. No theorem-changing repair was required.

## The two most important logical safeguards

**Fixed-sum derivatives.** If U = alpha G + gamma on a fixed-sum hyperplane, with alpha > 0 constant, then the restricted quadratic forms of the Lagrangian Hessians agree up to alpha. Dependence on the frozen block sum only changes the first-moment multiplier. The new manuscript proves this rather than treating an off-hyperplane representation as an identity everywhere.

**Flat-face exception.** The statement is not that every global minimizer is two-level. For example, p=(0.5,0.3,0.2,0,0) has c=0.38 and three positive levels, but P(K(t)>=4)=0 for every t>0. It is a global minimizer. A two-level vector with the same moments and support at most three also gives zero. The theorem asserts the latter representative exists. The k=1 objective is constant on the entire feasible set.

## Computational audit

The original verification script was rerun without changes:

- 100 exponential-mean and triple-curvature instances;
- 100 stationary outer-splitting instances;
- 60 general-threshold stratum instances;
- maximum scaled discrepancy: 1.7473305e-89 at 90 decimal digits.

The new checker is implemented separately and resets its random seed per suite, so each suite gives the same cases when run alone or as part of the full run.

| New suite | Checks |
|---|---:|
| Exact symbolic identities | 3 |
| Independent distributions, gradients, Hessians and conditional representations | 385 |
| Actual stationary populations, full KKT residuals and feasible-circle curvatures | 448 |
| Finite candidates, endpoint moments and random feasible comparisons | 2,331 |
| **Total** | **3,167** |

Thus the new suite has **3 exact symbolic checks and 3,164 numerical/sign checks**. Its largest scaled discrepancy is **5.85054271011e-94**. Ordinary checks use 110 decimal digits; actual-stationary-point checks use 160.

Independent formulations include:

- full subset enumeration versus dynamic-programming Poisson-binomial tails;
- direct full-tail derivative formulas versus numerical differentiation;
- actual Lagrangian Hessians versus second derivatives along exact moment-preserving circles;
- 28 singleton-outer stationary populations covering n=4 through n=10 and every intermediate threshold for those sizes;
- 12 genuine four-type, repeated-largest stationary populations;
- nearly coincident gaps down to 1e-9, strongly asymmetric gaps and widely separated rates;
- synthetic coefficient tests extending beyond the narrow coefficient range of the original checker;
- endpoint collision values, zero coordinates and the flat-face exception.

A negative-indexing mistake in the newly written mpmath matrix checker was detected and corrected before the final run; it was not an error in the proof. The final reproducible log includes only the corrected full run.

These are finite computational checks, not interval certificates covering the continuous parameter domain and not proofs of the universal claims. Those claims rest on the analytic argument.

## Recovery of the original four-type example

For N=4, c=51/128, k=3 and t=16 log 2, the complete candidate comparison gives:

| Positive-level multiplicities (zeros omitted) | Tail probability |
|---|---:|
| One large, two small, one zero | 0.84662216111770638315 |
| Two large, one small, one zero | 0.7383270263671875 |
| One large, three small | **0.88102459067389412942** |
| Two large, two small | **0.71248297427310771658** |

The proposed four-level vector (9/16,1/4,1/8,1/16) has tail 0.8427886962890625, between the sharp endpoints. These numbers are illustrative evaluations; the proof establishes the global reduction.

## Scope not established

The manuscript does not establish the fixed-number-of-draws analogue, a universal result for arbitrary symmetric occupancy rewards or weighted sums of tails, a single distribution maximizing every threshold, a general minimax risk theorem, or confidence intervals when the collision probability is estimated. It does not claim a complete bibliographic novelty search. Strictly positive support of exactly N types is a different attainment question because that domain is not closed.

## Deliverables and reproduction

- `two_level_occupancy_tails_audited.tex`: consolidated, self-contained proof.
- `two_level_occupancy_tails_audited.pdf`: 11-page compiled manuscript.
- `audit_occupancy_tails.py`: independent symbolic and numerical checker.
- `audit_occupancy_tails.log`: final full-run output.
- `original/`: unchanged input draft, original checker and rerun output in the ZIP bundle.
- `SHA256SUMS.txt`: artifact hashes in the bundle.

Run the new checker with Python 3.10 or newer:

```sh
python -m pip install mpmath sympy
python audit_occupancy_tails.py --suite all
```

Individual suites are `symbolic`, `identities`, `stationary`, and `candidates`.
Compile the manuscript twice with `pdflatex two_level_occupancy_tails_audited.tex`.

## Standard background checked

The self-contained proof uses elementary Hermite interpolation and Rolle's theorem, and elementary preservation of log-concavity under Bernoulli convolution. Background references are C. de Boor, *Divided Differences*, Surveys in Approximation Theory 1 (2005), 46-69; and O. Johnson and C. Goldschmidt, *Preservation of log-concavity on summation*, ESAIM: Probability and Statistics 10 (2006), 206-215. The related theorem of L. Mattner, arXiv:2204.06040, fixes moments of Bernoulli probabilities rather than exponential rates and therefore does not directly prove the result audited here.
