# Independent internal audit — 26 November 2026

**Conclusion:** the two main theorem packages survived this audit without a theorem-changing repair. The original source manuscripts and all recovered checkers were recovered and replayed. The release is a research draft with an internal analytic audit, not a formal verification or external peer review.

## Claims retained

For fixed `N`, total probability one and collision probability `c`, both extrema of every individual Poissonized discovery-count tail admit a representative with at most two positive levels. On a positive face with `n` coordinates, the nontrivial stationary-point classification is restricted to `3 <= k < n`. It excludes four distinct levels and makes every three-level stationary point a strict saddle. Completion and second-discovery tails have no regular stationary points with three levels.

For a fixed sample size, the minimum of every nondecreasing discovery-count reward admits a two-level representative. Maximum reduction is established for `m <= k+3`, all sample sizes for `k=2` or `k=N`, and `k=3, m<=8`. The general maximum remains open, beginning with `(N,m,k)=(5,8,4)`.

The claim ledger in `CLAIMS.tsv` records each proof dependency, audit action and retained limitation.

## Analytic rederivations

**Constraint geometry.** At nonuniform positive points, the moment gradients are independent. The explicit sphere-in-a-hyperplane curve preserves both moments exactly. Opposite splitting of equal coordinates is only a tangent direction; the second variation must use the Lagrangian Hessian. The original proof uses the correct quadratic multiplier and positive scaling when changing fixed-sum representations.

**Poissonized negative direction.** The three-coordinate restriction produces `q(r)=A exp(r)+B exp(-r)-lambda-nu*r` with `A<0`, `B>0`. The degree-five Hermite interpolant has leading coefficient equal to the weighted derivative sum. Repeated Rolle's theorem gives the factor `1/120` and a strictly negative fifth derivative. This establishes a genuine negative feasible curvature, not merely an unconstrained Hessian sign.

**Excluding four levels.** The secant-slope expression for the exponential divided-difference ratio gives strictly positive endpoint derivatives. The four-coordinate complementary law gives nonnegative `a,b` with `ab<=1`, hence a nondecreasing response `H`. The comparison uses the same outside law for both triples. Endpoint cases, including an empty outside population, satisfy the required denominator and positivity conditions.

**Positive directions.** The outer-splitting calculation freezes the coefficients and the chosen fixed block sum, rather than differentiating a family of stationary equations. The identity only needs `1+b(q-1)>0`, not the false restriction `1-b>=0`. The repeated-middle argument first combines all equal-coordinate partial derivatives in the full chain rule. Its outside distribution is then evaluated at the current point; no derivative of a moving complement is omitted. The derivative of the prefactor vanishes at stationarity because its residual is zero.

**Fixed-sample concavity.** Formal differentiation of `-log(1-s*t+b*t^2-eta*t^3)` yields the exact curvature identity. The complementary triple has product `s*b-eta`, so its second derivative has the same sign. The doubled complementary root list dominates the original list coordinatewise. Nonnegative conditioning weights therefore establish concavity. The affine range and strict range follow from their possible draw counts. The `j=0` conditioning discrepancy is constant and contributes no curvature; `m=0`, `k=1`, and impossible tails are handled separately.

**Minimum and boundary arguments.** Compactness and the auxiliary maximization of the third power sum avoid assuming strict curvature or uniqueness. Three distinct positive roots permit both signs of a small product perturbation. Zero coordinates stay fixed. Constant/zero-tail faces can contain multilevel minimizers, so the representative qualification is essential. Endpoint collision values and active uniform populations do not require invalid multiplier arguments.

**Fixed-sample maxima.** The affine case uses the same tie-break. For second discovery and completion, a strictly concave/convex marginal excludes three collinear multiplier values. For third discovery, the frozen scalar equation has at most three positive roots, with positive outer splitting curvature. The last multiplicity pattern reduces to an explicit quotient of complete homogeneous polynomials. Both derivative numerators through degree five were generated independently with exact coefficients. Every entry actually printed in the manuscript's two appendix arrays was checked against the regenerated polynomial.

**Other retained statements.** The stochastic-mixture corollary follows by finite-dimensional separation of the convex hull of candidate tail vectors plus the nonnegative orthant. The general degree bound follows by a small real-rooted coefficient perturbation and is attributed to the classical degree/half-degree principle, not claimed as an occupancy-specific novelty. Neither statement supplies the missing general maximum theorem.

## Corrections and scope clarifications

1. The original Poissonized abstract informally referred to stationary points whenever the face size exceeded the threshold. This would include the constant first-discovery tail. The abstract now states `3 <= k < n`, matching the original formal theorem.
2. Both manuscripts now carry the requested author and revision date. Bibliographic context is expanded, including Timofte/Riener for the degree reduction.
3. The fixed-sample manuscript's historical exploratory-search paragraph is replaced by fresh reproducible evidence. Historical counts were not silently presented as new runs.
4. The reference API returns `maximum=None` outside proved fixed-sample ranges. Its candidate maximum is labeled as a lower bound on the true maximum in those cases.

No further mathematical gap was identified in the retained theorem arguments. This is an assessment based on the written proofs and checks below, not a guarantee against all possible errors.

## Actual verification runs

| Suite | Result |
|---|---|
| Recovered original Poisson checker | 260 instances passed |
| Recovered Poisson independent audit | 3,167 checks passed; maximum scaled discrepancy `5.85054271011e-94` |
| Recovered fixed-sample exact checker | 2,113 checks passed |
| Fresh exact identities and certificate audit | 1,134 checks passed, including all 130 printed appendix entries |
| Fresh independent Poisson audit | 244 checks at 100 decimal digits; 32 stationary populations; maximum relative identity error `7.40343091137e-72` |
| Fresh feasible-population comparisons | 200 populations, 18,480 inequalities; largest apparent violation `2.7755575615628914e-15` |
| First open case `(5,8,4)` | 64 constrained optimizations, all accepted with constraint residual below `1e-9`; no excess over the candidate maximum |

A second replay of the packaged `make audit` target in a fresh CPython 3.13.18 environment also completed successfully, reproducing the 260, 3,167, 2,113, 1,134 and 244 check totals.

Fresh exact checks use rational arithmetic and symbolic integer coefficients. Fresh Poisson checks independently compute full Bernoulli laws, gradients and Hessians and compare them with second derivatives along exactly moment-preserving circles. The search covers skewed, nearly uniform and boundary populations, multiple times and draw counts, and nonnegative combinations of tails. The optimization runs are floating-point and local; failure to find a counterexample is not a global certificate.

The original archive's eight internal SHA-256 checks all passed. The manuscripts compile without undefined references or overfull/underfull box warnings. The final PDFs are rendered and inspected as part of the release check; build output is kept outside the published source tree.

## Prior work and remaining publication work

- [de Boor, Divided Differences](https://arxiv.org/abs/math/0502036) supplies standard interpolation background; the needed sign argument is also proved directly.
- [Johnson–Goldschmidt, Preservation of log-concavity on summation](https://www.numdam.org/articles/10.1051/ps:2006008/) supplies standard convolution background; the Bernoulli case is reproved in the appendix.
- [Mattner, Bernoulli-convolution extrema](https://arxiv.org/abs/2204.06040) constrains moments of Bernoulli parameters. The present constraint applies to sampling rates before the nonlinear map `p -> 1-exp(-t*p)`; that distinction is explicit.
- [Anceaume et al., coupon optimization](https://arxiv.org/abs/1504.03878) treats uniformity/floor constraints, providing relevant context rather than an exact match to the collision equality.
- [Timofte](https://www.imar.ro/~purice/Inst/2013/VTimofte/polynom1_MSN.pdf) and [Riener](https://arxiv.org/abs/1001.4464) establish the classical degree/half-degree methods.

A focused literature search did not establish bibliographic priority. That remains a separate review item before claiming a new theorem in a journal submission. No journal or preprint submission is represented by this repository preparation. Unknown-population confidence intervals, uncertainty in the collision constraint, arbitrary reward maxima, and general fixed-sample maxima remain outside the proved package.
