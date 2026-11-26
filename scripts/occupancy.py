"""Reference occupancy calculations. No optimizer is silently treated as proved."""
from math import sqrt, exp, comb


def candidates(n, collision, tolerance=1e-12):
    """Enumerate the complete two-positive-level candidate family.

    This is an exact structural parameterization implemented in floating point.
    It does not certify a maximum in unresolved fixed-sample parameter ranges.
    """
    if n < 1 or not 1 / n - tolerance <= collision <= 1 + tolerance:
        raise ValueError("Require n >= 1 and 1/n <= collision <= 1")
    out = []
    if abs(collision - 1) <= tolerance:
        out.append([1.] + [0.] * (n - 1))
    for r in range(2, n + 1):
        if collision < 1 / r - tolerance:
            continue
        for h in range(1, r):
            if collision > 1 / h + tolerance:
                continue
            ell = r - h
            gap = max(0., collision - 1 / r)
            a = 1 / r + sqrt(ell * gap / (h * r))
            b = 1 / r - sqrt(h * gap / (ell * r))
            if b >= -tolerance:
                out.append([a] * h + [max(b, 0.)] * ell + [0.] * (n - r))
    return out


def poisson_law(rates):
    law = [1.]
    for rate in rates:
        q = exp(-rate)
        nxt = [0.] * (len(law) + 1)
        for j, v in enumerate(law):
            nxt[j] += q * v
            nxt[j + 1] += (1 - q) * v
        law = nxt
    return law


def poisson_tail(p, time, threshold):
    if time < 0:
        raise ValueError("Require nonnegative time")
    return sum(poisson_law([time * v for v in p])[max(0, threshold):])


def fixed_law(p, draws):
    """Positive subset-state DP; exact when p uses Fraction arithmetic."""
    if draws < 0:
        raise ValueError("Require a nonnegative number of draws")
    states = {0: 1}
    for _ in range(draws):
        nxt = {}
        for mask, weight in states.items():
            for j, prob in enumerate(p):
                new = mask | (1 << j)
                nxt[new] = nxt.get(new, 0) + prob * weight
        states = nxt
    law = [0] * (len(p) + 1)
    for mask, weight in states.items():
        law[mask.bit_count()] += weight
    return law


def fixed_tail(p, draws, threshold):
    return sum(fixed_law(p, draws)[max(0, threshold):])


def two_group_law(h, ell, a, b, draws):
    """Positive (discovered-large, discovered-small) recurrence."""
    states = {(0, 0): 1}
    for _ in range(draws):
        nxt = {}
        for (u, v), weight in states.items():
            for state, prob in [((u, v), u*a+v*b),
                                ((u+1, v), (h-u)*a),
                                ((u, v+1), (ell-v)*b)]:
                if prob:
                    nxt[state] = nxt.get(state, 0) + weight * prob
        states = nxt
    law = [0] * (h + ell + 1)
    for (u, v), weight in states.items():
        law[u+v] += weight
    return law


def fixed_maximum_proved(n, draws, threshold):
    """Whether this package proves the finite-candidate maximum reduction."""
    return (threshold <= 1 or threshold > min(n, draws)
            or threshold == 2 or threshold == n
            or draws <= threshold + 3
            or (threshold == 3 and draws <= 8))


def finite_bounds(n, collision, *, draws=None, time=None, threshold=2):
    if (draws is None) == (time is None):
        raise ValueError("Supply exactly one of draws or time")
    pops = candidates(n, collision)
    if time is not None:
        vals = [poisson_tail(p, time, threshold) for p in pops]
        status = True
    else:
        vals = []
        for p in pops:
            # n in numerical examples is small; the generic DP is transparent.
            vals.append(fixed_tail(p, draws, threshold))
        status = fixed_maximum_proved(n, draws, threshold)
    return {"minimum": min(vals), "candidate_maximum": max(vals),
            "maximum_reduction_proved": status,
            "maximum": max(vals) if status else None,
            "candidate_count": len(vals)}
