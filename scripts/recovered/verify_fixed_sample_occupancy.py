#!/usr/bin/env python3
"""Exact certificates for the fixed-sample occupancy research note.

Python >=3.10; SymPy is used only for small polynomial sign certificates.
All distribution, conditioning, curvature and tangent-derivative checks use
fractions.Fraction, not floating-point probabilities or Monte Carlo.
"""
from __future__ import annotations
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from collections import Counter
import random
import sympy as sp

COUNTS: Counter[str] = Counter()

def verify(condition: bool, suite: str, detail: str = '') -> None:
    if not condition:
        raise AssertionError(f'{suite}: {detail}')
    COUNTS[suite] += 1

def outside_laws(w: list[Q], max_m: int) -> list[list[Q]]:
    """Unnormalized word weights, by length and number of distinct letters."""
    n = len(w)
    mass = [Q(0)] * (1 << n)
    mass[0] = Q(1)
    sums = [sum((w[i] for i in range(n) if mask >> i & 1), Q(0))
            for mask in range(1 << n)]
    result = []
    for m in range(max_m + 1):
        row = [Q(0)] * (n + 1)
        for mask, value in enumerate(mass):
            row[mask.bit_count()] += value
        result.append(row)
        if m == max_m:
            break
        nxt = [Q(0)] * (1 << n)
        for mask, value in enumerate(mass):
            if value:
                nxt[mask] += value * sums[mask]
                for i, p in enumerate(w):
                    if not (mask >> i & 1):
                        nxt[mask | (1 << i)] += value * p
        mass = nxt
    return result

def get(row: list[Q], k: int) -> Q:
    return row[k] if 0 <= k < len(row) else Q(0)

def tail_ie(p: list[Q], m: int, k: int) -> Q:
    n = len(p)
    if k <= 0:
        return sum(p, Q(0)) ** m
    if k > n or k > m:
        return Q(0)
    ans = sum(p, Q(0)) ** m
    for j in range(k):
        coeff = (-1) ** (k - 1 - j) * comb(n - j - 1, n - k)
        ans -= coeff * sum((sum((p[i] for i in A), Q(0)) ** m
                            for A in combinations(range(n), j)), Q(0))
    return ans

def tail_gradient(p: list[Q], m: int, k: int) -> list[Q]:
    n = len(p)
    grad = [m * sum(p, Q(0)) ** (m - 1)] * n
    for j in range(1, k):
        coeff = (-1) ** (k - 1 - j) * comb(n - j - 1, n - k)
        for A in combinations(range(n), j):
            dg = coeff * m * sum((p[i] for i in A), Q(0)) ** (m - 1)
            for i in A:
                grad[i] -= dg
    return grad

def h_all(nodes: list[Q], degree: int) -> list[Q]:
    if degree < 0:
        return []
    h = [Q(1)] + [Q(0)] * degree
    for x in nodes:
        for j in range(1, degree + 1):
            h[j] += x * h[j - 1]
    return h

def power_sums_and_second(s: Q, e2: Q, r: Q, m: int):
    P = [Q(0)] * (m + 1)
    D = P.copy(); DD = P.copy()
    P[0] = Q(3)
    if m >= 1: P[1] = s
    if m >= 2: P[2] = s*s - 2*e2
    for j in range(3, m + 1):
        P[j] = s*P[j-1] - e2*P[j-2] + r*P[j-3]
        D[j] = s*D[j-1] - e2*D[j-2] + r*D[j-3] + P[j-3]
        DD[j] = s*DD[j-1] - e2*DD[j-2] + r*DD[j-3] + 2*D[j-3]
    return P, DD

def coefficients(out_laws, m: int, k: int):
    a = [comb(m,j)*get(out_laws[m-j], k-3) for j in range(m+1)]
    b = [comb(m,j)*get(out_laws[m-j], k-2) for j in range(m+1)]
    return a,b

def triple_part(triple, a, b):
    s = sum(triple, Q(0))
    return sum(((a[j]-b[j])*sum((x**j for x in triple), Q(0))
                -a[j]*sum(((s-x)**j for x in triple), Q(0))
                for j in range(len(a))), Q(0))

def rotate_triple(t, rho=Q(1,80)):
    s = sum(t, Q(0)); mean=s/3
    a = [x-mean for x in t]
    ca = [a[2]-a[1], a[0]-a[2], a[1]-a[0]]
    den = 1+3*rho*rho
    return [mean+((1-3*rho*rho)*a[i]+2*rho*ca[i])/den for i in range(3)]

def exact_tests():
    rng = random.Random(261112)
    for n in range(3,9):
        # The first three weights are distinct; all coordinates are positive.
        raw = [2,5,11] + [rng.randrange(2,17) for _ in range(n-3)]
        den = sum(raw); p = [Q(x,den) for x in raw]
        t = p[:3]; alt=rotate_triple(t)
        verify(all(x>0 for x in alt), 'rational feasible perturbations')
        verify(sum(alt)==sum(t) and sum(x*x for x in alt)==sum(x*x for x in t),
               'rational feasible perturbations')
        full=outside_laws(p,15); out=outside_laws(p[3:],15)
        s=sum(t); e2=t[0]*t[1]+t[0]*t[2]+t[1]*t[2]; r=t[0]*t[1]*t[2]
        P,Pdd=power_sums_and_second(s,e2,r,15)
        V,Vdd=power_sums_and_second(2*s,s*s+e2,s*e2-r,15)
        U=[x for x in t for _ in range(2)]
        VV=[s-x for x in t for _ in range(2)]
        hu=h_all(U,9);hv=h_all(VV,9)
        for j in range(16):
            verify(P[j]==sum(x**j for x in t), 'Newton power-sum identities')
            verify(Pdd[j] == (j*hu[j-6] if j>=6 else 0), 'product-curvature identities')
            verify(Vdd[j] == (j*hv[j-6] if j>=6 else 0), 'product-curvature identities')
        for m in range(1,16):
            for k in range(1,n+1):
                verify(tail_ie(p,m,k)==sum(full[m][k:],Q(0)), 'exact occupancy laws')
                if k<3: continue
                a,b=coefficients(out,m,k)
                lhs=tail_ie(alt+p[3:],m,k)-tail_ie(p,m,k)
                rhs=triple_part(alt,a,b)-triple_part(t,a,b)
                verify(lhs==rhs, 'three-coordinate conditioning')
                dd=sum(((a[j]-b[j])*Pdd[j]-a[j]*Vdd[j] for j in range(m+1)),Q(0))
                cert=sum((j*((a[j]-b[j])*hu[j-6]-a[j]*hv[j-6]) for j in range(6,m+1)),Q(0))
                verify(dd==cert, 'exact concavity identity')
                verify(dd<=0, 'exact curvature signs')
                if m>=k+4:
                    verify(dd<0, 'strict-curvature regime')
                if m<=k+3:
                    verify(dd==0, 'affine regime')
    for n in range(4,10):
        r=n-2; den=2+5*r+11
        x,y,z=Q(2,den),Q(5,den),Q(11,den)
        p=[x]+[y]*r+[z];u=z-y;v=y-x;Delta=u*v*(u+v)
        tangent=[u]+[-(u+v)/r]*r+[v]
        for m in range(4,12):
            grad=tail_gradient(p,m,3);d=m-3
            A=h_all([x,y,z],d)[d]
            B=h_all([x+y,x+z,y+z],d)[d]
            C=h_all([x+y,2*y,y+z],d)[d]
            direct=sum((a*b for a,b in zip(grad,tangent)),Q(0))
            formula=m*Delta*(r*A+B-(r-1)*C)
            verify(direct==formula,'third-tail stationary residual')

def polynomial_sign_certificates():
    a,b=sp.symbols('a b')
    def h(d,nodes):
        v=[sp.Integer(1)]+[sp.Integer(0)]*d
        for z in nodes:
            for j in range(1,d+1):v[j]=sp.expand(v[j]+z*v[j-1])
        return v[d]
    for d in range(1,6):
        A=h(d,(a,1,b)); B=h(d,(a+1,a+b,b+1)); C=h(d,(a+1,2,b+1))
        P=sp.expand(B+C);Qd=sp.expand(C-A)
        Qa=sp.Poly(sp.expand(sp.diff(P,a)*Qd-P*sp.diff(Qd,a)),a,b)
        verify(all(v>=0 for v in Qa.coeffs()) and Qa.coeff_monomial(1)>0,
               'exact ratio-monotonicity certificates',f'd={d}')
        verify(sp.expand(P-P.xreplace({a:b,b:a}))==0 and
               sp.expand(Qd-Qd.xreplace({a:b,b:a}))==0,
               'exact ratio symmetry',f'd={d}')
        print(f'R_{d}: derivative numerator has {len(Qa.terms())} nonzero terms, all positive; constant={Qa.coeff_monomial(1)}')

if __name__=='__main__':
    exact_tests()
    polynomial_sign_certificates()
    print('\nEXACT VERIFICATION SUMMARY')
    for key,value in COUNTS.items():print(f'{key}: {value}')
    print(f'TOTAL: {sum(COUNTS.values())}')
    print('All checks passed. Exact identities and coefficient certificates; no floating-point tolerances.')
