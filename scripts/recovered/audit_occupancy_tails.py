#!/usr/bin/env python3
"""Independent reproducible audit of the two-level occupancy-tail argument.

Requires Python 3.10+, mpmath and sympy. No files or network input required.
Run: python audit_occupancy_tails.py --suite all
These are finite algebra/numerical checks, NOT a formal proof or exhaustive search.
"""
from __future__ import annotations
import argparse
import itertools
import random
from collections import defaultdict
import mpmath as mp

mp.mp.dps = 110
RNG = random.Random(20261112)
COUNTS: dict[str, int] = defaultdict(int)
MAXERR = mp.mpf(0)
TOL = mp.mpf('1e-65')


def check(a, b, label: str, *, absolute_floor=mp.mpf(1)) -> None:
    global MAXERR
    err = abs(a-b) / max(absolute_floor, abs(a), abs(b))
    MAXERR = max(MAXERR, err)
    if err > TOL:
        raise AssertionError(f'{label}: scaled error {mp.nstr(err, 15)}')
    COUNTS[label] += 1


def positive(x, label: str) -> None:
    if not x > 0:
        raise AssertionError(f'{label}: expected positive, got {mp.nstr(x, 20)}')
    COUNTS[label] += 1


def rand(a='0.05', b='2'):
    return mp.mpf(a) + (mp.mpf(b)-mp.mpf(a))*RNG.randrange(10**9)/10**9


def pmf(rates):
    a = [mp.mpf(1)]
    for r in rates:
        q, p = mp.exp(-r), -mp.expm1(-r)
        b = [mp.mpf(0)]*(len(a)+1)
        for j, w in enumerate(a):
            b[j] += q*w
            b[j+1] += p*w
        a = b
    return a


def at(a, j):
    return a[j] if 0 <= j < len(a) else mp.mpf(0)


def tail(rates, k):
    return mp.fsum(pmf(rates)[max(0,k):])


def subset_tail(rates, k):
    """Separate implementation: enumerate all success/failure subsets."""
    q = [mp.exp(-r) for r in rates]
    p = [-mp.expm1(-r) for r in rates]
    return mp.fsum(mp.fprod(p[i] if mask >> i & 1 else q[i]
                           for i in range(len(rates)))
                   for mask in range(1 << len(rates)) if mask.bit_count() >= k)


def derivatives(rates, k):
    """Direct derivatives of the Bernoulli expectation, without proof reductions."""
    n = len(rates)
    g = mp.matrix(n, 1)
    H = mp.matrix(n, n)
    for i in range(n):
        rest = [r for j, r in enumerate(rates) if j != i]
        g[i] = mp.exp(-rates[i])*at(pmf(rest), k-1)
        H[i,i] = -g[i]
        for j in range(i):
            rest2 = [r for h, r in enumerate(rates) if h != i and h != j]
            a = pmf(rest2)
            H[i,j] = H[j,i] = mp.exp(-rates[i]-rates[j])*(at(a,k-2)-at(a,k-1))
    return g, H


def dd(fun, x, y, z):
    return ((fun(z)-fun(y))/(z-y)-(fun(y)-fun(x))/(y-x))/(z-x)


def mean3(x, y, z):
    return mp.exp(x+y+z)*dd(lambda a: mp.exp(-a),x,y,z)/dd(mp.exp,x,y,z)


def R(u,v):
    return (v*mp.coth(v/2)-u*mp.coth(u/2))/(u+v)


def sphere_curve(rates, direction, s):
    n = len(rates)
    center = mp.fsum(rates)/n
    a = mp.matrix([r-center for r in rates])
    v = mp.matrix(direction)
    rho = mp.sqrt(mp.fdot(a,a))
    speed = mp.sqrt(mp.fdot(v,v))
    return list(mp.matrix([center]*n)+a*mp.cos(speed*s/rho)
                +(rho/speed)*v*mp.sin(speed*s/rho))


def symbolic():
    import sympy as sp
    q = sp.symbols('q0:4', positive=True)
    aa, bb = sp.symbols('a b')
    P = sp.prod(q)
    def numerator(k):
        return sp.expand(sum(sp.prod(q[i]-1 for i in S)
                  for j in range(k,5) for S in itertools.combinations(range(4),j)))
    e1 = sum(q)
    e2 = sum(q[i]*q[j] for i in range(4) for j in range(i))
    e3 = sum(sp.prod(S) for S in itertools.combinations(q,3))
    identity = aa*numerator(2)+numerator(3)+bb*numerator(4)
    target = (aa+1+bb)*P+(2-aa-bb)*e1-(1-bb)*e2-bb*e3+3*aa-3+bb
    assert sp.expand(identity-target) == 0
    COUNTS['exact four-coordinate polynomial identity'] += 1
    A,B,am2,am1,a0,ap1 = sp.symbols('A B am2 am1 a0 ap1')
    lhs=(A*a0+B*am1)**2-(A*am1+B*am2)*(A*ap1+B*a0)
    rhs=A*A*(a0*a0-am1*ap1)+B*B*(am1*am1-am2*a0)+A*B*(a0*am1-am2*ap1)
    assert sp.expand(lhs-rhs) == 0
    COUNTS['exact log-concavity convolution identity'] += 1
    x,y,z,s = sp.symbols('x y z s')
    hx,hy,hz = sp.symbols('hx hy hz')
    hermite=0
    for r,d,other in [(x,hx,(y,z)),(y,hy,(x,z)),(z,hz,(x,y))]:
        L=sp.prod((s-o)/(r-o) for o in other)
        hermite += d*(s-r)*L**2
    lead=sp.expand(hermite).coeff(s,5)
    Delta=(y-x)*(z-x)*(z-y)
    expected=hx*(z-y)**2+hy*(x-z)**2+hz*(y-x)**2
    assert sp.factor(Delta**2*lead-expected) == 0
    COUNTS['exact Hermite curvature coefficient identity'] += 1


def identities():
    for _ in range(45):
        n=RNG.randrange(4,9);k=RNG.randrange(3,n)
        r=[rand() for j in range(n)]
        check(tail(r,k),subset_tail(r,k),'DP versus subset enumeration')
        g,H=derivatives(r,k)
        w=[rand('-1','1') for j in range(n)]
        check(mp.diff(lambda s:tail([r[i]+s*w[i] for i in range(n)],k),0),
              mp.fdot(g,w),'direct full-tail gradient')
        check(mp.diff(lambda s:tail([r[i]+s*w[i] for i in range(n)],k),0,2),
              (mp.matrix(w).T*H*mp.matrix(w))[0],'direct full-tail Hessian')
        x,y,z=sorted(r[:3]); rr=[x,y,z]+r[3:]
        outside=pmf(r[3:]); ss=x+y+z
        A=mp.exp(-ss)*(at(outside,k-3)-at(outside,k-2)); B=at(outside,k-3)
        f=lambda a:A*mp.exp(a)-B*mp.exp(-a)
        v=[z-y,x-z,y-x]
        curve=lambda s:sphere_curve([x,y,z],v,s)
        check(mp.diff(lambda s:tail(curve(s)+r[3:],k),0,2),
              mp.diff(lambda s:mp.fsum(f(a) for a in curve(s)),0,2),
              'triple fixed-sum extension on feasible circle')
        outside4=pmf(r[4:]);w3=at(outside4,k-3)
        a,b=at(outside4,k-2)/w3,at(outside4,k-4)/w3
        if a*b>1+mp.mpf('1e-100'):
            raise AssertionError('conditional log-concavity')
        COUNTS['actual conditional coefficient log-concavity'] += 1
        q=[mp.exp(a) for a in r[:4]];P=mp.fprod(q)
        G=lambda v:(2-a-b)*mp.fsum(mp.exp(x) for x in v)-(1-b)*mp.fsum(
            mp.exp(v[i]+v[j]) for i in range(4) for j in range(i))-b*P*mp.fsum(mp.exp(-x) for x in v)
        w=[rand('-1','1') for j in range(3)];w.append(-mp.fsum(w))
        check(mp.diff(lambda s:tail([r[i]+s*w[i] for i in range(4)]+r[4:],k),0,2)*P/w3,
              mp.diff(lambda s:G([r[i]+s*w[i] for i in range(4)]),0,2),
              'four-coordinate fixed-sum Hessian transfer')
    # Algebra at arbitrary constructed stationary coefficients, not just b<0.05.
    for _ in range(50):
        x=rand('.001','1');y=x+rand('.001','3');z=y+rand('.001','3')
        d=RNG.choice([x,z]);q=mp.exp(d);b=rand('0','3');beta=1-b;M=mean3(x,y,z)
        a=2-b-beta*q+(beta+b*q)*M
        S=mp.exp(x)+mp.exp(y)+mp.exp(z)+q;P=mp.exp(x+y+z+d)
        fun=lambda r:beta*mp.exp(2*r)+(2-a-b-beta*S)*mp.exp(r)+b*P*mp.exp(-r)
        nu=(fun(z)-fun(x))/(z-x);lam=fun(x)-nu*x
        h=lambda r:fun(r)-lam-nu*r
        check(h(y),0,'synthetic scalar stationarity')
        Md=mp.diff((lambda s:mean3(s,y,z)) if d==x else (lambda s:mean3(x,y,s)),d)
        others=[r for r in [x,y,z] if r != d]
        rhs=mp.fprod(d-r for r in others)*dd(mp.exp,x,y,z)*(beta+b*q)*(Md+q*(1-a*b)/(beta+b*q)**2)
        check(mp.diff(h,d),rhs,'outer identity including b greater than one')
    for x,u,v in [(mp.mpf('0.1'),mp.mpf(s),mp.mpf(t))
                   for s,t in [('1e-9','2e-9'),('1e-8','20'),('20','1e-8'),('30','50'),('.3','.7')]]:
        y=x+v;z=y+u
        check(mean3(x,y,z),mp.exp(y)*(1-R(u,v))/(1+R(u,v)),'near-confluent or wide-gap mean')
        positive(mp.diff(lambda a:mean3(a,y,z),x),'mean smallest-node monotonicity')
        positive(mp.diff(lambda a:mean3(x,y,a),z),'mean largest-node monotonicity')


def bisect(fun, lo, hi, iterations=400):
    flo=fun(lo)
    if flo*fun(hi)>0: raise ValueError('not bracketed')
    for _ in range(iterations):
        mid=(lo+hi)/2;fm=fun(mid)
        if fm==0:return mid
        if fm*flo>0:lo=mid;flo=fm
        else:hi=mid
    return (lo+hi)/2


def stationary():
    with mp.workdps(160):
        for m in range(2,9):
            for ell in range(1,m):
                k=ell+2;u=mp.mpf('.1')
                threshold=mp.mpf(2)*ell/m-1
                if threshold<0:
                    u=v=mp.mpf('.01')
                elif threshold==0:
                    v=mp.mpf('.11')
                else:
                    hi=mp.mpf(1)
                    while R(u,hi)<=threshold:hi*=2
                    v0=bisect(lambda v:R(u,v)-threshold,mp.mpf('1e-10'),hi)
                    v=v0+mp.exp(-3*v0)/100
                Y=1+2*ell/(m*R(u,v)+m-2*ell);y=mp.log(Y)
                x,z=y-v,y+u
                positive(x,'constructed stationary population has positive support')
                rates=[x]+[y]*m+[z]
                g,H=derivatives(rates,k)
                nu=(g[m+1]-g[0])/(z-x);lam=g[0]-nu*x
                for i in range(m+2):
                    check(g[i],lam+nu*rates[i],'full objective KKT residual',absolute_floor=mp.mpf('1e-130'))
                HL=H-nu*mp.eye(m+2)
                b0=u+(m+1)*v
                wp=[m*u/b0]+[-(u+v)/b0]*m+[m*v/b0]
                wn=[u,-u-v]+[mp.mpf(0)]*(m-1)+[v]
                qp=(mp.matrix(wp).T*HL*mp.matrix(wp))[0]
                qn=(mp.matrix(wn).T*HL*mp.matrix(wn))[0]
                positive(qp,'actual higher-tail stationary positive curvature')
                positive(-qn,'actual higher-tail stationary negative curvature')
                check(mp.diff(lambda s:tail(sphere_curve(rates,wp,s),k),0,2),qp,
                      'positive curvature via exact feasible circle',absolute_floor=mp.mpf('1e-130'))
                check(mp.diff(lambda s:tail(sphere_curve(rates,wn,s),k),0,2),qn,
                      'negative curvature via exact feasible circle',absolute_floor=mp.mpf('1e-130'))
        # Genuine four-type repeated-largest stationary points, not synthetic weights.
        for j in range(1,13):
            u=mp.mpf(j)/100;v=mp.mpf(13-j)/100
            L=(1-R(u,v))/(1+R(u,v));Y=2/(mp.exp(u)-L)
            y=mp.log(Y);x=y-v;z=y+u;rates=[x,y,z,z]
            positive(x,'outer stationary positive support')
            g,H=derivatives(rates,3);nu=(g[1]-g[0])/(y-x);lam=g[0]-nu*x
            for i in range(4):
                check(g[i],lam+nu*rates[i],'actual outer KKT residual',absolute_floor=mp.mpf('1e-80'))
            HL=H-nu*mp.eye(4);w=mp.matrix([0,0,1,-1]);neg=mp.matrix([u,-u-v,v,0])
            positive((w.T*HL*w)[0],'actual outer splitting positive curvature')
            positive(-(neg.T*HL*neg)[0],'actual outer triple negative curvature')


def candidate_vectors(n,c):
    out=[]
    if c==1:return [[mp.mpf(1)]+[mp.mpf(0)]*(n-1)]
    for r in range(2,n+1):
        if c < mp.mpf(1)/r:continue
        for h in range(1,r):
            ell=r-h
            if c>mp.mpf(1)/h:continue
            a=mp.mpf(1)/r+mp.sqrt(mp.mpf(ell)/(h*r)*(c-mp.mpf(1)/r))
            b=mp.mpf(1)/r-mp.sqrt(mp.mpf(h)/(ell*r)*(c-mp.mpf(1)/r))
            out.append([a]*h+[max(mp.mpf(0),b)]*ell+[mp.mpf(0)]*(n-r))
    return out


def candidates():
    for j in range(100):
        n=RNG.randrange(2,10);raw=[rand('.001','1') for _ in range(n)]
        # Include zero-coordinate faces as well as full support.
        if j%3==0:raw[RNG.randrange(n)]=mp.mpf(0)
        s=mp.fsum(raw);p=[x/s for x in raw];c=mp.fsum(x*x for x in p)
        cv=candidate_vectors(n,c)
        if not cv:raise AssertionError('candidate list empty')
        for q in cv:
            check(mp.fsum(q),1,'candidate first moment')
            check(mp.fsum(x*x for x in q),c,'candidate second moment')
        t=mp.exp(rand('-4','4'));k=RNG.randrange(1,n+1)
        value=tail([t*x for x in p],k)
        vals=[tail([t*x for x in q],k) for q in cv]
        if value<min(vals)-TOL or value>max(vals)+TOL:
            raise AssertionError(f'candidate range violation n={n} k={k}')
        COUNTS['random feasible point inside candidate tail range']+=1
    for n in range(2,10):
        for r in range(1,n+1):
            c=mp.mpf(1)/r
            for q in candidate_vectors(n,c):
                check(mp.fsum(q),1,'endpoint candidate normalization')
                check(mp.fsum(x*x for x in q),c,'endpoint candidate collision')
    # Flat-face exception: a multilevel minimizer exists when its support is below k.
    p=[mp.mpf('.5'),mp.mpf('.3'),mp.mpf('.2'),0,0]
    check(tail(p,4),0,'flat zero-tail face exception')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--suite', choices=['all','symbolic','identities','stationary','candidates'],default='all')
    args=parser.parse_args()
    suites={'symbolic':symbolic,'identities':identities,'stationary':stationary,'candidates':candidates}
    for name,fun in suites.items():
        if args.suite not in ('all',name):continue
        RNG.seed(20261112)  # Each suite is reproducible both alone and in --suite all.
        fun();print(f'PASS suite: {name}',flush=True)
    for label,count in sorted(COUNTS.items()):print(f'{count:5d}  {label}')
    print('Total checks:',sum(COUNTS.values()))
    print('Maximum scaled discrepancy:',mp.nstr(MAXERR,12))
    print('All finite checks passed. Universal claims rest on the analytic manuscript.')

if __name__=='__main__':main()
