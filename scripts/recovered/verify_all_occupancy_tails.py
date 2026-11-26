#!/usr/bin/env python3
"""High-precision checks of identities used in the occupancy-tail proof.

These finite tests corroborate the algebra; they are not a proof of the theorem.
Requires mpmath. Run: python verify_all_occupancy_tails.py
"""
from __future__ import annotations
import random
import mpmath as mp

mp.mp.dps = 90
RNG = random.Random(20261111)
TOL = mp.mpf('1e-65')
MAXERR = mp.mpf(0)


def uniform(a: str, b: str) -> mp.mpf:
    return mp.mpf(a) + (mp.mpf(b)-mp.mpf(a))*mp.mpf(RNG.randrange(10**9))/10**9


def check_equal(a: mp.mpf, b: mp.mpf, name: str) -> None:
    global MAXERR
    err = abs(a-b)/max(mp.mpf(1), abs(a), abs(b))
    MAXERR = max(MAXERR, err)
    if err > TOL:
        raise AssertionError(f'{name}: relative/absolute error {mp.nstr(err, 10)}')


def dd2(fun, x: mp.mpf, y: mp.mpf, z: mp.mpf) -> mp.mpf:
    return ((fun(z)-fun(y))/(z-y)-(fun(y)-fun(x))/(y-x))/(z-x)


def M(x: mp.mpf, y: mp.mpf, z: mp.mpf) -> mp.mpf:
    return mp.exp(x+y+z)*dd2(lambda q: mp.exp(-q), x,y,z)/dd2(mp.exp,x,y,z)


def R(u: mp.mpf, v: mp.mpf) -> mp.mpf:
    return (v*mp.coth(v/2)-u*mp.coth(u/2))/(u+v)


def pmf(rates: list[mp.mpf]) -> list[mp.mpf]:
    out=[mp.mpf(1)]
    for r in rates:
        q=mp.exp(-r); s=-mp.expm1(-r)
        nxt=[mp.mpf(0)]*(len(out)+1)
        for j,a in enumerate(out):
            nxt[j]+=a*q; nxt[j+1]+=a*s
        out=nxt
    return out


def tail(rates: list[mp.mpf], k: int) -> mp.mpf:
    return sum(pmf(rates)[k:],mp.mpf(0))


def check_triple_identities(n: int = 100) -> None:
    for _ in range(n):
        x=uniform('.05','1'); y=x+uniform('.1','2');z=y+uniform('.1','2')
        u=z-y;v=y-x;r=R(u,v)
        check_equal(M(x,y,z),mp.exp(y)*(1-r)/(1+r),'exponential mean')
        assert mp.diff(lambda a: M(a,y,z),x)>0
        assert mp.diff(lambda a: M(x,y,a),z)>0
        # Construct the scalar stationary equation from the negative-curvature lemma.
        A=-dd2(lambda q:mp.exp(-q),x,y,z)/dd2(mp.exp,x,y,z)
        fp=lambda q:A*mp.exp(q)+mp.exp(-q)
        nu=(fp(y)-fp(x))/(y-x)
        lam=fp(x)-nu*x
        q=lambda a:fp(a)-lam-nu*a
        check_equal(q(z),mp.mpf(0),'three-root stationarity')
        curvature=sum(mp.diff(q,a)*v0*v0 for a,v0 in
                      zip([x,y,z],[z-y,x-z,y-x]))
        assert curvature<0
    print(f'PASS: {n} exponential-mean and three-coordinate curvature checks')


def check_outer_splits(n: int = 100) -> None:
    for _ in range(n):
        x=uniform('.05','.2');y=x+uniform('.1','.3');z=y+uniform('.1','.3')
        d=RNG.choice([x,z]);qd=mp.exp(d);b=uniform('0','.05');beta=1-b
        mm=M(x,y,z)
        # Solve the three-level stationarity equation for the conditional weight a.
        a=2-b-beta*qd+(beta+b*qd)*mm
        assert a>=0 and a*b<1
        A0=2-a-b;S=mp.exp(x)+mp.exp(y)+mp.exp(z)+qd;P=mp.exp(x+y+z+d)
        g=lambda r:beta*mp.exp(2*r)+(A0-beta*S)*mp.exp(r)+b*P*mp.exp(-r)
        nu=(g(y)-g(x))/(y-x);lam=g(x)-nu*x
        h=lambda r:g(r)-lam-nu*r
        check_equal(h(z),mp.mpf(0),'four-coordinate stationarity')
        if d==x:
            Md=mp.diff(lambda r:M(r,y,z),x);prod=(x-y)*(x-z)
        else:
            Md=mp.diff(lambda r:M(x,y,r),z);prod=(z-x)*(z-y)
        Hp=(1-a*b)/(beta+b*qd)**2
        rhs=prod*dd2(mp.exp,x,y,z)*(beta+b*qd)*(Md+qd*Hp)
        check_equal(mp.diff(h,d),rhs,'outer split derivative')
        assert rhs>0
    print(f'PASS: {n} stationary outer-splitting identities and signs')


def check_middle_strata(n: int = 60) -> None:
    for _ in range(n):
        m=RNG.randrange(2,12);k=RNG.randrange(3,m+2);ell=k-2
        x=uniform('.05','1');v=uniform('.1','1');y=x+v;u=uniform('.1','1');z=y+u
        T=x+m*y+z;C=(m+1)*(u*u+v*v)+2*u*v
        def along(uu):
            vv=(-uu+mp.sqrt((m+1)*C-m*(m+2)*uu*uu))/(m+1)
            yy=(T+vv-uu)/(m+2)
            return tail([yy-vv]+[yy]*m+[yy+uu],k)
        actual=mp.diff(along,u)
        Y=mp.exp(y);b0=u+(m+1)*v;rr=R(u,v)
        D=u*mp.exp(-v)-(u+v)+v*mp.exp(u)
        B=mp.binomial(m-1,k-3)*(-mp.expm1(-y))**(k-3)*mp.exp(-y*(m-k+2))
        J=m*rr+m-2*ell-2*ell/(Y-1)
        Cpos=m*B*mp.exp(-x-y-z)*Y*D*(Y-1)/(ell*b0*(1+rr))
        check_equal(actual,-Cpos*J,'middle-stratum derivative')
        vp=-((m+1)*u+v)/b0;yp=-(u+v)/b0
        Rp=mp.diff(lambda uu:R(uu,v),u)+mp.diff(lambda vv:R(u,vv),v)*vp
        Jp=m*Rp+2*ell*Y*yp/(Y-1)**2
        assert Cpos>0 and Jp<0
    print(f'PASS: {n} general-threshold stratum factorizations and residual signs')


if __name__=='__main__':
    check_triple_identities()
    check_outer_splits()
    check_middle_strata()
    print('Maximum scaled identity error:',mp.nstr(MAXERR,8))
    print('All checks passed. Universal signs are established analytically in the companion proof.')
