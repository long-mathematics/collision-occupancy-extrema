"""Fresh direct-law audit of the Poissonized saddle reductions.

Uses full Bernoulli laws and feasible circles rather than the recovered
checker's conditional formulas. Finite checks do not prove universality.
"""
import json
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'_deps'))
import mpmath as mp
mp.mp.dps=100
counts={};worst=mp.mpf(0)
def check(name,value):
    if not value:raise AssertionError(name)
    counts[name]=counts.get(name,0)+1
def close(name,a,b):
    global worst
    error=abs(a-b)/max(mp.mpf('1e-150'),abs(a),abs(b))
    worst=max(worst,error)
    check(name,error<mp.mpf('1e-65'))
def law(r):
    z=[mp.mpf(1)]
    for a in r:
        q=mp.exp(-a);p=-mp.expm1(-a);v=[mp.mpf(0)]*(len(z)+1)
        for j,f in enumerate(z):v[j]+=q*f;v[j+1]+=p*f
        z=v
    return z
def at(z,k):return z[k] if 0<=k<len(z) else mp.mpf(0)
def tail(r,k):return sum(law(r)[k:])
def derivatives(r,k):
    n=len(r);g=mp.matrix(n,1);H=mp.matrix(n)
    for i in range(n):
        g[i]=mp.exp(-r[i])*at(law(r[:i]+r[i+1:]),k-1)
        H[i,i]=-g[i]
        for j in range(i):
            outside=[a for q,a in enumerate(r) if q not in [i,j]]
            z=law(outside)
            H[i,j]=H[j,i]=mp.exp(-r[i]-r[j])*(at(z,k-2)-at(z,k-1))
    return g,H
def phi(t):return t/mp.tanh(t/2) if t else mp.mpf(2)
def R(u,v):return (phi(v)-phi(u))/(u+v)
def dd(f,x,y,z):return ((f(z)-f(y))/(z-y)-(f(y)-f(x))/(y-x))/(z-x)
def M(x,y,z):return mp.exp(x+y+z)*dd(lambda q:mp.exp(-q),x,y,z)/dd(mp.exp,x,y,z)
def curvature(r,k,v):
    g,H=derivatives(r,k)
    # Fit multipliers using the first and last distinct coordinates.
    nu=(g[len(r)-1]-g[0])/(r[-1]-r[0]);lam=g[0]-nu*r[0]
    residual=max(abs(g[i]-lam-nu*r[i]) for i in range(len(r)))
    check('stationarity',residual/max(abs(a) for a in g)<mp.mpf('1e-65'))
    v=mp.matrix(v);Q=(v.T*(H-nu*mp.eye(len(r)))*v)[0]
    mean=sum(r)/len(r);a=mp.matrix([q-mean for q in r]);rho=mp.norm(a);norm=mp.norm(v)
    def circle(t):return [mean+a[i]*mp.cos(norm*t/rho)+rho*v[i]/norm*mp.sin(norm*t/rho) for i in range(len(r))]
    direct=mp.diff(lambda t:tail(circle(t),k),0,2)
    close('circle_vs_lagrangian',Q,direct)
    return Q
def main():
    stationary=[]
    for x,y,z in [('0.2','0.5','1.1'),('0.00001','0.00002','0.00004'),('0.5','0.50000001','0.50000003'),('1','8','21')]:
        x,y,z=map(mp.mpf,[x,y,z]);u=z-y;v=y-x
        close('hyperbolic_identity',M(x,y,z),mp.exp(y)*(1-R(u,v))/(1+R(u,v)))
        check('endpoint_M_x',mp.diff(lambda a:M(a,y,z),x)>0)
        check('endpoint_M_z',mp.diff(lambda a:M(x,y,a),z)>0)
        check('R_u',mp.diff(lambda a:R(a,v),u)<0)
        check('R_v',mp.diff(lambda a:R(u,a),v)>0)
    for multiplicity in range(2,9):
        for ell in range(1,multiplicity):
            target=mp.mpf(2)*ell/multiplicity-1
            u=mp.mpf(1)
            while R(u,mp.mpf(0))>=target:u*=2
            low=mp.mpf(0);high=mp.mpf(1)
            while R(u,high)<=target:high*=2
            for _ in range(400):
                mid=(low+high)/2
                if R(u,mid)<target:low=mid
                else:high=mid
            root=(low+high)/2
            v=root+mp.exp(-root-10)
            D=multiplicity*(1+R(u,v))-2*ell
            y=mp.log1p(2*ell/D);x=y-v;z=y+u
            check('stationary_positive',x>0)
            rates=[x]+[y]*multiplicity+[z];k=ell+2
            negative=[u,-(u+v)]+[mp.mpf(0)]*(multiplicity-1)+[v]
            B0=u+(multiplicity+1)*v
            positive=[multiplicity*u/B0]+[-(u+v)/B0]*multiplicity+[multiplicity*v/B0]
            neg=curvature(rates,k,negative);pos=curvature(rates,k,positive)
            check('negative_triple_curvature',neg<0);check('positive_stratum_curvature',pos>0)
            stationary.append({'n':len(rates),'k':k,'rates':[mp.nstr(q,30) for q in rates],
                               'negative_curvature':mp.nstr(neg,20),'positive_curvature':mp.nstr(pos,20)})
    for u,v in [('0.05','0.08'),('0.1','0.2'),('0.3','0.1'),('0.2','0.3')]:
        u,v=mp.mpf(u),mp.mpf(v)
        shift=mp.log(2/(mp.exp(u+v)-M(0,v,u+v)))
        x=shift;y=shift+v;z=shift+v+u
        check('outer_population_positive',x>0)
        rates=[x,y,z,z]
        negative=[u,-(u+v),v,0];positive=[0,0,1,-1]
        check('outer_negative_curvature',curvature(rates,3,negative)<0)
        check('outer_positive_curvature',curvature(rates,3,positive)>0)
        stationary.append({'n':4,'k':3,'pattern':'repeated largest','rates':[mp.nstr(q,30) for q in rates]})
    result={'precision_digits':mp.mp.dps,'counts':counts,'total_checks':sum(counts.values()),
            'maximum_relative_identity_error':mp.nstr(worst,12),'stationary_populations':stationary,
            'scope':'Independent finite tests, not formal verification or exhaustive proof.'}
    (ROOT/'results'/'independent_poisson.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='stationary_populations'},indent=2))
if __name__=='__main__':main()
