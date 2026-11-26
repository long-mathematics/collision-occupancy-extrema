"""Reproducible numerical searches, including the open (N,m,k)=(5,8,4)."""
import json
import math
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from occupancy import candidates, poisson_law, fixed_law, fixed_maximum_proved, fixed_tail
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(20261126)
def suffixes(law):return np.cumsum(np.asarray(law,dtype=float)[::-1])[::-1]
def main():
    checks=0;population_count=0;worst=0.;open_best=-1.;open_witness=None
    for n in range(3,8):
        for trial in range(40):
            # Include strongly skewed, nearly uniform and zero-coordinate cases.
            p=rng.dirichlet(np.full(n,[.15,1.,8.][trial%3]))
            if trial%8==0:p[-1]=0;p/=sum(p)
            c=float(p@p);cs=candidates(n,c)
            population_count+=1
            for time in [.1,1.,5.,25.]:
                target=suffixes(poisson_law(time*p))
                values=np.array([suffixes(poisson_law(time*np.array(q))) for q in cs])
                violation=max(float(np.max(values.min(axis=0)-target)),float(np.max(target-values.max(axis=0))))
                worst=max(worst,violation);checks+=2*n
                if violation>2e-10:raise AssertionError(('poisson',n,c,time,p.tolist(),violation))
            for draws in [0,3,7,8,11]:
                target=suffixes(fixed_law(p,draws))
                values=np.array([suffixes(fixed_law(q,draws)) for q in cs])
                for k in range(1,n+1):
                    violation=float(values[:,k].min()-target[k]);checks+=1
                    if fixed_maximum_proved(n,draws,k):
                        violation=max(violation,float(target[k]-values[:,k].max()));checks+=1
                    if violation>2e-10:raise AssertionError(('fixed proved',n,c,draws,k,p.tolist(),violation))
                    worst=max(worst,violation)
                weights=rng.random(n+1);weights[0]=0
                violation=float(np.min(values@weights)-target@weights);checks+=1
                if violation>2e-10:raise AssertionError(('increasing_reward',n,c,draws,p.tolist(),violation))
                worst=max(worst,violation)
    runs=[]
    for c in [.205,.22,.25,.3,.38,.5,.7,.9]:
        cs=candidates(5,c);benchmark=max(fixed_tail(q,8,4) for q in cs)
        # Start at feasible candidates; random feasible starts are rotations
        # on the moment sphere rejected if they leave the positive orthant.
        starts=[np.array(q) for q in cs[:3]]
        while len(starts)<8:
            v=rng.normal(size=5);v-=v.mean();v/=np.linalg.norm(v)
            p=np.full(5,.2)+math.sqrt(c-.2)*v
            if min(p)>=0:starts.append(p)
            elif c>.5:
                # High-c feasible sphere patch is small; perturb a candidate.
                q=np.array(cs[0]);w=rng.normal(size=5);w-=w.mean()
                base=q-.2;w-=w@base/(base@base)*base;w/=np.linalg.norm(w)
                angle=rng.uniform(-.015,.015)
                p=.2+base*math.cos(angle)+math.sqrt(c-.2)*w*math.sin(angle)
                if min(p)>=0:starts.append(p)
        for start in starts:
            result=minimize(lambda q:-fixed_tail(q,8,4),start,method='SLSQP',bounds=[(0,1)]*5,
                constraints=[{'type':'eq','fun':lambda q:sum(q)-1},
                             {'type':'eq','fun':lambda q,c=c:q@q-c}],
                options={'ftol':1e-12,'maxiter':400})
            residual=max(abs(sum(result.x)-1),abs(result.x@result.x-c),max(0.,-min(result.x)))
            excess=-float(result.fun)-benchmark
            accepted=bool(result.success and residual<1e-9)
            if accepted and excess>open_best:open_best=excess;open_witness={'c':c,'p':result.x.tolist()}
            runs.append({'c':c,'success':bool(result.success),'accepted':accepted,'constraint_residual':residual,
                         'excess_above_candidate_maximum':excess,'iterations':int(result.nit)})
            if accepted and excess>2e-8:raise AssertionError(('open_counterexample',c,result.x.tolist(),excess))
    report={'seed':20261126,'sampled_populations':population_count,'inequality_checks':checks,
            'largest_proved_bound_violation_roundoff':worst,'open_case':[5,8,4],
            'optimization_runs':len(runs),'accepted_runs':sum(v['accepted'] for v in runs),
            'largest_open_case_excess':open_best,'largest_excess_population':open_witness,
            'runs':runs,'scope':'Floating-point non-exhaustive search. The general fixed-sample maximum remains open.'}
    (ROOT/'results'/'counterexample_search.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='runs'},indent=2))
if __name__=='__main__':main()
