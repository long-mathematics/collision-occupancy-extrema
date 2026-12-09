import numpy as np, math, json, time
from numba import njit
from scipy.optimize import minimize

@njit
def tails(p,m,W):
    n=len(p); sums=np.zeros(1<<n); cnt=np.zeros(1<<n,np.int64); Sj=np.zeros(n+1)
    for mask in range(1,1<<n):
        bit=mask & -mask; j=0; v=bit
        while v>1:
            v>>=1;j+=1
        sub=mask^bit
        sums[mask]=sums[sub]+p[j];cnt[mask]=cnt[sub]+1
        Sj[cnt[mask]]+=sums[mask]**m
    return 1-W@Sj

def weights(n):
    W=np.zeros((n+1,n+1))
    for k in range(1,n+1):
        for j in range(k):
            W[k,j]=(-1)**(k-1-j)*math.comb(n-j-1,n-k)
    return W

@njit
def candidates(n,c):
    out=np.zeros((n*(n-1)//2+n,n)); row=0
    for r in range(1,n+1):
        if c<1/r-1e-12: continue
        if abs(c-1/r)<1e-12:
            out[row,:r]=1/r; row+=1
        for h in range(1,r):
            l=r-h
            a=1/r+np.sqrt(max(0,l/(h*r)*(c-1/r)))
            b=1/r-np.sqrt(max(0,h/(l*r)*(c-1/r)))
            if b<-1e-12: continue
            out[row,:h]=a;out[row,h:r]=max(0,b);row+=1
    return out[:row]

@njit
def test_batch(ps,ms,W):
    n=ps.shape[1];best=np.zeros(8);qbest=np.zeros(n)
    for it in range(len(ps)):
        p=ps[it];c=p@p
        C=candidates(n,c)
        m=ms[it]
        vals=tails(p,m,W)
        lo=np.ones(n+1)*np.inf;hi=np.ones(n+1)*-np.inf
        for q in C:
            v=tails(q,m,W)
            lo=np.minimum(lo,v);hi=np.maximum(hi,v)
        for k in range(3,min(m,n)+1):
            gap=max(lo[k]-vals[k],vals[k]-hi[k])
            if gap>best[0]:
                best[:]=[gap,n,m,k,c,vals[k],lo[k],hi[k]];qbest=p.copy()
            if gap>1e-7:
                return best,qbest
    return best,qbest

def run():
    rng=np.random.default_rng(826735)
    total=0
    for n in range(3,11):
        W=weights(n)
        for alpha in [.12,.4,1.,3.,12.]:
            num=4000 if n<8 else 1500
            ps=rng.dirichlet(np.full(n,alpha),size=num)
            ms=rng.integers(3,8*n+1,size=num)
            best,p=test_batch(ps,ms,W);total+=num
            print(n,alpha,'tested',total,'best',best.tolist(), 'p',p.tolist(),flush=True)
            if best[0]>1e-7:
                json.dump({'best':best.tolist(),'p':p.tolist()},open('/mnt/data/fixed_sample_work/hit.json','w'));return
if __name__=='__main__': run()
