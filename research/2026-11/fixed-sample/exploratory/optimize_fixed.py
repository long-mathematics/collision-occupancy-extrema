from search_fixed import *
import scipy.linalg as la
@njit
def fg(p,m,coef):
    n=len(p); sums=np.zeros(1<<n);cnt=np.zeros(1<<n,np.int64);g=np.zeros(n);f=1.
    for mask in range(1,1<<n):
        bit=mask&-mask;j=0;v=bit
        while v>1:v>>=1;j+=1
        sub=mask^bit;sums[mask]=sums[sub]+p[j];cnt[mask]=cnt[sub]+1
        a=-coef[cnt[mask]]
        if a==0: continue
        s=sums[mask];f+=a*s**m;dg=a*m*s**(m-1)
        for jj in range(n):
            if mask&(1<<jj):g[jj]+=dg
    return f,g

def run():
    rng=np.random.default_rng(9421); num=0
    for n in range(4,11):
        W=weights(n)
        for z in range(180):
            p=rng.dirichlet(np.full(n,10**rng.uniform(-.4,1)))
            c=p@p;m=int(rng.integers(4,8*n+1));k=int(rng.integers(3,min(n,m)+1))
            if k==n and z%2: continue
            C=candidates(n,c);cs=np.array([tails(q,m,W)[k] for q in C]);lo=cs.min();hi=cs.max()
            if hi-lo<1e-9:continue
            cons=[{'type':'eq','fun':lambda p:p.sum()-1,'jac':lambda p:np.ones(n)}, {'type':'eq','fun':lambda p: p@p-c,'jac':lambda p:2*p}]
            for sign in [-1,1]:
                res=minimize(lambda p: (sign*fg(p,m,W[k])[0],sign*fg(p,m,W[k])[1]),p,jac=True,bounds=[(0,1)]*n,constraints=cons,method='SLSQP',options={'ftol':1e-13,'maxiter':350})
                num+=1;val=fg(res.x,m,W[k])[0]
                gap=max(lo-val,val-hi)
                if gap>2e-8 and abs(res.x@res.x-c)<1e-9 and abs(res.x.sum()-1)<1e-10:
                    print('HIT',num,n,m,k,c,val,lo,hi,res.x.tolist(),res.success,flush=True)
                    json.dump(dict(n=n,m=m,k=k,c=c,val=val,lo=lo,hi=hi,p=res.x.tolist()),open('/mnt/data/fixed_sample_work/opt_hit.json','w'));return
            if z%30==0: print('progress',n,z,num,flush=True)
        print('DONE',n,num,flush=True)
if __name__=='__main__':run()
