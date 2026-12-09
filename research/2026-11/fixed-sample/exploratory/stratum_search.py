import numpy as np, math, json
from numba import njit
from scipy.optimize import minimize_scalar
@njit
def group_dist(counts,probs,m):
 a,b,c=counts;A=a+1;B=b+1;C=c+1
 dp=np.zeros((A,B,C));dp[0,0,0]=1.
 for step in range(m):
  out=np.zeros_like(dp)
  for i in range(A):
   for j in range(B):
    for k in range(C):
     mass=dp[i,j,k]
     if mass==0: continue
     stay=i*probs[0]+j*probs[1]+k*probs[2]
     out[i,j,k]+=mass*stay
     if i<a:out[i+1,j,k]+=mass*(a-i)*probs[0]
     if j<b:out[i,j+1,k]+=mass*(b-j)*probs[1]
     if k<c:out[i,j,k+1]+=mass*(c-k)*probs[2]
  dp=out
 dist=np.zeros(a+b+c+1)
 for i in range(A):
  for j in range(B):
   for k in range(C):dist[i+j+k]+=dp[i,j,k]
 return dist

def rates(n,c,th):
 r=n-2;sc=math.sqrt((n*c-1)/(r+1+math.sin(2*th)));u=sc*math.cos(th);v=sc*math.sin(th)
 return np.array([(1-u-(r+1)*v)/n,(1+v-u)/n,(1+(r+1)*u+v)/n])

def limit(n,c):
 from scipy.optimize import brentq
 if rates(n,c,math.pi/2)[0]>=0:return math.pi/2
 return brentq(lambda th:rates(n,c,th)[0],0,math.pi/2)

def allcandidate(n,c,m,k):
 best=-1.;bst=None
 for r in range(1,n+1):
  if c<1/r-1e-12:continue
  if abs(c-1/r)<1e-12:
   v=group_dist(np.array([r,0,0]),np.array([1/r,0.,0.]),m)[k:].sum()
   if v>best:best=v;bst=(r,r,1/r,0)
  for h in range(1,r):
   if c>1/h+1e-12:continue
   a=1/r+math.sqrt((r-h)/(h*r)*(c-1/r));b=1/r-math.sqrt(h/((r-h)*r)*(c-1/r))
   v=group_dist(np.array([h,r-h,0]),np.array([a,max(b,0.),0.]),m)[k:].sum()
   if v>best:best=v;bst=(r,h,a,b)
 return best,bst

def run():
 rng=np.random.default_rng(1729);ncases=0;localmax=0
 for n in [4,5,6,7,8,9,10,12,15,20,30,50]:
  r=n-2
  for it in range(90):
   c=1/n+(1-1/n)*10**rng.uniform(-5,-.01)
   m=int(rng.integers(3,4*n+1));ma=limit(n,c)
   ths=np.linspace(.00001,ma-.00001,85)
   distributions=np.array([group_dist(np.array([1,r,1]),rates(n,c,th),m) for th in ths])
   ts=distributions[:,::-1].cumsum(axis=1)[:,::-1]
   ncases+=1
   for k in range(3,min(n,m)+1):
    v=ts[:,k]
    for j in range(1,len(ths)-1):
     if v[j]>max(v[j-1],v[j+1])+1e-10:
      res=minimize_scalar(lambda th:-group_dist(np.array([1,r,1]),rates(n,c,th),m)[k:].sum(),bounds=(ths[j-1],ths[j+1]),method='bounded',options={'xatol':1e-13})
      peak=-res.fun; p=rates(n,c,res.x);best,bp=allcandidate(n,c,m,k)
      localmax+=1
      print('LOCALMAX',n,m,k,c,p.tolist(),peak,best,'gap',peak-best,flush=True)
      if peak-best>1e-9:
       json.dump(dict(n=n,m=m,k=k,c=c,p=p.tolist(),val=peak,best=best,bp=bp),open('/mnt/data/fixed_sample_work/stratum_hit.json','w'));return
  print('done',n,'cases',ncases,'localmax',localmax,flush=True)
if __name__=='__main__':run()
