import numpy as np
import scipy.linalg as la
import scipy.special as sp
import scipy.sparse as sparse
import scipy.sparse.linalg as sla
import os,json,sys,time,multiprocessing as mp
pc=2756
id=int(sys.argv[1]);sm=len(sys.argv)>3
def sample(j):
 rng=np.random.default_rng([pc,id,j])
 return j,work(j,rng)
def finish(n):
 fn=sys.argv[2]
 def dump():
  with open(fn+'.part','w') as f:json.dump(dict(pc=pc,task=id,target=n,samples=rows),f,allow_nan=False,default=lambda x:x.tolist())
  os.replace(fn+'.part',fn)
 rows={};last=time.time()
 if sm:
  j,y=sample(0); rows[j]=y
 else:
  with mp.get_context('fork').Pool(min(n,{4355:8,5460:32,4490:48,1965:16,2612:16}.get(pc,128))) as pool:
   for j,y in pool.imap_unordered(sample,range(n),chunksize=1):
    rows[j]=y
    if len(rows)==1 or time.time()-last>600:dump();last=time.time()
 dump()
def work(j,rng):
 n=64 if sm else 4096
 v=10**(-5+(j%64)*4/63);detune=8.36+(.2*(j//64)/31-.1)
 scale=[1,.125][id%2];w=scale*v
 gap=np.hypot(detune,2*w);sq=2*w*w/(gap*(gap+detune))
 shift=2*w*w/(gap+detune)
 ratio=[1e4,1e5,1e6][id//2]
 rate=1e-3*(1-sq+sq*ratio**2)
 N=512
 # lifetimes estimated from sum of independent exponential records
 obs=rng.gamma(N,1/rate,n)/N
 return dict(v=w,gap=gap,shift=shift,mix=sq,dipole_ratio=ratio,lifetime=1/rate,interval=np.percentile(obs,[2.5,50,97.5]))
finish(2048)
