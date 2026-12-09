import numpy as np,pandas as pd
from scipy.integrate import solve_ivp
from scipy.linalg import eigvals
from scipy.optimize import root,least_squares
from ciclos import f,jac,x0,verify
from pathlib import Path
import json
# Recompute the 9 printed cycle rows from stored seeds, carrying all double digits.
data=pd.read_csv('ciclos.csv')
targets=[15,22.58579498808,57.40562693514,60,65,80,80.06,80.08,82]
out=[]
for target in targets:
 q=data.iloc[np.argmin(abs(data.r-target))]
 # for near-Hopf rows fix stored r (fixed r for all)
 r=float(q.r)
 def shoot(p,method='DOP853'):
  a,T,eta=p;u=x0(a,r,eta)
  S=solve_ivp(lambda t,x:f(x,r),(0,T),u,method=method,rtol=2e-13,atol=2e-14,max_step=T/100)
  return S.y[:,-1]-u
 p=root(shoot,[q.a,q['T'],q.dz],tol=1e-10).x
 a,T,eta=p; assert a>0 and eta>0 and np.linalg.norm(shoot(p),np.inf)<1e-10
 u=x0(a,r,eta)
 def aug(t,y):
  x=y[:3]; J=jac(x,r)
  return np.r_[f(x,r),(J@y[3:12].reshape(3,3)).ravel(),x[2]+1]
 vals=[]
 for m in ['DOP853','Radau']:
  sol=solve_ivp(aug,(0,T),np.r_[u,np.eye(3).ravel(),0],method=m,rtol=2e-12,atol=2e-14,max_step=T/160)
  aend=sol.y[:,-1];M=aend[3:12].reshape(3,3);mu=np.sort(np.linalg.eigvals(M).real)
  assert abs(mu[1]-1)<1e-7
  li=np.exp(-11*T-.1*aend[-1]);vals.append((np.linalg.norm(aend[:3]-u,np.inf),*mu,li,abs(np.prod(mu)-li)/li))
 out.append([r,a,eta,T,*vals[0],*vals[1]])
 print('cycle',r,vals,flush=True)
pd.DataFrame(out,columns=['r','a','eta','T']+[m+'_'+s for m in ['DOP853','Radau'] for s in ['resid','mu_s','mu_t','mu_u','liouville','relative_defect']]).to_csv('cycles_audited.csv',index=False,float_format='%.17g')
