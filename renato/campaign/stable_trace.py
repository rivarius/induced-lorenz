"""Local trace of stable manifold of the positive saddle cycle.
Approximate by n positive returns, solving terminal linear stable condition;
not a certification of global contact.
"""
import numpy as np,pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import root,root_scalar
from ciclos import f,jac,x0
seed=pd.read_csv('cycles_audited.csv');seed=seed.iloc[np.argmin(abs(seed.r-80.06))]
rs=[80.00,80.06,80.068,80.0688,80.069,80.08]
rows=[];cycles=[]
for r in rs:
 def shoot(p):
  a,T,eta=p;u=x0(a,r,eta);sol=solve_ivp(lambda t,x:f(x,r),(0,T),u,method='DOP853',rtol=2e-13,atol=2e-14,max_step=T/100);return sol.y[:,-1]-u
 a,T,eta=root(shoot,[seed.a,seed['T'],seed.eta],tol=1e-10).x
 u=x0(a,r,eta);assert np.linalg.norm(shoot([a,T,eta]),np.inf)<1e-10
 def aug(t,y):return np.r_[f(y[:3],r),(jac(y[:3],r)@y[3:].reshape(3,3)).ravel()]
 sol=solve_ivp(aug,(0,T),np.r_[u,np.eye(3).ravel()],method='DOP853',rtol=2e-13,atol=2e-14,max_step=T/160)
 mon=sol.y[3:,-1].reshape(3,3);flow=f(u,r);n=np.array([-1.,1,0]);Proj=np.eye(3)-np.outer(flow,n)/(n@flow)
 Q=np.array([[1,0],[1,0],[0,1]]);P=(Proj@mon@Q)[[0,2],:]
 ev,V=np.linalg.eig(P);l=np.linalg.inv(V)[np.argmax(ev.real),:].real
 l*=np.sign(l[0]);l/=np.linalg.norm(l)
 # stable linear x(z) from l1 dx + l2 dz=0
 cycles.append((r,u[0],u[2],T,ev.real.min(),ev.real.max(),l[0],l[1]))
 def section(t,X):return X[1]-X[0]
 section.direction=-1
 def gap(x,z,nreturn):
  U=[x,x,z]
  v=solve_ivp(lambda t,X:f(X,r),(0,(nreturn+.4)*T),U,method='DOP853',rtol=2e-12,atol=2e-13,max_step=T/80,events=section)
  good=v.y_events[0][v.t_events[0]>1e-8]
  if len(good)<nreturn:raise ValueError('section')
  return l@(good[nreturn-1,[0,2]]-u[[0,2]])
 for dz in np.linspace(-2,2,81):
  z=u[2]+dz; x=u[0]-l[1]/l[0]*dz
  x2=root_scalar(lambda X:gap(X,z,2),x0=x,x1=x+1e-4,method='secant',xtol=1e-13).root
  x4=root_scalar(lambda X:gap(X,z,4),x0=x2,x1=x2+1e-5,method='secant',xtol=1e-13).root
  rows.append([r,x2,x4,z,abs(x4-x2)])
 print('section',r,cycles[-1], 'max diff',max(z[-1] for z in rows if z[0]==r),flush=True)
pd.DataFrame(cycles,columns=['r','x','z','T','m_s','m_u','l_x','l_z']).to_csv('section_cycles.csv',index=False)
pd.DataFrame(rows,columns=['r','x2','x4','z','diff']).to_csv('stable_trace.csv',index=False)
