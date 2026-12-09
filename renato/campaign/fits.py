"""Descriptive scaling of numerical detection times, not a crisis certificate."""
import numpy as np,pandas as pd
from scipy.optimize import least_squares
coarse=pd.read_csv('crisis.csv');fine=pd.read_csv('crisis_fine.csv')
# prefer the longer run if duplicated
df=pd.concat([coarse,fine]).drop_duplicates(['r','dt','seed'],keep='last')
g=df[(df.dt==.002)&(df.r>=80.069)&(df.r<=80.16)].groupby('r')
assert all((t.code!=99).all() for _,t in g)
R=np.array(list(g.groups));m=g.t.mean().to_numpy();n=g.t.size().to_numpy()
print('r,mean_dt0.002,N',list(zip(R,m,n)))
for shift in [30,50,60]:
 for cut in [80.08,80.16]:
  r=R[R<=cut];y=m[R<=cut]-shift
  def fn(p):
   a,rc,gamma=p
   return a-gamma*np.log(r-rc)-np.log(y)
  res=least_squares(fn,[np.log(10),80.0685,.7],bounds=([-20,80.068,.01],[20,80.0689999,3]))
  print(shift,cut,'A,rc,gamma',np.exp(res.x[0]),res.x[1],res.x[2],'rms log',np.sqrt(np.mean(res.fun**2)))
