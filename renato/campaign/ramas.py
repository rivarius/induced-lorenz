from ciclos import *

def fixed(par,r):
    a,period,dz=par
    return shooting([r,period,dz],a)

for target, initial in [(15,[0.4,0.7955993243583,1.953974823427]),(82,[0.4,0.3170975740903,7.0633413567])]:
    if target==15:
        grid=np.arange(21,14.5,-0.5)
    else:
        grid=np.sort(np.r_[np.arange(59,82.5,0.5),80.06,80.08])
    for r in grid:
        sol=root(fixed,initial,args=(r,),tol=1e-11)
        if np.max(np.abs(sol.fun))>1e-8 or sol.x[0] < 0.1:
            raise RuntimeError((r,sol.x,sol.fun))
        a,T,dz=initial=sol.x
        result=verify(a,[r,T,dz],160)
        print(",".join(f"{v:.11g}" for v in result),flush=True)
