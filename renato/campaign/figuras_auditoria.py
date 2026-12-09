import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from scipy.interpolate import CubicSpline
from pathlib import Path
p=Path(__file__).resolve().parent
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
def save(fig,name):
 fig.savefig(p.parent/name,bbox_inches='tight',pad_inches=.06);plt.close(fig)
r=np.linspace(130/9,110,900)
fig,ax=plt.subplots(1,2,figsize=(7.2,2.8),layout='constrained')
for h,ls in [(0.25,'--'),(1,'-'),(3,':')]:
 y=(9*r-130)/((r+10)*(r+h-1));ax[0].plot(r,y,ls,label=f'$h={h}$')
ax[0].axhline(.1,color='0.3',lw=1);ax[0].scatter([40-10*np.sqrt(3),40+10*np.sqrt(3)],[.1,.1],c='black',s=12);ax[0].set(xlabel='$r$',ylabel='$b_H$',ylim=(0,.14));ax[0].legend(frameon=False)
B=(9*r-130)/(r+10);ax[1].plot(r,B,label='Hopf clásica',color='#244f78');ax[1].plot(r,.1*r,label='$B=0.1r$',color='#973a25');ax[1].scatter([40-10*np.sqrt(3),40+10*np.sqrt(3)],.1*np.array([40-10*np.sqrt(3),40+10*np.sqrt(3)]),c='black',s=12);ax[1].set(xlabel='$r$',ylabel='$B$',ylim=(0,10));ax[1].legend(frameon=False)
save(fig,'hopf_locus.pdf')
d=pd.read_csv(p/'basins.csv')
fig,axs=plt.subplots(2,3,figsize=(7.3,5),sharex=True,sharey=True,layout='constrained')
cmap=ListedColormap(['#e8bd37','#777777','#181818','#4aa86c']);norm=BoundaryNorm([-1.5,-.5,.5,1.5,100],4)
for (r,g),a in zip(d.groupby('r'),axs.flat):
 m=g[g.x>0].copy();m.x=-m.x;m.code=m.code.map({1:-1,-1:1,99:99});g=pd.concat([g,m]);g[['x','z']]=g[['x','z']].round(6);z=g.pivot(index='z',columns='x',values='code').sort_index(); a.pcolormesh(z.columns,z.index,z.values,cmap=cmap,norm=norm,shading='nearest',rasterized=True);a.set_title(f'$r={r:g}$')
for a in axs[-1]:a.set_xlabel('$x_0=y_0$')
for a in axs[:,0]:a.set_ylabel('$z_0$')
from matplotlib.patches import Patch
fig.legend(handles=[Patch(color=c,label=l) for c,l in zip(cmap.colors,['$E_-$','Eje','$E_+$','Sin captura'])],loc='outside lower center',ncol=4,frameon=False)
save(fig,'cuencas_auditadas.pdf')
d=pd.read_csv(p/'crisis_fine.csv');base=pd.read_csv(p/'crisis.csv')
fig,axs=plt.subplots(1,2,figsize=(7.2,2.9),layout='constrained')
for r in [80.068,80.069,80.070,80.072]:
 g=d[(d.r==r)&(d.dt==.002)];times=np.sort(g[g.code!=99].t);axs[0].step(np.r_[0,times,8000],np.r_[1,1-np.arange(1,len(times)+1)/32,1-len(times)/32],where='post',label=f'{r:.3f}')
axs[0].set(xlabel='$t$',ylabel='Fracción sin captura',xlim=(0,4000),ylim=(-.03,1.03));axs[0].legend(frameon=False,fontsize=8)
for dt,marker in [(.001,'o'),(.002,'s')]:
 g=pd.concat([base[(base.dt==dt)&(base.r>80.072)],d[d.dt==dt]]);g=g[g.code!=99].groupby('r').t.agg(['mean','count']);g=g[g['count']==32];axs[1].scatter(g.index-80.06874,g['mean'],marker=marker,label=f'$\\Delta t={dt:g}$',s=20)
x=np.geomspace(.00025,.095,200);axs[1].plot(x,50+12.14*x**(-.528),color='0.5',lw=1,label='Ajuste ilustrativo');axs[1].set(xscale='log',yscale='log',xlabel='$r-80.06874$',ylabel='Tiempo medio de captura');axs[1].legend(frameon=False,fontsize=8)
save(fig,'crisis_auditada.pdf')
d=pd.read_csv(p/'returns.csv');s=pd.read_csv(p/'stable_trace.csv')
fig,axs=plt.subplots(1,2,figsize=(7.2,2.8),layout='constrained',sharey=True)
for r,a in zip([80.068,80.0688],axs):
 g=d[(d.r==r)&(d.dt==.001)];b=s[s.r==r].sort_values('z');g=g[g.z.between(b.z.min(),b.z.max())];delta=g.x-CubicSpline(b.z,b.x4)(g.z);a.scatter(g.z,delta,s=1,alpha=.35,c='#244f78',rasterized=True);a.axhline(0,c='#973a25',lw=1);a.set(title=f'$r={r:g}$',xlabel='$z$')
axs[0].set_ylabel('$x-x_s(z)$');axs[0].set_ylim(-.09,.10)
save(fig,'contacto_auditado.pdf')
