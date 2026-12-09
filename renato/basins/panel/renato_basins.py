from pathlib import Path
import numpy as np, matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent
from matplotlib.patches import Rectangle
from matplotlib.colors import ListedColormap
from scipy.integrate import solve_ivp
plt.rcParams.update({'mathtext.fontset':'cm','font.family':'serif','pdf.fonttype':42,'font.size':11})
colors=['white','black','#ffd21a','#b5df75','red','#aaaaaa']
f=plt.figure(figsize=(9,13))
for r,l,b in [(15,.081,.712),(60,.57,.712),(65,.3255,.4),(80,.081,.088),(82,.57,.088)]:
 d=np.load(BASE / f'r{r}.npz');x,z,c=d['x'],d['z'],d['c']
 if r==15:
  v=[1.1989400424922738,1.1846617796019017,14.173652764840355]
  q=solve_ivp(lambda t,u:[10*(u[1]-u[0]),15*u[0]-u[1]-u[0]*u[2],(u[2]+1)*(u[0]*u[1]-.1*u[2])],[0,400],v,method='DOP853',rtol=1e-11,atol=1e-13)
  assert np.allclose(q.y[:,-1],[np.sqrt(1.4)]*2+[14]) and c[379,192]==3
  c[379,192]=1
 a=f.add_axes([l,b,.414,.25])
 dx,dz=x[1]-x[0],z[1]-z[0]
 a.imshow(c,origin='lower',extent=[x[0]-dx/2,x[-1]+dx/2,z[0]-dz/2,z[-1]+dz/2],cmap=ListedColormap(colors),vmin=0,vmax=5,interpolation='nearest',aspect='auto')
 a.set(xlim=(x[0],x[-1]),ylim=(-5,z[-1]))
 ticks=np.arange(-10,11,5) if r==80 else np.arange(-7.5,8,2.5)
 a.set_xticks(ticks,[f'${t:g}$' for t in ticks])
 a.set_yticks(np.arange(0,z[-1]+.01,10 if r==15 else 20))
 a.set_title(f'$r={r}$',fontsize=17,pad=4)
 a.set_xlabel('$x_0=y_0$',fontsize=16,labelpad=1);a.set_ylabel('$z_0$',fontsize=16,labelpad=1)
 a.axvline(0,color='gray',alpha=.45,lw=.55)
 a.axhline(-1,color='#9243ad',ls='--',lw=.85)
 a.text(.96,.109 if r==15 else .061,'$z=-h$',transform=a.transAxes,ha='right',fontsize=11,color='#742b91')
 for u in [-1,1,0]:a.plot(u*np.sqrt(.1*(r-1)),r-1 if u else -1,'o' if u else 's',ms=4,mfc='none',mec='#009e9b',mew=1.1)
bar=f.add_axes([.095,.025,.86,.014]);bar.set_axis_off()
for i,s in enumerate([r'$\tilde{x}_2$  Stable attractor',r'$\tilde{x}_3$  Stable attractor',r'$\mathcal{A}_c$  Chaotic attractor','Escape region']):
 bar.add_patch(Rectangle((i/4,0),.25,1,facecolor=colors[(i+1)%4],ec='black',lw=.8,clip_on=False))
 bar.text((i+.5)/4,-.22,s,ha='center',va='top',fontsize=12)
for ext in ['pdf','png']:f.savefig(BASE / ('renato_basins.'+ext),dpi=500)
