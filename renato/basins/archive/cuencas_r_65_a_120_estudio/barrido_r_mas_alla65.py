# -*- coding: utf-8 -*-
"""Estudio exploratorio de cuencas del Lorenz cúbico para r>65.

Emplea simetría exacta S(x,y,z)=(-x,-y,z) sobre y0=x0.
Categorías:
 0 = escape analítico por z0<-h
 1 = C+ (negro, tilde{x}_2)
 2 = C- (amarillo, tilde{x}_3)
 3 = no convergente a focos antes de tf; clase oscilatoria (verde limón)
 4 = escape / fallo numérico (magenta, diagnóstico)
 5 = otro/no resuelto (gris, diagnóstico)
La clase 3 no es, por sí sola, prueba de un atractor caótico.
"""
from __future__ import annotations
import os, time, json, argparse, csv
from pathlib import Path
import numpy as np
from numba import njit, prange

SIGMA=10.0; B=0.1; H=1.0

@njit(inline='always')
def deriv(x,y,z,r):
    return SIGMA*(y-x), r*x-y-x*z, (z+H)*(x*y-B*z)

@njit(inline='always')
def rk4(x,y,z,r,dt):
    a1,a2,a3=deriv(x,y,z,r)
    b1,b2,b3=deriv(x+dt*a1/2,y+dt*a2/2,z+dt*a3/2,r)
    c1,c2,c3=deriv(x+dt*b1/2,y+dt*b2/2,z+dt*b3/2,r)
    d1,d2,d3=deriv(x+dt*c1,y+dt*c2,z+dt*c3,r)
    return x+dt*(a1+2*b1+2*c1+d1)/6, y+dt*(a2+2*b2+2*c2+d2)/6, z+dt*(a3+2*b3+2*c3+d3)/6

@njit(inline='always')
def classify(x0,z0,r,dt,steps,window_steps):
    if z0<-H: return 0,0.0,0.0,0.0,0.0
    x=x0; y=x0; z=z0
    a=np.sqrt(B*(r-1.0)); eqz=r-1.0
    xmin=1e90;xmax=-1e90;zmin=1e90;zmax=-1e90
    for i in range(steps):
        x,y,z=rk4(x,y,z,r,dt)
        if not(np.isfinite(x) and np.isfinite(y) and np.isfinite(z)) or abs(x)>1e5 or abs(y)>1e5 or abs(z)>1e5 or z< -1.00001:
            return 4,x,y,z,(i+1)*dt
        # In a small ball about equilibrium, guaranteed local attractive and numerical status stable.
        if i>=int(50.0/dt) and i%150==0:
            dpos=(x-a)**2+(y-a)**2+(z-eqz)**2
            dneg=(x+a)**2+(y+a)**2+(z-eqz)**2
            if dpos<1e-9: return 1,x,y,z,(i+1)*dt
            if dneg<1e-9: return 2,x,y,z,(i+1)*dt
        if i>=steps-window_steps:
            if x<xmin:xmin=x
            if x>xmax:xmax=x
            if z<zmin:zmin=z
            if z>zmax:zmax=z
    dx=xmax-xmin; dz=zmax-zmin
    dp=(x-a)**2+(y-a)**2+(z-eqz)**2
    dm=(x+a)**2+(y+a)**2+(z-eqz)**2
    if dx<1e-3 and dz<1e-3:
        if dp<.2**2: return 1,x,y,z,steps*dt
        if dm<.2**2: return 2,x,y,z,steps*dt
        return 5,x,y,z,steps*dt
    return 3,x,y,z,steps*dt

@njit(parallel=True)
def grid_r(xpos,zs,r,dt,steps,window_steps):
    nz,nx=len(zs),len(xpos)
    data=np.empty((nz,nx),dtype=np.uint8)
    tstop=np.empty((nz,nx),dtype=np.float32)
    for j in prange(nz):
        for k in range(nx):
            cl,x,y,z,tt=classify(xpos[k],zs[j],r,dt,steps,window_steps)
            data[j,k]=cl;tstop[j,k]=tt
    return data,tstop

def reflect(right):
    left=right[:,::-1].copy()
    mask1=left==1;mask2=left==2
    left[mask1]=2;left[mask2]=1
    return np.hstack((left,right))

def colors():
    from matplotlib.colors import ListedColormap, BoundaryNorm
    colors=['#FFFFFF','#000000','#FFD21A','#B4DE73','#d73b76','#888888']
    return ListedColormap(colors),BoundaryNorm(np.arange(-.5,6.5,1),6)

def save_figure(grid,xs,zs,r,path,title=True):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.ticker import FuncFormatter
    plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':18})
    fig=plt.figure(figsize=(8,7),dpi=160)
    ax=fig.add_axes([.11,.14,.69,.79]); cax=fig.add_axes([.845,.22,.035,.57])
    cmap,norm=colors()
    ax.imshow(grid,origin='lower',extent=[xs[0],xs[-1],zs[0],zs[-1]],interpolation='nearest',aspect='auto',cmap=cmap,norm=norm)
    ax.axhline(-1,color='#8C39B2',ls='--',lw=1.1)
    a=np.sqrt(B*(r-1))
    ax.plot([-a,a],[r-1,r-1],marker='o',ls='none',ms=6,mfc='none',mec='#009D7A',mew=1.4)
    ax.plot([0],[-1],marker='s',ls='none',ms=5,mfc='none',mec='#009D7A',mew=1.3)
    ax.set(xlim=(-8,8),ylim=(zs[0],zs[-1]))
    ax.set_title(rf'$r={r:g}$',fontsize=23)
    ax.set_xlabel(r'$x_0=y_0$',fontsize=25);ax.set_ylabel(r'$z_0$',fontsize=25)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_:rf'${v:g}$'))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:rf'${v:g}$'))
    ax.tick_params(labelsize=17)
    bar=ListedColormap(['#000000','#FFD21A','#B4DE73'])
    sm=ScalarMappable(cmap=bar,norm=BoundaryNorm([0,1,2,3],3));sm.set_array([])
    cb=fig.colorbar(sm,cax=cax,boundaries=[0,1,2,3],ticks=[.5,1.5,2.5],spacing='uniform')
    cb.ax.set_yticklabels([r'$\tilde{x}_2$',r'$\tilde{x}_3$',r'$\mathcal{A}_c$'])
    cb.ax.tick_params(labelsize=23,length=0,pad=10)
    fig.savefig(path,dpi=350,bbox_inches='tight',pad_inches=.04)
    plt.close(fig)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--r',nargs='+',type=float,default=[70,75,80,82,84,86,88,90,95,100,120])
    p.add_argument('--nx',type=int,default=160)
    p.add_argument('--nz',type=int,default=200)
    p.add_argument('--tf',type=float,default=400.)
    p.add_argument('--dt',type=float,default=0.005)
    p.add_argument('--out',type=Path,default=Path(__file__).parent/'cuencas_r_mayor65')
    args=p.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
    assert args.nx%2==0 and args.tf>=50
    summary=[]
    for r in args.r:
        xs=np.linspace(-8,8,args.nx)
        xpos=xs[args.nx//2:]
        zs=np.linspace(-5,max(50,1.65*r-1),args.nz)
        tic=time.perf_counter()
        half,ts=grid_r(xpos,zs,r,args.dt,int(args.tf/args.dt),int(50/args.dt))
        full=reflect(half)
        counts=np.bincount(full.ravel(),minlength=6)
        inside=zs> -H
        count_inside=np.bincount(full[inside].ravel(),minlength=6)
        fraction=100*count_inside/np.sum(count_inside)
        tag=f'{r:g}'.replace('.','p')
        np.savez_compressed(out/f'r{tag}_datos.npz',classes=full,x0=xs,z0=zs,t_stop_pos=ts,
                     half_classes=half,parameters=np.array([SIGMA,r,B,H,args.dt,args.tf]))
        save_figure(full,xs,zs,r,out/f'r{tag}_cuencas.png')
        summary.append([r, args.nx,args.nz,float(zs[-1]), *counts.tolist(),*fraction.tolist()])
        print(f'r={r:g}: {time.perf_counter()-tic:.2f}s, classes {counts.tolist()}, proportions upper {[round(v,3) for v in fraction.tolist()]}',flush=True)
    with open(out/'resumen_barrido.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['r','nx','nz','zmax','count0','count1','count2','count3','count4','count5','pct0','pct1','pct2','pct3','pct4','pct5'])
        writer.writerows(summary)
    (out/'LEEME.txt').write_text('''Barrido numérico de cuencas sobre (x0,y0,z0)=(x0,x0,z0).\n'
        'Parámetros sigma=10, b=0.1, h=1; integración RK4 con Numba.\n'
        'Simetría S(x,y,z)=(-x,-y,z) empleada para la mitad negativa de la malla.\n'
        'Clase 3 es oscilatoria/no convergida para tiempo finito, NO prueba caos.\n'
        'Para r crecientes se escala zmax=1.65*r-1, x0 fijo [-8,8].\n'
        'Los porcentajes se calculan exclusivamente para z0> -1.\n''',encoding='utf-8')
if __name__=='__main__':main()
