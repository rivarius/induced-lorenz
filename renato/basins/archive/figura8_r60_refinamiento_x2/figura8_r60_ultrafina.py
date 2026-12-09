# -*- coding: utf-8 -*-
"""Figura 8(c), r=60: cálculo refinado de cuencas y representación científica.

Sistema: x'=10(y-x), y'=60x-y-xz, z'=(z+1)(xy-0.1z).
Sección: (x0,y0,z0)=(u,u,v), u in [-8,8], v in [-5,120].

Clases:
    0 escape finito en v < -1 (establecido analíticamente)
    1 C+ = x tilde 2 (negro)
    2 C- = x tilde 3 (amarillo)
    3 oscilatorio / no convergido a tiempo final (verde limón; no demuestra caos)
    4 escape numérico / violación de invariancia (diagnóstico)
    5 otros/no clasificados (diagnóstico)

Se integra únicamente u>0; para u<0 se reconstruye por la simetría EXACTA
  (x,y,z) -> (-x,-y,z).
Esto reduce el costo sin interpolar ni inferir nuevas soluciones.

Uso:
  py -3 figura8_r60_ultrafina.py --nx 800 --nz 1000 --dt 0.005 --tf 400
  py -3 figura8_r60_ultrafina.py --solo-grafica
Dependencias: numpy, numba, matplotlib
"""
from __future__ import annotations
import os
import json
import argparse
import time
from pathlib import Path
import numpy as np
from numba import njit, prange

SIGMA=10.0
R=60.0
B=0.1
H=1.0
XMIN,XMAX=-8.0,8.0
ZMIN,ZMAX=-5.0,120.0
ESCAPE_LIMIT=1e4
EQ_WINDOW_TOL=1e-3
EQ_DISTANCE_TOL=0.20

@njit(inline='always')
def rhs(x,y,z):
    return SIGMA*(y-x), R*x-y-x*z, (z+H)*(x*y-B*z)

@njit(inline='always')
def rk4(x,y,z,dt):
    k1x,k1y,k1z=rhs(x,y,z)
    k2x,k2y,k2z=rhs(x+dt*k1x/2,y+dt*k1y/2,z+dt*k1z/2)
    k3x,k3y,k3z=rhs(x+dt*k2x/2,y+dt*k2y/2,z+dt*k2z/2)
    k4x,k4y,k4z=rhs(x+dt*k3x,y+dt*k3y,z+dt*k3z)
    return (x+(k1x+2*k2x+2*k3x+k4x)*dt/6,
            y+(k1y+2*k2y+2*k3y+k4y)*dt/6,
            z+(k1z+2*k2z+2*k3z+k4z)*dt/6)

@njit(inline='always')
def classify(x0,z0,dt,nsteps,nwindow):
    if z0 < -H:
        return 0,np.nan,np.nan,np.nan,0.0,np.nan,np.nan
    x,y,z=x0,x0,z0
    zeq=R-1.0
    a=np.sqrt(B*zeq)
    xmin=1e100; xmax=-1e100; zmin=1e100; zmax=-1e100
    for k in range(nsteps):
        x,y,z=rk4(x,y,z,dt)
        if (not (np.isfinite(x) and np.isfinite(y) and np.isfinite(z))
                or abs(x)>ESCAPE_LIMIT or abs(y)>ESCAPE_LIMIT or abs(z)>ESCAPE_LIMIT
                or z < -H-1e-6):
            return 4,x,y,z,(k+1)*dt,np.nan,np.nan
        if (k+1)*dt >= 100. and (k%100)==0:
            dplus=(x-a)**2+(y-a)**2+(z-zeq)**2
            dminus=(x+a)**2+(y+a)**2+(z-zeq)**2
            if min(dplus,dminus)<1e-10:
                return (1 if dplus<dminus else 2),x,y,z,(k+1)*dt,0.,0.
        if k >= nsteps-nwindow:
            if x<xmin:xmin=x
            if x>xmax:xmax=x
            if z<zmin:zmin=z
            if z>zmax:zmax=z
    dx=xmax-xmin; dz=zmax-zmin
    if dx<EQ_WINDOW_TOL and dz<EQ_WINDOW_TOL:
        dplus=(x-a)**2+(y-a)**2+(z-zeq)**2
        dminus=(x+a)**2+(y+a)**2+(z-zeq)**2
        if dplus<EQ_DISTANCE_TOL**2:
            return 1,x,y,z,nsteps*dt,dx,dz
        if dminus<EQ_DISTANCE_TOL**2:
            return 2,x,y,z,nsteps*dt,dx,dz
        return 5,x,y,z,nsteps*dt,dx,dz
    return 3,x,y,z,nsteps*dt,dx,dz

@njit(parallel=True)
def integrate_positive(xpos,zvals,dt,nsteps,nwindow):
    nz=len(zvals); nxpos=len(xpos)
    classes=np.empty((nz,nxpos),dtype=np.uint8)
    xf=np.empty((nz,nxpos),dtype=np.float64)
    yf=np.empty((nz,nxpos),dtype=np.float64)
    zf=np.empty((nz,nxpos),dtype=np.float64)
    tstop=np.empty((nz,nxpos),dtype=np.float64)
    dxspan=np.empty((nz,nxpos),dtype=np.float64)
    dzspan=np.empty((nz,nxpos),dtype=np.float64)
    for j in prange(nz):
        z0=zvals[j]
        for i in range(nxpos):
            cl,x,y,z,t,dx,dz=classify(xpos[i],z0,dt,nsteps,nwindow)
            classes[j,i]=cl
            xf[j,i]=x;yf[j,i]=y;zf[j,i]=z
            tstop[j,i]=t;dxspan[j,i]=dx;dzspan[j,i]=dz
    return classes,xf,yf,zf,tstop,dxspan,dzspan

def mirror_data(positive,negate=False,swap_classes=False):
    left=positive[:,::-1].copy()
    if negate: left=-left
    if swap_classes:
        ones=(left==1); twos=(left==2)
        left[ones]=2; left[twos]=1
    return np.concatenate((left,positive),axis=1)

def plot_map(classes,xs,zs,png,zoom=False):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap,BoundaryNorm
    from matplotlib.cm import ScalarMappable
    from matplotlib.ticker import FuncFormatter
    plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':18})

    cmap=ListedColormap(['#FFFFFF','#000000','#FFD21A','#B4DE73','#E95E4B','#A18ABA'])
    norm=BoundaryNorm(np.arange(-0.5,6.5,1),6)
    fig=plt.figure(figsize=(8,7),dpi=300)
    ax=fig.add_axes([.10,.12,.72,.82])
    cbax=fig.add_axes([.86,.19,.035,.6])
    im=ax.imshow(classes,origin='lower',
        extent=[xs[0],xs[-1],zs[0],zs[-1]],
        aspect='auto',interpolation='nearest',cmap=cmap,norm=norm,
        rasterized=True)
    a=np.sqrt(B*(R-1))
    if zoom:
        ax.set_xlim(1.1,3.9)
        ax.set_ylim(42,78)
        ax.set_title(r'$r=60\quad (\tilde{x}_2)$',fontsize=22,pad=8)
        ax.set_xticks([1.5,2,2.5,3,3.5])
        ax.set_yticks([45,50,55,60,65,70,75])
        ax.plot([a],[R-1],ls='none',marker='o',ms=8,mfc='none',mec='#009D7A',mew=1.6)
    else:
        ax.set_xlim(XMIN,XMAX);ax.set_ylim(ZMIN,ZMAX)
        ax.set_title(r'$r=60$',fontsize=22,pad=8)
        ax.set_xticks(np.arange(-8,9,2))
        ax.set_yticks(np.arange(0,121,20))
        ax.axhline(-H,ls='--',lw=1.3,color='#8C39B2')
        ax.plot([-a,a],[R-1,R-1],ls='none',marker='o',ms=7.3,mfc='none',mec='#009D7A',mew=1.6)
        ax.plot([0],[0],ls='none',marker='s',ms=5.6,mfc='none',mec='#009D7A',mew=1.4)
        ax.plot([0],[-H],ls='none',marker='s',ms=5.6,mfc='none',mec='#009D7A',mew=1.4)
        ax.text(4.25,-3.85,r'$z=-h$',fontsize=14,color='#8C39B2')
    ax.set_xlabel(r'$x_0=y_0$',fontsize=26,labelpad=8)
    ax.set_ylabel(r'$z_0$',fontsize=26,labelpad=8)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:rf'${v:g}$'))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,pos:rf'${v:g}$'))
    ax.tick_params(labelsize=18,direction='out',length=5.5,width=1)
    for spine in ax.spines.values(): spine.set_linewidth(.9)
    cm=ListedColormap(['#000000','#FFD21A','#B4DE73'])
    sm=ScalarMappable(norm=BoundaryNorm([0,1,2,3],3),cmap=cm);sm.set_array([])
    cb=plt.colorbar(sm,cax=cbax,boundaries=[0,1,2,3],ticks=[.5,1.5,2.5],spacing='uniform')
    cb.ax.set_yticklabels([r'$\tilde{x}_2$',r'$\tilde{x}_3$',r'$\mathcal{A}_c$'])
    cb.ax.tick_params(labelsize=26,length=0,pad=11)
    cb.outline.set_linewidth(.9)
    fig.savefig(png,dpi=600,bbox_inches='tight',pad_inches=.035)
    plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--nx',type=int,default=800,help='Número PAR de puntos x0, recomendado 800')
    p.add_argument('--nz',type=int,default=1000)
    p.add_argument('--dt',type=float,default=.005)
    p.add_argument('--tf',type=float,default=400.)
    p.add_argument('--window',type=float,default=50.)
    p.add_argument('--solo-grafica',action='store_true')
    p.add_argument('--carpeta',type=Path,default=Path(__file__).resolve().parent)
    args=p.parse_args()
    out=args.carpeta;out.mkdir(parents=True,exist_ok=True)
    if args.solo_grafica:
        xs=np.loadtxt(out/'eje_x0.csv',delimiter=',')
        zs=np.loadtxt(out/'eje_z0.csv',delimiter=',')
        classes=np.load(out/'r60_clases.npy')
    else:
        if args.nx<2 or args.nx%2!=0 or args.nz<2 or args.dt<=0 or args.tf<args.window:
            p.error('nx debe ser par, nz>=2, dt>0, tf>=window')
        nsteps=round(args.tf/args.dt)
        nwindow=round(args.window/args.dt)
        if abs(nsteps*args.dt-args.tf)>1e-8 or abs(nwindow*args.dt-args.window)>1e-8:
            p.error('tf y window deben ser múltiplos de dt')
        xs=np.linspace(XMIN,XMAX,args.nx)
        zs=np.linspace(ZMIN,ZMAX,args.nz)
        xpos=xs[args.nx//2:]
        print('Integrando',len(xpos)*len(zs),'trayectorias (sección positiva),',
              'reflejando con simetría exacta para total',args.nx*args.nz,flush=True)
        t=time.perf_counter()
        half=integrate_positive(xpos,zs,args.dt,nsteps,nwindow)
        print('Integración terminada:',round(time.perf_counter()-t,1),'s',flush=True)
        classes=mirror_data(half[0],swap_classes=True)
        xf=mirror_data(half[1],negate=True)
        yf=mirror_data(half[2],negate=True)
        zf=mirror_data(half[3])
        tt=mirror_data(half[4]);dx=mirror_data(half[5]);dz=mirror_data(half[6])
        np.save(out/'r60_clases.npy',classes)
        np.savetxt(out/'r60_matriz_clases.csv',classes,fmt='%d',delimiter=',')
        np.savetxt(out/'eje_x0.csv',xs,delimiter=',',fmt='%.16g')
        np.savetxt(out/'eje_z0.csv',zs,delimiter=',',fmt='%.16g')
        np.savez_compressed(out/'r60_datos.npz',classes=classes,x0=xs,z0=zs,
                            x_final=xf,y_final=yf,z_final=zf,t_stop=tt,
                            variation_x=dx,variation_z=dz)
        counts=np.bincount(classes.ravel(),minlength=6)
        n_sup=int((zs>-H).sum()*len(xs))
        summary={'sigma':SIGMA,'r':R,'b':B,'h':H,'nx':args.nx,'nz':args.nz,
                'dt':args.dt,'t_final':args.tf,'ventana':args.window,
                'intervalo_x0':[XMIN,XMAX],'intervalo_z0':[ZMIN,ZMAX],
                'total':int(classes.size),'n_superior':n_sup,
                'cuentas':{str(i):int(counts[i]) for i in range(6)},
                'nota':'Clase 3 es oscilatoria/no resuelta a tiempo finito; no certifica caos',
                'simetria':'(x,y,z)->(-x,-y,z), intercambia clases 1 y 2'}
        (out/'resumen.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding='utf-8')
        print('Clases',summary['cuentas'],flush=True)
    path=out/'fig8_r60_ultrafina.png'
    pathzoom=out/'fig8_r60_x2_detalle.png'
    plot_map(classes,xs,zs,path)
    plot_map(classes,xs,zs,pathzoom,zoom=True)
    print('Imágenes:',path,pathzoom,flush=True)

if __name__=='__main__':
    main()
