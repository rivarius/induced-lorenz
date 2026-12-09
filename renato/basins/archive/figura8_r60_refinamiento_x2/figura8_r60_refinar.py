# -*- coding: utf-8 -*-
"""Figura 8 (r=60): cuencas sobre (x0,y0,z0)=(u,u,z0).

Modelo:
  x' = sigma (y-x)
  y' = r*x-y-x*z
  z' = (z+h)(x*y-b*z)

Código de clases:
  0 : z0<-h (escape en tiempo finito; asignación analítica)
  1 : convergencia a C_+ (negro; tilde{x}_2)
  2 : convergencia a C_- (amarillo; tilde{x}_3)
  3 : oscilatorio / no convergido en [tf-window, tf] (verde limón)
  4 : escape numérico en H+ o pérdida de invariancia (diagnóstico; no se oculta)
  5 : otro equilibrio / comportamiento no clasificado

El verde es una CLASE FINITA de clasificación, no una prueba independiente
formal de caos. Se contrasta con la evidencia del manuscrito original.

Requisitos: numpy, matplotlib, numba. Comando típico:
  python figura8_r60_refinar.py --nx 300 --nz 400 --dt 0.005 --tf 400

Para visualizar únicamente los datos existentes:
  python figura8_r60_refinar.py --solo-grafica
"""
from __future__ import annotations
import argparse
import csv
import json
import os
import time
from pathlib import Path
import numpy as np
from numba import njit, prange

SIGMA = 10.0
R = 60.0
B = 0.1
H = 1.0
XMIN, XMAX = -8.0, 8.0
ZMIN, ZMAX = -5.0, 120.0
ESCAPE_LIMIT = 1e4
EQ_WINDOW_TOL = 1e-3
EQ_DISTANCE_TOL = 0.20

@njit(inline='always')
def rhs(x, y, z):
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
def punto(x0,z0,dt,nsteps,nwindow):
    # 0=analítico, 1/2=equilibrio, 3=oscilatorio, 4=escape espurio o real
    if z0 < -H:
        return 0, np.nan, np.nan, np.nan, 0.0, np.nan, np.nan, 1
    x=x0; y=x0; z=z0
    zz=R-1.0
    a=np.sqrt(B*zz)
    xmin=1e100; xmax=-1e100; zmin=1e100; zmax=-1e100
    for k in range(nsteps):
        x,y,z=rk4(x,y,z,dt)
        if not (np.isfinite(x) and np.isfinite(y) and np.isfinite(z)):
            return 4,x,y,z,(k+1)*dt,np.nan,np.nan,2
        if max(abs(x),abs(y),abs(z)) > ESCAPE_LIMIT or z < -H-1e-6:
            return 4,x,y,z,(k+1)*dt,np.nan,np.nan,2
        if (k+1)*dt >= 100. and k%100==0:
            # Apenas si la trayectoria ya está prácticamente en un equilibrio.
            dplus=(x-a)*(x-a)+(y-a)*(y-a)+(z-zz)*(z-zz)
            dminus=(x+a)*(x+a)+(y+a)*(y+a)+(z-zz)*(z-zz)
            if min(dplus,dminus) < 1e-10:
                if dplus<dminus:
                    return 1,x,y,z,(k+1)*dt,0.,0.,3
                return 2,x,y,z,(k+1)*dt,0.,0.,3
        if k >= nsteps-nwindow:
            if x<xmin:xmin=x
            if x>xmax:xmax=x
            if z<zmin:zmin=z
            if z>zmax:zmax=z
    dx=xmax-xmin;dz=zmax-zmin
    if dx < EQ_WINDOW_TOL and dz < EQ_WINDOW_TOL:
        dplus=(x-a)*(x-a)+(y-a)*(y-a)+(z-zz)*(z-zz)
        dminus=(x+a)*(x+a)+(y+a)*(y+a)+(z-zz)*(z-zz)
        if dplus < EQ_DISTANCE_TOL*EQ_DISTANCE_TOL:
            return 1,x,y,z,nsteps*dt,dx,dz,4
        if dminus < EQ_DISTANCE_TOL*EQ_DISTANCE_TOL:
            return 2,x,y,z,nsteps*dt,dx,dz,4
        return 5,x,y,z,nsteps*dt,dx,dz,4
    return 3,x,y,z,nsteps*dt,dx,dz,4

@njit(parallel=True)
def malla(xs,zs,dt,nsteps,nwindow):
    nz,nx=len(zs),len(xs)
    c=np.empty((nz,nx),dtype=np.uint8)
    xf=np.empty((nz,nx)); yf=np.empty((nz,nx)); zf=np.empty((nz,nx))
    tstop=np.empty((nz,nx)); dx=np.empty((nz,nx)); dz=np.empty((nz,nx))
    metodo=np.empty((nz,nx),dtype=np.uint8)
    for j in prange(nz):
        for i in range(nx):
            cl,xx,yy,zz,tt,xxspan,zzspan,mm=punto(xs[i],zs[j],dt,nsteps,nwindow)
            c[j,i]=cl;xf[j,i]=xx;yf[j,i]=yy;zf[j,i]=zz
            tstop[j,i]=tt;dx[j,i]=xxspan;dz[j,i]=zzspan;metodo[j,i]=mm
    return c,xf,yf,zf,tstop,dx,dz,metodo

def figura(classes,xs,zs,destino):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.cm import ScalarMappable
    from matplotlib import rcParams
    from matplotlib.ticker import FuncFormatter

    rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':18})
    # Región bajo el plano en blanco; el resto conserva categorías separadas.
    cmap=ListedColormap(['#FFFFFF','#000000','#FFD21A','#B4DE73','#E95E4B','#A18ABA'])
    norm=BoundaryNorm(np.arange(-.5,6.5,1),6)
    fig=plt.figure(figsize=(8,7),dpi=300)
    ax=fig.add_axes([0.11,0.14,0.69,0.79])
    cax=fig.add_axes([0.845,0.22,0.035,0.57])
    im=ax.imshow(classes,origin='lower',extent=[xs[0],xs[-1],zs[0],zs[-1]],
                 interpolation='nearest',aspect='auto',cmap=cmap,norm=norm)
    ax.axhline(-H,ls='--',lw=1.3,color='#8C39B2')
    a=np.sqrt(B*(R-1))
    ax.plot([-a,a],[R-1,R-1],ls='none',marker='o',ms=7.3,mfc='none',mec='#009D7A',mew=1.6)
    ax.plot([0],[0],ls='none',marker='s',ms=5.6,mfc='none',mec='#009D7A',mew=1.4)
    ax.plot([0],[-H],ls='none',marker='s',ms=5.6,mfc='none',mec='#009D7A',mew=1.4)
    ax.set_title(r'$r=60$',fontsize=22,pad=8)
    ax.set_xlabel(r'$x_0=y_0$',fontsize=26,labelpad=8)
    ax.set_ylabel(r'$z_0$',fontsize=26,labelpad=8)
    ax.set_xticks(np.arange(-8,9,2))
    ax.set_yticks(np.arange(0,121,20))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:rf'${v:g}$'))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,pos:rf'${v:g}$'))
    ax.tick_params(labelsize=18,direction='out',length=5.5,width=1)
    ax.set(xlim=(XMIN,XMAX),ylim=(ZMIN,ZMAX))
    ax.text(4.25,-3.85,r'$z=-h$',fontsize=14,color='#8C39B2')
    for spine in ax.spines.values():spine.set_linewidth(.9)

    # Barra con EXACTAMENTE tres segmentos de atractores; sin escape.
    cb_cmap=ListedColormap(['#000000','#FFD21A','#B4DE73'])
    cb_norm=BoundaryNorm([0,1,2,3],3)
    sm=ScalarMappable(norm=cb_norm,cmap=cb_cmap);sm.set_array([])
    cb=plt.colorbar(sm,cax=cax,boundaries=[0,1,2,3],ticks=[.5,1.5,2.5],spacing='uniform')
    cb.ax.set_yticklabels([r'$\tilde{x}_2$',r'$\tilde{x}_3$',r'$\mathcal{A}_c$'])
    cb.ax.tick_params(labelsize=26,length=0,pad=11)
    cb.outline.set_linewidth(.9)

    fig.savefig(destino,dpi=600,bbox_inches='tight',pad_inches=.035)
    plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--nx',type=int,default=300)
    p.add_argument('--nz',type=int,default=400)
    p.add_argument('--dt',type=float,default=.005)
    p.add_argument('--tf',type=float,default=400.)
    p.add_argument('--window',type=float,default=50.)
    p.add_argument('--solo-grafica',action='store_true')
    p.add_argument('--carpeta',type=Path,default=Path(__file__).resolve().parent)
    args=p.parse_args()
    out=args.carpeta;out.mkdir(exist_ok=True,parents=True)
    if not args.solo_grafica:
        if args.nx<2 or args.nz<2 or args.tf<args.window or args.dt<=0:
            p.error('Parámetros incorrectos')
        xs=np.linspace(XMIN,XMAX,args.nx);zs=np.linspace(ZMIN,ZMAX,args.nz)
        nsteps=round(args.tf/args.dt);nwindow=round(args.window/args.dt)
        if abs(args.tf-nsteps*args.dt)>1e-6 or abs(args.window-nwindow*args.dt)>1e-6:
            p.error('tf y window deben ser múltiplos exactos de dt')
        tic=time.perf_counter()
        print(f'Calculando r=60, {args.nx} x {args.nz}, dt={args.dt}, tf={args.tf} ...',flush=True)
        c,xf,yf,zf,tstop,dx,dz,meth=malla(xs,zs,args.dt,nsteps,nwindow)
        print(f'Cálculo finalizado en {time.perf_counter()-tic:.1f} segundos.',flush=True)
        np.savetxt(out/'eje_x0.csv',xs,delimiter=',',fmt='%.16g')
        np.savetxt(out/'eje_z0.csv',zs,delimiter=',',fmt='%.16g')
        np.savetxt(out/'r60_matriz_clases.csv',c,delimiter=',',fmt='%d')
        np.save(out/'r60_clases.npy',c)
        np.savez_compressed(out/'r60_datos.npz',classes=c,x0=xs,z0=zs,
                            x_final=xf,y_final=yf,z_final=zf,
                            t_stop=tstop,variation_x=dx,variation_z=dz,method=meth)
        counts=np.bincount(c.ravel(),minlength=6)
        n_sup=int(np.count_nonzero(zs>-H)*len(xs))
        sums={'sigma':SIGMA,'r':R,'b':B,'h':H,'nx':args.nx,'nz':args.nz,'dt':args.dt,
             't_final':args.tf,'ventana':args.window,'x0_interval':[XMIN,XMAX],
             'z0_interval':[ZMIN,ZMAX], 'total':int(c.size),'n_superior':n_sup,
             'clases':{str(i):int(counts[i]) for i in range(6)},
             'leyenda':{'0':'Escape analitico (sin integrar)', '1':'C+ / x_tilde_2',
                       '2':'C- / x_tilde_3', '3':'Oscilatorio/no resuelto',
                       '4':'Escape numerico o perdida de invariancia', '5':'Otro/no clasificado'},
             'advertencia':'Clase 3 no certifica caos. El mapa debe validarse cerca de fronteras.'}
        (out/'resumen.json').write_text(json.dumps(sums,indent=2,ensure_ascii=False),encoding='utf-8')
        print(json.dumps(sums['clases'],ensure_ascii=False),flush=True)
        if counts[4] or counts[5]:
            print('ATENCIÓN: existen puntos clase 4/5, se muestran en colores diagnósticos.',flush=True)
    else:
        xs=np.loadtxt(out/'eje_x0.csv',delimiter=',')
        zs=np.loadtxt(out/'eje_z0.csv',delimiter=',')
        c=np.load(out/'r60_clases.npy')
    fig_path=out/'fig8_r60_refinada_negro_amarillo_limon.png'
    figura(c,xs,zs,fig_path)
    print('PNG:',fig_path,flush=True)

if __name__=='__main__': main()
