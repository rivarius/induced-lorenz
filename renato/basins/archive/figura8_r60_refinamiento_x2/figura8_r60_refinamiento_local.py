# -*- coding: utf-8 -*-
"""Refinamiento NUMERICO LOCAL de la figura 8(c), r=60.

Datos base: r60_clases.npy, eje_x0.csv, eje_z0.csv (malla original 320x420).
Refina únicamente el rectángulo positivo [1.0,4.1] x [40,82]; por simetría
F(-x,-y,z)=S F(x,y,z) se refleja al lado negativo, intercambiando clases 1 y 2.
No se interpolan los destinos numéricos en las fronteras refinadas: se integran
las trayectorias correspondientes a cada nuevo punto de la malla local.

Colores: 0 blanco escape, 1 negro tilde{x}_2, 2 amarillo tilde{x}_3,
3 verde limón oscilatorio/no convergido; 4/5 clases diagnósticas.

Instalar:  py -3 -m pip install numpy matplotlib numba
Ejecutar: py -3 figura8_r60_refinamiento_local.py
Replot:   py -3 figura8_r60_refinamiento_local.py --solo-grafica
"""
from pathlib import Path
import argparse, time, json
import numpy as np
from figura8_r60_refinar import malla, figura
from figura8_r60_ultrafina import plot_map

XREG=(1.0,4.1)
ZREG=(40.,82.)

def indices_cercanos(origen, destino):
    dx=origen[1]-origen[0]
    return np.clip(np.rint((destino-origen[0])/dx).astype('int64'), 0, len(origen)-1)

def construir_mapa(base, eje_x, eje_z, local, xlocal, zlocal,
                  nxf=1200, nzf=1400):
    xf=np.linspace(eje_x[0],eje_x[-1],nxf)
    zf=np.linspace(eje_z[0],eje_z[-1],nzf)
    # Fuera de las ventanas refinadas, retenemos la clasificación original.
    mapa=base[np.ix_(indices_cercanos(eje_z,zf), indices_cercanos(eje_x,xf))].copy()
    # Se trasplantan resultados INTEGRADOS, solo dentro de sus dominios.
    inside_z=np.flatnonzero((zf>=zlocal[0]) & (zf<=zlocal[-1]))
    if len(inside_z):
        jj=indices_cercanos(zlocal,zf[inside_z])
        pos=np.flatnonzero((xf>=xlocal[0]) & (xf<=xlocal[-1]))
        if len(pos):
            ii=indices_cercanos(xlocal,xf[pos])
            mapa[np.ix_(inside_z,pos)]=local[np.ix_(jj,ii)]
        neg=np.flatnonzero((xf<=-xlocal[0]) & (xf>=-xlocal[-1]))
        if len(neg):
            ii=indices_cercanos(xlocal,-xf[neg])
            lab=local[np.ix_(jj,ii)].copy()
            posmask=(lab==1);negmask=(lab==2)
            lab[posmask]=2;lab[negmask]=1
            mapa[np.ix_(inside_z,neg)]=lab
    return mapa,xf,zf

def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--nx-local',type=int,default=320)
    p.add_argument('--nz-local',type=int,default=450)
    p.add_argument('--dt',type=float,default=.005)
    p.add_argument('--tf',type=float,default=400.)
    p.add_argument('--window',type=float,default=50.)
    p.add_argument('--solo-grafica',action='store_true')
    p.add_argument('--carpeta',type=Path,default=Path(__file__).resolve().parent)
    a=p.parse_args()
    out=a.carpeta;out.mkdir(parents=True,exist_ok=True)
    xs=np.loadtxt(out/'eje_x0.csv',delimiter=',')
    zs=np.loadtxt(out/'eje_z0.csv',delimiter=',')
    coarse=np.load(out/'r60_clases.npy')
    localfile=out/'r60_x2_refinamiento_local.npz'
    if a.solo_grafica:
        localdata=np.load(localfile)
        local=localdata['classes']; xlocal=localdata['x0'];zlocal=localdata['z0']
    else:
        xlocal=np.linspace(*XREG,a.nx_local)
        zlocal=np.linspace(*ZREG,a.nz_local)
        dt=a.dt; nf=round(a.tf/dt); nw=round(a.window/dt)
        if abs(nf*dt-a.tf)>1e-8 or abs(nw*dt-a.window)>1e-8:
            p.error('Tiempo y ventana deben ser múltiplos de dt')
        print(f'Integrando malla refinada x0 positivo: {len(xlocal)} x {len(zlocal)} = {len(xlocal)*len(zlocal)}',flush=True)
        tic=time.perf_counter()
        cls,xf,yf,zf,tstop,dx,dz,meth=malla(xlocal,zlocal,dt,nf,nw)
        print(f'Integración local finalizada en {time.perf_counter()-tic:.1f} segundos',flush=True)
        np.savez_compressed(localfile,classes=cls,x0=xlocal,z0=zlocal,
             x_final=xf,y_final=yf,z_final=zf,t_stop=tstop,variation_x=dx,variation_z=dz,method=meth)
        local=cls
        s=np.bincount(cls.ravel(),minlength=6)
        print('Conteos clases locales:',s.tolist(),flush=True)
        (out/'resumen_refinamiento.json').write_text(json.dumps({
            'malla_base':list(coarse.shape),'malla_local':[a.nz_local,a.nx_local],
            'dominio_local_x0':XREG,'dominio_local_z0':ZREG,
            'metodo':'RK4+simetría exacta','dt':dt,'tiempo_final':a.tf,'ventana':a.window,
            'clases_locales':s.tolist(),
            'notas':['fuera de las regiones locales la imagen usa clasificación de la malla base',
                     'categoría 3: oscilatorio/no convergido (no prueba de caos)']},
            indent=2,ensure_ascii=False),encoding='utf-8')
    display,xc,zc=construir_mapa(coarse,xs,zs,local,xlocal,zlocal)
    plot_map(display,xc,zc,out/'fig8_r60_refinamiento_local.png')
    plot_map(display,xc,zc,out/'fig8_r60_x2_zoom.png',zoom=True)
    print('PNG guardados:',out/'fig8_r60_refinamiento_local.png',out/'fig8_r60_x2_zoom.png',flush=True)

if __name__=='__main__':main()
