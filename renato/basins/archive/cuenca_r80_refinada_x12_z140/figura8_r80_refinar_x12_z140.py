
# -*- coding: utf-8 -*-
"""Cuenca refinada para r=80 ampliando x0=y0 a [-12,12] y z0 a 140.

Modelo:
    x' = sigma (y-x)
    y' = r x - y - x z
    z' = (z+h)(xy - b z)

Clasificación:
    0 = z0 < -h (debajo del plano invariante)
    1 = convergencia a \tilde{x}_2
    2 = convergencia a \tilde{x}_3
    3 = oscilatorio / no convergido en la ventana final
    4 = escape numérico / pérdida de invariancia
    5 = otro comportamiento no clasificado
"""
from __future__ import annotations
import argparse, json, time
from pathlib import Path
import numpy as np
from numba import njit, prange

SIGMA=10.0
R=80.0
B=0.1
H=1.0
XMIN,XMAX=-12.0,12.0
ZMIN,ZMAX=-5.0,140.0
ESCAPE_LIMIT=1e4
EQ_WINDOW_TOL=1e-3
EQ_DISTANCE_TOL=0.20

@njit(inline='always')
def rhs(x,y,z):
    return SIGMA*(y-x), R*x-y-x*z, (z+H)*(x*y-B*z)

@njit(inline='always')
def rk4(x,y,z,dt):
    k1x,k1y,k1z = rhs(x,y,z)
    k2x,k2y,k2z = rhs(x+0.5*dt*k1x, y+0.5*dt*k1y, z+0.5*dt*k1z)
    k3x,k3y,k3z = rhs(x+0.5*dt*k2x, y+0.5*dt*k2y, z+0.5*dt*k2z)
    k4x,k4y,k4z = rhs(x+dt*k3x, y+dt*k3y, z+dt*k3z)
    return (
        x + (k1x + 2*k2x + 2*k3x + k4x)*dt/6.0,
        y + (k1y + 2*k2y + 2*k3y + k4y)*dt/6.0,
        z + (k1z + 2*k2z + 2*k3z + k4z)*dt/6.0,
    )

@njit(inline='always')
def classify_point(x0,z0,dt,nsteps,nwindow):
    if z0 < -H:
        return 0, np.nan, np.nan, np.nan, 0.0, np.nan, np.nan, 1
    x=x0; y=x0; z=z0
    zeq = R-1.0
    a = np.sqrt(B*zeq)
    xmin=1e100; xmax=-1e100; zmin=1e100; zmax=-1e100
    for k in range(nsteps):
        x,y,z = rk4(x,y,z,dt)
        if not (np.isfinite(x) and np.isfinite(y) and np.isfinite(z)):
            return 4,x,y,z,(k+1)*dt,np.nan,np.nan,2
        if max(abs(x),abs(y),abs(z)) > ESCAPE_LIMIT or z < -H-1e-6:
            return 4,x,y,z,(k+1)*dt,np.nan,np.nan,2
        if (k+1)*dt >= 100.0 and k % 100 == 0:
            dplus = (x-a)*(x-a) + (y-a)*(y-a) + (z-zeq)*(z-zeq)
            dminus = (x+a)*(x+a) + (y+a)*(y+a) + (z-zeq)*(z-zeq)
            if min(dplus,dminus) < 1e-10:
                if dplus < dminus:
                    return 1,x,y,z,(k+1)*dt,0.0,0.0,3
                return 2,x,y,z,(k+1)*dt,0.0,0.0,3
        if k >= nsteps - nwindow:
            if x < xmin: xmin = x
            if x > xmax: xmax = x
            if z < zmin: zmin = z
            if z > zmax: zmax = z
    dx = xmax - xmin
    dz = zmax - zmin
    if dx < EQ_WINDOW_TOL and dz < EQ_WINDOW_TOL:
        dplus = (x-a)*(x-a) + (y-a)*(y-a) + (z-zeq)*(z-zeq)
        dminus = (x+a)*(x+a) + (y+a)*(y+a) + (z-zeq)*(z-zeq)
        if dplus < EQ_DISTANCE_TOL*EQ_DISTANCE_TOL:
            return 1,x,y,z,nsteps*dt,dx,dz,4
        if dminus < EQ_DISTANCE_TOL*EQ_DISTANCE_TOL:
            return 2,x,y,z,nsteps*dt,dx,dz,4
        return 5,x,y,z,nsteps*dt,dx,dz,4
    return 3,x,y,z,nsteps*dt,dx,dz,4

@njit(parallel=True)
def sweep(xs,zs,dt,nsteps,nwindow):
    nz, nx = len(zs), len(xs)
    classes = np.empty((nz,nx), dtype=np.uint8)
    xf = np.empty((nz,nx)); yf = np.empty((nz,nx)); zf = np.empty((nz,nx))
    tstop = np.empty((nz,nx)); spanx = np.empty((nz,nx)); spanz = np.empty((nz,nx)); method = np.empty((nz,nx), dtype=np.uint8)
    for j in prange(nz):
        for i in range(nx):
            cl,xx,yy,zz,tt,dx,dz,mm = classify_point(xs[i],zs[j],dt,nsteps,nwindow)
            classes[j,i] = cl; xf[j,i]=xx; yf[j,i]=yy; zf[j,i]=zz; tstop[j,i]=tt; spanx[j,i]=dx; spanz[j,i]=dz; method[j,i]=mm
    return classes, xf, yf, zf, tstop, spanx, spanz, method


def reflect_positive_half(cpos):
    left = cpos[:,1:][:,::-1].copy()
    m1 = left == 1
    m2 = left == 2
    left[m1] = 2
    left[m2] = 1
    return np.concatenate([left, cpos], axis=1)


def save_plot(classes, xs, zs, out_png):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.cm import ScalarMappable
    from matplotlib.ticker import FuncFormatter
    plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':18})

    cmap = ListedColormap(['#FFFFFF','#000000','#FFD21A','#B4DE73','#E95E4B','#A18ABA'])
    norm = BoundaryNorm(np.arange(-0.5,6.5,1.0), 6)
    fig = plt.figure(figsize=(8,7), dpi=180)
    ax = fig.add_axes([0.11,0.14,0.69,0.79])
    cax = fig.add_axes([0.845,0.22,0.035,0.57])
    ax.imshow(classes, origin='lower', extent=[xs[0],xs[-1],zs[0],zs[-1]], aspect='auto', interpolation='nearest', cmap=cmap, norm=norm)
    ax.axhline(-H, color='#8C39B2', linestyle='--', linewidth=1.15)
    a = np.sqrt(B*(R-1.0))
    ax.plot([-a,a],[R-1.0,R-1.0], ls='none', marker='o', ms=6.5, mfc='none', mec='#009D7A', mew=1.4)
    ax.plot([0],[-H], ls='none', marker='s', ms=5.4, mfc='none', mec='#009D7A', mew=1.25)
    ax.set_xlim(XMIN,XMAX); ax.set_ylim(ZMIN,ZMAX)
    ax.set_title(r'$r=80$', fontsize=23, pad=8)
    ax.set_xlabel(r'$x_0=y_0$', fontsize=25)
    ax.set_ylabel(r'$z_0$', fontsize=25)
    ax.text(6.3,-3.8,r'$z=-h$', color='#8C39B2', fontsize=14)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_: rf'${v:g}$'))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_: rf'${v:g}$'))
    ax.tick_params(labelsize=17, direction='out', length=5.0, width=1.0)

    cb_cmap = ListedColormap(['#000000','#FFD21A','#B4DE73'])
    sm = ScalarMappable(norm=BoundaryNorm([0,1,2,3], 3), cmap=cb_cmap)
    sm.set_array([])
    cb = fig.colorbar(sm, cax=cax, boundaries=[0,1,2,3], ticks=[0.5,1.5,2.5], spacing='uniform')
    cb.ax.set_yticklabels([r'$\tilde{x}_2$', r'$\tilde{x}_3$', r'$\mathcal{A}_c$'])
    cb.ax.tick_params(labelsize=24, length=0, pad=11)
    cb.outline.set_linewidth(0.9)

    fig.savefig(out_png, dpi=350, bbox_inches='tight', pad_inches=0.04)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--nx', type=int, default=481, help='Número total de puntos en x0=y0; usar impar para incluir 0.')
    ap.add_argument('--nz', type=int, default=560)
    ap.add_argument('--dt', type=float, default=0.005)
    ap.add_argument('--tf', type=float, default=400.0)
    ap.add_argument('--window', type=float, default=50.0)
    ap.add_argument('--solo-grafica', action='store_true')
    ap.add_argument('--carpeta', type=Path, default=Path(__file__).resolve().parent)
    args = ap.parse_args()

    out = args.carpeta
    out.mkdir(parents=True, exist_ok=True)

    if args.solo_grafica:
        classes = np.load(out/'r80_clases.npy')
        xs = np.loadtxt(out/'eje_x0.csv', delimiter=',')
        zs = np.loadtxt(out/'eje_z0.csv', delimiter=',')
    else:
        xs = np.linspace(XMIN, XMAX, args.nx)
        if args.nx % 2 == 0:
            raise ValueError('Usa nx impar para que 0 quede exactamente en la malla.')
        x_pos = xs[xs >= 0.0]
        zs = np.linspace(ZMIN, ZMAX, args.nz)
        nsteps = round(args.tf/args.dt)
        nwindow = round(args.window/args.dt)
        print(f'Integrando semimalla positiva: {len(x_pos)} x {len(zs)} = {len(x_pos)*len(zs)} puntos')
        tic = time.perf_counter()
        cpos, xfpos, yfpos, zfpos, tpos, dxpos, dzpos, mpos = sweep(x_pos, zs, args.dt, nsteps, nwindow)
        elapsed = time.perf_counter() - tic
        print(f'Tiempo total: {elapsed:.1f} s')
        classes = reflect_positive_half(cpos)
        np.savetxt(out/'eje_x0.csv', xs, delimiter=',', fmt='%.16g')
        np.savetxt(out/'eje_z0.csv', zs, delimiter=',', fmt='%.16g')
        np.savetxt(out/'r80_matriz_clases.csv', classes, delimiter=',', fmt='%d')
        np.save(out/'r80_clases.npy', classes)
        np.savez_compressed(out/'r80_semimalla_positiva.npz', classes_positive=cpos, x0_positive=x_pos, z0=zs,
                            x_final=xfpos, y_final=yfpos, z_final=zfpos, t_stop=tpos,
                            variation_x=dxpos, variation_z=dzpos, method=mpos)
        counts = np.bincount(classes.ravel(), minlength=6)
        mask = zs >= -H
        classes_upper = classes[mask,:]
        counts_upper = np.bincount(classes_upper.ravel(), minlength=6)
        summary = {
            'parameters': {'sigma':SIGMA,'r':R,'b':B,'h':H},
            'domain': {'x0_equal_y0':[XMIN,XMAX],'z0':[ZMIN,ZMAX]},
            'grid': {'nx':args.nx,'nz':args.nz,'positive_half_points': int(len(x_pos)*len(zs))},
            'integration': {'dt':args.dt,'tf':args.tf,'window':args.window,'nsteps':nsteps},
            'counts_all_classes': {str(i): int(counts[i]) for i in range(6)},
            'counts_for_z_ge_minus_h': {str(i): int(counts_upper[i]) for i in range(6)},
            'note': 'La malla completa se reconstruyó por simetría exacta a partir de x0>=0.'
        }
        (out/'resumen.json').write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding='utf-8')
    save_plot(classes, xs, zs, out/'figura_r80_refinada_x12_z140.png')
    print('Figura guardada en:', out/'figura_r80_refinada_x12_z140.png')

if __name__ == '__main__':
    main()
