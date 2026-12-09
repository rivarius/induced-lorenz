# -*- coding: utf-8 -*-
"""Abre los datos .npz de r=82 y r=90 y regenera las figuras sin la barra verde.
También puede mostrar/guardar nuevamente las figuras a partir de los datos guardados.

Uso:
    python abrir_r82_r90.py --r 82
    python abrir_r82_r90.py --r 90 --mostrar
"""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import FuncFormatter


def cargar_datos(base: Path, r: int):
    nombre = f'datos_r{r}_alta_resolucion.npz'
    path = base / nombre
    if not path.exists():
        raise FileNotFoundError(f'No existe {path}')
    d = np.load(path, allow_pickle=True)
    return d['classes'], d['x0'], d['z0'], float(d['parameters'][1])


def graficar(grid, xs, zs, r, out_path: Path | None = None, mostrar: bool = False):
    plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 18})
    fig = plt.figure(figsize=(8, 7), dpi=180)
    ax = fig.add_axes([.11, .14, .69, .79])
    cax = fig.add_axes([.845, .28, .035, .42])

    cmap = ListedColormap(['#FFFFFF', '#000000', '#FFD21A', '#B4DE73', '#d73b76', '#888888'])
    norm = BoundaryNorm(np.arange(-.5, 6.5, 1), 6)
    ax.imshow(grid, origin='lower', extent=[xs[0], xs[-1], zs[0], zs[-1]],
              interpolation='nearest', aspect='auto', cmap=cmap, norm=norm)
    ax.axhline(-1, color='#8C39B2', ls='--', lw=1.1)
    a = np.sqrt(0.1 * (r - 1))
    ax.plot([-a, a], [r - 1, r - 1], marker='o', ls='none', ms=6,
            mfc='none', mec='#009D7A', mew=1.4)
    ax.plot([0], [-1], marker='s', ls='none', ms=5,
            mfc='none', mec='#009D7A', mew=1.3)
    ax.set(xlim=(-8, 8), ylim=(zs[0], zs[-1]))
    ax.set_title(rf'$r={r:g}$', fontsize=23)
    ax.set_xlabel(r'$x_0=y_0$', fontsize=25)
    ax.set_ylabel(r'$z_0$', fontsize=25)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: rf'${v:g}$'))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: rf'${v:g}$'))
    ax.tick_params(labelsize=17)

    # Barra solo para los dos equilibrios de Lorenz
    bar = ListedColormap(['#000000', '#FFD21A'])
    sm = ScalarMappable(cmap=bar, norm=BoundaryNorm([0, 1, 2], 2))
    sm.set_array([])
    cb = fig.colorbar(sm, cax=cax, boundaries=[0, 1, 2], ticks=[0.5, 1.5], spacing='uniform')
    cb.ax.set_yticklabels([r'$\tilde{x}_2$', r'$\tilde{x}_3$'])
    cb.ax.tick_params(labelsize=23, length=0, pad=10)
    cb.outline.set_linewidth(0.9)

    if out_path is not None:
        fig.savefig(out_path, dpi=350, bbox_inches='tight', pad_inches=.04)
    if mostrar:
        plt.show()
    else:
        plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--r', type=int, choices=[82, 90], required=True)
    p.add_argument('--base', type=Path, default=Path(__file__).resolve().parent)
    p.add_argument('--mostrar', action='store_true')
    args = p.parse_args()

    grid, xs, zs, r = cargar_datos(args.base, args.r)
    out_path = args.base / f'figura_r{args.r}_alta_resolucion_sin_verde.png'
    graficar(grid, xs, zs, r, out_path=out_path, mostrar=args.mostrar)
    print(f'Figura guardada en: {out_path}')


if __name__ == '__main__':
    main()
