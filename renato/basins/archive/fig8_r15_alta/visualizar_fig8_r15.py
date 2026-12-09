# -*- coding: utf-8 -*-
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.cm import ScalarMappable
from matplotlib import rcParams


def main():
    carpeta = os.path.dirname(os.path.abspath(__file__))
    clases = np.load(os.path.join(carpeta, 'r15_classes.npy'))
    eje_x0 = np.loadtxt(os.path.join(carpeta, 'eje_x0.csv'), delimiter=',')
    eje_z0 = np.loadtxt(os.path.join(carpeta, 'eje_z0.csv'), delimiter=',')

    clases = clases.copy()
    clases[clases == 3] = 0

    img_cmap = ListedColormap(['#ffffff', '#000000', '#ffd400'])
    img_norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5], img_cmap.N)

    rcParams['mathtext.fontset'] = 'cm'
    rcParams['font.family'] = 'serif'
    rcParams['font.size'] = 18

    fig = plt.figure(figsize=(8, 7), dpi=300)
    ax = fig.add_axes([0.10, 0.12, 0.74, 0.82])
    cax = fig.add_axes([0.87, 0.20, 0.045, 0.58])

    im = ax.imshow(
        clases,
        origin='lower',
        extent=[eje_x0.min(), eje_x0.max(), eje_z0.min(), eje_z0.max()],
        aspect='auto',
        cmap=img_cmap,
        norm=img_norm,
        interpolation='nearest'
    )

    ax.axhline(-1.0, color='#7b2cbf', linestyle='--', linewidth=1.2)
    a = (0.1*(15-1))**0.5
    z_eq = 14
    ax.plot([-a, a], [z_eq, z_eq], linestyle='None', marker='o', markersize=7.0,
            markerfacecolor='none', markeredgecolor='#00cfa0', markeredgewidth=1.5)
    ax.plot(0, -1, linestyle='None', marker='s', markersize=6.0,
            markerfacecolor='none', markeredgecolor='#00cfa0', markeredgewidth=1.4)

    ax.set_title(r'$r=15$', fontsize=22, pad=10)
    ax.set_xlabel(r'$x_0=y_0$', fontsize=26, labelpad=10)
    ax.set_ylabel(r'$z_0$', fontsize=26, labelpad=8)
    ax.tick_params(labelsize=18, direction='out', length=6, width=1.0)
    ax.text(3.55, -3.4, r'$z=-h$', color='#7b2cbf', fontsize=26)

    cb_cmap = ListedColormap(['#ffffff', '#000000', '#ffd400'])
    cb_norm = BoundaryNorm([0, 1, 2, 3], cb_cmap.N)
    sm = ScalarMappable(norm=cb_norm, cmap=cb_cmap)
    sm.set_array([])
    cb = plt.colorbar(sm, cax=cax, ticks=[0.5, 1.5, 2.5], boundaries=[0, 1, 2, 3], spacing='proportional')
    cb.ax.set_yticklabels(['Escape', r'$\tilde{x}_2$', r'$\tilde{x}_3$'])
    cb.ax.tick_params(labelsize=26, length=0, pad=12)
    cb.outline.set_linewidth(1.0)

    for spine in ax.spines.values():
        spine.set_linewidth(1.0)

    salida_png = os.path.join(carpeta, 'fig8_r15_8x7_barra_derecha.png')
    fig.savefig(salida_png, dpi=600, bbox_inches='tight', pad_inches=0.03)
    plt.show()


if __name__ == '__main__':
    main()
