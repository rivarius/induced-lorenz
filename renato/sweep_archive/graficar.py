"""Grafica los máximos de y y el máximo exponente de Lyapunov del barrido."""

import argparse
import csv
import json
from pathlib import Path
import shutil

import matplotlib as mpl
import numpy as np


BASE = Path(__file__).resolve().parent
COLORES = ("#191919", "#D7A100", "#518E31")
UMBRAL = "#8B8B8B"
ESTADOS_DE_EQUILIBRIO = {"origen", "equilibrio_positivo", "equilibrio_negativo"}


def argumentos():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datos", type=Path, default=BASE / "datos",
                        help="Carpeta con las matrices del barrido")
    parser.add_argument("--salida", type=Path, default=BASE / "figuras",
                        help="Carpeta de salida")
    parser.add_argument("--formato", choices=("pdf", "png", "ambos"), default="pdf")
    parser.add_argument("--dpi", type=int, default=350,
                        help="Resolución de las nubes de puntos y del PNG")
    parser.add_argument("--sin-latex", action="store_true",
                        help="Usa las fuentes Computer Modern que trae Matplotlib")
    return parser.parse_args()


def cargar_datos(ruta):
    parametros = json.loads((ruta / "configuracion.json").read_text(encoding="utf-8"))
    iniciales = np.loadtxt(ruta / "CIs.dat", ndmin=2)
    maximos = [np.loadtxt(ruta / f"CI{i}.dat", ndmin=2) for i in range(1, 4)]
    lyapunov = np.loadtxt(ruta / "lyapunov_max.csv", delimiter=",", skiprows=1, ndmin=2)
    r_equilibrios = [[], [], []]
    with (ruta / "estado.csv").open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if row["estado"] in ESTADOS_DE_EQUILIBRIO:
                r_equilibrios[int(row["ci"]) - 1].append(float(row["r"]))
    return parametros, iniciales, maximos, lyapunov, r_equilibrios


def caja_numerica(parametros):
    sigma, b, h = (parametros[k] for k in ("sigma", "b", "h"))
    lo, hi, dr, dt = (parametros[k] for k in ("r_min", "r_max", "dr", "dt"))
    trans, obs, total = (parametros[k] for k in ("t_trans", "t_obs", "t_int"))
    align, tau = (parametros[k] for k in ("t_align", "tau_ren"))
    metodo = parametros["metodo"]
    return "\n".join((
        rf"$\sigma={sigma:g},\quad b={b:g},\quad h={h:g}\quad(\mathrm{{{metodo}}})$",
        rf"$r\in[{lo:g},{hi:g}],\quad \Delta r={dr:g},\quad \Delta t={dt:g}$",
        rf"$T_{{\mathrm{{tr}}}}={trans:g},\quad T_{{\mathrm{{obs}}}}={obs:g},"
        rf"\quad T_{{\mathrm{{int}}}}={total:g}$",
        rf"$T_{{\mathrm{{al}}}}={align:g},\quad \tau_{{\mathrm{{ren}}}}={tau:g}$",
    ))


def umbrales_hopf(parametros):
    sigma, b, h = (parametros[k] for k in ("sigma", "b", "h"))
    coef = b * (sigma + h - 1) - (sigma - 1)
    constante = b * sigma * (h - 1) + sigma * (sigma + 3)
    discriminante = coef**2 - 4 * b * constante
    if discriminante <= 0:
        return ()
    resta, suma = sorted((-coef + sign * np.sqrt(discriminante)) / (2 * b)
                         for sign in (-1, 1))
    return ((resta, r"$r_-$"), (suma, r"$r_+$")) if resta > 1 else ()


def construir_figura(parametros, iniciales, maximos, lyapunov, r_equilibrios):
    from matplotlib import pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import AutoMinorLocator, MaxNLocator

    fig, (ax_y, ax_l) = plt.subplots(
        2, 1, figsize=(8.2, 6.4), sharex=True,
        gridspec_kw={"height_ratios": (1.48, 1)},
    )
    fig.subplots_adjust(left=0.10, right=0.98, top=0.903, bottom=0.105, hspace=0.095)

    # Los marcadores pequeños contienen todos los máximos conservados.
    for i in (2, 1, 0):
        matriz = maximos[i]
        equilibrio = np.isin(matriz[:, 0], r_equilibrios[i])
        puntos = matriz[~equilibrio]
        ax_y.scatter(puntos[:, 0], puntos[:, 1], s=0.26, c=COLORES[i],
                     alpha=0.43, linewidths=0, rasterized=True, zorder=2)
    for i in (2, 1, 0):
        matriz = maximos[i]
        eq = matriz[np.isin(matriz[:, 0], r_equilibrios[i])]
        if i == 2:
            # El borde verde también se aprecia cuando coincide con otra CI.
            ax_y.scatter(eq[:, 0], eq[:, 1], s=6.0, facecolors="none",
                         edgecolors=COLORES[i], linewidths=0.55, rasterized=True, zorder=3)
        else:
            ax_y.scatter(eq[:, 0], eq[:, 1], s=2.7, c=COLORES[i],
                         linewidths=0, rasterized=True, zorder=4)

    r = lyapunov[:, 0]
    ax_l.axhline(0, color="#9B9B9B", lw=0.65, zorder=1)
    # Los tres tamaños muestran las series superpuestas sin desplazar sus abscisas.
    ax_l.scatter(r, lyapunov[:, 1], s=5.7, c=COLORES[0], linewidths=0, rasterized=True, zorder=2)
    ax_l.scatter(r, lyapunov[:, 3], s=3.0, c=COLORES[2], linewidths=0, rasterized=True, zorder=3)
    ax_l.scatter(r, lyapunov[:, 2], s=1.55, c=COLORES[1], linewidths=0, rasterized=True, zorder=4)

    lo, hi = parametros["r_min"], parametros["r_max"]
    ax_l.set_xlim((lo, hi) if hi > lo else (lo - 0.1, hi + 0.1))
    y_lo = min(np.min(block[:, 1]) for block in maximos if len(block))
    y_hi = max(np.max(block[:, 1]) for block in maximos if len(block))
    span = max(y_hi - y_lo, 0.8)
    ax_y.set_ylim(y_lo - 0.253 * span, y_hi + 0.063 * span)
    ax_l.margins(y=0.09)

    for ax in (ax_y, ax_l):
        ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
        ax.xaxis.set_minor_locator(AutoMinorLocator(2))
        ax.tick_params(which="major", direction="in", length=4, top=True, right=True)
        ax.tick_params(which="minor", direction="in", length=2, top=True, right=True)
        for rm, label in umbrales_hopf(parametros):
            if lo < rm < hi:
                ax.axvline(rm, color=UMBRAL, lw=0.65, linestyle=(0, (3, 4)), zorder=1)
                if ax is ax_y:
                    ax.text(rm, 0.977, label, transform=ax.get_xaxis_transform(),
                            ha="center", va="top", fontsize=10, color="#575757")
    ax_l.xaxis.set_major_locator(MaxNLocator(nbins=10, integer=True))
    ax_y.set_ylabel(r"$y_{\max}$")
    ax_l.set_ylabel(r"$\lambda_{\max}$")
    ax_l.set_xlabel(r"$r$")
    for ax, panel in zip((ax_y, ax_l), ("(a)", "(b)")):
        ax.text(0.024, 0.97, panel, transform=ax.transAxes,
                ha="left", va="top", fontsize=12)

    ax_y.text(0.025, 0.034, caja_numerica(parametros),
              transform=ax_y.transAxes, ha="left", va="bottom",
              fontsize=10, linespacing=1.10, zorder=6,
              bbox={"boxstyle": "square,pad=0.43", "facecolor": "none",
                    "edgecolor": "#8B8B8B", "linewidth": 0.7})

    elementos = []
    for i, ci in enumerate(iniciales):
        xyz = ",".join(f"{coordenada:g}" for coordenada in ci)
        etiqueta = rf"$\mathrm{{CI}}_{{{i+1}}}\quad ({xyz})$"
        elementos.append(Line2D([], [], marker="o", markersize=5.5, linestyle="none",
                                 markeredgewidth=0, color=COLORES[i], label=etiqueta))
    fig.legend(handles=elementos, ncol=3, loc="upper center",
               bbox_to_anchor=(0.54, 0.983), frameon=False,
               handletextpad=0.5, columnspacing=1.75, fontsize=11)
    return fig


def main():
    args = argumentos()
    if args.dpi <= 0:
        raise SystemExit("Usa un valor positivo para --dpi.")
    if not args.sin_latex:
        if not shutil.which("pdflatex"):
            raise SystemExit("Hace falta pdflatex con PGF. Puedes usar --sin-latex para una vista local.")
        if args.formato in ("png", "ambos") and not any(
            shutil.which(exe) for exe in ("pdftocairo", "gs", "gswin64c", "gswin32c")
        ):
            raise SystemExit("Para el PNG con LaTeX hace falta Poppler o Ghostscript. El PDF usa pdflatex.")
    mpl.use("Agg" if args.sin_latex else "pgf")
    mpl.rcParams.update({
        "font.family": "serif",
        "font.serif": ["cmr10", "DejaVu Serif"],
        "font.size": 12,
        "mathtext.fontset": "cm",
        "axes.formatter.use_mathtext": True,
        "axes.labelsize": 15,
        "axes.linewidth": 0.75,
        "savefig.facecolor": "white",
        "pgf.texsystem": "pdflatex",
        "pgf.rcfonts": False,
    })
    from matplotlib import pyplot as plt

    args.salida.mkdir(parents=True, exist_ok=True)
    figura = construir_figura(*cargar_datos(args.datos))
    formatos = ("pdf", "png") if args.formato == "ambos" else (args.formato,)
    for extension in formatos:
        destino = args.salida / f"lorenz_bifurcacion_lyapunov.{extension}"
        figura.savefig(destino, dpi=args.dpi)
        print(destino.resolve())
    plt.close(figura)


if __name__ == "__main__":
    main()
