#!/usr/bin/env python3
"""Run renato computations without modifying archived inputs."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
PY = sys.executable
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("OMP_NUM_THREADS", str(min(os.cpu_count() or 1, 8)))

def run(*args, cwd=BUILD, output=None, append=False):
    args = list(map(str, args))
    print("+", " ".join(args), flush=True)
    if output is None:
        subprocess.run(args, cwd=cwd, check=True)
    else:
        with Path(output).open("a" if append else "w") as stream:
            subprocess.run(args, cwd=cwd, check=True, stdout=stream)

def stage(name):
    dest = BUILD / name
    shutil.copytree(ROOT / "campaign", dest, dirs_exist_ok=True)
    return dest

def compile_all(dest):
    for source in sorted((ROOT / "campaign").glob("*.cpp")):
        run(os.environ.get("CXX", "g++"), "-O3", "-std=c++17", "-fopenmp",
            *([] if source.stem == "sweep" else ["-ffp-contract=off"]),
            source, "-o", dest / source.stem)
    return dest

def figures():
    dest = BUILD / "figures"
    dest.mkdir(parents=True, exist_ok=True)
    for name, path in [("hopf", ROOT / "figures/scripts"), ("basins", ROOT / "basins/panel")]:
        tmp = BUILD / ("plot_" + name)
        shutil.copytree(path, tmp, dirs_exist_ok=True)
        run(PY, tmp / ("plot_hopf.py" if name == "hopf" else "renato_basins.py"), cwd=tmp)
        if name == "hopf":
            shutil.copy2(tmp / "hopf_locus.pdf", dest / "fig2_hopf_locus.pdf")
        else:
            for ext in ["pdf", "png"]:
                shutil.copy2(tmp / ("renato_basins." + ext), dest / ("fig4_cuencas." + ext))
    run(PY, ROOT / "sweep_archive/graficar.py", "--datos", ROOT / "sweep_archive/datos",
        "--salida", dest, "--sin-latex")
    (dest / "lorenz_bifurcacion_lyapunov.pdf").replace(dest / "fig3_bifurcaciones.pdf")
    shutil.copy2(ROOT / "figures/published/fig1_geometria.pdf", dest)
    tmp = stage("supplementary")
    run(PY, tmp / "figuras_auditoria.py", cwd=tmp)
    for name in ["hopf_locus", "cuencas_auditadas", "crisis_auditada", "contacto_auditado"]:
        shutil.move(BUILD / (name+".pdf"), dest / (name+".pdf"))
    print("Figures:", dest)

def smoke():
    run(PY, ROOT / "scripts/verify.py")
    dest = stage("smoke")
    compile_all(dest)
    run(PY, dest / "hopf.py", cwd=dest, output=dest / "hopf_smoke.txt")
    run(PY, dest / "exact_hopf.py", cwd=dest, output=dest / "exact_hopf.txt")
    run(dest / "sweep", dest / "test_sweep", 60, 60, 0.002, 10, cwd=dest)
    run(PY, ROOT / "scripts/recompute_basins.py", "--r", 15, "--stride", 40, "--horizon", 400)
    print("Smoke completed:", dest)

def audit():
    dest = compile_all(stage("audit"))
    run(PY, dest / "hopf.py", cwd=dest, output=dest / "hopf.txt")
    run(PY, dest / "exact_hopf.py", cwd=dest, output=dest / "exact_hopf.txt")
    run(PY, dest / "ciclos.py", cwd=dest, output=dest / "puntos.csv")
    run(PY, dest / "ramas.py", cwd=dest, output=dest / "puntos.csv", append=True)
    # Preserve the archived cycle seeds for the independent DOP853/Radau audit.
    run(PY, dest / "independent.py", cwd=dest, output=dest / "cycles_audited.txt")
    run(PY, dest / "stable_trace.py", cwd=dest, output=dest / "stable_trace.txt")
    for exe, arg, name in [
        ("audit_runs", "lyap", "factorial.csv"), ("audit_runs", "crisis", "crisis.csv"),
        ("audit_runs", "basins", "basins.csv"), ("audit_fine", "crisis", "crisis_fine.csv"),
        ("check_basins", "basins", "basin_check.csv"), ("dopri", None, "dopri.csv"),
        ("section", None, "returns.csv"), ("perturbaciones", "ciclos.csv", "perturbaciones.csv")]:
        run(dest / exe, *([arg] if arg else []), cwd=dest, output=dest / name)
    run(PY, dest / "fits.py", cwd=dest, output=dest / "fits.txt")
    run(PY, dest / "figuras_auditoria.py", cwd=dest)

def sweep():
    dest = compile_all(stage("sweep"))
    for name, args in [
        ("datos", []), ("ver60", [60,60,.0005,450,"independiente"]),
        ("ver65", [65,65,.0005,450,"independiente"]),
        ("cruce", [80,80.16,.0005,450,"independiente"]),
        ("ver82", [82,82,.0005,450,"independiente"])]:
        run(dest / "sweep", dest / name, *args, cwd=dest)
    run(PY, dest / "graficar.py", "--datos", dest / "datos", "--salida", dest / "figures", "--sin-latex")

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("task", choices=["verify","smoke","figures","audit","sweep","full"])
    args = p.parse_args()
    BUILD.mkdir(exist_ok=True)
    if args.task == "verify":
        run(PY, ROOT / "scripts/verify.py")
    elif args.task == "full":
        smoke(); figures(); audit(); sweep()
        run(PY, ROOT / "scripts/recompute_basins.py", "--r", 15,60,65,80,82,"--stride",1)
    else:
        globals()[args.task]()
