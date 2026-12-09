"""Independent uniform protocol, NOT the original high-resolution classifier."""
import argparse
from pathlib import Path
import os
import subprocess
import numpy as np

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--r", nargs="+", type=int, choices=[15,60,65,80,82], default=[15,60,65,80,82])
p.add_argument("--stride", type=int, default=10)
p.add_argument("--dt", type=float, default=.004)
p.add_argument("--horizon", type=float, default=1500)
a=p.parse_args()
if a.stride < 1: p.error("--stride must be positive")
if not 0 < a.dt <= .01 or a.horizon < 30: p.error("invalid integration settings")
root=Path(__file__).resolve().parents[1]
out=root/"build"/"reclassified"
out.mkdir(parents=True,exist_ok=True)
exe=out/"grid_basin"
os.environ.setdefault("OMP_NUM_THREADS",str(min(os.cpu_count() or 1,8)))
subprocess.run([os.environ.get("CXX","g++"),"-O3","-std=c++17","-fopenmp","-ffp-contract=off",str(root/"scripts/grid_basin.cpp"),"-o",str(exe)],check=True)
for r in a.r:
    with np.load(root/f"basins/panel/r{r}.npz") as d:
        xi=np.unique(np.r_[np.arange(0,d["x"].size,a.stride),d["x"].size-1])
        zi=np.unique(np.r_[np.arange(0,d["z"].size,a.stride),d["z"].size-1])
        x,z=d["x"][xi],d["z"][zi]
        original=d["c"][np.ix_(zi,xi)]
    folder=out/f"r{r}_stride{a.stride}_dt{a.dt:g}_T{a.horizon:g}"
    folder.mkdir(exist_ok=True)
    np.savetxt(folder/"x.txt",x);np.savetxt(folder/"z.txt",z)
    with (folder/"classification.csv").open("w") as f:
        subprocess.run([str(exe),str(r),str(a.dt),str(a.horizon),str(folder/"x.txt"),str(folder/"z.txt")],stdout=f,check=True)
    result=np.loadtxt(folder/"classification.csv",delimiter=",",skiprows=1).reshape(len(z),len(x),4)
    c=result[:,:,2].astype(np.uint8)
    np.savez_compressed(folder/"grid.npz",x=x,z=z,c=c,t=result[:,:,3],original=original)
    print(f"r={r}; shape={c.shape}; classes={dict(zip(*np.unique(c,return_counts=True)))}")
