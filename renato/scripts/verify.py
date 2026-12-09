"""Validate archived inputs, data consistency and principal reported numerical diagnostics."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parents[1]
arc=root/"sweep_archive"/"datos"
campaign=root/"campaign"
def rows(name): return pd.read_csv(campaign/name)
def digest(p):
    with p.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()
manifest=root/"SHA256SUMS"
for line in manifest.read_text().splitlines():
    expected, name=line.split("  ",1)
    assert digest(root/name)==expected, name
print("SHA256: all archived inputs match")
for name in ["estado.csv","lyapunov_max.csv","configuracion.json","verificacion.csv"]:
    assert digest(arc/name)==digest(campaign/name), name
s=rows("estado.csv")
l=rows("lyapunov_max.csv")
assert len(s)==15003 and len(l)==5001
assert np.allclose(l.r,np.arange(5001)*.02)
assert not s.duplicated(["r","ci"]).any()
assert np.array_equal(l.lambda_CI1,l.lambda_CI2)
for i in range(1,4):
    a=np.loadtxt(arc/f"CI{i}.dat")
    counts=s[s.ci==i].sort_values("r").puntos_diagrama.to_numpy()
    rcounts=np.bincount(np.rint(a[:,0]/.02).astype(int),minlength=5001)
    assert np.array_equal(counts,rcounts)
    assert np.isfinite(a).all()
    print(f"CI{i}: {len(a):,} archived extrema/terminal equilibrium markers")
assert np.allclose(np.loadtxt(arc/"CIs.dat"),[[2.5,2.5,59],[-2.5,-2.5,59],[1,1,30]])
# Hopf polynomial: D(r) = (sigma+B+1)*B*(sigma+r) - 2*sigma*B*(r-1).
rminus,rplus=40-10*np.sqrt(3),40+10*np.sqrt(3)
def rh(r):
    B=.1*r
    return B*((11+B)*(10+r)-20*(r-1))
assert abs(rh(rminus))<1e-10 and abs(rh(rplus))<1e-10
assert rh(15)>0 and rh(40)<0 and rh(80)>0
print(f"Hopf roots: {rminus:.12f}, {rplus:.12f}")
paths={15:"fig8_r15_alta/r15_classes.npy",60:"figura8_r60_refinamiento_x2/r60_clases.npy",65:"fig8_r65_ultrafina/r65_clases.npy",80:"cuenca_r80_refinada_x12_z140/r80_clases.npy",82:"cuencas_r_65_a_120_estudio/datos_r82_alta_resolucion.npz"}
for r,name in paths.items():
    path=root/"basins/archive"/name
    orig=np.load(path)
    with np.load(root/f"basins/panel/r{r}.npz") as p:
        c=p["c"]; x=p["x"]; z=p["z"]
        assert c.shape==(len(z),len(x))
        assert np.all(np.diff(x)>0) and np.all(np.diff(z)>0)
        assert np.array_equal(c,orig["classes"] if r==82 else orig)
        if r==82:
            assert np.allclose(x,orig["x0"]) and np.allclose(z,orig["z0"])
            orig.close()
        else:
            for ax,vec in [("x0",x),("z0",z)]:
                raw=np.loadtxt(path.parent/f"eje_{ax}.csv",delimiter=",")
                assert np.allclose(vec,raw,rtol=0,atol=1e-7)
        assert set(np.unique(c)) <= set(range(6))
        if r==15: assert c[379,192]==3 and np.count_nonzero(c==3)==1
        print(f"Basin r={r}: {c.shape[0]} x {c.shape[1]}, {c.size:,} points, original labels verified")
cy=rows("ciclos.csv")
assert len(cy)==72 and ((cy.mu_s>0)&(cy.mu_s<1)&(cy.mu_u>1)).all()
ca=rows("cycles_audited.csv")
assert len(ca)==9
for solver in ["DOP853","Radau"]:
    assert ca[f"{solver}_resid"].max()<3e-12
    assert ca[f"{solver}_relative_defect"].max()<1.5e-9
print("72 cycle records and 9 cross-integrator checks")
fine=rows("crisis_fine.csv")
assert len(fine)==512 and (fine.groupby(["r","dt"]).size()==32).all()
assert (fine[fine.r<=80.068].code==99).all()
assert (fine[fine.r<=80.068].t==8000).all()
assert fine[fine.r>=80.069].code.isin([-1,1]).all()
print("Finite-time capture transition: 256 censored, 256 captured; NOT a rigorous crisis bracket.")
bb=rows("basins.csv")
fracs={}
for r,g in bb.groupby("r"):
    assert len(g)==36*81
    denom=2*len(g)-(g.x==0).sum()
    frac=2*(g.code==99).sum()/denom
    fracs[f"{r:g}"]=round(100*frac,3)
print("Uncaptured percentages on reflected common grid:",json.dumps(fracs))
assert len(rows("returns.csv"))==219881
print("219,881 Poincare returns verified; all checks passed.")
