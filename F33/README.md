# F33 — Numerical campaign

Companion to *Dynamical Consequences of Equilibrium Induction in the Lorenz System*, revision v18 (IJMPC target; unpublished).

Renato González Bernal, Joaquín Estévez Delgado, Umberto Cotti Gollini, Juan José Rivas Ramírez, Itzel Luviano-Soto, Rogelio Cuevas Torres.

## Model

```
dx/dt = sigma (y - x)
dy/dt = r x - y - x z
dz/dt = (z + h)(x y - b z)
```

The affine factor introduces the invariant plane z = -h and the equilibrium (0,0,-h). The campaign focuses on the upper invariant domain. Unless otherwise specified, sigma = 10, b = 0.1, h = 1. The Hopf thresholds are 40 ± 10 sqrt(3).

## Campaign inventory

The prepared archive contains a 5,001-point parameter sweep with three initial conditions, finite-time Lyapunov estimates, five basin matrices (r = 15, 60, 65, 80, 82), saddle-cycle continuation, Floquet multipliers, capture statistics and Poincaré returns. Four main figures and four supplementary diagnostics are included in that archive.

## Reproduction protocol (after archive import)

From the campaign directory, install requirements.txt and run:

```sh
python scripts/reproduce.py verify
python scripts/reproduce.py figures
python scripts/reproduce.py smoke
```

The audit, sweep and full modes require longer computation. See the archive's data dictionary and validation report after import.

## Interpretation and limitations

Finite-time noncapture does not prove the existence of an asymptotic attractor. The observed transition between r = 80.068 and 80.069 is consistent with a boundary crisis but does not rigorously locate one. The original geometry figure is archived rather than regenerated. Historical full-grid generators for r = 15 and 65 were not recovered; their original matrices and an independent classifier are available in the prepared archive.

## Import status

Documentation only: the numerical archive, source code and figures have not yet been committed. No DOI, publication status or license is asserted.
