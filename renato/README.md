# Renato — Numerical and symbolic material

**Dynamical consequences of equilibrium induction in the Lorenz system**  
Renato González Bernal, Joaquín Estévez Delgado, Umberto Cotti Gollini, Juan José Rivas Ramírez, Itzel Luviano-Soto, Rogelio Cuevas Torres.

Numerical and symbolic companion to the manuscript. This is a pre-submission research archive; no DOI or publication status is asserted.

## Model and scope

    dx/dt = sigma (y - x)
    dy/dt = r x - y - x z
    dz/dt = (z + h)(x y - b z)

Unless noted, sigma = 10, b = 0.1, h = 1; the control parameter is r.
The symmetric equilibria are (±sqrt(b(r−1)), ±sqrt(b(r−1)), r−1).
The induced equilibrium is (0,0,−h) and the invariant plane is z=−h. The numerical campaign concentrates on the upper invariant domain.

The main numerical result is the persistence of chaotic dynamics after the recovery of local equilibrium stability and the subsequent finite-time capture transition. The Hopf thresholds are 40 ± 10 sqrt(3). The evidence for a later boundary crisis is numerical, not a validated existence or nonexistence proof for an asymptotic invariant set.

## Quick reproduction

On Linux/macOS (GCC with OpenMP installed), or Windows with WSL:

    python3.12 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt
    python scripts/reproduce.py verify
    python scripts/reproduce.py figures
    python scripts/reproduce.py smoke

- **verify**: checks SHA-256, consistency of raw diagrams and state tables, basin data, cycle and capture diagnostics.
- **figures**: reconstructs Figures 2, 3 and 4 from scripts and archived data, copies the archived Figure 1, and draws four supplementary diagnostics in build/figures/. Figure 3 uses mathtext instead of external TeX; PDF bytes/layout may differ slightly from the archived manuscript figure.
- **smoke**: compiles all C++ executables, checks the numerical and symbolic Hopf computation, integrates a short sweep and a downsampled basin.
- **audit**: reruns local Hopf calculations, shooting/continuation, 9 independent cycle checks, stable trace, temporal/parametric refinement, adaptive Lyapunov calculation, capture, perturbations and returns.
- **sweep**: recomputes the full 5,001-point diagram and reduced-step checks.
- **full**: all of the above plus independent reclassification of all archived basin grid points with the uniform protocol below. This is computationally expensive and is **not** needed to reproduce the supplied plots.

    export OMP_NUM_THREADS=8
    python scripts/reproduce.py audit
    python scripts/reproduce.py sweep
    python scripts/recompute_basins.py --r 15 60 65 80 82 --stride 10 --dt 0.004 --horizon 1500

Use --stride 1 for every grid point (potentially very costly). The new independent high-resolution classifier uses RK4, the same capture rule as the common-grid audit (distance ≤ 1e-4 to a fixed sink for at least 30 time units), and explicitly flags finite-time noncapture rather than declaring chaos. It is not the historical classifier. The commands write generated files to build/; archives remain unchanged. Set CXX to select a different GCC compiler.

## Archive and figure mapping

| Item | Source or data | Reproduction |
|---|---|---|
| Figure 1: geometry | figures/published/fig1_geometria.pdf | Original supplied PDF; exact original drawing/trajectory generator not recovered. |
| Figure 2: Hopf locus | figures/scripts/plot_hopf.py | Analytic plot. |
| Figure 3: bifurcation and finite-time largest Lyapunov exponent | sweep_archive/ | Full original raw extrema; plotter and C++ sweep. |
| Figure 4: basin slices | basins/panel/, basins/archive/ | Five original matrices plus plotter and documented r=15 postprocessing. |
| Local Hopf criticality | campaign/hopf.py, exact_hopf.py | Numerical normal form and exact symbolic sign identities. |
| Saddle cycles and Floquet multipliers | campaign/ciclos.py, ramas.py, independent.py, CSVs | Shooting, continuation and DOP853/Radau cross-check. |
| Coexistence | campaign/audit_runs.cpp, check_basins.cpp, dopri.cpp | Common grid, finite-time Lyapunov estimates and refinement checks. |
| Global transition | campaign/audit_fine.cpp, section.cpp, stable_trace.py, fits.py | Capture statistics, section returns, stable-manifold trace, descriptive fits. |

See [Data dictionary and provenance](docs/DATA.md), [validation report](docs/VALIDATION.md) and the data limitations below. Historical data notes are retained in their original language.

## Research integrity and limitations

The original sweep uses exact reflection for CI2 by default. Independent reintegration is enabled for reduced-step tests. Numerical chaos cannot be reproduced pointwise across compilers or integrators; compare statistical diagnostics and qualitative structure instead. The capture threshold and finite horizon are part of the data definition. An unclassified point is **not** proof of an attractor, and lack of capture for t ≤ 8000 is not proof of an asymptotic attractor. The observed change between 80.068 and 80.069 does not rigorously bound a crisis parameter.

The original basin scripts and metadata are under basins/archive/; the exact historical full-grid generation workflows for r=15 and r=65 were not recovered. Thus Figure 4 can be reconstructed from original numeric matrices, but exact from-scratch regeneration of each historical label is not claimed. Some archived basin plotting scripts require Numba; use a separate environment with requirements-legacy.txt. The independent classifier does not require Numba.

## How to cite and release

Cite the associated manuscript and the repository commit used. Before public release, confirm authorship, final bibliographic data and the software/data license with the coauthors. No license has been assigned here. No journal template, private correspondence, credentials or executable binaries are included. The manuscript PDF itself is not distributed in this archive.
