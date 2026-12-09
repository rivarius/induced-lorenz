# Data dictionary and provenance

## 1 — Spectral correspondence

B=b(r+h−1). For sigma=10, h=1 and b=0.1 the Hopf thresholds are 22.679491924311 and 57.320508075689. The scripts hopf.py and exact_hopf.py compute the normal form and symbolic sign identities; compare coefficients only under consistent normalization.

## 2 — Main diagram and Lyapunov exponent

sweep_archive preserves the original archive Lorenz_bifurcacion_Lyapunov_3CI.zip. The state, Lyapunov, configuration and verification tables and both source codes are byte-identical to the corresponding manuscript files.

- datos/CI1.dat, CI2.dat, CI3.dat: whitespace-delimited (r, y extremum or terminal equilibrium marker), no header; 636741, 636745 and 1185872 records. CI2 is reflected, so extrema counts need not equal CI1.
- CIs.dat: initial conditions (x,y,z), three rows: (2.5,2.5,59), (−2.5,−2.5,59), (1,1,30).
- estado.csv: r, CI index, terminal classification, number of plotted points, detected maxima, last state and two blocks of the finite-time maximal exponent. 15003 rows.
- lyapunov_max.csv: 5001 r values (0–100, dr=.02), three finite-time maximal exponents.
- configuracion.json: RK4, dt=.001, transient 600, observation 150, tangent alignment 150, normalization interval 1, numerical equilibrium tolerance 1e-6, 30 time units confirmation.
- maximos_en_convergencia.csv: extrema diagnostics in converging runs.
- verificacion.csv: reduced-step comparisons at r=60,65,80,82.
- estado_refinado.csv, lyapunov_refinado.csv: finer step within 80–80.16.
- factorial.csv: 48 records, r,dt,observation T,CI,full and half-window estimates,equilibrium flag.
- dopri.csv: 24 adaptive Dormand–Prince 5(4) estimates, multiple r and tolerances, accepted/rejected step counts and block ranges.

## 3 — Periodic branches

ciclos.csv: 72 numerical shooting records, amplitude a of initial x relative to positive equilibrium, period T, relative z height dz, stable/trivial/unstable multipliers mu_s,mu_t,mu_u, closure residual. Reflected branches follow symmetry. ciclos.py computes 10 points near Hopf; ramas.py continues 62 more. independent.py starts at archived seeds and uses DOP853 and Radau, checks the monodromy matrix and Liouville's identity; cycles_audited.csv contains nine cycles, columns named by solver. perturbaciones.csv contains the 32 perturbation experiments across periodic-orbit points in x=y.

## 4 — Basin maps

basins/panel/r*.npz: arrays x,z,c; shape c=(len(z),len(x)); same matrix values as original NPY/NPZ archives. Coordinates x0=y0, z0 as ordinate, rows increasing in z. Classes: 0 escape domain, 1 positive stable equilibrium, 2 negative stable equilibrium, 3 finite-time noncapture, 4 numerical failure, 5 unresolved/other (includes invariant axis). Black=1, yellow=2, green=3, white=0, red=4, gray=5. Green in the manuscript legend is associated with the numerically supported chaotic attractor where appropriate, not solely by label 3.

| r | nx | nz | x0 interval | z0 interval |
|---|---:|---:|---|---|
| 15 | 360 | 480 | [-8,8] | [-5,50] |
| 60 | 320 | 420 | [-8,8] | [-5,120] |
| 65 | 241 | 340 | [-8,8] | [-5,130] |
| 80 | 361 | 460 | [-12,12] | [-5,140] |
| 82 | 420 | 560 | [-8,8] | [-5,134.3] |

Raw legacy archive (original cuencas.zip) includes r=90 and other exploratory comparisons. r=60 and r=80 scripts use RK4, typical dt=.005, T=400, terminal window=50. r=82 archived parameter vector specifies dt=.0025, T=400. Do not substitute script defaults for actual archived grids. For r=65 see coarse/local refinement metadata. Exact original full-grid generations for r=15,65 are missing; archived matrices are authoritative.

r=15 has one original class-3 pixel at [379,192]. The plotting script uses its archived endpoint (x,y,z)=(1.1989400424922738,1.1846617796019017,14.173652764840355) for DOP853 to T=400, rtol=1e-11, atol=1e-13; it verifies approach to the positive equilibrium and changes that pixel to class 1 only in memory. Raw archives remain unchanged.

basins.csv independently samples nonnegative x0, 36×81 = 2916 rows per r; reflection reconstructs the 71×81 common grid. For audit files class codes differ: ±1 captured by corresponding sink, 0 invariant axis, 99 censored, 98 numerical failure. Common-grid noncapture fractions use the entire reflected grid including axis. basin_check.csv contains 1512 finer-time checks. scripts/recompute_basins.py is a new uniform classifier, not an exact rerun of legacy Numba labels. Output grid.npz contains original labels, new labels, confirmation times and grid coordinates.

## 5 — Global transition

- crisis.csv: coarse ensemble of capture times, r,dt,seed,x0,y0,z0,code,t. Seed MT19937-64=33012026. Capture if distance ≤1e-4 for 30 consecutive time units; recorded time includes confirmation.
- crisis_fine.csv: eight r points (80.065–80.072), two steps (.001,.002), 32 seeds each, 512 records. 256 censored up to t=8000 at r≤80.068; 256 captures at r≥80.069.
- fits.py/fits.txt: descriptive power-law fits restricted to completely captured parameter groups; variation of fitting range and confirmation offset retained. Not a certified critical parameter or universal exponent.
- returns.csv: r,dt,seed,t,x,z; 219881 returns from eight seeds at six r points, two steps. section.cpp uses bisection localization on x=y and symmetry folding.
- section_cycles.csv, stable_trace.csv: numerical intersections and distances to sampled stable trace, not a rigorous manifold enclosure. stable_trace.py requires independent cycle computation.
- Supplementary diagnostics generated by figuras_auditoria.py.

## Numerical comparison policy

Archived results are actual computed values. SHA-256 identifies immutable inputs. New numerical experiments can differ due to roundoff, solver, compiler, hardware and chaotic sensitivity. Capture, finite-time Lyapunov estimates and observed distances do not certify an asymptotic chaotic attractor, hiddenness, or crisis. Report differences in capture fractions, censored-data uncertainty and numerical convergence rather than expecting identical trajectories.
