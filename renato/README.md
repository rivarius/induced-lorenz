# Dynamical Consequences of Equilibrium Induction in the Lorenz System

## Model

The modified Lorenz equations are

$$
\begin{aligned}
\dot{x}&=\sigma(y-x),\\
\dot{y}&=rx-y-xz,\\
\dot{z}&=(z+h)(xy-bz).
\end{aligned}
$$

The affine factor introduces the invariant plane $z=-h$ and the equilibrium $(0,0,-h)$. The numerical study concerns the invariant half-space $z>-h$. For $\sigma=10$, $b=0.1$ and $h=1$, the Hopf thresholds are $r_\pm=40\pm10\sqrt{3}$.

## Numerical experiments

The associated numerical archive comprises a parameter sweep over 5,001 values of $r$ with three initial conditions, finite-time Lyapunov exponents, basin sections at $r=15,60,65,80,82$, continuation of saddle periodic orbits, Floquet multipliers, capture-time statistics and Poincaré returns.

The numerical transition observed between $r=80.068$ and $r=80.069$ is consistent with a boundary crisis. These computations do not establish a rigorous crisis parameter or prove asymptotic attraction.

## Reproducibility

The numerical archive and source files have not yet been deposited in this repository. The original basin matrices for $r=15$ and $r=65$ are retained in the archive, although their historical grid generators are unavailable. An independent classifier is included in the prepared archive.
