# Discrete ordinates in a rectangular domain

Consider a homogeneous square with vacuum boundaries. Even for an isotropic source, the angular flux at a point near an edge depends on the direction of flight. In particular, the incident angular flux at a vacuum boundary vanishes, while neutrons travelling in the opposite direction may leave the domain.

## Numerical experiments

From this repository, in a fresh MATLAB or GNU Octave session, run

```matlab
cd examples/square
make_input
r = solution(false)
```

Use `solution()` for a flux plot. The same commands apply in `examples/checkerboard`. Edit `make_input.m` and regenerate `mesh.mat` and `input.mat` after changing a parameter. The numerical routines in `solver/` neither read files nor plot results. Add only this folder to the search path. The previous Practice and Checkerboard directories, including the unfinished experimental sweep, are preserved in `legacy/`.

## Governing equation

Let $D=(0,X)\times(0,Y)$, and let $\Omega=(\mu,\eta,\xi)$ be a unit vector. Assume steady, one-group transport, translational invariance along $z$, isotropic scattering and isotropic emission. Write $\psi$ for $4\pi$ times the usual angular flux. This convention gives

$$
\phi=\frac{1}{4\pi}\int_{S^2}\psi\,d\Omega,\qquad
\mu\partial_x\psi+\eta\partial_y\psi+\Sigma_t\psi=Q.
$$

For a prescribed source $q$, $Q=q+\Sigma_s\phi$. For the eigenvalue problem, replace $q$ with $\nu\Sigma_f\phi/k$. Cross sections have units of inverse length. On a face with outward normal $n$, impose $\psi=0$ whenever $\Omega\cdot n<0$.

The discrete approximation is $\phi_{ji}=\sum_m w_m\psi_{ji,m}$. The weights sum to unity. Opposite out-of-plane directions have the same projected equation and share a quadrature point. `level_symmetric.m` constructs the signed list from one quadrant. The supplied $S_2$ and $S_{16}$ tables give 4 and 144 projected directions, respectively. Adding a rule requires its levels and weights.

## Cell balance and closure

Fix a direction. Denote the incoming and outgoing values on the two pairs of faces by superscripts $-$ and $+$. Integrating over a cell and dividing by its area gives

$$
\frac{|\mu|}{\Delta x}(\psi_x^+-\psi_x^-)
+\frac{|\eta|}{\Delta y}(\psi_y^+-\psi_y^-)
+\Sigma_t\bar\psi=Q.
$$

Diamond difference approximates the mean by the arithmetic average of either pair of face values. Thus $\psi_x^+=2\bar\psi-\psi_x^-$ and similarly in $y$. With $a=2|\mu|/\Delta x$ and $b=2|\eta|/\Delta y$, substitution gives

$$
\bar\psi=\frac{Q+a\psi_x^-+b\psi_y^-}{\Sigma_t+a+b}.
$$

For a single vacuum cell of width 2 and height 1, let $\Sigma_t=1$, $Q=2$ and $|\mu|=|\eta|=1/\sqrt{3}$. Both incident values vanish. The mean is $2/(1+\sqrt{3})$ in every direction, so the scalar flux has the same value. This calculation is checked in `tests/run_tests.m`.

In `transport_sweep.m` the signs determine the two starting faces. Cells on the same upwind diagonal have no mutual dependence. The sweep stores one incoming value per row and column per ordinate in the active quadrant. The weighted current on the last faces gives the leakage. Diamond difference can give negative outgoing values on optically thick cells. Check mesh convergence before interpreting such a solution.

## Iteration and verification

`solve_sn.m` freezes the fission source and updates scattering from the previous scalar flux. With `p.singleSweep=true` the eigenvalue iteration performs one sweep per outer step. Set it to false to converge the scattering source before updating $k$. For fixed sources set `p.eigen=false` and supply `p.external` as a matrix of cell sources.

Let $P(\phi)=\sum_{ij}\Delta x\Delta y\,\nu\Sigma_{f,ji}\phi_{ji}$. For a trial field $\widehat\phi$, multiply $k$ by $P(\widehat\phi)/P(\phi)$ and divide the trial field by the same ratio. This preserves total production. Both $k$ and the normalized field must satisfy the absolute plus relative tolerance. `p.verbose` prints the iteration history. `p.trace` prints a starting cell for each quadrant. A failed solve returns `converged=false` with a reason.

Run `addpath('tests'); run_tests` from the root. The tests check angular moments, the hand calculation above, reflected input symmetry under a change of coordinates, particle balance and termination at an iteration limit.

| Case | Mesh | Sweeps | Computed $k$ | Absolute balance defect |
|---|---:|---:|---:|---:|
| Square, side 4 cm | 80 by 80 | 36 | 0.762026884 | 6.10e-7 |
| Checkerboard, side 24 cm | 120 by 120 | 359 | 1.054423553 | 1.47e-6 |

These are regression observations in GNU Octave 9.4 with $S_{16}$. The defect is integrated production divided by $k$, less absorption and leakage. Its magnitude depends on the flux normalization.

The original checkerboard repository cites B. R. Nease and T. Ueki, *Time series analysis and Monte Carlo methods for eigenvalue separation in neutron multiplication problems*.
