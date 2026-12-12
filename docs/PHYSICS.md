# Physics, dimensions, and what the solvers omit

## Thin-filament magnetic field

For a current loop, Biot–Savart is integrated using periodic midpoint quadrature:

`B(x) = (mu0 I / 4pi) ∮ dl × (x-x') / |x-x'|^3`

On the axis of a circular loop of radius `a`, displaced by `z`, independent analytical comparison is:

`Bz = mu0 N I a^2 / [2 (a^2 + z^2)^(3/2)]`.

Each coil is infinitely thin and rigid. Near the ideal filament the field is singular, and such points are rejected. Mutual force, current density distribution, external return conductors, finite thickness, saturation, cooling, shielding and current supply dynamics are absent.

## Rotating fields

Two circular coils with perpendicular normals can be driven by specified quadrature currents `I_x=I0 cos(omega t)`, `I_y=I0 sin(omega t)`. Computing `B_x(t), B_y(t)` is **not** computing field penetration into an FRC plasma. Plasma induced currents, electric fields, Hall effects, resistive slip and 3D perturbations require a separate validated model.

## Annular R–Z flux operator

Axisymmetry permits `psi = R Aphi`, with `B_R = -(1/R) dpsi/dZ` and `B_Z=(1/R) dpsi/dR`. The Grad–Shafranov operator is:

`Delta* psi = d2psi/dR2 - (1/R)dpsi/dR + d2psi/dZ2 = -mu0 R^2 p'(psi) - F F'(psi)`.

The implemented pressure-equilibrium reference holds `p'` constant and `F'=0` with a **fixed Dirichlet boundary**, on `R_min > 0`. A separate `source` argument is for independent operator verification, not an automatically inferred plasma current.

The analytic polynomial `psi = c R^4 + B0 R^2/2` solves `Delta*psi = 8 c R^2` with `p' = -8 c/mu0`. Numerical convergence against this formula verifies a PDE discretization, not an actual full-device equilibrium. External coil boundaries are computed from the independent vector-potential line integral, not an independently measured field map. The simulation domain excludes the axis and cannot reconstruct an entire FRC separatrix. Internal contour heuristics cannot establish 3D stability or a closed containment volume.

## Reduced plasma time evolution: 1D ideal MHD

The conserved state `U=[rho, rho v_x, E, B_y]` evolves under planar, periodic, ideal, single-fluid MHD with a constant `B_x=0`. Total energy includes internal, bulk kinetic and magnetic contributions. The Rusanov flux is first-order accurate, and the time step is bounded by the largest local fast magnetosonic signal speed. No numerical pressure floor is silently applied: a nonphysical negative-pressure state causes a clear failure.

Validation includes a uniform stationary solution, a small-amplitude right-traveling acoustic wave compared with a separate analytical reference, grid refinement, and conservation of all volume-integrated variables under periodic boundaries. The solver does **not** have axial end losses, free boundaries, rotation, alpha heating, anisotropic pressure, Hall effects or a self-consistent coil coupling. It is not a reactor-scale FRC calculation.

## Passive mutual circuits

`L dI/dt + R I = V` is solved by a trapezoidal rule for constant symmetric positive definite `L` and nonnegative `R`. The discrete energy identity

`source work = increase in 0.5 I^T L I + ∫ I^T R I dt`

is numerically checked. The second circuit is only a conductive surrogate. It is *not* a dynamical plasma response and does not update the magnetic geometry, density or pressure.

## Conditional fusion physics

Published NRL Maxwell-averaged D–T reaction rates are represented by a six-point lookup with log-log interpolation, strictly between 1 and 50 keV. The reaction rate per volume is `n_D n_T <sigma v>`. Each D–T reaction emits a 3.5 MeV alpha and a 14.1 MeV neutron, and the alpha deposition fraction is independently **assumed**.

For a fully ionized, uniform D/T mixture with equal electron and ion number density, thermal energy density is `1.5 n (Ti+Te) k`, and pressure is `n (Ti+Te) k`, with temperature in energy units. The magnetic pressure comparison `B_required = sqrt(2 mu0 p / beta_limit)` is a *necessary algebraic screen*, not a sufficient criterion for confinement.

The elementary optically thin bremsstrahlung approximation assumes a pure hydrogenic plasma. The model omits impurities, radiation transport, alpha slowing-down dynamics, turbulence, kinetic losses, charge exchange, wall sputtering, ion/electron equilibration and geometry-dependent fusion burn. The computed positive-alpha balance would be a **conditional parameter result**, not experimental ignition.

## Finite-length transport screening

Assumed end-streaming and cross-field diffusion rates are added as competing leakage terms. They are not inferred from the magnetic equilibrium. Do **not** interpret their resultant `tau_E` as a device prediction. Validation would require independently measured or independently verified transport coefficients and a real separatrix/topology calculation.

## Evidence and instrument independence

File hashes verify integrity, not authenticity. Synthetically created files remain synthetic even when their checksums match. Nuclear identity demands calibrated detectors, distinctive particle/energy signatures, backgrounds and independently reviewed provenance. The code always sets `fusion_experiment_physically_verified_by_software` to false.
