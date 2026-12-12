# Translating an apparent fusion signal into physical evidence

**Research extension, December 11, 2026. Release remains v1.0.0.**

A numerical D–T power calculation can be mathematically consistent without predicting an achievable device. Plasma power gain Q, alpha heating and energy confinement need source-term, transport and geometry assumptions that the modeled coils do **not** determine.

## The new independent numerical counter-test

`src/kirincore/burn_dynamics.py` integrates a uniform 0D energy equation with separate volumetric 3.5 MeV-alpha source, 14.1 MeV neutron channel, declared alpha deposition, bremsstrahlung, thermal transport losses and optional external heater cut-off:

`3 n k_B dT/dt = P_alpha,dep(T) + P_external(t) - P_brems(T) - W(T)/tau_E * loss_multiplier`.

- Equal-ion/electron temperature, fixed D:T ion density, pure hydrogenic plasma and constant alpha-retention/energy-confinement assumptions are **inputs**, not outputs of the actual coil model.
- A result may cross a self-heating threshold in the reduced equation while remaining physically impossible for the unvalidated device. No experimental claim is promoted.
- The NRL published 1–50 keV reactivity table is interpolated only within range. Exiting that range **halts** the model instead of extrapolating a spectacular runaway.
- Fuel depletion, ash accumulation, the plasma energy-distribution function, fast-ion confinement, fuel injection and full 3D instability dynamics are **not present**. Never call this a reactor demonstration.
- The 0D model is an independent **falsification screen**, not a replacement for validated extended-MHD/kinetic plasma transport.

## Reproducible numerical negative controls

From an initial assumed plasma temperature of 10 keV over five modeled seconds, with **zero external heating**, assumed ion density 1×10^20 m^-3 and assumed energy confinement time 5 s:

| Alpha deposition (assumed) | Final 0D temperature | Meaning |
|---:|---:|---|
| 20% | ~3.34 keV | Model cools even with assumed 5-s confinement |
| 80% | ~12.56 keV | Conditional self-heating **if** both assumptions held physically |

Neither fraction is derived from Kirin's modeled coil geometry. Shortening assumed confinement to 0.5 s drives the calculation below its temperature-authority limit before five seconds. Numerical tests verify the no-fuel source, D–T 3.5/14.1 branching, exponentially decaying cooling limit, increasing-loss control, source-off behavior and table-range stopping.

Run:

```shell
python -m kirincore burn-challenge --tau 5 --alpha-fraction 0.8 --duration 5
python -m kirincore burn-challenge --tau 5 --alpha-fraction 0.2 --duration 5
python -m kirincore burn-challenge --tau 0.5 --alpha-fraction 0.8 --duration 5
python -m kirincore campaign
```

## Finite-length field-line challenge

`src/kirincore/fieldlines.py` solves `d𝘹/ds = ± B(𝘹)/|B(𝘹)|` from multiple seeds in a bounded cylindrical numerical domain, detecting side-wall and axial-end exits. The algorithm is tested against exactly known uniform axial/radial magnetic fields, with a zero-field rejection and a short-path negative control that refuses to infer closed surfaces.

For the provided nine-coil **vacuum** geometry, a hypothetical 600 A per one-turn coil, cylinder radius 0.25 m, and half-length 0.45 m, all **three seeded field lines** exit the positive axial end in the forward direction and the negative axial end in reverse. This supplies direct numerical evidence that the *prescribed vacuum coil field within this particular domain* does not itself produce closed field-line trajectories. It says **nothing conclusive** about a self-consistent FRC with plasma-induced currents, dynamic stabilization, turbulent diffusion, or particle confinement. Those require a coupled plasma model and independent observations.

Run: `python -m kirincore fieldline-screen`.

## Five transition gates, all currently OPEN

1. **Magnetic topology:** show measured or independently validated *closed* finite-length flux surfaces, not a low vacuum B-field fit error or mathematical axisymmetric equilibrium.
2. **Two-way plasma/circuit response:** calculate and validate plasma current, magnetic pressure, feedback fields, tilt/interchange modes and drive penetration in a properly coupled solver.
3. **Unforced confinement:** obtain plasma-appropriate transport and alpha-orbit loss times from validated dynamics or measurements, including turbulent, axial and radial losses; do not set them to convenient values.
4. **Whole-system energy:** account for magnet power supplies, vacuum, diagnostics, cooling/cryogenics, plasma heating and neutron blanket/heat rejection before any net-energy claim.
5. **Nuclear evidence:** require calibrated, independent neutron/charged-product measurements, energy/spectrum signatures, background-control shots and full instrumentation provenance. Software cannot supply missing physical measurements.

A **negative** result at any gate is actionable research evidence. A positive 0D power number never overrides that gate.

## Cross-checks with established public research

- Experimental D–T tokamak confinement and energy: UKAEA / EUROfusion JET records (experimentally measured energy): https://www.gov.uk/government/news/jets-final-tritium-experiments-yield-new-fusion-energy-record
- NIF target gain and direct fusion ignition demonstration (not net-electricity): https://lmf.llnl.gov/science/achieving-fusion-ignition
- Experimentally formed FRC from neutral beams, including topology reconstruction: https://www.nature.com/articles/s41467-025-58849-5
- FRC magnetic feedback control, 2026 (specific experimental device): https://iopscience.iop.org/article/10.1088/1741-4326/ae213e
- Extended MHD equations with full two-way plasma dynamics: https://m3dc1.pppl.gov/m3dc1_overview.html
- Fast-ion/kinetic FRC cross-validation, August 2026: https://iopscience.iop.org/article/10.1088/1741-4326/ae96c0
- D–T reactivity foundation: Bosch and Hale, Nuclear Fusion 32, 611 (1992); NRL Plasma Formulary (2023), https://www.nrl.navy.mil/Our-Work/Areas-of-Research/Plasma-Physics/NRL-Plasma-Formulary/

## Evaluation boundary

This is research software for **hypothesis rejection**. The model has no physical fuel, no external experimental hardware and no simulation-derived validated confinement time. It neither ignites fusion nor proves that a particular coil arrangement can ignite it. Any public claim that it has is incorrect.
