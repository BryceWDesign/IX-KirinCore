# Changelog

## Unreleased pre-publication research: upper-root and hardware-feasibility challenge (v1.0.0 unchanged)

- Tested both Bosch–Hale upper mathematical thermal equilibria with finite temperature perturbations and 20-second 0D time evolution.
- Implemented a separate no-refueling/no-ash-exhaust D–T + helium-4 model over the full Bosch–Hale authority window, with independent RK4 cross-integration, charge/neutron-inclusive nucleon inventory and integrated thermal-energy closure.
- Demonstrated that favorable fixed-fuel upper roots cool substantially with a finite sealed fuel inventory, without claiming universal impossibility of refueled or actively stabilized plasmas.
- Added direct coil/current-limit and β-dependent magnetic-pressure comparisons, independently checked against finite-filament Biot–Savart integration, and rejected the original example coil set as the source of a manufactured Solov’ev toroidal equilibrium.
- Implemented correctly dimensional ISS04 sensitivity as an empirical *comparison* rather than a Kirin confinement prediction; all five physical fusion gates remain unverified.
- Added 20-case parameter survey, reproducible JSON, simulation figure, numerical negative controls, public documentation and CLI command `operating-point-audit`.
- Reorganized README around executed capabilities, measurable findings, reproducible commands and a concise evidence boundary instead of repeated disclaimers.

## v1.0.0 — 2026-12-11

Initial unified publication of original numerical research code with Apache-2.0 licensing.

**Pre-publication research checkpoint (same v1.0.0, December 11, 2026):** Added a separately derived time-dependent 0D D–T self-heating falsification model, heater-cutoff and transport/alpha-retention sensitivity checks, a bounded 1–50 keV authority stop, new negative-control tests, a 16-case reproducible sensitivity record, and research documentation. No physical gate was promoted.

- Added finite circular coil fields, rotating transverse field, bounded coil optimization and 19-layout magnetic geometry screen.
- Added an axisymmetric fixed-boundary Grad–Shafranov verification solver and independent vector-potential field integration.
- Added independently verified conservative 1D ideal-MHD time evolution for magnetic and acoustic disturbances.
- Added passive mutual-induction circuit energy checks and copper DC-loss accounting.
- Added conditional D–T reaction/energy screens with transparent transport assumptions and the five physical gates.
- Added strict measurement-evidence intake and hypothesis-disagreement experiment selection.
- Added independent analytical tests, synthetic negative controls, cross-platform CI, a technology-class inventory, documented limitations and reproducible outputs.

**Not claimed:** self-consistent 3D fusion plasma, actual ignition, real experiment or net facility energy.

### Further pre-publication physics challenge (version retained v1.0.0)
- Added bounded zero-auxiliary thermal fixed-point and local feedback testing.
- Added 20-case confinement/alpha-deposition assumption grid.
- Added closed-box D–T fuel depletion and retained helium ash model with conservation tests.
- Added numerical campaign negative controls and CLI tools; no physical fusion claims.
- Added an alternative reaction-rate interpolation sensitivity control and a same-heating/different-assumptions identifiability test.
- Corrected nuclear-inventory bookkeeping to include emitted neutrons and verified integrated source-to-thermal-energy conservation.

### Pre-publication integrated evidence-and-integrity investigation (same v1.0.0)
- Reimplemented conservative offline structural/cooling/vacuum integrity monitoring with independent acquisition groups, bounded uncertainty and mandatory no-actuation scope.
- Added independent, deterministic six-fault synthetic challenge and source-data/replay digest checks.
- Added exact conditional Poisson candidate-neutron count screening with a multiple-testing correction, explicitly refusing to certify fusion.
- Added local sensitivity-rank tests separating one-observation degeneracy from two-temperature model distinguishability, without claiming actual measurements.
- Added a mandatory-input conditional facility electricity ledger that accounts for declared electrical subsystems and explicitly flags missing fuel-cycle qualification.
- Added an energy-conserving nonrelativistic Boris single-particle orbit test, analytical gyro controls, and nine-coil axial escape negative control.
- Added separate 2026 primary-source research review, new CLI subcommands, adversarial tests and updated numerical acceptance checks.
- No physical fusion gate was promoted; no runtime control, hardware procedure, or reactor safety certification was added.

## Pre-publication research checkpoint (release remains 1.0.0)

- Added an explicitly manufactured, divergence-free toroidal field reference, analytic rotational-transform comparison, independent flux-surface tracing, numerical curl and an unbalanced-force negative control. No plasma equilibrium or coil feasibility is inferred.
- Added fail-closed offline coil feedback on synthetic vacuum fields with two acquisition groups, hard current/step bounds, separate frozen-audit locations and four injected fault classes.
- Expanded numerical acceptance campaign, unit tests and reproducible synthetic figures. The five physical fusion gates remain failed/unverified.
- Kept original independently authored code, Bryce Lovell attribution and Apache License 2.0. No third-party donor source incorporated.

### Unreleased research additions within v1.0.0 (model-credibility cross-check)

- Independently implemented Bosch-Hale D-T reactivity (Table VII, 0.2–100 keV) alongside, not silently replacing, archived NRL-derived numerical baselines.
- Demonstrated lower and upper *conditional 0D* thermal roots, including an explicitly normalized power-degraded confinement sensitivity.
- Added exact Solov'ev-type axisymmetric force-balanced mathematical reference and analytic falsification of the older manufactured toroidal equilibrium.
- Added numerical checks and strict negative physical-evidence gates. Version remains v1.0.0.
