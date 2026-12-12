# Single-flagship research program · five physical gates

This is an evidence-first plan. Milestone completion is determined by independent tests, not a version number or a pleasing visualization. The release remains v1.0.0 until the author approves a change.

| Gate | Current state | Necessary next evidence | Reject or revise if… |
|---|---|---|---|
| Finite-length topology / stability | Fixed-boundary axisymmetric mathematics and non-reacting vacuum coil fields | Converged 3D resistive/Hall-MHD or kinetic solution; perturbation growth spectra, end losses, topology diagnostics; independently reproduced reference case | Closed contours depend on numerical grid, end loss is unbounded, or unstable modes disrupt confinement |
| Plasma ↔ coils | Passive mutual-induction surrogate only | Two-way electromagnetic and plasma dynamics with coupled circuit energy closure, measured inductance, plasma shape and current changes | Solution breaks conservation, ignores feedback on field geometry or assumes prescribed current drive |
| Temperature, density, `tau_E` | Uniform 0D algebra and declared finite-loss parameters | Time-dependent profiles from qualified models and independently calibrated diagnostics; uncertainties and transport sensitivity | Fitting conditions requires unsupported transport coefficients or assumed alpha capture |
| Whole-facility energy | Partial copper/current and illustrative neutron conversion ledger | Resistive/AC/cryogenic/power-supply losses, plasma-facing components, neutron transport and tritium-breeding model, heat extraction, life-cycle accounting | Input electrical and thermal requirements dominate credible output or required materials cannot be qualified |
| Real fusion proof | No measurements | Independent calibrated nuclear signatures, on/off controls, instrument calibration records and raw datasets, third-party review | Evidence is synthetic, background-only, lacking provenance, or non-specific to nuclear fusion |

## Research priority: challenge the confinement architecture

1. Falsify the presently tested nine-ring layout against matched two/three-ring controls at equal field targets, bounded current, thermal budget and independent withheld points. **Do not equate low vacuum-field residual with fusion confinement.**
2. Select a clearly defined physical topology (e.g. FRC vs stellarator), not an impossible mixture of contradictory assumptions. Use independent established-equilibrium and transport codes for cross-checks; no third-party solver source is bundled here.
3. Model finite ends and unstable 3D modes, including tilt, interchange, reconnection, pressure anisotropy and beam/particle kinetic effects as required.
4. Measure plasma-coupled response rather than extrapolate pure-vacuum rotating fields. Evaluate how strong drive increases wall losses, not only magnetic reversal.
5. Institute a locked benchmark suite in which the design cannot select favorable evaluation points after optimization, and quantify model-disagreement measurement value.

## Inventive research is welcome, but hypotheses must compete

Possible new hypotheses: intentionally nonuniform end-correction profiles, independently measured trim coils, mixed slow-background and fast-correction coil layers, field-line shape objectives robust to misalignment, and feedback policies that explicitly trade off current, AC losses and confinement. These are **candidate experiments**, not validated physical mechanisms or build drawings. Promote only when a matched baseline and independent audit support the improvement.

## Experimental responsibility

High fields, stored electromagnetic energy, cryogenics, plasma, high voltage and fusion reaction products introduce serious hazards and regulation. No hardware should be energized based on this package. Qualified institutional review, safe operating procedures, shielding/dose controls and independently validated engineering are prerequisites to any experiment.


## Unresolved physics after topology and offline control tests

The new toroidal reference proves **only** that a divergence-free field with rotational transform can be written and checked numerically. It does not provide pressure-balanced force equilibrium, independently derived plasma currents, or a coil/winding design. The current-bounded feedback model proves **only** that synthetic vacuum-field errors can be corrected on disjoint positions; it also exhibits correlated-sensor failure modes. The decisive physical questions therefore remain unchanged: obtain a physically realizable equilibrium, evaluate 3D mode and transport stability, measure actual thermodynamic confinement time and nuclear products, and account for reactor-scale energy losses. Solving an inverse magnetic field fit is necessary for some design paths, never sufficient for fusion.

A credible future external-solver comparison must supply (a) solver version and frozen input; (b) independent magnetic/probe and equilibrium measurements; (c) current and winding constraints; (d) force and pressure residuals; (e) stability and edge/end-loss observables; (f) numerical convergence; (g) independent diagnostics and uncertainty. Missing results must remain **NOT_DEMONSTRATED**, not be filled with synthetic success flags.
