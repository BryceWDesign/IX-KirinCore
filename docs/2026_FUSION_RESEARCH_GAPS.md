# Evidence-focused fusion feasibility program: 2026 research review

**Version:** IX-KirinCore v1.0.0 (pre-publication research update) · **Author:** Bryce Lovell

The project's objective remains to find and test a physically plausible route to hot-plasma fusion, not to decorate an unvalidated coil concept with favorable simulations. **No physical fusion reaction or confinement has been demonstrated by KirinCore.**

## 1. Why the current model is not a reactor prediction

The magnetostatics module calculates prescribed vacuum coil fields. The axisymmetric Grad–Shafranov solver verifies a manufactured equilibrium with preselected pressure/current profiles; it cannot establish what a real finite-length FRC will form. The conservative 1D ideal-MHD model lacks the 3D, kinetic, axial/end-loss and plasma–conductor effects necessary for credible FRC formation and stabilization prediction. The burn and facility calculators stipulate tau_E and alpha deposition rather than deriving them from confinement. The vacuum-line calculation has observed sampled trajectories exit its finite computational domain. These limitations cannot be repaired merely by increasing current, adding symbolic hardware layers, or repeating positive conditional cases.

## 2. Independent research that can falsify or improve the approach

**Experimentally validated hybrid kinetics.** A 2026 *Nuclear Fusion* paper compares WarpX hybrid particle-in-cell simulations against TAE C-2W results, explicitly using reconstructed experimental states and kinetic ions with fluid electrons. This is the right *validation methodology*: compare a model to an independently measured plasma state, then measure its prediction error. It is not evidence that the Kirin coils form an FRC. DOI: https://doi.org/10.1088/1741-4326/ae96c0

**3D self-consistent conductor/plasma simulation.** A 2026 article describes embedded conductor coils and a coupled circuit in a 3D fully kinetic FRC-formation calculation. That work shows why the present externally prescribed fields are insufficient. Reimplementing this rigorously requires multi-scale computation, resolved conductor geometry, circuit/plasma time integration, verification suites and substantial compute infrastructure, not simply extending a 1D solver. https://pubs.aip.org/aip/mre/article/12/1/017601/3406106/Integrated-3D-fully-kinetic-simulation-of-field

**Finite-length feedback and axial instability.** Experiments with FRCs show active feedback is needed to stabilize plasma position and shape. This supports research on observing and controlling the real plant, but does not validate Kirin's nine-layer geometry. https://iopscience.iop.org/article/10.1088/1741-4326/ae213e

**Confinement is an experimental problem, not a power-balance input.** The National Academies/DOE/ITER fusion engineering bodies distinguish plasma Q from engineering breakeven and require simultaneous validation of confinement, plasma material survivability, heating efficiency, diagnostics, fuel systems and neutronics. https://www.iter.org/faqs ; https://www.energy.gov/articles/energy-department-releases-finalized-fusion-science-and-technology-roadmap-accelerate

**Structure and diagnostic survivability.** Qualified sensors and a credible failure-response architecture matter for any eventual plasma device, but neither passive layered armor nor a fault-response simulation supplies magnetic confinement. https://www.exail.com/index.php/news/exail-selected-to-equip-iter-fusion-reactor-with-diagnostic-fibers

## 3. New independent computational tests (no measured data)

- **Failure-aware structural observation:** bounded intervals with explicit units and absolute uncertainty, independent acquisition groups, stale/unhealthy sensors, mandatory evidence class and replay digest.
- **Six deterministic synthetic faults:** each must be detected as coded. This is a software regression, not a 100% hardware fault-detection performance claim.
- **Single-sample identifiability failure:** a single net-power observation has rank one for two unknowns, tau_E and alpha deposition. It cannot identify both.
- **Multi-temperature rank challenge:** assumed observations at distinct temperatures produce a full-rank local Jacobian in the restricted 0D model. That **does not** establish measurable independent plasma parameters; it identifies what extra information might help discriminate hypotheses.
- **Closed electrical accounting:** a conditional D–T power scenario subtracts explicitly declared auxiliary, magnet, cryogenic, vacuum, heat-removal and diagnostics loads from possible captured-fusion electricity. An illustrative example remains net-negative and does not include the full fuel cycle or qualified blanket.
- **Exact counting statistics:** two synthetic independent count channels can reject an equal-rate Poisson background hypothesis under a multiple-test correction, while the physical nuclear-evidence gate stays failed.

## 4. Honest next milestones (research, not promises)

| Gate | Independent milestone | What still blocks promotion |
|---|---|---|
| Magnetic topology | Independent finite-length plasma equilibrium plus experimentally compared closed flux surfaces | Current test has only prescribed coils and manufactured equilibrium |
| Plasma–coil feedback | Model plasma currents, field feedback and power circuits self-consistently, validated against diagnostics | Current coupled circuit is a non-plasma surrogate |
| D–T operating conditions | Measure or predict \(T_i,T_e,n,\tau_E\), alpha energy deposition, stability and end losses | All favorable burn conditions are assumed |
| Net electricity | Audit full material, neutron, power, cooling, blanket and fuel cycle systems with uncertainty | Current plant screen is explicitly incomplete |
| Nuclear evidence | Calibrated independent neutron spectrum, controls and confirmatory thermal/plasma diagnostics | Software cannot verify authenticity or produce physical neutrons |

## 5. Research verdict

The most valuable near-term direction is not higher optimistic simulated gain. It is **prediction of confinement and losses from an externally validated kinetic/plasma model**, accompanied by independent diagnostic acquisition and a complete energy ledger. Until then the work is a reproducible computational research platform, not a working reactor and not evidence that fusion is near.

## 6. Single-particle test of the actual vacuum field

`kirincore orbit-check` uses an energy-preserving magnetic-only Boris pusher in the nine-coil vacuum field. Independent checks include a uniform-field analytic gyro-orbit, no-field ballistic motion, purely axial motion, and numerical kinetic-energy conservation. A deuteron started on-axis at 500 km/s exits the finite ±0.45 m axial domain in 0.90 μs for this prescribed field and test seed. This is a **one-orbit counterexample**, not a collective transport law, not a gyrokinetic or FRC plasma calculation, and not a universally applicable plasma confinement time. The result is stored in `results/single-deuteron-escape.json`.
