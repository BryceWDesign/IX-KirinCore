# Physics still required before any fusion-performance claim

**Research register (2026-12-11). Publication version: v1.0.0.** No hardware, no measured fusion and no validated reactor geometry are present. The purpose of this register is to keep unresolved questions falsifiable and prevent simulations of assumed conditions from being promoted to evidence of an achieved device.

## Primary scientific blockers

| Gate | Current implementation | What is absent | Meaningful independent validation |
|---|---|---|---|
| Magnetic topology / stability | Filament vacuum fields; bounded field-line exits; manufactured Grad–Shafranov case | Self-consistent closed-flux FRC, experimentally constrained pressure/current profiles, finite-length 3D instabilities, FLR effects | Reproduce published field reversal, separatrix, shape and dynamic mode measurements before testing new geometry |
| Plasma–coil interaction | Passive RL surrogate, 1D ideal MHD | Fully self-consistent current drive, kinetic penetration, electron-ion physics, wall currents, field coils and circuit, nonlinear plasma–circuit feedback | Compare field-map probes, circuit transients, separatrix and energy closure against external measurements |
| Hot–dense confinement | User-selected tau_E and alpha deposition, not predicted by topology | Predictive transport, ion/electron heat loss, scrape-off/end losses, alpha-orbit loss, impurity radiation and turbulent transport | Out-of-sample prediction of measured plasma profiles, transport coefficients and losses, with uncertainty |
| Complete plant and fuel cycle | Illustrative copper heating and simple alpha/neutron ledger | Qualified materials, shielding, heat extraction, cryogenic plant, tritium processing, availability and recirculating energy | Independent engineering design and instrumentation, validated heat/neutronics calculations |
| Nuclear fusion evidence | Measurement provenance and on/off counting-control template | Calibrated nuclear-specific diagnostics, contemporaneous backgrounds, physical run, independent review | Actual nuclear products and uncertainty-aware attribution; numerical power is not measured reaction |

### Literature that changes the modeling requirements

- **Measured FRC field reversal from neutral-beam injection (2025):** demonstrates that open-field initial states can be reorganized by plasma-generated current; a vacuum coil field calculation cannot substitute for plasma-driven topology. https://www.nature.com/articles/s41467-025-58849-5
- **Energetic-ion suppression of tilt instability (2025):** finite-Larmor-radius and energetic-particle physics can invalidate simple fluid instability conclusions. https://doi.org/10.1063/5.0277175
- **Active magnetic feedback control of FRC shape (2026):** actual actuators and plasma measurements are required for validation. https://iopscience.iop.org/article/10.1088/1741-4326/ae213e
- **Experimentally validated hybrid-PIC FRC modeling (2026):** relevant precedent for benchmarking kinetic simulations against real plasma experiments. https://iopscience.iop.org/article/10.1088/1741-4326/ae96c0
- **Integrated 3D kinetic FRC with embedded coils (online October 2026):** explicitly includes coil/plasma/circuit feedback; non-axisymmetric mode physics is unavailable in 1D or axisymmetric fluid Kirin models. https://doi.org/10.1063/5.0347913
- **Helium ash and fueling:** fuels must be replenished and ash exhausted to sustain physical operation; net temperature growth with fixed density is not proof of stationary burn. https://www.nationalacademies.org/read/25991/chapter/5
- **DOE Fusion S&T Roadmap (June 2026):** plasma-facing components, materials, integrated modeling, fuel cycle and hardware qualification are separate technology gates. https://www.energy.gov/articles/energy-department-releases-finalized-fusion-science-and-technology-roadmap-accelerate

## Specific research hypotheses that can fail

1. **Topology:** test whether a plasma-generated current, not just an applied vacuum field, creates independently reconstructed closed core flux. Reject candidates if open-field SOL end loss dominates or current drive is physically inconsistent.
2. **Kinetic effects:** compare fluid and hybrid-kinetic results under matched initial states. If finite-Larmor-radius or energetic-particle behavior changes the stability outcome, do not generalize the fluid result.
3. **Heating:** test whether the no-auxiliary power balance has a stable fixed point under parameter perturbation. Current original 0D research finds a **locally unstable** balance at approximately 9.60 keV under the specified default assumptions. This is a bounded thermal finding, not a plasma-instability prediction.
4. **Fuel and ash:** enforce D/T atom consumption and helium charge neutrality and emitted-neutron nucleon accounting. Without replenishment or ash exhaust, the modeled reference temperature is lower than in the fixed-fuel version. This remains an idealized homogeneous closed box.
5. **Experiment:** require independently measured values for quantities previously supplied as inputs, including alpha energy retention and tau_E. Refuse to declare ignition based on fitted or synthetic evidence.

## Non-goals / prohibited inference

- A convergent numerical solve is **not** validation of an experimental plasma.
- A transient Q value above 1 is **not** proof of ignition, self-sustained burn, or net electricity.
- A closed core flux surface is **not** proof of confinement time, loss suppression, thermal stability, or a reaction event.
- Published experiments do **not** validate a distinct, unbuilt apparatus. Hardware validation and qualified safety review are prerequisites for any physical testing.

The model cannot exhaust all of fusion science, and this register intentionally labels the unsolved parts rather than inventing values for them.


### New distinction from topology/control research

The manufactured toroidal reference has nested flux surfaces, but the calculated `J × B` without an accompanying pressure gradient is nonzero. It therefore does **not** solve equilibrium. The simulated current-correction controller reduces a prescribed vacuum-field residual but has no validated plasma response, radiation-qualified sensors or physical authorization. Neither result satisfies a fusion acceptance gate. See `docs/TOPOLOGY_AND_FEEDBACK.md`.
