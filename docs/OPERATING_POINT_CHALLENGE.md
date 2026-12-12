# Operating-point challenge: a thermal root is not an attainable fusion device

**Version:** IX-KirinCore v1.0.0, research addendum. **Evidence:** executable numerical models, independent published equations, *not* experimental Kirin data.

## Hypotheses under test

The standalone Bosch–Hale reactivity model (1992, D–T Maxwellian fit, 0.2–100 keV) admits two *locally stable* high-temperature zeros of its 0D, no-auxiliary-heater net-power balance:

| Hypothetical 0D closure | Upper mathematical root | Root classification |
| --- | ---: | --- |
| 5 s confinement, 80% deposited alpha energy, constant n_D and n_T | 94.55 keV | Stable **only** against small T perturbations in this 0D closure |
| Same initial assumptions, with τ_E ∝ deposited-alpha-power^-0.6, normalized at 10 keV | 23.41 keV | Stable **only** in this invented scaling scenario |

The second row **does not implement ISS04**. The source of the power exponent and the *choice of the normalized power input* are distinct; the latter has no calibration. The retained alpha fraction, energy confinement time, equal temperatures, fixed homogeneity, reactor volume and impurity-free assumptions are imposed. None is predicted by Kirin's magnetic geometry. The power source is the deposited alpha fraction, not total heating power.

**Independent check of the critique's original numbers:** at 50 keV, the implemented fixed-τ Bosch–Hale model returns approximately **+4.52×10⁵ W/m³** net heating, agreeing with the previously quoted ~+4.6×10⁵ W/m³ to the stated precision. The six-point NRL interpolation can be 12–13% lower near 7, 15 and 30 keV, and about 21% lower at 3 keV; the error is temperature-dependent and is **not** a single 10% offset.

### Test 1: Finite thermal perturbations

The program integrates dT/dt = P_net(T) / [3 n_i × 1 keV in joules] for a 50/50, T_e=T_i D–T plasma while artificially maintaining fresh fuel. Starting 2% above or below either upper root returns toward the root over 20 s. **This independently supports the mathematical local stability claim, but only with the assumed inputs.**

### Test 2: Close the fuel inventory

The second integrator evolves T and the produced helium-4 number density simultaneously. D and T each decrease by the number of reactions; each reaction creates one helium-4 nucleus and one escaped neutron. Charge and nucleon bookkeeping include the neutron. Bremsstrahlung uses the evolving nuclear-charge-weighted ion inventory and remains a simplified optically thin, single-temperature expression.

**No fueling and no helium-ash exhaust are provided.** Under these different assumptions, 20 simulated seconds starting at the nominal upper root reach approximately **37.14 keV** (94.55 keV case) and **14.77 keV** (23.41 keV case). This defeats the claim that the mathematical upper root is a *sustained sealed-box burn*. It does **not** prove that external fueling, pumping or active feedback could never stabilize a real device. Such subsystems are not solved.

The code checks numerical convergence against different output sample counts, charge balance, nucleon inventory including neutrons, and integrated thermal-energy closure. An invalid reaction-temperature extrapolation is rejected rather than used as evidence. The model assumes deposited alpha heating instantaneously; it does not evolve fast-ion slowing, particle orbit escape, plasma current, turbulence, recycling or a tritium breeding blanket.

### Test 3: Compare with the actual existing coil example

The v1.0.0 `nine-coil-staggered` geometry consists of **nine single-turn, coaxial circular filaments** with 600 A as the defined example current bound. Its computed on-axis vacuum field, with all nine currents in the same positive direction at their bound, is **0.005134 T**. This is independently confirmed by numerical Biot–Savart integration rather than trusted from a single formula.

Using a uniform equal-ion/electron-temperature plasma, density 10²⁰ ions/m³ and an **assumed β = 0.5**, the basic magnetic-pressure magnitude screen gives:

| Assumed T | β-dependent magnitude proxy | Ratio to example nine-coil axis field |
| --- | ---: | ---: |
| 23.41 keV | 1.942 T | 378× |
| 94.55 keV | 3.903 T | 760× |

These are **necessary pressure/magnitude proxies, not sufficient confinement criteria and not universal minimum field requirements**. They apply to a selected β and idealized local pressure, and they do not determine topology, boundary current, stability, turbulence or actual coil feasibility. Linear extrapolations of current or quadratic copper heating are **not qualified design recommendations** because conductor size, quench, superconductors, coils, mechanical stresses, energy storage and cooling are absent.

### Test 4: The force-balanced reference is not from these coils

The original manufactured toroidal field was deliberately *not* a Grad–Shafranov equilibrium. A new exact Solov'ev-type mathematical equilibrium *does* satisfy ideal axisymmetric force balance, but the original nine coaxial circular coils make zero toroidal vacuum field component B_phi by symmetry. The Solov'ev reference demands a nonzero toroidal B_phi (1 T at its reference major radius). Numerically sampling the nine coils at that point verifies B_phi approximately zero. The *reference* cannot be credited as a demonstrated coil-produced equilibrium.

This does **not** rule out an independently designed toroidal/helical coil arrangement, or an FRC with an entirely different field topology; those require separate complete equilibrium and stability calculations.

### Test 5: Empirical confinement is not free

The empirical ISS04 stellarator comparison is implemented with **explicit dimensions** and no hidden fitted normalization:

```text
τ_E [s] = 0.134 f_ren a[m]^2.28 R[m]^0.64 P[MW]^-0.61
           n̄_e[10^19 m^-3]^0.54 B[T]^0.84 ι_(2/3)^0.41
```

For an **illustrative—not Kirin-calibrated—parameter set** (a=0.5 m, R=5.5 m, 7 MW, n̄_e=7×10¹⁹ m⁻³, B=2.5 T, ι_(2/3)=0.9 and f_ren=1), this yields **0.148 s**. Doubling heating power within the scaling gives **0.097 s**. This is a sensitivity example, **not a prediction for a particular W7-X discharge**. The Kirin coil example has no measured stellarator rotational transform, optimized surface, nor empirically calibrated renormalization. The 5-second input cannot be justified using this example.

**Important:** ISS04 is an empirical cross-device scaling with known caveats. Actual W7-X profiles and transport differ depending on experimental scenarios; direct predictions require frozen discharge data and validated transport models.

## Decision after these tests

- **Mathematical root existence / local stability:** confirmed for two precisely defined restricted 0D models.
- **Sealed-box sustained thermal balance:** rejected in the tested 20-second no-fueling/no-exhaust examples.
- **Existing bounded nine-coil candidate achieves the required example magnetic field:** rejected by a necessary-field-magnitude screen.
- **Existing coaxial coil set realizes the Solov'ev equilibrium:** rejected by its missing toroidal component.
- **Kirin stable confinement, alpha deposition, real fusion or ignition:** no proof. **All five physical gates remain open.**

## External validation still necessary

A definitive hardware viability assessment requires a candidate **physical** magnetic topology with finite coil dimensions, 3D free-boundary MHD equilibrium and stability, nonlinear/kinetic transport, alpha-orbit and ash/fueling calculations, structural and electrical engineering, and measurement against independent experimental plasma data. Current code does not run DESC, VMEC++, SIMSOPT, SFINCS, GX or OpenMC, and is **not an equivalent replacement** for these tools.

## Reproduction

```bash
python -m pip install -e '.[test]'
python -m kirincore model-credibility
python -m kirincore operating-point-audit
python scripts/generate_operating_point_report.py
python -m kirincore campaign
python -m pytest -q
```

Re-running the report regenerates `results/operating-point-challenge.json` and `figures/operating-point-challenge.png`. Negative results and acceptance flags are preserved in machine-readable outputs.

## Primary reference sources

- H.-S. Bosch & G. M. Hale, *Improved formulas for fusion cross-sections and thermal reactivities*, Nuclear Fusion 32 (1992) 611, DOI: https://doi.org/10.1088/0029-5515/32/4/i07
- UKAEA PROCESS fusion reactivities: https://ukaea.github.io/PROCESS/source/reference/process/models/physics/fusion_reactions/
- A. Yamada et al., ISS04 confinement scaling: see https://www.mdpi.com/2076-3417/12/6/2862 and https://indico.euro-fusion.org/event/1040/attachments/1254/2523/eurofusion_databases_stellarators_fuchert.pdf
- 2026 experimental W7-X profiles and confinement limitations: https://iopscience.iop.org/article/10.1088/1361-6587/ae5cd2
- DESC: https://desc-docs.readthedocs.io/en/stable/ and SIMSOPT: https://simsopt.readthedocs.io/latest/

All cited sources provide *physics context*, not experimental validation of this particular repository.
