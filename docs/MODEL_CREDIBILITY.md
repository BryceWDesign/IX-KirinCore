# Independent D–T reactivity and axisymmetric equilibrium cross-check

**Classification:** verified mathematical/numerical screening only. **No actual magnetic confinement, fusion event, or reactor ignition is demonstrated.**

## Source-of-truth distinction

The existing v1.0.0 plasma budget and burn solver use the NRL Plasma Formulary D–T table interpolated over 1–50 keV. They **do not** use Bosch–Hale even though earlier literature references discuss it. Their exact baselines remain available, so earlier figures can be reproduced without quietly changing the physical assumptions.

The new `model_credibility.py` independently evaluates the published **Bosch–Hale D–T Maxwellian reactivity** using Table VII coefficients (H.-S. Bosch and G. M. Hale, *Nuclear Fusion* 32 [1992], 611–631, DOI: 10.1088/0029-5515/32/4/i07). The fit is valid here only for 0.2–100 keV and refuses to extrapolate. The numerical coefficients were cross-checked against independently published UKAEA PROCESS, PlasmaPy, and Tokamak Neutron Source reference documentation; none of those implementation files was copied.

Formula, with T, theta, xi and m_r c² expressed consistently in keV:

```text
theta = T / [1 - T*(C2 + T*(C4 + T*C6)) / (1 + T*(C3 + T*(C5 + T*C7)))]
xi = (B_G**2 / (4*theta))**(1/3)
<sigma v> = C1*theta*sqrt(xi / (m_r*c**2 * T**3))*exp(-3*xi) * 1e-6 m^3/s
```

The 1e-6 factor converts cm³/s to m³/s. This is a **numerical cross-check against published reactivity physics**, not new reaction data. NRL knots differ from the smooth Bosch–Hale curve, often by more than 10% between knots. Fitting only six knots can change thermal-root positions.

## Two mathematical thermal roots, not one

The original 1–50 keV table produced one **lower, locally unstable** zero-heater root of about 9.60 keV for a 0D homogeneous 50/50 D–T mixture, assumed ion density 10²⁰ m⁻³, equal ion/electron temperatures, fixed 5 s energy confinement and 80% alpha deposition.

The new full-authority Bosch–Hale calculation at **the same assumed parameters** gives:

| Conditional 0D model | Lower balance | Upper balance |
|---|---:|---:|
| Fixed 5 s energy confinement | 9.30 keV; **locally unstable** | 94.55 keV; **locally stable** |
| Illustrative power-dependent energy confinement | 7.81 keV; **locally unstable** | 23.41 keV; **locally stable** |

Here, *locally stable* means only that d(net heating)/dT is negative for infinitesimal perturbations **under the modeled constraints**. It says nothing about actual confinement, kink/interchange modes, particle transport, alpha-orbit loss, material limits, active control, tritium handling, or stability against large disturbances.

### A caveat about the empirical power scaling

For a **sensitivity exercise only**, the second row uses:

```text
tau_E(T) = 5 seconds * [P_alpha,deposited(T) / P_alpha,deposited(10 keV)]**(-0.6)
```

The exponent is broadly analogous to the power-degradation trend in published tokamak/stellarator confinement correlations (e.g., ISS04 has P^-0.61), but the choice to normalize to *deposited alpha power at 10 keV* and the retention of a 5-second starting confinement time are **not predicted for Kirin**, and this is **not a valid direct application of ISS04**. True empirical correlations also require machine geometry, field, density, transform and appropriate heating power. The 23.41 keV root is therefore not a design target established by experiment.

In both rows, no physical fusion gate passes.

## Correctly interpreting the manufactured toroidal counterexample

The old `toroidal_reference.py` deliberately imposes

```text
psi = K[(R - R0)^2 + Z^2]/2, F = B0*R0 = constant.
Delta*psi = K(1 + R0/R).
```

It gives nested mathematical flux surfaces and finite rotational transform, but **does not satisfy a Grad–Shafranov force balance with a single p(psi)** and constant F. On the same constant-psi contour, the inferred pressure gradient p'(psi) varies with R. Thus the approximately 4,743 N/m³ unbalanced Lorentz force reported by the old numerical test is a built-in feature of this *manufactured field*, **not evidence that real Kirin coils were tested and failed plasma force balance**.

The new independent analytical **Solov'ev-type axisymmetric** reference uses

```text
psi(R,Z) = a*(R^2 - R0^2)^2 + b*R^2*Z^2
F(psi) = B0*R0
p'(psi) = -(8*a + 2*b)/mu0
Delta*psi = (8*a+2*b)*R^2.
```

Therefore `Delta*psi + mu0*R^2*p'(psi) + F*F'(psi) = 0` identically, and `J x B - grad p = 0` at the sampled points. The code tests these identities **using both analytic calculations and independent finite-difference derivatives**. For sufficiently small flux labels, constant-psi contours close in the R–Z poloidal plane.

**This is an idealized, axisymmetric tokamak-type mathematical equilibrium**, requiring an appropriate plasma-current/source configuration. It is **not a 3D stellarator or FRC equilibrium, not computed from Kirin's coil set, and not a stability or confinement-time prediction**. It does not solve the physical confinement/ignition problem.

## Next falsifiable steps

1. Replace prescribed plasma geometry and field with coil-constrained 3D equilibrium solutions, including explicit failure cases and cross-code convergence tests.
2. Validate computed temperature/density and transport profiles against held-out published W7-X diagnostics before evaluating new candidate coils.
3. Evaluate transport, alpha slowing-down/deposition, plasma-facing heat loads, fuel/ash particle balance and burn control with parameters derived from validated geometry, not chosen to produce positive heating.
4. Preserve independent measurements, uncertainties and negative outcomes; software agreement cannot satisfy the external nuclear-evidence gate.

## Literature and technical references

- Bosch & Hale (1992): https://doi.org/10.1088/0029-5515/32/4/i07
- PlasmaPy documentation, published fit and valid bounds: https://docs.plasmapy.org/en/latest/_modules/plasmapy/formulary/fusion.html
- UKAEA PROCESS, Bosch–Hale implementation and stellarator scaling: https://ukaea.github.io/PROCESS/fusion-devices/stellarator/
- UW Madison Grad–Shafranov derivation: https://magnetohydrodynamics.physics.wisc.edu/lecture10.html
- W7-X high-performance 2026 published overview: https://iopscience.iop.org/article/10.1088/1741-4326/ae5f32
- W7-X 2025 published turbulent heat transport benchmarks: https://iopscience.iop.org/article/10.1088/1361-6587/ade824
