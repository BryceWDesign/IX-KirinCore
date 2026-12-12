# Structural assurance, diagnostic independence and nuclear evidence

**Scope:** offline research software. **Not a safety interlock, not a certified diagnostic, and not authority to energize a device.** Every supplied limit and calibration reference is an input assertion until supported by real independent laboratory evidence. None of the included examples is a measured experiment.

## Four deliberately separate claims

1. **Numerical correctness:** mathematical checks against independently known expressions, convergence and negative controls.
2. **Recorded-data consistency:** a supplied frame lies inside declared engineering intervals and has distinct claimed acquisition groups, complete timestamps, declared units, stated uncertainty and calibration identifiers. Input metadata is not proof the claimed instruments exist or have been qualified.
3. **Statistical candidate excess:** multiple claimed independent on/off counting channels exhibit an excess relative to an equal-background-rate null, using an exact conditional binomial test with a Bonferroni screen. A statistically significant counting excess does not identify neutrons or fusion.
4. **Experimentally verified fusion:** requires qualified measurement chain, neutron energy spectrum/time origin, independent backgrounds, corroborating plasma parameters, provenance, external review and appropriately controlled experiments. The software never awards this label.

## How to reproduce

```bash
python -m pip install -e '.[test]'
python -m kirincore integrity-check examples/synthetic-integrity-frame.json examples/synthetic-integrity-policy.json --replay-output results/local-integrity-replay.json
python -m kirincore integrity-faults examples/synthetic-integrity-frame.json examples/synthetic-integrity-policy.json
python -m kirincore candidate-neutrons examples/synthetic-neutron-candidates.json
python -m kirincore observability-check --temperature-kev 10 20
python -m kirincore facility-screen examples/synthetic-facility-assumptions.json
python -m kirincore campaign
```

The reference policy values are invented solely to exercise the offline interval logic. **Do not use them as actual coil, pressure, cooling, vessel, or radiation safety limits.**

## Engineering monitoring roles

- **Structural monitoring:** strain/vibration and crack/leak surveillance for a vessel and mounts. This protects mechanical infrastructure; it is not magnetic plasma confinement.
- **Thermal monitoring:** coil, vessel, and coolant temperatures; non-compliant readings and uncertainty intervals crossing configured limits cause a review-required output.
- **Vacuum surveillance:** pressure trends and fault diagnosis under instrument-specific calibrations.
- **Redundant acquisition:** separately declared acquisition groups are required. Two sensor identifiers sharing a common acquisition system cannot count as two independent groups.
- **Fault challenge:** six deliberately injected faults (overrange, threshold uncertainty, shared acquisition, stale reading, unhealthy sensor, missing required channel) must be recognized. Passing is a software rule check, not a quantitative false-negative rate or a reactor qualification result.
- **Integrity and replay:** a canonical SHA-256 digest detects changes relative to an externally trusted digest; computing a new hash does not authenticate the source or establish experimental provenance.

## Nuclear counting: exact test is not nuclear identification

For independent background and candidate-signal counting windows with exposures \(t_0,t_1\) and counts \(b,s\), under equal underlying background rate and conditional on \(n=s+b\), the null distribution is

\[
 S \mid S+B=n \sim \mathrm{Binomial}(n,\;t_1/(t_0+t_1)).
\]

`count_channel` evaluates the **one-sided exact** tail. Multi-channel screening applies a per-channel threshold of familywise_alpha/number_of_channels and requires at least two distinct acquisition groups. This assumes valid Poisson counting, independence, equal background rate, no changing environment, and properly characterized detectors. It does not correct for dead time, scattering, neutron efficiency, cosmic backgrounds, gamma misidentification, or correlated noise. A positive candidate-count screen **never** sets the nuclear-fusion physical gate to passed.

For actual verification, the existing measurement-evidence intake additionally asks for independently acquired raw neutron-spectrum and background files, calibration, plasma temperature/density, timing, device configuration, and external review. Even a complete checksum manifest is only an intake gate: external specialists must verify the physics.

## Diagnostic environment and 2026 materials research

Engineering sensors that work on a bench may fail near a fusion plasma due to thermal exposure, EM interference, gamma/neutron irradiation and activation. Fusion-relevant fiber-optic structure monitoring was selected for ITER in June 2026, illustrating an **instrument qualification route**, not qualification of this project's synthetic sensor channels. The physical requirements for coils, first wall, cooling, structural fatigue, neutronics, and materials compatibility remain a separate engineering review.

- ITER-compatible radiation-resistant monitoring fibers: https://www.exail.com/index.php/news/exail-selected-to-equip-iter-fusion-reactor-with-diagnostic-fibers
- 2026 published neutron irradiation study on magnetic sensor technologies: https://iopscience.iop.org/article/10.1088/1361-6587/ae87cb
- Fusion diagnostic cross-validation at established ignition experiments: https://iopscience.iop.org/article/10.1088/1741-4326/ad703b

## Hard acceptance boundary

All new functions return `device_operation_authorized=false`, `physical_qualification=false`, or equivalent values. They provide **no interlock dispatch, no fuel handling, no high-voltage controller, and no energization procedure**. Independent hardware safety engineering remains mandatory for any experiment.
