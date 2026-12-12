# Verification procedure and acceptance boundaries

## Run

From the project root:

```sh
python -m pip install -e ".[test]"
python -m pytest -q
python -m pytest --cov=kirincore --cov-report=term-missing
python -m kirincore campaign --output results/local.json
python -m kirincore equilibrium-check
python -m kirincore mhd-check
```

Numerical regression names and tolerances are in `src/kirincore/campaign.py`. The canonical acceptance JSON shipped with this snapshot is `results/numerical-acceptance.json`.

## Independent code checks

- Analytical `B_z` for a single circular filament on its symmetry axis, across different offsets/segment counts.
- Numerical `div B` away from the singular conductor.
- Independent coil-vector-potential flux vs B-field derivative.
- Fixed-boundary flux PDE convergence against a closed-form polynomial solution, plus exact uniform-field solution.
- Original coil geometry vs withheld field points and a deliberately impossible target-current negative control.
- 1D conservative ideal-MHD acoustic wave convergence and periodic mass, momentum, energy and transverse-field conservation.
- Coupled passive circuit stored/source/dissipated energy closure and zero-source test.
- D–T tabular unit conversion, density scaling, alpha-neutron energy separation, no-fuel and no-deposition controls.
- Sensitivity to assumed end/radial losses, and rejection of loss-free unsupported assumptions.
- No-evidence gate fails and forged/synthetic-data records cannot turn into physical proof.
- Experimental selection proposes a measurement without using holdout outcomes; a false hypothesis is rejected by its holdout audit.

## Not yet verified

Third-party high-fidelity plasma-code agreement; 3D stability, finite-length end transport, reconnection, two-fluid/kinetic effects, coil quench, thermal-structural fatigue, real lab instrumentation, nuclear detection and reactor economics. The test suite makes no claim about these capabilities. Remote GitHub CI must run on publication.

## Reproducibility specifics

GitHub Actions runs on Windows and Linux using Python 3.11 and 3.13. Small floating-point differences across BLAS versions/platforms are expected; numerical tolerances, not byte-identity, are the appropriate software check. JSON is deterministic within a fixed platform and dependency version. Each release artifact includes SHA256SUMS for provenance; the ZIP checksum is reported separately outside the ZIP.


### Toroidal reference and offline feedback (pre-publication checkpoint)

Run `python -m kirincore topology-reference`, `python -m kirincore feedback-research` and `python scripts/generate_topology_feedback_figures.py`. The analytical transform test uses numerical quadrature as an independent comparator. The Lorentz-force cross-check independently derives the cylindrical curl expression. The feedback test fits only training sensors and evaluates the proposed correction on disjoint frozen points. Fault injections block proposals, not just lower a synthetic confidence score. These are mathematical and synthetic verification results only, not physical magnetic confinement.
