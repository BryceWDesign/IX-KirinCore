# Evidence and claims register

| Claim | Evidence type | What is legitimately established | What is not established |
|---|---|---|---|
| Loop magnetic field | Analytical comparison to circular-loop on-axis formula | Numerical filament quadrature correctness for sampled points | Finite-winding engineering performance |
| Rotating field | Prescribed two-phase currents applied to physical vacuum coil geometry | Calculated rotating B at the center of the paired coils | Current drive or field penetration in plasma |
| Coil layout search | Constrained least squares, distinct training, validation/selection and frozen audit points, DC cost | Performance for the stated *vacuum-field target* and assumptions | Confinement topology, stability, electrical system adequacy |
| Flux equilibrium mathematics | Analytical Solov'ev manufactured reference and second-order refinement | Correctness of a restricted axisymmetric GS discretization | Free-boundary FRC equilibrium or kinetic stability |
| Finite-coil boundary | Independently integrated vector potential | Consistency of axisymmetric vacuum flux with the finite-coil field in the sampled region | Self-consistent coil/plasma interaction |
| Reduced ideal MHD | Linear wave analytic comparison and periodic integral conservation | Numerically consistent 1D ideal-fluid evolution | Finite-length 3D confinement, nuclear fusion or plasma-coil feedback |
| Passive electrical dynamics | Exact discrete energy ledger and zero-source negative control | Lumped RL surrogate solves its stated equations | Full MHD/two-way plasma/circuit solver |
| D–T reactivity | Published NRL tabulation, unit and reaction-energy tests | Correct interpolation and 0D energy accounting in tested range | Achieved plasma temperature, density, tau or actual fusion event |
| Energy balance | Explicit prescribed loss coefficients and electrical loads | Sensitivity and algebraic bounds | Device gain, reactor Q, net electricity |
| Physical evidence | Checksum/provenance protocol and missing-evidence negative control | Intake detects missing or corrupted files | Demonstration that any fusion has occurred |

| Structural, cooling and vacuum monitoring | Declared synthetic measurements, uncertainty intervals, stale/fault and independent-group controls | Offline software screens and deterministic six-fault injection checks | Qualified sensors, reliable interlocks, radiation survivability, real-vessel protection |
| Candidate nuclear statistics | Exact on/off conditional binomial tests with multiplicity screening | Mathematical rejection of an equal-count-rate null for synthetically supplied counts | Neutron spectroscopy, nuclear origin, independent physical evidence |
| Model parameter distinguishability | Local sensitivity rank for tau_E and alpha deposition | One assumed power sample is insufficient for two unknowns; two model temperatures can be full rank | Measured transport, alpha retention, predictive plasma kinetics |
| Facility electrical screen | Explicit six electrical loads and separate fusion product capture/conversion | Scenario arithmetic, including negative wall-plug margin with illustrative inputs | Real system design, total cost or qualified net electricity |
| Vacuum-particle orbit | Analytic uniform-B orbit, no-B ballistic motion, and axial escape in the prescribed nine-coil field | Numerical single deuteron trajectory exits the tested finite geometry | Collective confinement, FRC formation, measured tau_E, fusion |

**Scientific software checks passing does not change a physical acceptance gate.**

| Manufactured toroidal magnetic topology | Explicit divergence-free flux function, independent rotational-transform quadrature and field-line integration, Cartesian curl and analytic force comparison | Correctness of the manufactured mathematical field, plus an unbalanced Lorentz-force counterexample | Kirin coil realizability, balanced plasma equilibrium, finite-length confinement or fusion |
| Offline magnetic-feedback falsification | Two synthetic independent sensor groups, current/step bounding, frozen spatial audit, sensor faults and shared-bias counterexample | A reproducible numerical correction under a stated ideal vacuum coil model and blocked faults | Real sensor independence, hardware control authority, plasma stabilization, energy confinement or ignition |
