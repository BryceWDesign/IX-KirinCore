# Thermal burn stability and closed-box fuel/ash falsification

**Research software, not physical fusion. No hardware measurements and no validated confinement. Version remains v1.0.0.**

## 1. Restrained question

The previous temperature evolution could rise after auxiliary power was switched off. Is the modeled self-heating a **locally stable operating equilibrium**, or merely a temporary positive heating balance under fixed assumptions?

We compute P_net(T)=f_alpha P_alpha(T)-P_brem(T)-U(T)/tau_E using the already published-data-bounded (1–50 keV) D–T rates. With the heater off and prescribed density, alpha deposition, and confinement, solve P_net(T*)=0. Local thermal feedback uses the sign of dP_net/dT at T*. **Negative = locally restoring; positive = locally destabilizing** in this scalar model. A thermal root is not 3D MHD stability, nor device stability.

Run: `python -m kirincore burn-stability --tau 5 --alpha-fraction 0.8`

For n=10^20 ions/m³, Te=Ti and equal D/T fraction, the default model finds one root near 9.60 keV with **positive** slope (locally unstable). The numerical benchmark perturbs the initial temperature and confirms opposite subsequent tendencies. A second, shape-preserving PCHIP interpolation of the SAME six NRL rates gives a nearby root (~9.44 keV), again with positive feedback. This is interpolation sensitivity, **not independent nuclear measurements**. A 20-case assumption grid reports both heating and cooling rather than generalizing one favorable case.

### Non-identifiability: one impressive observation does not identify the cause

At 10 keV and the default fixed density, the **same net volumetric heating** can be produced in the model by **(tau_E=5 s, alpha deposition=0.80)** and **(tau_E=10 s, alpha deposition≈0.4883)**. Both are allowable but unmeasured input combinations. A single net-power snapshot cannot establish either confinement or alpha deposition uniquely; additional independent observables are necessary. These alternatives need **not** predict identical full trajectories.

## 2. Fuel and helium ash

The earlier model fixed the deuterium and tritium densities. In a sealed, homogeneous closed-box model without fueling or ash exhaust, D+T→He-4+n decreases both fuel species by each reaction and increases helium by one. This correction changes fuel rates and free–free emission.

The new module evolves fuel burn-up alongside temperature, maintains charge neutrality and nucleon inventory **including the emitted neutron**, and checks the integral of net source power against the thermal-energy inventory change, and includes effective-charge bremsstrahlung (Z_D=1, Z_T=1, Z_He=2). Each reaction converts **two thermal fuel ions to one thermal helium ion**, so the total thermal particle count and heat capacity are adjusted. Electrons remain charge neutral. Alpha deposition remains **assumed** rather than computed from slowing-down physics.

Run: `python -m kirincore fuel-challenge --tau 5 --alpha-fraction 0.8 --duration 5`

In the default five-second case, fixed-fuel predicts ~12.56 keV; with no replenishment and retained helium, the new idealized box predicts ~11.95 keV. These two simplified closures provide *sensitivity evidence*, not experimental fusion.

## 3. Missing physics / fail-closed interpretation

This model omits 3D plasma geometry, kinetic alpha slowing and escape, ion-electron temperature differences, fueling, exhaust, impurities, recombination, edge plasma/neutral losses, transport coefficients derived from actual fields, magnetic instabilities, vessel/wall physics, and realistic reactor power conversion. The NRL reactivity table is only used within its 1–50 keV range. A temperature increase does **not** satisfy any physical fusion gate.

## 4. Independent sources

- ITER: https://www.iter.org/sites/default/files/education/Naujoks.pdf
- National Academies: https://www.nationalacademies.org/read/25991/chapter/5
- Nuclear Fusion 2025: https://iopscience.iop.org/article/10.1088/1741-4326/adb763

All code and numerical results here are original and do not copy published source implementations.
