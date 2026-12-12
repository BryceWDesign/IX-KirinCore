# Independent scientific references · checked December 11, 2026

1. NRL Plasma Formulary, 2023 edition. D–T reaction reactivities and optically thin bremsstrahlung tables. https://www.nrl.navy.mil/Our-Work/Areas-of-Research/Plasma-Physics/NRL-Plasma-Formulary/ . The project uses six printed table entries; it does not reproduce a complete reaction solver or claim sub-percent accuracy between all entries.
2. ITER, Diagnostics. Magnetic, temperature, density and radiation measurement families. https://www.iter.org/machine/supporting-systems/diagnostics
3. LLNL/NIF, *Achieving Fusion Ignition* and FY2025 report. April 7, 2025: 8.6 MJ fusion yield from 2.08 MJ laser energy delivered to target, not positive facility net electricity. https://lmf.llnl.gov/science/achieving-fusion-ignition ; https://annual.llnl.gov/fy-2025/national-ignition-facility-2025
4. Max Planck IPP, Wendelstein 7-X 2025 high-triple-product long-pulse experiment. Demonstrated plasma confinement research, not D–T net electricity. https://www.ipp.mpg.de/5532945/w7x
5. *Generation of field-reversed configurations via neutral beam injection*, Nature Communications (2025). Field-reversal demonstration, not a Kirin ignition result. https://www.nature.com/articles/s41467-025-58849-5
6. *Revealing coupled formation and acceleration process of field reversed configuration plasmoid ...*, Aerospace Science and Technology (2026). RMF field reversal can coexist with greater wall losses; implementation-specific physics. https://www.sciencedirect.com/science/article/pii/S1270963826012460
7. US DOE, final Fusion Science and Technology Roadmap (June 9, 2026). Structural materials, plasma-facing materials, confinement, fuel cycle, blankets and plant engineering. https://www.energy.gov/articles/energy-department-releases-finalized-fusion-science-and-technology-roadmap-accelerate
8. MIT/CFS, 20 T REBCO high-field magnet test and research program. Validates a technology class, not applicability to any arbitrary geometry. https://news.mit.edu/2024/tests-show-high-temperature-superconducting-magnets-fusion-ready-0304
9. MIT et al., REBCO magnet test findings and quench risks, cited at the same official MIT source.
10. PlasmaPy: https://docs.plasmapy.org/en/stable/ . Independent fusion formulas and diagnostic conventions, not copied implementation.
11. FreeGSNKE: https://docs.freegsnke.com/ . Independent high-fidelity free-boundary Grad–Shafranov reference, not bundled or claimed compatible with this annular verification solver.
12. Apache Software Foundation, Apache License Version 2.0: https://www.apache.org/licenses/LICENSE-2.0.html

Sources are used to choose verification targets and to understand open physics, not to manufacture device-specific measurements. Any third-party library introduced later requires its own dependency and license check.

## Burn-stability and helium-ash source material
- ITER education, *Ignition and Burn Criteria*, includes helium-ash, bremsstrahlung and energy-balance terms: https://www.iter.org/sites/default/files/education/Naujoks.pdf
- National Academies, *Bringing Fusion to the U.S. Grid* (2021), Chapter 3, fueling and ash requirements: https://www.nationalacademies.org/read/25991/chapter/5
- *Energetic particle physics: on the path to tokamak burning plasma operation*, Nuclear Fusion (2025), on alpha heating and ash dilution: https://iopscience.iop.org/article/10.1088/1741-4326/adb763
- *Integrated 3D fully kinetic simulation of FRC formation with embedded coils*, accepted 2026, noting fluid limitations and coil/plasma feedback: https://doi.org/10.1063/5.0347913
