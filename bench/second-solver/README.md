# Independent checks on page grids

Run from the repository root with `bash bench/second-solver/run.sh`. It needs Node, Python 3,
NumPy, SciPy, and mpmath. The command runs the README, `llms.txt`, and documentation templates on
their stated grids, solves the reference problems, writes [results.json](results.json), and prints
the table. An optional path sets the JSON destination. Use `bash bench/second-solver/run.sh --table`
to regenerate the table from the saved JSON alone. To run each step under a memory cap,
set `DRIFTLET_SLOT` to a wrapper command.

The JavaScript driver imports the public device and kit entry points and captures `r.warnings` and
`statusLine(r)` after each result. Python takes the material constants and drives. It independently
solves Poisson and drift–diffusion by collocation, uses exact electroneutral flux integrals or
diffusion modes where available, and integrates the plate, particle, and membrane equations.
The exception is a small set of labeled reduced-model or ledger checks. They bound or explain
the measurements and are marked `matched: false`. No Python reference uses driftlet's mesh
operator or a driftlet solution as a starting guess.

The saved results are from `07256fb9`. Each JSON row carries the values, units, reference
method, warning records, and the full status text. The relative difference has the sign of
driftlet minus Python. A quiet row means `statusLine` returned an empty string.

| Device and reading | Python | driftlet | Difference | Page status |
|---|---:|---:|---:|---|
| Donnan membrane, dilute-face Na⁺ (1 V) | 2.9710801e-07 mol/m³ | 5.4138703e-05 mol/m³ | +1.81e+04% | quiet |
| Blocking plates, charge relaxation, right current (100 µV at 1000 ns, 55 nodes) | 0.042934566 A/m² | 0.067787975 A/m² | +57.9% | grid.debye |
| Electrolyte near Sand depletion, depleted-end Li⁺ (300 A/m², 100 µm, 9.7 s) | 3.8003109 mol/m³ | 4.846657 mol/m³ | +27.5% | grid.salt-end |
| Blocking plates, equilibrium, right charge (0.2 V, 1 mm) | 0.01575709 C/m² | 0.019988907 C/m² | +26.9% | grid.error |
| Battery electrolyte, held current, terminal voltage (154 A/m², 100 µm, steady) | 344.69552 mV | 331.90765 mV | -3.71% | grid.error |
| Battery electrolyte, near Sand depletion, terminal voltage (300 A/m², 100 µm, 9.7 s) | 360.15471 mV | 347.63319 mV | -3.48% | grid.salt-end |
| Squid axon, coarse template grid, pulse speed (36 nodes) | 18.725127 m/s | 18.240093 m/s | -2.59% | quiet |
| Trapped hole diode, left current (10 V, equilibrated traps) | 20944.887 A/m² | 21069.508 A/m² | +0.595% | quiet |
| Electrochromic film, site filling (5 s) | 0.13754644 fraction | 0.13801764 fraction | +0.343% | quiet |
| MOS in inversion, series capacitance (2 V, 1000 Hz) | 0.0033555431 F/m² | 0.0033562936 F/m² | +0.0224% | statistics.degenerate |
| Solar junction, open-circuit terminal voltage (1 sun, 20 µm at open circuit) | 0.51816408 V | 0.51816541 V | +0.000256% | quiet |
| Cell membrane with pump, resting potential (1.4e-07 mol/(m²·s) pump) | -73.383202 mV | -73.383202 mV | +2.56e-12% | quiet |

The depleted-ion comparisons use a local concentration. The MOS warning concerns using
Boltzmann statistics in inversion. The separate Fermi–Dirac pressure integral shifts the
2 V surface potential by 6.75 mV and the capacitance by about 0.68%. The LED reference is the uniform ABC limit. The illuminated electrode
also has a low-injection limit when the full BVP does not converge. The voltammogram omits
migration, the GHK pulse uses a lumped cell, and corrosion checks the current ledger only.
