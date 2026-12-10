# Gold Phase-Change Simulation

Molecular-dynamics demo of gold melting: a face-centred cubic (FCC)
crystal of gold atoms is heated from 300 K through its melting point.
Atoms interact through a Lennard-Jones pair potential, the equations of
motion are integrated with velocity-Verlet, and a simple
velocity-rescaling thermostat drives a linear temperature ramp. The
solid → liquid transition shows up as a drop in the crystalline fraction
and a rise in the potential energy.

## Status — rebuilt, not original

This is a **rebuilt portfolio version** of the gold phase-change
simulation from my WS-25 HPC Optimization Methods coursework (DIT,
grade 1.7). The coursework simulation itself was never committed to the
course repository — only its write-up and two screenshots survive
(`results/solid-phase.png` and `results/full-molten.png`, from the
original run). This implementation was written from scratch for this
portfolio. It is a simplified model, not a reproduction of the original
run.

## Model

- 4×4×4 FCC unit cells (256 atoms), lattice constant 4.08 Å, periodic
  boundaries. 8 atoms are removed at random: vacancies are the
  nucleation sites where melting starts — a defect-free crystal would
  superheat far above its melting point in a 40–120 ps run.
- Lennard-Jones: σ = 2.636 Å, ε = 0.064 eV, cutoff 3σ. The ε value was
  calibrated on this machine so the model's melting point lands near
  gold's experimental value (see below).
- Velocity-Verlet, timestep 2 fs, 60,000 steps (120 ps). Maxwell-Boltzmann
  starting velocities, fixed seed (42) — runs are reproducible.
- Observables printed every 100 steps: step, time, target and actual
  temperature, potential energy per atom, RMS displacement from the
  starting lattice sites, and the crystalline fraction (fraction of atoms
  still within 1.0 Å of their lattice site; ~1 in the solid, ~0 in the
  liquid).

## Build and run

```bash
cmake -S . -B build && cmake --build build
cd results && ../build/gold_phase_change > trajectory.csv
```

Or without CMake:

```bash
g++ -std=c++17 -O2 -o gold_phase_change src/gold_phase_change.cpp
./gold_phase_change > trajectory.csv
```

Takes about a minute on a single core. The program also writes three
snapshots to the working directory (`snapshot_start.xyz`,
`snapshot_melting.xyz`, `snapshot_end.xyz`), viewable in e.g. OVITO.

Options: `--epsilon EV` (default 0.064), `--t-end K` (default 1600),
`--steps N` (default 60000), `--vacancies N` (default 8),
`--seed N` (default 42).

## Results — measured with this rebuilt code, 10 Dec 2026

`results/trajectory.csv` is the output of the default run above:

- The crystalline fraction crosses 0.5 at **1337.8 K** — gold's
  experimental melting point is 1337.33 K. That match is by calibration
  (ε was tuned for it), not a prediction: this is a simplified
  Lennard-Jones model, and its melting point is a property of the chosen
  parameters.
- By 1600 K the crystal is fully molten (crystalline fraction 0.008,
  RMS displacement 5.4 Å).
- Potential energy per atom rises from about −0.43 eV in the solid to
  about −0.24 eV in the liquid.

## Honest limits

- Lennard-Jones is a crude pair potential for a metal; there is no
  electronic structure here and no real solidification run (the ramp
  only heats).
- The thermostat is simple velocity rescaling, not Nosé-Hoover.
- 248 atoms is a small system; the transition is broadened by the
  finite size and the fast (120 ps) heating ramp.
- The two screenshots in `results/` are from the original coursework
  run, not from this rebuild.
