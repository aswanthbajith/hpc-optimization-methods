# MPI Game of Life — Strong-Scaling Study

Conway's Game of Life, parallelised with MPI for a strong-scaling study:
a 256×256 grid, 1,000 generations, one horizontal strip of rows per
rank, halo rows exchanged every generation.

## Status — rebuilt, not original

This is a **rebuilt portfolio version** of the Game of Life scaling study
from my WS-25 HPC Optimization Methods coursework (DIT, grade 1.7). The
coursework program itself was never committed to the course repository —
only its write-up and the speedup plot survive
(`results/speedup_plot.png`). This implementation was written from
scratch for this portfolio.

## Design

- **Decomposition:** the global grid is split into horizontal strips,
  one per MPI rank. Each rank stores its strip plus one halo row above
  and below.
- **Halo exchange:** `MPI_Sendrecv` every generation. Boundaries are
  toroidal in both directions (the top halo of rank 0 comes from the
  last rank).
- **Comparable timing runs:** the initial grid is generated from a
  fixed seed (default 42, 30% of cells alive), so every run starts from
  the same state. `--write-input` dumps that grid to `input/input.txt`
  (the default 256×256 grid is already there); `--input` loads a grid
  back.
- **Correctness:** `--selftest` runs a glider on a 10×10 grid and checks
  it has moved one cell diagonally after 4 generations.

## Build and run

```bash
cmake -S . -B build && cmake --build build
mpirun -np 4 ./build/game_of_life            # 256x256, 1000 generations
mpirun -np 2 ./build/game_of_life --width 64 --height 64 --generations 200
./build/game_of_life --selftest              # glider correctness check
```

Options: `--width N` / `--height N` (default 256), `--generations N`
(default 1000), `--density F` (default 0.30), `--seed N` (default 42),
`--input FILE`, `--write-input FILE`.

`scripts/scaling.sh` runs the default problem on 1, 2, 4 and 8 ranks
and appends the timings to `results/scaling.csv`.

## Coursework results — measured on HexHPC during the coursework

These numbers are from the original coursework runs on the HexHPC
cluster. They are **not** measurements of this rebuilt code.

| Ranks | Runtime |
|---|---|
| 1 | ~831 s |
| 64 | ~18.5 s |

That is about a **45× speedup** on 64 cores. Scaling is near-linear at
low core counts and becomes communication-bound around 32–64 cores: as
more ranks are added, each strip gets thinner, so halo exchange takes a
growing share of the time. See `results/speedup_plot.png` and the
write-up's reasoning (fixed input grid for comparable runs; faster
interconnect / more cores per node would keep the program compute-bound
longer).

## Verification of this rebuild — 10 Dec 2026

- Glider self-test: **PASS**.
- 1 rank vs 2 ranks on a 64×64 grid, 200 generations: identical final
  live-cell counts (296) — the halo exchange is correct.
- Default problem (256×256, 1000 generations) runs on 4 ranks in
  ~0.3 s on this machine.
- `--write-input` / `--input` round-trip reproduces the same result.
- `results/scaling.csv` holds a local run of `scripts/scaling.sh` on
  this small VM (1.5 shared vCPUs): 1 rank 0.48 s, 2 ranks 0.34 s,
  4 ranks 0.56 s. That is only proof that the script works — a 1.5-CPU
  VM is not a scaling study, and those numbers say nothing about
  HexHPC. Do not quote them as scaling results.
