# HPC Optimization Methods — Rebuilt Portfolio Projects

Three high-performance computing projects, rebuilt as clean, portfolio-ready
code in a layout of my own. They come from the HPC Optimization Methods
course (WS 2025/26) at Deggendorf Institute of Technology, where they
earned a grade of 1.7 — but this repository is **not** the course
submission. There are no weekly learning logs here and nothing is copied
from the course template.

| Project | What it is | Tech |
|---|---|---|
| [`01-gold-phase-change/`](01-gold-phase-change/) | Gold melting / solidification: Lennard-Jones molecular dynamics of an FCC crystal heated through its melting point | C++17 |
| [`02-mpi-game-of-life/`](02-mpi-game-of-life/) | Conway's Game of Life with MPI, built for a strong-scaling study | C++17, MPI |
| [`03-opencl-image-filters/`](03-opencl-image-filters/) | Real-time greyscale, Sobel edge detection and effect filters on a camera feed | C++, OpenCL, OpenCV |

## Origin — read this before judging the code

Only the OpenCL project survives as original coursework code (it was
rescued from inside a `build/` folder in the course repository and
reorganised here; the code itself is unchanged apart from four file-path
strings — see that project's README).

The gold simulation and the MPI Game of Life were **never committed** to
the course repository: only their write-ups and result plots survive.
So those two were **rebuilt from scratch** for this portfolio, from the
write-ups and the measured results. Each project's README says exactly
what is rebuilt and what is original, and where a number is quoted from
the coursework it is labelled as measured on the HexHPC cluster during
the coursework — never presented as a measurement of this rebuilt code.

## Build

Each project builds on its own with CMake (gold needs only a C++17
compiler; the Game of Life needs MPI; the image filters need OpenCV and
an OpenCL SDK). See the README in each folder.

## Author

Aswanth Bindu Ajith — M.Sc. High Performance Computing & Quantum
Computing, Deggendorf Institute of Technology.
