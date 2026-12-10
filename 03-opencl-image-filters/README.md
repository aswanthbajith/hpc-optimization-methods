# GPU Image Filters — C++ / OpenCL

Real-time image filtering with OpenCL: a camera feed (or the fallback
image `assets/preview.png` when no camera is present) is converted to
greyscale, run through a Sobel edge detector, and combined into an
effect filter that colours strong edges and draws a grid overlay.
Four windows show the original, greyscale, edge and effect images.

## Status — original coursework code, reorganised

This is my WS-25 HPC Optimization Methods coursework project (DIT,
grade 1.7). Unlike the other two projects in this repo, the code here
**is** the original submitted code — it survived only inside a `build/`
folder of the course repository and was rescued from there. The
reorganisation changed only the layout:

- `src/` — C++ sources and headers (unchanged, except four file paths
  in `main.cpp`)
- `kernels/` — the two OpenCL kernels (`greyImageFilters.cl`,
  `effectFilter.cl`)
- `assets/` — `preview.png`, the fallback image
- `CMakeLists.txt` — new, at the project root (the original one lived
  inside `src/` and assumed a CUDA installation)

The four changed path strings in `src/main.cpp`: the kernels moved from
`src/*.cl` to `kernels/*.cl`, and the fallback image from `preview.png`
to `assets/preview.png`. Everything else in the code is as submitted.

## Filters

- **Grey** (`grey` kernel in `kernels/greyImageFilters.cl`): luminance
  conversion, Y = 0.2126R + 0.7152G + 0.0722B, one work-item per pixel.
- **Sobel** (`sobel` kernel, same file): 3×3 Sobel operator with a
  10×10 local-memory tile; interior pixels get
  c·√(Gx² + Gy²), borders are blacked out.
- **Effect** (`effectFilter` kernel in `kernels/effectFilter.cl`):
  colours pixels above an edge threshold and overlays a grid every
  20 pixels.

Device selection (`src/DeviceInterface.hpp`) takes the first GPU it
finds and falls back to a CPU device.

## Build and run

Needs OpenCV and an OpenCL SDK, plus an OpenCL-capable device.

```bash
cmake -S . -B build && cmake --build build
cd build && ./image_filters
```

The kernels and the fallback image are copied into `build/` by CMake.
With no camera attached, the program uses `assets/preview.png`. Press
any key to quit.

## Verification — 10 Dec 2026

- Builds cleanly with CMake (OpenCV 4.6, OpenCL 3.0 headers) — only
  informational `#pragma` notes from the bundled old `cl2.hpp`.
- Both kernels compile: verified with a standalone OpenCL build check
  on this machine's CPU device (PoCL) under OpenCL C 1.2.
- **Not run end-to-end here:** this machine has no GPU and no display.
  The program's first step is to find a device, and the bundled
  `cl2.hpp` requests `-cl-std=CL2.0` when building the kernels, which
  the PoCL CPU device does not support — so on this VM it stops with
  that OpenCL build error. On a GPU (the intended target, as in the
  coursework) it runs as originally written.
