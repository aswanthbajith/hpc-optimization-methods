// game_of_life.cpp
//
// Fresh MPI implementation of Conway's Game of Life, written for a
// strong-scaling study: 256x256 grid, 1000 generations, 1-D row
// decomposition with halo exchange.
//
// This is a REBUILT portfolio version of the Game of Life scaling study
// from Aswanth Bindu Ajith's WS-25 HPC Optimization Methods coursework
// (Deggendorf Institute of Technology, grade 1.7). The coursework
// program itself was never committed to the course repository — only its
// write-up and speedup plot survive — so this implementation was written
// from scratch for this portfolio. The HexHPC timings quoted in README.md
// are the ones measured during the coursework; they are NOT timings of
// this rebuild. Use scripts/scaling.sh to measure this code on your own
// machine or cluster.
//
// Design
// -------
// * The global grid is split into horizontal strips, one per MPI rank.
//   Each rank stores its strip plus one halo row above and below.
// * Boundaries are toroidal: the top halo of rank 0 comes from the last
//   rank, and vice versa. With a single rank the grid is fully toroidal.
// * Halo rows are exchanged with MPI_Sendrecv every generation.
// * The initial grid is deterministic: it is generated from a fixed
//   seed (default 42, 30% of cells alive), so every timing run starts
//   from the same state and runs are comparable. Pass --write-input to
//   dump that grid to input.txt, or --input <file> to load a grid.
// * Every generation the total live-cell count is reduced to rank 0,
//   which prints progress and the final timing.
//
// Build (needs an MPI implementation, e.g. Open MPI):
//   mpicxx -std=c++17 -O3 -o game_of_life src/game_of_life.cpp
// Run:
//   mpirun -np 4 ./game_of_life                 # 256x256, 1000 generations
//   mpirun -np 2 ./game_of_life --width 64 --height 64 --generations 200
//   ./game_of_life --selftest                   # glider correctness check
//   ./game_of_life --write-input input/input.txt

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <mpi.h>
#include <random>
#include <string>
#include <vector>

namespace {

int g_width = 256;        // global grid width
int g_height = 256;       // global grid height
int g_generations = 1000;
double g_density = 0.30;  // fraction of live cells in the initial grid
uint32_t g_seed = 42;     // fixed seed: identical start for every run
std::string g_inputFile;  // optional: load the initial grid from this file
std::string g_writeInput; // optional: dump the generated grid to this file
bool g_selftest = false;

// Row-major grid with one halo row above and one below.
// Row 0 and row localH+1 are halos; rows 1..localH hold owned cells.
struct Grid {
    int localH;  // owned rows on this rank
    int W;       // global width
    std::vector<uint8_t> cells;  // (localH + 2) * W

    Grid(int localH_, int W_) : localH(localH_), W(W_), cells((localH_ + 2) * W_, 0) {}

    uint8_t at(int r, int c) const { return cells[r * W + c]; }
    uint8_t& at(int r, int c) { return cells[r * W + c]; }
};

int wrapCol(int c, int W) {
    if (c < 0) return c + W;
    if (c >= W) return c - W;
    return c;
}

// One Game of Life step on the owned rows, reading halos for neighbours.
void stepGrid(const Grid& cur, Grid& nxt) {
    const int H = cur.localH, W = cur.W;
    for (int r = 1; r <= H; ++r) {
        for (int c = 0; c < W; ++c) {
            int live = 0;
            for (int dr = -1; dr <= 1; ++dr) {
                for (int dc = -1; dc <= 1; ++dc) {
                    if (dr == 0 && dc == 0) continue;
                    live += cur.at(r + dr, wrapCol(c + dc, W));
                }
            }
            const uint8_t alive = cur.at(r, c);
            nxt.at(r, c) = (alive && (live == 2 || live == 3)) || (!alive && live == 3);
        }
    }
}

long countLive(const Grid& g) {
    long n = 0;
    for (int r = 1; r <= g.localH; ++r)
        for (int c = 0; c < g.W; ++c) n += g.at(r, c);
    return n;
}

// Generate the full global grid deterministically (rank 0 does this,
// then scatters strips). Same seed -> same grid, every run.
std::vector<uint8_t> generateGlobalGrid() {
    std::mt19937_64 rng(g_seed);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    std::vector<uint8_t> grid(g_width * g_height);
    for (auto& cell : grid) cell = uniform(rng) < g_density ? 1 : 0;
    return grid;
}

bool loadGridFile(const std::string& path, std::vector<uint8_t>& grid) {
    std::ifstream in(path);
    if (!in) return false;
    grid.clear();
    std::string line;
    while (std::getline(in, line)) {
        for (char ch : line) {
            if (ch == '0' || ch == '1') grid.push_back(ch == '1' ? 1 : 0);
        }
    }
    return static_cast<int>(grid.size()) == g_width * g_height;
}

void writeGridFile(const std::string& path, const std::vector<uint8_t>& grid) {
    std::ofstream out(path);
    for (int r = 0; r < g_height; ++r) {
        for (int c = 0; c < g_width; ++c) out << static_cast<int>(grid[r * g_width + c]);
        out << '\n';
    }
}

// Glider self-test: a 10x10 grid, one glider. After 4 generations a
// glider has moved one cell down and one right, still with 5 live cells.
bool selftest() {
    Grid cur(10, 10), nxt(10, 10);
    auto set = [&](int r, int c) { cur.at(r + 1, c) = 1; };
    set(0, 1);
    set(1, 2);
    set(2, 0);
    set(2, 1);
    set(2, 2);
    for (int gen = 0; gen < 4; ++gen) {
        stepGrid(cur, nxt);
        cur.cells.swap(nxt.cells);
    }
    // Expected glider position after 4 steps: shifted by (+1, +1).
    const int expected[5][2] = {{1, 2}, {2, 3}, {3, 1}, {3, 2}, {3, 3}};
    bool ok = countLive(cur) == 5;
    for (const auto& e : expected) ok = ok && cur.at(e[0] + 1, e[1]) == 1;
    return ok;
}

void usage(const char* prog) {
    std::fprintf(stderr,
                 "Usage: %s [options]\n"
                 "  --width N         grid width (default 256)\n"
                 "  --height N        grid height (default 256)\n"
                 "  --generations N   generations (default 1000)\n"
                 "  --density F       initial live fraction (default 0.30)\n"
                 "  --seed N          initial-grid seed (default 42)\n"
                 "  --input FILE      load initial grid from FILE ('0'/'1')\n"
                 "  --write-input FILE  dump the generated grid to FILE\n"
                 "  --selftest        glider correctness check, then exit\n",
                 prog);
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto needValue = [&](const char* opt) -> const char* {
            if (i + 1 >= argc) {
                if (rank == 0) std::fprintf(stderr, "Missing value for %s\n", opt);
                MPI_Finalize();
                std::exit(2);
            }
            return argv[++i];
        };
        if (a == "--width") g_width = std::atoi(needValue("--width"));
        else if (a == "--height") g_height = std::atoi(needValue("--height"));
        else if (a == "--generations") g_generations = std::atoi(needValue("--generations"));
        else if (a == "--density") g_density = std::atof(needValue("--density"));
        else if (a == "--seed") g_seed = static_cast<uint32_t>(std::atoi(needValue("--seed")));
        else if (a == "--input") g_inputFile = needValue("--input");
        else if (a == "--write-input") g_writeInput = needValue("--write-input");
        else if (a == "--selftest") g_selftest = true;
        else if (a == "--help" || a == "-h") {
            if (rank == 0) usage(argv[0]);
            MPI_Finalize();
            return 0;
        } else {
            if (rank == 0) {
                std::fprintf(stderr, "Unknown option: %s\n", a.c_str());
                usage(argv[0]);
            }
            MPI_Finalize();
            return 2;
        }
    }

    // The self-test needs no MPI communication; every rank runs it and
    // rank 0 reports the result.
    if (g_selftest) {
        const bool ok = selftest();
        if (rank == 0) std::printf("glider self-test: %s\n", ok ? "PASS" : "FAIL");
        MPI_Finalize();
        return ok ? 0 : 1;
    }

    if (g_height % size != 0) {
        if (rank == 0) {
            std::fprintf(stderr,
                         "Error: grid height %d is not divisible by the "
                         "number of ranks %d. Pick a height divisible by %d.\n",
                         g_height, size, size);
        }
        MPI_Finalize();
        return 2;
    }
    const int localH = g_height / size;

    // Rank 0 builds the global grid (deterministic seed, or from file)
    // and scatters one strip to each rank.
    std::vector<uint8_t> global;
    if (rank == 0) {
        if (!g_inputFile.empty()) {
            if (!loadGridFile(g_inputFile, global)) {
                std::fprintf(stderr, "Error: could not load %s (expected %dx%d "
                                     "cells of 0/1)\n",
                             g_inputFile.c_str(), g_width, g_height);
                MPI_Abort(MPI_COMM_WORLD, 2);
            }
        } else {
            global = generateGlobalGrid();
            if (!g_writeInput.empty()) writeGridFile(g_writeInput, global);
        }
    }
    std::vector<uint8_t> strip(localH * g_width);
    MPI_Scatter(global.data(), localH * g_width, MPI_UINT8_T, strip.data(),
                localH * g_width, MPI_UINT8_T, 0, MPI_COMM_WORLD);

    Grid cur(localH, g_width), nxt(localH, g_width);
    for (int r = 0; r < localH; ++r)
        for (int c = 0; c < g_width; ++c) cur.at(r + 1, c) = strip[r * g_width + c];

    const int up = (rank - 1 + size) % size;    // rank above (toroidal)
    const int down = (rank + 1) % size;         // rank below (toroidal)
    MPI_Status status;

    MPI_Barrier(MPI_COMM_WORLD);
    const double t0 = MPI_Wtime();
    for (int gen = 0; gen < g_generations; ++gen) {
        // Exchange halo rows: send owned top row up, receive bottom halo
        // from below; send owned bottom row down, receive top halo from above.
        MPI_Sendrecv(&cur.at(1, 0), g_width, MPI_UINT8_T, up, 0,
                     &cur.at(localH + 1, 0), g_width, MPI_UINT8_T, down, 0,
                     MPI_COMM_WORLD, &status);
        MPI_Sendrecv(&cur.at(localH, 0), g_width, MPI_UINT8_T, down, 1,
                     &cur.at(0, 0), g_width, MPI_UINT8_T, up, 1,
                     MPI_COMM_WORLD, &status);
        stepGrid(cur, nxt);
        cur.cells.swap(nxt.cells);

        // Progress only; the live-cell count is reduced once at the end,
        // so no extra collectives appear inside the timed loop.
        if ((gen + 1) % 200 == 0 && rank == 0) {
            std::printf("generation %d / %d\n", gen + 1, g_generations);
            std::fflush(stdout);
        }
    }
    const double t1 = MPI_Wtime();

    long localLive = countLive(cur);
    long totalLive = 0;
    MPI_Reduce(&localLive, &totalLive, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
    if (rank == 0) {
        std::printf("done: %dx%d grid, %d generations, %d rank(s), "
                    "%ld live cells, %.3f seconds\n",
                    g_width, g_height, g_generations, size, totalLive, t1 - t0);
    }
    MPI_Finalize();
    return 0;
}
