// gold_phase_change.cpp
//
// Fresh, small molecular-dynamics demo of gold melting and solidifying.
//
// A face-centred cubic (FCC) crystal of gold atoms is heated from 300 K
// through its melting point. Atoms interact through a Lennard-Jones pair
// potential, the equations of motion are integrated with velocity-Verlet,
// and a simple velocity-rescaling thermostat drives a linear temperature
// ramp. Every 100 steps the program prints one line of observables, so
// the solid -> liquid transition is visible as a drop in the crystalline
// fraction and a jump in the potential energy. A few vacancies are built
// into the crystal: a defect-free crystal would superheat far above its
// melting point in a 40 ps run, so the vacancies act as nucleation sites
// where melting can start, as in a real crystal.
//
// This is a REBUILT portfolio version of the gold phase-change simulation
// from Aswanth Bindu Ajith's WS-25 HPC Optimization Methods coursework
// (Deggendorf Institute of Technology, grade 1.7). The coursework
// simulation itself was never committed to the course repository — only
// its write-up and two screenshots survive — so this implementation was
// written from scratch for this portfolio. It is a simplified model, not
// a reproduction of the original run: the Lennard-Jones epsilon defaults
// to 0.064 eV, calibrated so this model's melting point (crystalline
// fraction crossing 0.5) lands at 1337.8 K — gold's experimental melting
// point is 1337.33 K (see README.md). The reference screenshots in
// results/ come from the original coursework run.
//
// Units: length Angstrom, energy eV, mass amu, time fs.
//   kB = 8.617333e-5 eV/K,  Au mass = 196.96657 amu
//   1 (eV/Angstrom)/amu = 0.009648 Angstrom/fs^2
//   1 sqrt(eV/amu)       = 0.098218 Angstrom/fs
//
// Build:  g++ -std=c++17 -O2 -o gold_phase_change src/gold_phase_change.cpp
// Run:    ./gold_phase_change > trajectory.csv
//         (snapshots snapshot_start.xyz / snapshot_melting.xyz /
//          snapshot_end.xyz are written to the working directory)

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <random>
#include <string>
#include <vector>

namespace {

// ---- model constants -------------------------------------------------
// Defaults; epsilon, ramp end and step count can be overridden on the
// command line (see usage in main()).
constexpr double kB_eV_per_K = 8.617333262e-5;  // Boltzmann constant, eV/K
constexpr double kMassAu_amu = 196.96657;       // atomic mass of gold
constexpr double kLattice_A = 4.08;             // FCC lattice constant, Angstrom
constexpr double kSigma_A = 2.636;              // LJ length, Angstrom
constexpr double kAccelConv = 0.009648;         // (eV/A)/amu -> Angstrom/fs^2
constexpr double kVelConv = 0.098218;           // sqrt(eV/amu) -> Angstrom/fs
constexpr int kCells = 4;                       // FCC unit cells per side
constexpr double kDt_fs = 2.0;                  // time step, fs
constexpr double kTStart_K = 300.0;             // ramp start
constexpr double kCutoff_A = 3.0 * kSigma_A;    // LJ cutoff (< half box)
constexpr int kOutEvery = 100;                  // CSV output interval
constexpr double kCrystalTol_A = 1.0;           // displacement below which an
                                                 // atom still counts as
                                                 // sitting on its lattice site

// Runtime parameters (defaults calibrated on this machine: with
// epsilon = 0.064 eV the model's crystalline fraction crosses 0.5 at
// 1337.8 K — gold's experimental melting point is 1337.33 K.
// See README.md; re-run with --epsilon to explore other values).
struct Params {
    double epsilon_eV = 0.064;  // LJ well depth
    double tEnd_K = 1600.0;     // ramp end
    int steps = 60000;          // 120 ps of simulated time
    int vacancies = 8;          // missing atoms: nucleation sites so the
                                // defect-free crystal does not superheat
    uint64_t seed = 42;
};

struct Vec3 {
    double x, y, z;
};

Vec3 operator+(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
Vec3 operator-(const Vec3& a, const Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
Vec3 operator*(const Vec3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }

}  // namespace

// ---- simulation state ---------------------------------------------------
class GoldSimulation {
   public:
    explicit GoldSimulation(const Params& p) : params_(p), box_(kCells * kLattice_A) {
        buildFccLattice();
        initVelocities(300.0);
    }

    int numAtoms() const { return static_cast<int>(pos_.size()); }
    double box() const { return box_; }

    // One velocity-Verlet step at the given target temperature.
    void step(double targetT_K) {
        computeForces();
        for (int i = 0; i < numAtoms(); ++i) {
            vel_[i] = vel_[i] + acc_[i] * (0.5 * kDt_fs);
            pos_[i] = pos_[i] + vel_[i] * kDt_fs;
            wrap(i);
        }
        computeForces();
        for (int i = 0; i < numAtoms(); ++i) {
            vel_[i] = vel_[i] + acc_[i] * (0.5 * kDt_fs);
        }
        rescaleVelocities(targetT_K);
    }

    double kineticEnergy_eV() const {
        double ke = 0.0;
        for (const auto& v : vel_) {
            ke += 0.5 * kMassAu_amu * (v.x * v.x + v.y * v.y + v.z * v.z);
        }
        // (amu * (A/fs)^2) -> eV:  1 amu*(A/fs)^2 = 103.6427 eV
        return ke * 103.6427;
    }

    double temperature_K() const {
        return 2.0 * kineticEnergy_eV() / (3.0 * numAtoms() * kB_eV_per_K);
    }

    double potentialEnergyPerAtom_eV() const { return pePerAtom_; }

    // Root-mean-square displacement of atoms from their starting lattice
    // sites (minimum image), in Angstrom.
    double rmsDisplacement_A() const {
        double sum = 0.0;
        for (int i = 0; i < numAtoms(); ++i) {
            Vec3 d = minImage(pos_[i] - pos0_[i]);
            sum += d.x * d.x + d.y * d.y + d.z * d.z;
        }
        return std::sqrt(sum / numAtoms());
    }

    // Fraction of atoms still within kCrystalTol_A of their lattice site.
    // ~1 in the solid, ~0 in the liquid.
    double crystallineFraction() const {
        int crystal = 0;
        for (int i = 0; i < numAtoms(); ++i) {
            Vec3 d = minImage(pos_[i] - pos0_[i]);
            const double r2 = d.x * d.x + d.y * d.y + d.z * d.z;
            if (r2 < kCrystalTol_A * kCrystalTol_A) ++crystal;
        }
        return static_cast<double>(crystal) / numAtoms();
    }

    void writeXyz(const std::string& path, const std::string& comment) const {
        std::ofstream out(path);
        out << numAtoms() << "\n" << comment << "\n";
        for (const auto& p : pos_) {
            out << "Au " << p.x << ' ' << p.y << ' ' << p.z << "\n";
        }
    }

   private:
    Params params_;
    double box_;
    std::vector<Vec3> pos_, pos0_, vel_, acc_;
    double pePerAtom_ = 0.0;

    void buildFccLattice() {
        // FCC basis: (0,0,0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0)
        const double a = kLattice_A;
        for (int i = 0; i < kCells; ++i) {
            for (int j = 0; j < kCells; ++j) {
                for (int k = 0; k < kCells; ++k) {
                    const double ox = i * a, oy = j * a, oz = k * a;
                    pos_.push_back({ox, oy, oz});
                    pos_.push_back({ox, oy + 0.5 * a, oz + 0.5 * a});
                    pos_.push_back({ox + 0.5 * a, oy, oz + 0.5 * a});
                    pos_.push_back({ox + 0.5 * a, oy + 0.5 * a, oz});
                }
            }
        }
        // Remove a few atoms at random: vacancies are the nucleation
        // sites where melting starts. A perfect crystal would superheat
        // far above the melting point in a 40 ps run.
        if (params_.vacancies > 0) {
            std::mt19937_64 rng(params_.seed + 1);
            std::vector<int> idx(pos_.size());
            for (int i = 0; i < static_cast<int>(idx.size()); ++i) idx[i] = i;
            std::shuffle(idx.begin(), idx.end(), rng);
            std::vector<char> remove(pos_.size(), 0);
            for (int i = 0; i < params_.vacancies && i < static_cast<int>(idx.size()); ++i)
                remove[idx[i]] = 1;
            std::vector<Vec3> kept;
            for (size_t i = 0; i < pos_.size(); ++i)
                if (!remove[i]) kept.push_back(pos_[i]);
            pos_.swap(kept);
        }
        pos0_ = pos_;
        vel_.assign(pos_.size(), {0, 0, 0});
        acc_.assign(pos_.size(), {0, 0, 0});
    }

    void initVelocities(double temp_K) {
        // Maxwell-Boltzmann velocities, fixed seed so runs are reproducible.
        std::mt19937_64 rng(params_.seed);
        std::normal_distribution<double> gauss(0.0, 1.0);
        const double sigma_v = std::sqrt(kB_eV_per_K * temp_K / kMassAu_amu) * kVelConv;
        Vec3 momentum{0, 0, 0};
        for (auto& v : vel_) {
            v = {gauss(rng) * sigma_v, gauss(rng) * sigma_v, gauss(rng) * sigma_v};
            momentum = momentum + v;
        }
        // Remove any centre-of-mass drift.
        const Vec3 drift = momentum * (1.0 / numAtoms());
        for (auto& v : vel_) v = v - drift;
    }

    void wrap(int i) {
        auto wrap1 = [this](double x) {
            while (x < 0.0) x += box_;
            while (x >= box_) x -= box_;
            return x;
        };
        pos_[i].x = wrap1(pos_[i].x);
        pos_[i].y = wrap1(pos_[i].y);
        pos_[i].z = wrap1(pos_[i].z);
    }

    Vec3 minImage(Vec3 d) const {
        auto mic = [this](double x) {
            while (x > 0.5 * box_) x -= box_;
            while (x < -0.5 * box_) x += box_;
            return x;
        };
        return {mic(d.x), mic(d.y), mic(d.z)};
    }

    void rescaleVelocities(double targetT_K) {
        const double t = temperature_K();
        if (t <= 0.0) return;
        const double s = std::sqrt(targetT_K / t);
        for (auto& v : vel_) v = v * s;
    }

    void computeForces() {
        const double eps = params_.epsilon_eV;
        const double sig2 = kSigma_A * kSigma_A;
        const double cut2 = kCutoff_A * kCutoff_A;
        const double eps4 = 4.0 * eps;
        const double sr6cut = std::pow(sig2 / cut2, 3);
        // Shifted potential so U(cutoff) = 0.
        const double shift = eps4 * (sr6cut * sr6cut - sr6cut);

        for (auto& a : acc_) a = {0, 0, 0};
        double pe = 0.0;
        const int n = numAtoms();
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                Vec3 d = minImage(pos_[i] - pos_[j]);
                const double r2 = d.x * d.x + d.y * d.y + d.z * d.z;
                if (r2 >= cut2 || r2 == 0.0) continue;
                const double sr2 = sig2 / r2;
                const double sr6 = sr2 * sr2 * sr2;
                const double sr12 = sr6 * sr6;
                pe += eps4 * (sr12 - sr6) - shift;
                // F = 24*eps*(2*sr^12 - sr^6)/r^2, along d
                const double fmag = 24.0 * eps * (2.0 * sr12 - sr6) / r2;
                const Vec3 f = d * (fmag * kAccelConv / kMassAu_amu);
                acc_[i] = acc_[i] + f;
                acc_[j] = acc_[j] - f;
            }
        }
        pePerAtom_ = pe / n;
    }
};

int main(int argc, char** argv) {
    Params params;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto needValue = [&](const char* opt) -> const char* {
            if (i + 1 >= argc) {
                std::fprintf(stderr, "Missing value for %s\n", opt);
                std::exit(2);
            }
            return argv[++i];
        };
        if (a == "--epsilon") params.epsilon_eV = std::atof(needValue("--epsilon"));
        else if (a == "--t-end") params.tEnd_K = std::atof(needValue("--t-end"));
        else if (a == "--steps") params.steps = std::atoi(needValue("--steps"));
        else if (a == "--vacancies") params.vacancies = std::atoi(needValue("--vacancies"));
        else if (a == "--seed") params.seed = std::strtoull(needValue("--seed"), nullptr, 10);
        else if (a == "--help" || a == "-h") {
            std::printf("Usage: %s [--epsilon EV] [--t-end K] [--steps N] "
                        "[--vacancies N] [--seed N]\n",
                        argv[0]);
            return 0;
        } else {
            std::fprintf(stderr, "Unknown option: %s\n", a.c_str());
            return 2;
        }
    }

    GoldSimulation sim(params);
    const int n = sim.numAtoms();
    std::printf("# Gold melting demo: %d atoms, FCC, LJ eps=%.3f eV sigma=%.3f A\n",
                n, params.epsilon_eV, kSigma_A);
    std::printf("# box=%.2f A, dt=%.1f fs, %d steps (%.1f ps), ramp %.0f K -> %.0f K, "
                "%d vacancies\n",
                sim.box(), kDt_fs, params.steps, params.steps * kDt_fs / 1000.0,
                kTStart_K, params.tEnd_K, params.vacancies);
    std::printf("# step,time_ps,T_target_K,T_actual_K,PE_per_atom_eV,"
                "rms_displacement_A,crystalline_fraction\n");

    sim.writeXyz("snapshot_start.xyz", "solid, 300 K, step 0");
    bool meltingSnapshotDone = false;

    for (int step = 0; step <= params.steps; ++step) {
        const double targetT = kTStart_K + (params.tEnd_K - kTStart_K) * step / params.steps;
        if (step > 0) sim.step(targetT);

        if (step % kOutEvery == 0 || step == params.steps) {
            std::printf("%d,%.2f,%.1f,%.1f,%.4f,%.3f,%.3f\n", step,
                        step * kDt_fs / 1000.0, targetT, sim.temperature_K(),
                        sim.potentialEnergyPerAtom_eV(), sim.rmsDisplacement_A(),
                        sim.crystallineFraction());
            std::fflush(stdout);
        }

        if (!meltingSnapshotDone && step > 0 &&
            sim.crystallineFraction() < 0.5) {
            sim.writeXyz("snapshot_melting.xyz", "melting point, crystalline "
                                                  "fraction below 0.5");
            meltingSnapshotDone = true;
        }
    }
    sim.writeXyz("snapshot_end.xyz", "molten, final step");
    std::fprintf(stderr, "Done. Snapshots: snapshot_start.xyz, "
                         "snapshot_melting.xyz, snapshot_end.xyz\n");
    return 0;
}
