// Timing program for the generalized-exponential alphar kernel (COO-235), built as the
// COOLPROP_MY_MAIN executable so the same source runs against master and against a branch:
//
//   cmake -S . -B build-timing -DCMAKE_BUILD_TYPE=Release -DCOOLPROP_MY_MAIN=<abs path to this file>
//   cmake --build build-timing --target Main --config Release
//
// It uses only API present before and after the kernel change.  Prints one line per measurement,
//   RESULT <fluid> <metric> <nanoseconds per call>
// each the best of several trials.  dev/ci/genexp_timing/compare.py runs two builds alternately
// and tabulates the speedup.  Temporary CI tooling: see .github/workflows/genexp_timing_TEMP.yml.

#include "CoolProp/AbstractState.h"
#include "Backends/Helmholtz/HelmholtzEOSMixtureBackend.h"
#include "CoolProp/fluids/Helmholtz.h"

#include <algorithm>
#include <chrono>
#include <iostream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

using namespace CoolProp;

namespace {

volatile double g_sink = 0;  // keeps the optimizer from discarding the work

template <class F>
double best_ns_per_call(const F& body, std::size_t calls_per_trial, int trials) {
    double best = 1e300;
    for (int k = 0; k < trials; ++k) {
        const auto t0 = std::chrono::steady_clock::now();
        body();
        const double ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
        best = std::min(best, ns / static_cast<double>(calls_per_trial));
    }
    return best;
}

void result(const std::string& fluid, const char* metric, double ns) {
    std::cout << "RESULT " << fluid << " " << metric << " " << ns << std::endl;
}

}  // namespace

int main() {
    const int trials = 7;
    // Water, R134a, Methane, CO2, Propane: the earlier M1 table; Hydrogen: Gaussian terms that run
    // the per-term (product-rule) path.
    for (const std::string fluid : {"Water", "R134a", "Methane", "CarbonDioxide", "n-Propane", "Hydrogen"}) {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
        auto* heos = dynamic_cast<HelmholtzEOSMixtureBackend*>(AS.get());
        if (heos == nullptr) return 1;
        ResidualHelmholtzGeneralizedExponential phi = heos->get_components().at(0).EOS().alphar.GenExp;

        std::vector<std::pair<double, double>> pts;
        for (int i = 0; i < 40; ++i)
            for (int j = 0; j < 40; ++j)
                pts.emplace_back(0.5 + 2.5 * i / 39.0, 1e-3 + 3.5 * j / 39.0);
        const int reps = 60;
        const std::size_t ncalls = pts.size() * reps;

        // Warm the term (lazy finish(), caches) before timing.
        {
            HelmholtzDerivatives D;
            phi.all(1.0, 1.0, D);
        }
        result(fluid, "all",
               best_ns_per_call(
                 [&] {
                     double s = 0;
                     for (int r = 0; r < reps; ++r)
                         for (const auto& p : pts) {
                             HelmholtzDerivatives D;
                             phi.all(p.first, p.second, D);
                             s += static_cast<double>(D.alphar + D.d4alphar_ddelta4 + D.d2alphar_ddelta_dtau);
                         }
                     g_sink = g_sink + s;
                 },
                 ncalls, trials));
        result(fluid, "all_deltaonly",
               best_ns_per_call(
                 [&] {
                     double s = 0;
                     for (int r = 0; r < reps; ++r)
                         for (const auto& p : pts) {
                             HelmholtzDerivatives D;
                             phi.all_deltaonly(p.first, p.second, D);
                             s += static_cast<double>(D.alphar + D.d4alphar_ddelta4);
                         }
                     g_sink = g_sink + s;
                 },
                 ncalls, trials));

        // End to end: a state update and three properties, at a supercritical gas-like state.
        const double rhoc = AS->rhomolar_critical(), Tc = AS->T_critical(), pc = AS->p_critical();
        const int nupd = 20000;
        result(fluid, "update_DT_p_h_cp",
               best_ns_per_call(
                 [&] {
                     double s = 0;
                     for (int i = 0; i < nupd; ++i) {
                         AS->update(DmolarT_INPUTS, rhoc * (0.5 + 1e-6 * i), 1.2 * Tc);
                         s += AS->p() + AS->hmolar() + AS->cpmolar();
                     }
                     g_sink = g_sink + s;
                 },
                 nupd, trials));
        const int nflash = 2000;
        result(fluid, "update_PT",
               best_ns_per_call(
                 [&] {
                     double s = 0;
                     for (int i = 0; i < nflash; ++i) {
                         AS->update(PT_INPUTS, 0.5 * pc * (1 + 1e-6 * i), 1.2 * Tc);
                         s += AS->rhomolar();
                     }
                     g_sink = g_sink + s;
                 },
                 nflash, trials));
    }
    return 0;
}
