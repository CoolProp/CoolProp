// PT flash inside and just outside the two-phase dome of HELIUM and NEON mixtures (COO-256).
//
// The Wilson K-factors are far off for helium (Tc = 5.2 K, negative acentric factor): at 129.9 K and 3.27 MPa they
// give K_He = 1.7 in argon, where the EOS gives about 42.  Both Wilson trials of the stability test then start next
// to the feed and collapse onto it, and the gate for the near-pure trials, itself a ratio of Wilson K-factors,
// never opened, so the PT flash returned single phase, without an error, for most helium + argon dome states.
//
// The tie-lines below do not come from a CoolProp flash.  They were traced with the EOS of Tkaczuk et al.,
// JPCRD 49, 023101 (2020) by continuation in (rho_i', rho_i'') at fixed T, solving equal fugacities and equal
// pressures only, and each passed a global tangent-plane check.  They include the gas-gas equilibria of
// helium + argon above the critical temperature of argon.  Left out: the tie-lines within a few percent of the
// gas-gas critical pressure at 193-199 K (0.8-1 GPa), where the flash still misses the split.

#if defined(ENABLE_CATCH)

#    include <catch2/catch_all.hpp>

#    include "CoolProp/AbstractState.h"
#    include "CoolProp/Configuration.h"
#    include "CoolProp/DataStructures.h"

#    include <algorithm>
#    include <memory>
#    include <string>
#    include <vector>

using namespace CoolProp;

namespace {

struct TieLine
{
    const char* fluids;
    double T, p;    // [K], [Pa]
    double lo, hi;  // mole fractions of the first component in the two phases, lo < hi
};

const std::vector<TieLine> tie_lines = {
  // clang-format off
  {"Helium&Neon", 24.707, 81180.5706922, 0.0001563950378, 0.4288315432},
  {"Helium&Neon", 25.998, 195825.436397, 0.0006041525605, 0.6195719042},
  {"Helium&Neon", 26.999, 659912.466107, 0.002996804411, 0.8224518838},
  {"Helium&Neon", 29.912, 1383437.04312, 0.008962671813, 0.7849618087},
  {"Helium&Neon", 32.891, 2955207.90757, 0.02955231909, 0.742034204},
  {"Helium&Neon", 35.905, 3796371.48599, 0.05559251949, 0.6232028234},
  {"Helium&Neon", 38.889, 4522725.66305, 0.09982273265, 0.4620167244},
  {"Helium&Neon", 41.91, 4112530.40897, 0.1272133533, 0.2352909725},
  {"Helium&Argon", 85.015, 169559.026778, 7.246254464e-05, 0.5288847982},
  {"Helium&Argon", 85.015, 501054830.521, 0.01103424851, 0.9997139532},
  {"Helium&Argon", 91.358, 129439153.253, 0.03766979282, 0.9941675549},
  {"Helium&Argon", 102.968, 93777122.7907, 0.06636661391, 0.9831706054},
  {"Helium&Argon", 110.01, 34725882.0492, 0.05663188478, 0.9588578643},
  {"Helium&Argon", 129.861, 35797992.3012, 0.1196839142, 0.8633690082},
  {"Helium&Argon", 139.404, 18885751.1726, 0.1068236992, 0.6310816342},
  {"Helium&Argon", 145.98, 14964374.0075, 0.1177166635, 0.4234191585},
  {"Helium&Argon", 147.786, 5057047.84635, 0.01185708121, 0.06430323047},
  {"Helium&Argon", 147.786, 26347588.7775, 0.2832946483, 0.422053728},
  {"Helium&Argon", 147.786, 543545254.854, 0.2399343956, 0.9681407901},
  {"Helium&Argon", 151.004, 539521890.365, 0.2631990713, 0.9620666522},
  {"Helium&Argon", 159.913, 538852629.772, 0.3370348328, 0.9400933588},
  {"Helium&Argon", 193.012, 919401384.9, 0.5834820336, 0.8467879862},
  {"Neon&Argon", 84.435, 131526.812749, 0.0005166048059, 0.4288486118},
  {"Neon&Argon", 90.583, 14715078.675, 0.1252829862, 0.9297862009},
  {"Neon&Argon", 92.896, 3363750.37988, 0.0337056857, 0.9152236689},
  {"Neon&Argon", 95.841, 547655.032534, 0.003616352075, 0.5559104698},
  {"Neon&Argon", 99.77, 21551239.391, 0.2077229799, 0.8583417282},
  {"Neon&Argon", 109.681, 5309347.0268, 0.06091136081, 0.78609734},
  {"Neon&Argon", 121.348, 3091360.46756, 0.02748578085, 0.4720307006},
  {"Neon&Argon", 137.844, 11228707.814, 0.2149986157, 0.4013182452},
  // clang-format on
};

// Runs the test with the Chebyshev density solver on or off and restores the previous setting
struct ChebyshevSolver
{
    const bool previous = get_config_bool(CHEBYSHEV_DENSITY_SOLVER);
    explicit ChebyshevSolver(bool on) {
        set_config_bool(CHEBYSHEV_DENSITY_SOLVER, on);
    }
    ~ChebyshevSolver() {
        set_config_bool(CHEBYSHEV_DENSITY_SOLVER, previous);
    }
    ChebyshevSolver(const ChebyshevSolver&) = delete;
    ChebyshevSolver& operator=(const ChebyshevSolver&) = delete;
    ChebyshevSolver(ChebyshevSolver&&) = delete;
    ChebyshevSolver& operator=(ChebyshevSolver&&) = delete;
};

}  // namespace

TEST_CASE("PT flash finds the traced tie-lines of helium and neon mixtures", "[PT_flash][stability][COO-256]") {
    const bool chebyshev = GENERATE(false, true);
    const ChebyshevSolver solver(chebyshev);
    for (const auto& tl : tie_lines) {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", tl.fluids));
        const double w = tl.hi - tl.lo;
        for (const double beta : {0.01, 0.1, 0.5, 0.9, 0.99}) {
            const double z = tl.lo + beta * w;
            CAPTURE(chebyshev, tl.fluids, tl.T, tl.p, tl.lo, tl.hi, z);
            AS->set_mole_fractions(std::vector<double>{z, 1 - z});
            REQUIRE_NOTHROW(AS->update(PT_INPUTS, tl.p, tl.T));
            CHECK(AS->phase() == iphase_twophase);
            if (AS->phase() != iphase_twophase) continue;
            const double a = AS->mole_fractions_liquid()[0], b = AS->mole_fractions_vapor()[0];
            CHECK_THAT(std::min(a, b), Catch::Matchers::WithinAbs(tl.lo, 1e-5));
            CHECK_THAT(std::max(a, b), Catch::Matchers::WithinAbs(tl.hi, 1e-5));
        }
        // Just outside the dome the feed is single phase
        for (const double z : {tl.lo - 0.05 * std::min(tl.lo, w), tl.hi + 0.05 * std::min(1 - tl.hi, w)}) {
            CAPTURE(chebyshev, tl.fluids, tl.T, tl.p, tl.lo, tl.hi, z);
            AS->set_mole_fractions(std::vector<double>{z, 1 - z});
            REQUIRE_NOTHROW(AS->update(PT_INPUTS, tl.p, tl.T));
            CHECK(AS->phase() != iphase_twophase);
        }
    }
}

// The near-pure trials must not pre-empt a Wilson trial whose split converges: running them first published this
// dome state as single phase, because no split could be converged from the helium trial.  The reference is the split
// the flash found before COO-256.
TEST_CASE("PT flash keeps the helium + methane split found through a Wilson trial", "[PT_flash][stability][COO-256]") {
    const bool chebyshev = GENERATE(false, true);
    const ChebyshevSolver solver(chebyshev);
    const double T = 133.80082, p = 91114326;
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Helium&Methane"));
    for (const double z : {0.12, 0.138351}) {
        CAPTURE(chebyshev, z);
        AS->set_mole_fractions(std::vector<double>{z, 1 - z});
        REQUIRE_NOTHROW(AS->update(PT_INPUTS, p, T));
        REQUIRE(AS->phase() == iphase_twophase);
        CHECK_THAT(std::min(AS->mole_fractions_liquid()[0], AS->mole_fractions_vapor()[0]), Catch::Matchers::WithinAbs(0.05065545, 1e-6));
        CHECK_THAT(std::max(AS->mole_fractions_liquid()[0], AS->mole_fractions_vapor()[0]), Catch::Matchers::WithinAbs(0.72136327, 1e-6));
    }
}

// CO2 and water have spurious, mechanically stable density roots near rho_c below Tc, with a very low fugacity.  A near-pure
// trial that accepts one "finds" a split with 1e-20 to 1e-300 helium in the "liquid" of an ordinary gas.
TEST_CASE("PT flash does not split helium and hydrogen gas mixtures on a spurious density root", "[PT_flash][stability][COO-256]") {
    struct Gas
    {
        const char* fluids;
        std::vector<double> z;
        double T, p;
    };
    const std::vector<Gas> gases = {
      {"Helium&CarbonDioxide", {0.2, 0.8}, 283, 1e5},
      {"Helium&CarbonDioxide", {0.2, 0.8}, 285, 1e6},
      {"Hydrogen&CarbonDioxide", {0.2, 0.8}, 286, 1.6e6},
      {"Hydrogen&CarbonDioxide", {0.45, 0.55}, 284.36155, 6351016.375},
      {"Hydrogen&Water", {0.6, 0.4}, 600, 2.6e6},
      {"Helium&Nitrogen&CarbonDioxide", {0.2137, 0.3067, 0.4796}, 285.299, 806745},
      {"Hydrogen&Methane&Water", {0.6625423432935674, 0.14816886800811932, 0.1892887886983133}, 595.7730191529921, 1363214.5341169108},
    };
    const bool chebyshev = GENERATE(false, true);
    const ChebyshevSolver solver(chebyshev);
    for (const auto& g : gases) {
        CAPTURE(chebyshev, g.fluids, g.T, g.p);
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", g.fluids));
        AS->set_mole_fractions(g.z);
        REQUIRE_NOTHROW(AS->update(PT_INPUTS, g.p, g.T));
        CHECK(AS->phase() != iphase_twophase);
        // A gas, not the spurious dense root
        CHECK_THAT(AS->rhomolar(), Catch::Matchers::WithinRel(g.p / (AS->gas_constant() * g.T), 0.5));
    }
}

// The Wilson trial finds this mid-dome instability but hands over a start from which no split converges; only the retry
// from the near-pure trials does.
TEST_CASE("PT flash retries a failed split from the near-pure trials", "[PT_flash][stability][COO-256]") {
    const bool chebyshev = GENERATE(false, true);
    const ChebyshevSolver solver(chebyshev);
    CAPTURE(chebyshev);
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Helium&Argon"));
    AS->set_mole_fractions(std::vector<double>{0.6, 0.4});
    REQUIRE_NOTHROW(AS->update(PT_INPUTS, 760e6, 151));
    REQUIRE(AS->phase() == iphase_twophase);
    CHECK_THAT(std::min(AS->mole_fractions_liquid()[0], AS->mole_fractions_vapor()[0]), Catch::Matchers::WithinAbs(0.2244062, 1e-5));
    CHECK_THAT(std::max(AS->mole_fractions_liquid()[0], AS->mole_fractions_vapor()[0]), Catch::Matchers::WithinAbs(0.9747590, 1e-5));
}

// The density test for spurious roots uses the real critical density; the liquid of a cubic is far less dense and must
// not be rejected by it.
TEST_CASE("PT flash keeps the near-pure liquids of cubic mixtures", "[PT_flash][stability][COO-256]") {
    std::shared_ptr<AbstractState> SRK(AbstractState::factory("SRK", "Helium&Water"));
    SRK->set_mole_fractions(std::vector<double>{0.08233377023437329, 1 - 0.08233377023437329});
    SRK->update(PT_INPUTS, 16386627.834368996, 602.4986437172844);
    REQUIRE(SRK->phase() == iphase_twophase);
    CHECK_THAT(SRK->Q(), Catch::Matchers::WithinAbs(0.64, 0.01));

    // The same for a cubic that replaces the fluid's own equation inside the HEOS backend
    for (const bool by_name : {true, false}) {
        CAPTURE(by_name);
        std::shared_ptr<AbstractState> replaced(AbstractState::factory("HEOS", by_name ? "Helium-SRK&Water-SRK" : "Helium&Water"));
        replaced->set_mole_fractions(std::vector<double>{0.1, 0.9});
        if (!by_name) {
            replaced->change_EOS(0, "SRK");
            replaced->change_EOS(1, "SRK");
        }
        replaced->update(PT_INPUTS, 16e6, 0.93 * replaced->get_fluid_constant(1, iT_critical));
        REQUIRE(replaced->phase() == iphase_twophase);
        CHECK_THAT(replaced->Q(), Catch::Matchers::WithinAbs(0.503, 0.01));
    }

    std::shared_ptr<AbstractState> PR(AbstractState::factory("PR", "Nitrogen&Ammonia"));
    PR->set_mole_fractions(std::vector<double>{0.004255458696222689, 1 - 0.004255458696222689});
    PR->update(PT_INPUTS, 11377500.556174954, 404.3890946783526);
    REQUIRE(PR->phase() == iphase_twophase);
    CHECK_THAT(PR->Q(), Catch::Matchers::WithinAbs(0.094, 0.001));
}

#endif
