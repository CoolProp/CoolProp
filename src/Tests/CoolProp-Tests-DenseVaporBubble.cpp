// Bubble points at which the vapor is dense enough for d2p/drho2 > 0 (GH #3658).
//
// solver_rho_Tp takes d2p/drho2 > 0 as the sign of a liquid root when a gas is requested, and restarts from a tiny
// density.  Along these bubble lines the rejected root is the vapor and the restart diverges.
//
// The states are checked against the definition of a bubble point, not only against stored pressures.

#if defined(ENABLE_CATCH)

#    include <catch2/catch_all.hpp>

#    include "CoolProp/AbstractState.h"
#    include "CoolProp/DataStructures.h"
#    include "Backends/Helmholtz/HelmholtzEOSMixtureBackend.h"

#    include <algorithm>
#    include <cmath>
#    include <memory>
#    include <string>
#    include <vector>

using namespace CoolProp;

namespace {

const char* const condensate = "Methane&Ethane&Propane&n-Butane&n-Pentane&n-Hexane&n-Heptane&n-Octane";
const std::vector<double> z_condensate = {0.70, 0.08, 0.05, 0.04, 0.03, 0.03, 0.04, 0.03};
const char* const binary = "Methane&n-Pentane";
const std::vector<double> z_binary = {0.8, 0.2};

std::shared_ptr<AbstractState> make(const std::string& backend, const char* fluids, const std::vector<double>& z) {
    std::shared_ptr<AbstractState> AS(AbstractState::factory(backend, fluids));
    AS->set_mole_fractions(z);
    return AS;
}

// Equal pressure and fugacities in two phases that differ, evaluated on a fresh state
void check_bubble_point(AbstractState& AS, const std::string& backend, const char* fluids, const std::vector<double>& z) {
    const std::vector<double> x = AS.mole_fractions_liquid_double(), y = AS.mole_fractions_vapor_double();
    const double T = AS.T(), p = AS.p();
    auto L = make(backend, fluids, x), V = make(backend, fluids, y);
    // Imposed phases, so that the densities are evaluated as they are and not passed through a stability test
    L->specify_phase(iphase_liquid);
    V->specify_phase(iphase_gas);
    L->update(DmolarT_INPUTS, AS.saturated_liquid_keyed_output(iDmolar), T);
    V->update(DmolarT_INPUTS, AS.saturated_vapor_keyed_output(iDmolar), T);
    CHECK(L->p() == Catch::Approx(p).epsilon(1e-6));
    CHECK(V->p() == Catch::Approx(p).epsilon(1e-6));
    double spread = 0;
    for (std::size_t i = 0; i < z.size(); ++i) {
        CAPTURE(i);
        CHECK(x.at(i) == Catch::Approx(z.at(i)).epsilon(1e-9));
        CHECK(std::log(L->fugacity(i) / V->fugacity(i)) == Catch::Approx(0).margin(1e-6));
        spread = std::max(spread, std::abs(x.at(i) - y.at(i)));
    }
    CHECK(spread > 0.01);
}

}  // namespace

TEST_CASE("Mixture bubble points with a dense vapor", "[mixture_bubble][3658]") {
    struct Point
    {
        const char* backend;
        const char* fluids;
        std::vector<double> z;
        double T, p;  // [K], [Pa]
    };
    // Pressures: Newton's method on ln K and ln p along the bubble curve, independent of the flash (GH #3658)
    const std::vector<Point> points = {
      {"GERG2008", binary, z_binary, 250, 125.08e5},           {"GERG2008", binary, z_binary, 260, 137.27e5},
      {"GERG2008", condensate, z_condensate, 230, 96.4071e5},  {"GERG2008", condensate, z_condensate, 240, 113.4753e5},
      {"GERG2008", condensate, z_condensate, 270, 155.4829e5}, {"HEOS", condensate, z_condensate, 240, 113.1429e5},
      {"HEOS", condensate, z_condensate, 270, 155.4183e5},
    };
    for (const auto& pt : points) {
        CAPTURE(pt.backend, pt.fluids, pt.T);
        auto AS = make(pt.backend, pt.fluids, pt.z);
        REQUIRE_NOTHROW(AS->update(QT_INPUTS, 0, pt.T));
        CHECK(AS->p() == Catch::Approx(pt.p).epsilon(1e-4));
        check_bubble_point(*AS, pt.backend, pt.fluids, pt.z);

        const double p = AS->p();
        auto PQ = make(pt.backend, pt.fluids, pt.z);
        REQUIRE_NOTHROW(PQ->update(PQ_INPUTS, p, 0));
        CHECK(PQ->T() == Catch::Approx(pt.T).epsilon(1e-6));
    }
}

TEST_CASE("An imposed gas root is a dense vapor, or an error beyond a van der Waals loop", "[mixture_bubble][3658]") {
    SECTION("dense vapor of the bubble point") {
        auto AS = make("GERG2008", condensate, z_condensate);
        REQUIRE_NOTHROW(AS->update(QT_INPUTS, 0, 240));
        auto V = make("GERG2008", condensate, AS->mole_fractions_vapor_double());
        V->specify_phase(iphase_gas);
        REQUIRE_NOTHROW(V->update(PT_INPUTS, AS->p(), 240));
        CHECK(V->rhomolar() == Catch::Approx(AS->saturated_vapor_keyed_output(iDmolar)).epsilon(1e-6));
        CHECK(V->first_partial_deriv(iP, iDmolar, iT) > 0);
        // The premise of this test
        CHECK(V->second_partial_deriv(iP, iDmolar, iT, iDmolar, iT) > 0);
    }
    SECTION("compressed liquid is not returned as a gas") {
        // Subcooled n-pentane-rich liquid: the only root is on the far side of the loop
        auto AS = make("HEOS", binary, {0.02, 0.98});
        auto& H = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS);
        AS->specify_phase(iphase_liquid);
        AS->update(PT_INPUTS, 100e5, 300);
        const double rho_liquid = AS->rhomolar();
        CHECK_FALSE(H.pressure_increases_up_to(300, rho_liquid));
        AS->specify_phase(iphase_gas);
        // Seeded on the liquid root itself, which is the root the guard has to refuse
        double rho = -1;
        try {
            rho = H.solver_rho_Tp(300, 100e5, rho_liquid);
        } catch (const std::exception&) {
            rho = -1;
        }
        CHECK(rho < 0.5 * rho_liquid);
    }
}

TEST_CASE("Bubble-point flashes do not return the trivial solution", "[mixture_bubble][3658]") {
    // Where the saturation solve collapses, an error is acceptable and two equal phases are not
    int answered = 0;
    for (const std::string backend : {"GERG2008", "HEOS"}) {
        for (const bool is_binary : {true, false}) {
            const char* fluids = is_binary ? binary : condensate;
            const auto& z = is_binary ? z_binary : z_condensate;
            for (int T = 280; T <= 330; T += 10) {
                CAPTURE(backend, fluids, T);
                auto AS = make(backend, fluids, z);
                try {
                    AS->update(QT_INPUTS, 0, T);
                } catch (const std::exception&) {
                    continue;
                }
                ++answered;
                check_bubble_point(*AS, backend, fluids, z);
            }
        }
    }
    // Errors must not be the only outcome.  Eight states are answered (280 and 290 K of the condensate, 310 and 320 K of
    // the binary); the margin is for the platform dependence of the ones next to a failure.
    CHECK(answered >= 4);
}

TEST_CASE("Collapsed bubble points of methane + ethane are reported", "[mixture_bubble][3658]") {
    // Here the two phases stop up to 1.2e-2 apart in density.  The highest temperatures are near-critical.
    const char* fluids = "Methane&Ethane";
    const std::vector<double> z = {0.5, 0.5};
    for (const std::string backend : {"HEOS", "GERG2008", "PR", "SRK"}) {
        double p_previous = 0;
        int answered = 0;
        for (int T = 244; T <= 266; ++T) {
            CAPTURE(backend, T);
            auto AS = make(backend, fluids, z);
            try {
                AS->update(QT_INPUTS, 0, T);
            } catch (const std::exception&) {
                continue;
            }
            ++answered;
            const std::vector<double> x = AS->mole_fractions_liquid_double(), y = AS->mole_fractions_vapor_double();
            CAPTURE(AS->p(), x.at(0), y.at(0));
            CHECK(std::abs(x.at(0) - y.at(0)) > 5e-3);
            // The bubble pressure of all four models rises up to here; a collapsed pair falls off the curve
            if (T <= 258) {
                CHECK(AS->p() > p_previous);
            }
            p_previous = AS->p();
        }
        CAPTURE(backend);
        CHECK(answered >= 4);
    }
}

TEST_CASE("A collapsed PQ flash is reported", "[mixture_bubble][3658]") {
    // The bubble point is at 290 K; without the check the flash returned two equal phases near 390 K
    const double p = 175.8195e5;
    auto AS = make("GERG2008", condensate, z_condensate);
    double T = 290;
    try {
        AS->update(PQ_INPUTS, p, 0);
        T = AS->T();
    } catch (const std::exception&) {
        T = 290;  // an error is acceptable
    }
    CHECK(T == Catch::Approx(290).margin(0.01));
}

#endif
