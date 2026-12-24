// Regression tests for pure-fluid P+H and P+T flashes close to the critical point.
//
// Two independent defects of HelmholtzEOSMixtureBackend::solver_rho_Tp:
//  * the liquid-density ancillary is NaN above its own reducing temperature, which lies below Tc for several
//    fluids, so the flash raised "p is not a valid number";
//  * just above Tc the SRK-seeded Householder4 iteration could return a spurious dense root, onto which the
//    P+H flash then converged without raising.

#if defined(ENABLE_CATCH)

#    include <catch2/catch_all.hpp>

#    include <memory>
#    include <string>

#    include "CoolProp/AbstractState.h"
#    include "CoolProp/DataStructures.h"

TEST_CASE("Pure-fluid HmassP flash round-trips near the critical point", "[flash][near_critical]") {
    struct Case
    {
        std::string fluid{};
        double T{}, rhomass{};
    };
    const auto c = GENERATE(Case{"R40", 417.3018, 427.1},       // ancillary NaN window
                            Case{"Methanol", 512.8661, 337.8},  // ancillary NaN window
                            Case{"R12", 385.12, 678.0},         // spurious dense root
                            Case{"R152A", 386.4149, 450.8});    // spurious dense root
    CAPTURE(c.fluid, c.T, c.rhomass);

    std::shared_ptr<CoolProp::AbstractState> ref(CoolProp::AbstractState::factory("HEOS", c.fluid));
    ref->update(CoolProp::DmassT_INPUTS, c.rhomass, c.T);

    std::shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory("HEOS", c.fluid));
    REQUIRE_NOTHROW(AS->update(CoolProp::HmassP_INPUTS, ref->hmass(), ref->p()));

    CHECK(AS->T() == Catch::Approx(c.T).margin(1e-5));
    CHECK(AS->rhomass() == Catch::Approx(c.rhomass).epsilon(1e-4));
}

TEST_CASE("Pure-fluid PT flash does not return a spurious dense root just above Tc", "[flash][near_critical]") {
    std::shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory("HEOS", "R12"));
    AS->update(CoolProp::DmassT_INPUTS, 678.0, 385.12);
    const double p = AS->p();

    // Returned 5099.8 kg/m^3 before the fix; the neighbouring temperatures give about 677.5 kg/m^3.
    AS->update(CoolProp::PT_INPUTS, p, 385.121775);
    CHECK(AS->rhomass() == Catch::Approx(677.5).epsilon(1e-3));
}

#endif
