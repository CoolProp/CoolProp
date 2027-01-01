// HelmholtzDensityBatch (SIMD residual Helmholtz energy over densities) and the HEOS fast_evaluate
// built on it.  update() and all() are the reference throughout.
#include "CoolProp/detail/tools.h"

#if defined(ENABLE_CATCH)

#    include "Backends/Helmholtz/HelmholtzEOSMixtureBackend.h"
#    include "CoolProp/AbstractState.h"
#    include "CoolProp/Configuration.h"
#    include "CoolProp/CoolProp.h"
#    include "CoolProp/Exceptions.h"
#    include "CoolProp/fluids/HelmholtzDensityBatch.h"

#    include <catch2/catch_all.hpp>

#    include <algorithm>
#    include <array>
#    include <cmath>
#    include <cstdlib>
#    include <limits>
#    include <memory>
#    include <random>
#    include <string>
#    include <vector>

// Loop indexes over vectors sized in the same test
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

using namespace CoolProp;

namespace {

const std::vector<parameters> all_outputs = {iT,      iP,       iDmolar, iDmass,      iQ,     iHmolar,         iHmass,         iSmolar,
                                             iSmass,  iUmolar,  iUmass,  iGmolar,     iGmass, iHelmholtzmolar, iHelmholtzmass, iCvmolar,
                                             iCvmass, iCpmolar, iCpmass, ispeed_sound};
const std::vector<parameters> homogeneous_only = {iCvmolar, iCvmass, iCpmolar, iCpmass, ispeed_sound};

bool contains(const std::vector<parameters>& v, parameters key) {
    return std::find(v.begin(), v.end(), key) != v.end();
}

struct BatchResult
{
    std::vector<double> out;
    std::vector<int> status;
};
BatchResult evaluate(AbstractState& AS, const std::vector<double>& rho, const std::vector<double>& T,
                     const std::vector<parameters>& outputs = all_outputs, input_pairs pair = DmolarT_INPUTS, phases phase = iphase_not_imposed) {
    BatchResult r{std::vector<double>(rho.size() * outputs.size(), 12345.0), std::vector<int>(rho.size(), -1)};
    AS.fast_evaluate(pair, rho.data(), T.data(), rho.size(), outputs.data(), outputs.size(), r.out.data(), r.out.size(), r.status.data(),
                     r.status.size(), phase);
    return r;
}

/// The same points in an order where neighbors have different temperatures, results back in the order given
BatchResult evaluate_shuffled(AbstractState& AS, const std::vector<double>& rho, const std::vector<double>& T,
                              const std::vector<parameters>& outputs = all_outputs, input_pairs pair = DmolarT_INPUTS,
                              phases phase = iphase_not_imposed) {
    std::vector<std::size_t> at(rho.size());
    for (std::size_t i = 0; i < at.size(); ++i)
        at[i] = i;
    std::mt19937 gen(7);  // NOLINT(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp): the same points every run
    std::shuffle(at.begin(), at.end(), gen);
    std::vector<double> rho2(rho.size()), T2(rho.size());
    for (std::size_t i = 0; i < at.size(); ++i) {
        rho2[i] = rho[at[i]];
        T2[i] = T[at[i]];
    }
    const BatchResult r = evaluate(AS, rho2, T2, outputs, pair, phase);
    BatchResult back = r;
    for (std::size_t i = 0; i < at.size(); ++i) {
        back.status[at[i]] = r.status[i];
        std::copy_n(r.out.begin() + static_cast<std::ptrdiff_t>(i * outputs.size()), outputs.size(),
                    back.out.begin() + static_cast<std::ptrdiff_t>(at[i] * outputs.size()));
    }
    return back;
}

/// Size of the terms a property is summed from: the rounding of any evaluation scales with this,
/// not with the (possibly cancelled, or reference-state dependent) value
double natural_scale(AbstractState& ref, parameters key) {
    const double RT = ref.gas_constant() * ref.T(), M = ref.molar_mass();
    switch (key) {
        case iP:
            if (ref.phase() == iphase_twophase) return 0;  // psat, straight from the superancillary
            return ref.rhomolar() * RT * (1 + std::abs(ref.delta() * ref.dalphar_dDelta()));
        case iHmolar:
        case iUmolar:
        case iGmolar:
        case iHelmholtzmolar:
            return 30 * RT;
        case iHmass:
        case iUmass:
        case iGmass:
        case iHelmholtzmass:
            return 30 * RT / M;
        case iSmolar:
            return 30 * ref.gas_constant();
        case iSmass:
            return 30 * ref.gas_constant() / M;
        default:
            return 0;
    }
}

/// Compare row k of a batch with the state `ref` already holds
void check_row(const BatchResult& r, std::size_t k, AbstractState& ref, double tol, const std::vector<parameters>& outputs = all_outputs) {
    REQUIRE(r.status[k] == fast_evaluate_ok);
    const bool dome = ref.phase() == iphase_twophase;
    for (std::size_t o = 0; o < outputs.size(); ++o) {
        const parameters key = outputs[o];
        const double v = r.out[k * outputs.size() + o];
        CAPTURE(get_parameter_information(key, "short"), ref.T(), ref.rhomolar(), dome, v);
        if (key == iQ) {
            CHECK(std::abs(v - (dome ? ref.Q() : -1.0)) < 1e-12);
        } else if (dome && contains(homogeneous_only, key)) {
            CHECK(std::isnan(v));
        } else {
            const double expected = ref.keyed_output(key);
            if (std::isnan(expected)) {  // speed of sound inside the spinodal
                CHECK(std::isnan(v));
                continue;
            }
            CAPTURE(expected);
            CHECK(std::abs(v - expected) <= tol * std::max(std::abs(expected), natural_scale(ref, key)));
        }
    }
}

}  // namespace

TEST_CASE("The AVX2 density batch is available where CI requires it", "[density_batch][helmholtz]") {
    // The tests below leave out instruction sets this CPU lacks; CI sets the variable so that cannot happen unnoticed
    const char* require = std::getenv("COOLPROP_REQUIRE_AVX2");
    if (require == nullptr || std::string(require) != "1") SKIP("COOLPROP_REQUIRE_AVX2 is not 1");
    CHECK(HelmholtzDensityBatch::isa_available(HelmholtzDensityBatch::ISA::avx2));
}

TEST_CASE("HelmholtzDensityBatch agrees with all() for every instruction set", "[density_batch][helmholtz]") {
    if (!HelmholtzDensityBatch::isa_available(HelmholtzDensityBatch::ISA::baseline)) SKIP("no vector extensions in this compiler");
    // Water, CO2: non-analytic; R125: Lemmon2005; Methanol: double exponential; Propane: Gaussians; Ammonia: GaoB
    for (const std::string fluid : {"Water", "CarbonDioxide", "R125", "Methanol", "n-Propane", "Hydrogen", "Ammonia"}) {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
        auto& alphar = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).get_components().at(0).EOS().alphar;
        REQUIRE(HelmholtzDensityBatch::supported(alphar));
        std::vector<double> delta;
        for (int i = 1; i <= 37; ++i)  // not a multiple of any block size
            delta.push_back(0.09 * i);
        delta.push_back(1.0);
        delta.push_back(1e-5);
        const std::size_t N = delta.size();
        for (const auto isa : {HelmholtzDensityBatch::ISA::baseline, HelmholtzDensityBatch::ISA::avx2, HelmholtzDensityBatch::ISA::avx512}) {
            if (!HelmholtzDensityBatch::isa_available(isa)) {
                if (fluid == "Water") WARN("instruction set " << static_cast<int>(isa) << " is not available here and was not tested");
                continue;
            }
            HelmholtzDensityBatch B(alphar, isa);
            CHECK(B.matches(alphar));
            for (const double tau : {0.5, 0.97, 1.0, 1.6}) {
                std::vector<std::vector<double>> d(5, std::vector<double>(N)), s(6, std::vector<double>(N));
                B.set_tau(tau, true);
                B.delta_derivatives(delta.data(), N, 4, {d[0].data(), d[1].data(), d[2].data(), d[3].data(), d[4].data()});
                for (int kmax = 1; kmax < 4; ++kmax) {  // the lower orders have their own instantiations
                    std::vector<std::vector<double>> low(5, std::vector<double>(N, -99.0));
                    B.delta_derivatives(delta.data(), N, kmax, {low[0].data(), low[1].data(), low[2].data(), low[3].data(), low[4].data()});
                    for (int k = 0; k < 5; ++k) {
                        for (std::size_t i = 0; i < N; ++i) {
                            CAPTURE(fluid, static_cast<int>(isa), tau, delta[i], kmax, k);
                            if (k > kmax) {
                                CHECK(low[k][i] == -99.0);  // not written
                            } else {
                                CHECK(std::abs(low[k][i] - d[k][i]) <= 1e-12 * std::abs(d[k][i]));
                            }
                        }
                    }
                }
                B.second_order(delta.data(), N, {s[0].data(), s[1].data(), s[2].data(), s[3].data(), s[4].data(), s[5].data()});
                std::vector<std::array<double, 11>> ref(N);
                std::array<double, 11> scale{};
                for (std::size_t i = 0; i < N; ++i) {
                    const HelmholtzDerivatives a = alphar.all(tau, delta[i]);
                    ref[i] = {a.alphar,         a.dalphar_ddelta,   a.d2alphar_ddelta2, a.d3alphar_ddelta3,     a.d4alphar_ddelta4, a.alphar,
                              a.dalphar_ddelta, a.d2alphar_ddelta2, a.dalphar_dtau,     a.d2alphar_ddelta_dtau, a.d2alphar_dtau2};
                    if (delta[i] != 1.0) {  // the critical point's huge derivatives must not loosen the others
                        for (std::size_t q = 0; q < 11; ++q)
                            scale[q] = std::max(scale[q], std::abs(ref[i][q]));
                    }
                }
                for (std::size_t i = 0; i < N; ++i) {
                    for (std::size_t q = 0; q < 11; ++q) {
                        const double v = q < 5 ? d[q][i] : s[q - 5][i];
                        CAPTURE(fluid, static_cast<int>(isa), tau, delta[i], q, v, ref[i][q]);
                        // At low density the value itself sets the scale: nothing cancels there
                        const double size = delta[i] < 1e-3 ? std::abs(ref[i][q]) : std::max(scale[q], std::abs(ref[i][q]));
                        CHECK(std::abs(v - ref[i][q]) <= 1e-12 * size);
                    }
                }
            }
        }
    }
}

TEST_CASE("HelmholtzDensityBatch with a temperature per state agrees with all()", "[density_batch][helmholtz]") {
    if (!HelmholtzDensityBatch::isa_available(HelmholtzDensityBatch::ISA::baseline)) SKIP("no vector extensions in this compiler");
    for (const std::string fluid : {"Water", "CarbonDioxide", "R125", "Methanol", "n-Propane", "Hydrogen", "Ammonia"}) {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
        auto& alphar = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).get_components().at(0).EOS().alphar;
        const std::vector<double> taus = {0.5, 0.97, 1.0, 1.6, 0.75};
        std::vector<double> tau, delta;
        for (int i = 0; i < 139; ++i) {  // not a multiple of any block size
            tau.push_back(taus[static_cast<std::size_t>(i) % taus.size()]);
            delta.push_back(i == 7 ? 1.0 : 0.024 * (i + 1));  // i = 7 is at tau = 1
        }
        const std::size_t N = tau.size();
        REQUIRE(tau[7] == 1.0);
        std::vector<std::array<double, 11>> ref(N), scale(taus.size(), std::array<double, 11>{});
        for (std::size_t i = 0; i < N; ++i) {
            const HelmholtzDerivatives a = alphar.all(tau[i], delta[i]);
            ref[i] = {a.alphar,         a.dalphar_ddelta,   a.d2alphar_ddelta2, a.d3alphar_ddelta3,     a.d4alphar_ddelta4, a.alphar,
                      a.dalphar_ddelta, a.d2alphar_ddelta2, a.dalphar_dtau,     a.d2alphar_ddelta_dtau, a.d2alphar_dtau2};
            for (std::size_t q = 0; i != 7 && q < 11; ++q)
                scale[i % taus.size()][q] = std::max(scale[i % taus.size()][q], std::abs(ref[i][q]));
        }
        for (const auto isa : {HelmholtzDensityBatch::ISA::baseline, HelmholtzDensityBatch::ISA::avx2, HelmholtzDensityBatch::ISA::avx512}) {
            if (!HelmholtzDensityBatch::isa_available(isa)) continue;  // reported by the test above
            HelmholtzDensityBatch B(alphar, isa);
            for (int kmax = 1; kmax <= 5; ++kmax) {  // 5: the second-order set
                std::vector<std::vector<double>> d(6, std::vector<double>(N, -99.0));
                if (kmax == 5) {
                    B.mixed_second_order(tau.data(), delta.data(), N, {d[0].data(), d[1].data(), d[2].data(), d[3].data(), d[4].data(), d[5].data()});
                } else {
                    B.mixed_delta_derivatives(tau.data(), delta.data(), N, kmax, {d[0].data(), d[1].data(), d[2].data(), d[3].data(), d[4].data()});
                }
                for (std::size_t q = 0; q < (kmax == 5 ? 6U : 5U); ++q) {
                    const std::size_t iq = kmax == 5 ? q + 5 : q;
                    for (std::size_t i = 0; i < N; ++i) {
                        CAPTURE(fluid, static_cast<int>(isa), tau[i], delta[i], kmax, q, d[q][i], ref[i][iq]);
                        if (q > static_cast<std::size_t>(kmax)) {
                            CHECK(d[q][i] == -99.0);  // not written
                        } else {
                            CHECK(std::abs(d[q][i] - ref[i][iq]) <= 1e-12 * std::max(scale[i % taus.size()][iq], std::abs(ref[i][iq])));
                        }
                    }
                }
            }
        }
    }
}

TEST_CASE("HEOS fast_evaluate matches update() for every pure fluid", "[density_batch][fast_evaluate]") {
    std::size_t compared = 0;
    for (const std::string& fluid : strsplit(get_global_param_string("FluidsList"), ',')) {
        CAPTURE(fluid);
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid)), ref(AbstractState::factory("HEOS", fluid));
        const bool pseudo_pure = !dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).is_pure();
        const double Tc = AS->T_critical(), rhoc = AS->rhomolar_critical(), Tt = std::max(AS->Ttriple(), 0.45 * Tc);
        std::vector<double> rho, T;
        for (const double t : {Tt + 0.3 * (Tc - Tt), 0.95 * Tc, 1.05 * Tc, 1.6 * Tc}) {
            if (pseudo_pure && t < Tc) continue;
            for (const double d : {1e-6, 1e-3, 0.05, 0.3, 0.9, 1.4, 2.0, 2.6}) {
                rho.push_back(d * rhoc);
                T.push_back(t);
            }
        }
        const BatchResult r = evaluate(*AS, rho, T), mixed = evaluate_shuffled(*AS, rho, T);
        for (std::size_t k = 0; k < rho.size(); ++k) {
            ref->update(DmolarT_INPUTS, rho[k], T[k]);
            check_row(r, k, *ref, 1e-11);
            check_row(mixed, k, *ref, 1e-11);
            ++compared;
        }
    }
    CHECK(compared > 3000);
}

TEST_CASE("HEOS fast_evaluate uses the SIMD kernel and keeps its tables", "[density_batch][fast_evaluate]") {
    // The scalar fallback and a rebuild on every call give the right numbers too, only slowly
    if (!HelmholtzDensityBatch::isa_available(HelmholtzDensityBatch::ISA::baseline)) SKIP("no vector extensions in this compiler");
    std::vector<std::string> fallback;
    for (const std::string& fluid : strsplit(get_global_param_string("FluidsList"), ',')) {
        CAPTURE(fluid);
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
        auto& H = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS);
        CHECK(H.get_density_batch() == nullptr);
        evaluate(*AS, {H.rhomolar_critical()}, {1.5 * H.T_critical()});
        if (H.get_density_batch() == nullptr) {
            fallback.push_back(fluid);
            continue;
        }
        evaluate(*AS, {H.rhomolar_critical()}, {1.6 * H.T_critical()});
        CHECK(H.get_density_batch_builds() == 1);
        H.get_components().at(0).EOS().alphar.GenExp.elements.at(0).n *= 1.01;
        evaluate(*AS, {H.rhomolar_critical()}, {1.6 * H.T_critical()});
        CHECK(H.get_density_batch_builds() == 2);
    }
    CHECK(fallback == std::vector<std::string>{});
}

TEST_CASE("HEOS fast_evaluate fails where update() throws, down to very low temperature", "[density_batch][fast_evaluate]") {
    // Below the triple point the superancillary is extrapolated and can give unusable saturation states
    std::size_t nfail = 0, nok = 0;
    for (const std::string& fluid : strsplit(get_global_param_string("FluidsList"), ',')) {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid)), ref(AbstractState::factory("HEOS", fluid));
        if (!dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).is_pure()) continue;
        std::vector<double> rho, T;
        for (int i = 1; i <= 19; ++i) {
            for (const double d : {1.0, 6.0}) {
                rho.push_back(d * AS->rhomolar_reducing());
                T.push_back(0.05 * i * AS->T_critical());
            }
        }
        for (const auto& outputs : {std::vector<parameters>{iP}, std::vector<parameters>{iP, iHmolar, iSmolar}}) {
            const BatchResult r = evaluate(*AS, rho, T, outputs), mixed = evaluate_shuffled(*AS, rho, T, outputs);
            CHECK(mixed.status == r.status);
            for (std::size_t k = 0; k < rho.size(); ++k) {
                bool ok = true;
                try {
                    ref->update(DmolarT_INPUTS, rho[k], T[k]);
                    for (const parameters key : outputs)
                        ok = ok && std::isfinite(ref->keyed_output(key));
                } catch (const std::exception&) {
                    ok = false;
                }
                CAPTURE(fluid, T[k], rho[k], outputs.size(), ok);
                if (ok) {
                    ++nok;
                    CHECK(r.status[k] == fast_evaluate_ok);
                } else {
                    ++nfail;
                    CHECK(r.status[k] == fast_evaluate_out_of_range);
                }
                for (std::size_t o = 0; o < outputs.size(); ++o) {
                    CHECK(std::isfinite(r.out[k * outputs.size() + o]) == ok);
                    CHECK(std::isfinite(mixed.out[k * outputs.size() + o]) == ok);
                }
            }
        }
    }
    // An invalid saturation state must fail the dome points of every internal chunk, and only those
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "R134a"));
    const double T0 = 0.1 * AS->T_critical(), rhor = AS->rhomolar_reducing();
    std::vector<double> rho(300), T(300, T0);
    for (std::size_t k = 0; k < rho.size(); ++k)
        rho[k] = (k < 140 || k % 3 == 0) ? 1e4 * rhor : (k % 3 == 1 ? 6 * rhor : -1.0);
    const BatchResult many = evaluate(*AS, rho, T, {iP, iHmolar});
    for (std::size_t k = 0; k < rho.size(); ++k) {
        const BatchResult one = evaluate(*AS, {rho[k]}, {T0}, {iP, iHmolar});
        CAPTURE(k, rho[k]);
        CHECK(many.status[k] == one.status[0]);
        if (rho[k] == 6 * rhor) CHECK(many.status[k] == fast_evaluate_out_of_range);
        for (std::size_t o = 0; o < 2; ++o) {
            const double m = many.out[2 * k + o], s = one.out[o];
            CHECK(((std::isnan(m) && std::isnan(s)) || std::abs(m - s) <= 1e-12 * std::abs(s)));
        }
    }
    CHECK(nfail > 20);  // the case this test is about does occur
    CHECK(nok > 3000);
}

TEST_CASE("HEOS fast_evaluate: results do not depend on batch size or point order", "[density_batch][fast_evaluate]") {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Water")), ref(AbstractState::factory("HEOS", "Water"));
    // 300 points on one isotherm crosses the internal chunk size; 500 K crosses the dome
    for (const std::size_t N : {1, 2, 7, 8, 9, 16, 17, 127, 128, 129, 300}) {
        std::vector<double> rho(N), T(N, 500.0);
        for (std::size_t k = 0; k < N; ++k)
            rho[k] = 1.0 + 55000.0 * static_cast<double>(k) / static_cast<double>(N);
        const BatchResult r = evaluate(*AS, rho, T);
        for (std::size_t k = 0; k < N; ++k) {
            CAPTURE(N, k);
            ref->update(DmolarT_INPUTS, rho[k], T[k]);
            check_row(r, k, *ref, 1e-11);
        }
    }
    // Temperatures changing at every point, and in short runs
    std::vector<double> rho, T;
    for (int k = 0; k < 90; ++k) {
        rho.push_back(10.0 + 600.0 * k);
        const int run = k / 7;
        T.push_back(k < 45 ? 400.0 + 20 * (k % 3) : 700.0 + run);
    }
    const BatchResult r = evaluate(*AS, rho, T);
    for (std::size_t k = 0; k < rho.size(); ++k) {
        CAPTURE(k);
        ref->update(DmolarT_INPUTS, rho[k], T[k]);
        check_row(r, k, *ref, 1e-11);
    }
    // Asking only for the pressure takes a different path through the kernel
    const BatchResult p = evaluate(*AS, rho, T, {iP});
    for (std::size_t k = 0; k < rho.size(); ++k) {
        ref->update(DmolarT_INPUTS, rho[k], T[k]);
        check_row(p, k, *ref, 1e-11, {iP});
    }
    // Mass-based density
    std::vector<double> rhomass(rho);
    for (double& x : rhomass)
        x *= AS->molar_mass();
    const BatchResult m = evaluate(*AS, rhomass, T, all_outputs, DmassT_INPUTS);
    for (std::size_t k = 0; k < rho.size(); ++k) {
        ref->update(DmassT_INPUTS, rhomass[k], T[k]);
        check_row(m, k, *ref, 1e-10);
    }
}

TEST_CASE("HEOS fast_evaluate flags bad points and leaves their neighbors alone", "[density_batch][fast_evaluate]") {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Water")), ref(AbstractState::factory("HEOS", "Water"));
    const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
    const std::vector<double> rho = {100, nan, 200, 0.0, -5.0, inf, 300, 1e300, 400, 400, 400, 400, 1e-305};
    const std::vector<double> T = {700, 700, 700, 700, 700, 700, 700, 700, nan, 0.0, -300, 700, 700};
    const std::vector<bool> good = {true, false, true, false, false, false, true, false, false, false, false, true, false};
    const BatchResult r = evaluate(*AS, rho, T);
    for (std::size_t k = 0; k < rho.size(); ++k) {
        CAPTURE(k, rho[k], T[k]);
        if (good[k]) {
            ref->update(DmolarT_INPUTS, rho[k], T[k]);
            check_row(r, k, *ref, 1e-11);
        } else {
            CHECK(r.status[k] == fast_evaluate_out_of_range);
            for (std::size_t o = 0; o < all_outputs.size(); ++o)
                CHECK(std::isnan(r.out[k * all_outputs.size() + o]));
        }
    }
    // Bad points between good ones, every one at its own temperature, past the internal chunk size
    std::vector<double> rho2, T2;
    for (int k = 0; k < 300; ++k) {
        rho2.push_back(k % 7 == 3 ? rho[static_cast<std::size_t>(k) % 6] : 50.0 + 150.0 * k);
        T2.push_back(k % 11 == 5 ? (k % 2 == 0 ? nan : -300.0) : 450.0 + k);
    }
    const BatchResult r2 = evaluate(*AS, rho2, T2);
    std::size_t nbad = 0;
    for (std::size_t k = 0; k < rho2.size(); ++k) {
        CAPTURE(k, rho2[k], T2[k]);
        if (std::isfinite(rho2[k]) && rho2[k] > 0 && T2[k] > 0) {
            ref->update(DmolarT_INPUTS, rho2[k], T2[k]);
            check_row(r2, k, *ref, 1e-11);
        } else {
            ++nbad;
            CHECK(r2.status[k] == fast_evaluate_out_of_range);
            for (std::size_t o = 0; o < all_outputs.size(); ++o)
                CHECK(std::isnan(r2.out[k * all_outputs.size() + o]));
        }
    }
    CHECK(nbad > 30);
}

TEST_CASE("HEOS fast_evaluate phase handling", "[density_batch][fast_evaluate]") {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Water")), ref(AbstractState::factory("HEOS", "Water"));
    SECTION("an imposed phase gives the metastable homogeneous state, by argument or specify_phase") {
        ref->update(QT_INPUTS, 0, 500);
        const std::vector<double> rho = {0.97 * ref->rhomolar()}, T = {500};
        ref->specify_phase(iphase_liquid);
        ref->update(DmolarT_INPUTS, rho[0], T[0]);
        CHECK(ref->phase() == iphase_liquid);
        check_row(evaluate(*AS, rho, T, all_outputs, DmolarT_INPUTS, iphase_liquid), 0, *ref, 1e-11);
        AS->specify_phase(iphase_liquid);
        check_row(evaluate(*AS, rho, T), 0, *ref, 1e-11);
        AS->unspecify_phase();
        CHECK(evaluate(*AS, rho, T, {iQ}).out[0] > 0);
    }
    SECTION("the cached state is not touched") {
        AS->update(PT_INPUTS, 1e5, 300);
        const double rho0 = AS->rhomolar(), h0 = AS->hmolar();
        evaluate(*AS, {100, 30000}, {500, 800});
        CHECK(AS->T() == 300);
        CHECK(AS->p() == 1e5);
        CHECK(AS->rhomolar() == rho0);
        CHECK(AS->hmolar() == h0);
    }
    SECTION("pseudo-pure below Tc needs an imposed phase") {
        std::shared_ptr<AbstractState> air(AbstractState::factory("HEOS", "Air")), airref(AbstractState::factory("HEOS", "Air"));
        const std::vector<double> rho = {40, 40}, T = {120, 300};
        const BatchResult r = evaluate(*air, rho, T);
        CHECK(r.status[0] == fast_evaluate_unsupported_input);
        CHECK(std::isnan(r.out[1]));
        airref->update(DmolarT_INPUTS, rho[1], T[1]);
        check_row(r, 1, *airref, 1e-11);
        airref->specify_phase(iphase_gas);
        airref->update(DmolarT_INPUTS, rho[0], T[0]);
        check_row(evaluate(*air, rho, T, all_outputs, DmolarT_INPUTS, iphase_gas), 0, *airref, 1e-11);
    }
}

TEST_CASE("HEOS fast_evaluate follows changes to the EOS", "[density_batch][fast_evaluate]") {
    const std::vector<double> rho = {500, 5000}, T = {800, 800};
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Water")), ref(AbstractState::factory("HEOS", "Water"));
    const double p_before = evaluate(*AS, rho, T, {iP}).out[1];  // builds the tables
    const auto both = [&](auto&& change) {
        change(*AS);
        change(*ref);
        const BatchResult r = evaluate(*AS, rho, T);
        CHECK(r.out[all_outputs.size() + 1] != p_before);
        for (std::size_t k = 0; k < rho.size(); ++k) {
            ref->update(DmolarT_INPUTS, rho[k], T[k]);
            check_row(r, k, *ref, 1e-11);
        }
    };
    SECTION("one coefficient edited in place") {
        both([](AbstractState& A) {
            auto& G = dynamic_cast<HelmholtzEOSMixtureBackend&>(A).get_components().at(0).EOS().alphar.GenExp;
            G.elements.at(3).n *= 1.01;
            G.finish();  // for update(): the scalar kernel keeps its own copy of the coefficients
        });
    }
    SECTION("one non-analytic exponent edited in place") {
        // Near the critical point, where the non-analytic terms matter
        const std::vector<double> rc = {17900, 17000}, tc = {648, 648};
        const double before = evaluate(*AS, rc, tc, {iP}).out[0];
        for (AbstractState* A : {AS.get(), ref.get()})
            dynamic_cast<HelmholtzEOSMixtureBackend&>(*A).get_components().at(0).EOS().alphar.NonAnalytic.elements.at(0).b *= 1.1;
        const BatchResult r = evaluate(*AS, rc, tc);
        CHECK(std::abs(r.out[1] / before - 1) > 1e-9);
        for (std::size_t k = 0; k < rc.size(); ++k) {
            ref->update(DmolarT_INPUTS, rc[k], tc[k]);
            check_row(r, k, *ref, 1e-10);
        }
    }
    SECTION("each GaoB coefficient edited in place") {
        // Dense and near Tc, where these terms of ammonia matter
        const std::vector<double> rn = {13000, 20000}, tn = {410, 420};
        for (const auto member :
             {&ResidualHelmholtzGaoB::n, &ResidualHelmholtzGaoB::t, &ResidualHelmholtzGaoB::d, &ResidualHelmholtzGaoB::eta,
              &ResidualHelmholtzGaoB::beta, &ResidualHelmholtzGaoB::gamma, &ResidualHelmholtzGaoB::epsilon, &ResidualHelmholtzGaoB::b}) {
            std::shared_ptr<AbstractState> A(AbstractState::factory("HEOS", "Ammonia")), Aref(AbstractState::factory("HEOS", "Ammonia"));
            const double before = evaluate(*A, rn, tn).out[1];
            for (AbstractState* S : {A.get(), Aref.get()})
                (dynamic_cast<HelmholtzEOSMixtureBackend&>(*S).get_components().at(0).EOS().alphar.GaoB.*member).at(0) *= 1.05;
            const BatchResult r = evaluate(*A, rn, tn);
            CHECK(dynamic_cast<HelmholtzEOSMixtureBackend&>(*A).get_density_batch_builds() == 2);
            CHECK(std::isfinite(r.out[1]));
            CHECK(std::abs(r.out[1] / before - 1) > 1e-9);
            for (std::size_t k = 0; k < rn.size(); ++k) {
                Aref->update(DmolarT_INPUTS, rn[k], tn[k]);
                check_row(r, k, *Aref, 1e-10);
            }
        }
    }
    SECTION("GaoB coefficients of different lengths are an error") {
        if (!HelmholtzDensityBatch::isa_available(HelmholtzDensityBatch::ISA::baseline)) SKIP("no vector extensions in this compiler");
        std::shared_ptr<AbstractState> A(AbstractState::factory("HEOS", "Ammonia"));
        evaluate(*A, {13000}, {410}, {iP});
        dynamic_cast<HelmholtzEOSMixtureBackend&>(*A).get_components().at(0).EOS().alphar.GaoB.b.pop_back();
        CHECK_THROWS_AS(evaluate(*A, {13000}, {410}, {iP}), ValueError);
    }
    SECTION("replaced by a cubic, which has no SIMD kernel") {
        both([](AbstractState& A) { A.change_EOS(0, "SRK"); });
        CHECK(dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).get_density_batch() == nullptr);
    }
}

namespace {
/// Compare fast_evaluate with update() for a homogeneous mixture at several temperatures and densities
void check_mixture(AbstractState& AS, AbstractState& ref, double tol) {
    std::vector<double> rho, T;
    AS.specify_phase(iphase_gas);
    ref.specify_phase(iphase_gas);
    for (const double t : {1.05, 1.5, 2.5}) {
        for (const double d : {1e-6, 1e-3, 0.05, 0.3, 0.7, 1.0, 1.4, 2.0, 2.5}) {
            rho.push_back(d * AS.rhomolar_reducing());
            T.push_back(t * AS.T_reducing());
        }
    }
    const BatchResult r = evaluate(AS, rho, T), p = evaluate(AS, rho, T, {iP}), mixed = evaluate_shuffled(AS, rho, T);
    for (std::size_t k = 0; k < rho.size(); ++k) {
        ref.update(DmolarT_INPUTS, rho[k], T[k]);
        check_row(r, k, ref, tol);
        check_row(mixed, k, ref, tol);
        check_row(p, k, ref, tol, {iP});
    }
}
}  // namespace

TEST_CASE("HEOS fast_evaluate matches update() for homogeneous mixtures", "[density_batch][fast_evaluate][mixture]") {
    struct Mix
    {
        std::string fluids;
        std::vector<double> x1, x2;
    };
    // A departure function; non-analytic terms in both components; GaoB, and a pair with F_ij = 0; another
    // departure function; ten components; and a component that is absent
    const std::vector<Mix> mixes = {
      {"Methane&Ethane", {0.4, 0.6}, {0.9, 0.1}},
      {"CarbonDioxide&Water", {0.3, 0.7}, {0.95, 0.05}},
      {"Ammonia&R134a", {0.4, 0.6}, {0.8, 0.2}},
      {"R32&R125", {0.7, 0.3}, {0.5, 0.5}},
      {"Methane&Nitrogen&CarbonDioxide&Ethane&n-Propane&n-Butane&IsoButane&n-Pentane&Isopentane&n-Hexane",
       {0.8, 0.02, 0.03, 0.07, 0.04, 0.01, 0.01, 0.008, 0.007, 0.005},
       {0.5, 0.1, 0.1, 0.1, 0.05, 0.05, 0.03, 0.03, 0.03, 0.01}},
      {"Methane&Ethane&Nitrogen", {0.5, 0.5, 0.0}, {0.3, 0.3, 0.4}},
    };
    for (const Mix& m : mixes) {
        CAPTURE(m.fluids);
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", m.fluids)), ref(AbstractState::factory("HEOS", m.fluids));
        for (const auto& x : {m.x1, m.x2, m.x1}) {
            AS->set_mole_fractions(x);
            ref->set_mole_fractions(x);
            check_mixture(*AS, *ref, 1e-11);
        }
        auto& H = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS);
        if (HelmholtzDensityBatch::isa_available(HelmholtzDensityBatch::ISA::baseline)) {
            REQUIRE(H.get_density_batch() != nullptr);
            CHECK(H.get_density_batch_builds() == 1);  // a new composition only changes weights
        }
    }
}

TEST_CASE("HEOS fast_evaluate follows changes to a mixture model", "[density_batch][fast_evaluate][mixture]") {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Methane&Ethane")), ref(AbstractState::factory("HEOS", "Methane&Ethane"));
    const std::vector<double> rho = {9000}, T = {320};
    for (AbstractState* A : {AS.get(), ref.get()}) {
        A->set_mole_fractions({0.4, 0.6});
        A->specify_phase(iphase_gas);
    }
    const double before = evaluate(*AS, rho, T, {iP}).out[0];
    const auto both = [&](auto&& change) {
        change(*AS);
        change(*ref);
        CHECK(std::abs(evaluate(*AS, rho, T, {iP}).out[0] / before - 1) > 1e-9);
        check_mixture(*AS, *ref, 1e-11);
    };
    SECTION("F_ij") {
        both([](AbstractState& A) { A.set_binary_interaction_double(0, 1, "Fij", 0.5); });
    }
    SECTION("F_ij set to zero") {
        both([](AbstractState& A) { A.set_binary_interaction_double(0, 1, "Fij", 0.0); });
    }
    SECTION("another departure function") {
        both([](AbstractState& A) { A.set_binary_interaction_string(0, 1, "function", "Methane-Nitrogen"); });
    }
    SECTION("a reducing parameter") {
        both([](AbstractState& A) { A.set_binary_interaction_double(0, 1, "gammaT", 1.1); });
    }
    SECTION("one component replaced by a cubic, which has no SIMD kernel") {
        both([](AbstractState& A) { A.change_EOS(0, "SRK"); });
        CHECK(dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).get_density_batch() == nullptr);
    }
    SECTION("a departure coefficient edited in place") {
        both([](AbstractState& A) {
            auto& E = dynamic_cast<HelmholtzEOSMixtureBackend&>(A).residual_helmholtz->Excess;
            auto fresh = std::make_shared<DepartureFunction>(E.DepartureFunctionMatrix.at(0).at(1)->phi);  // the library's copy is shared
            fresh->phi.elements.at(0).n *= 1.5;
            fresh->phi.finish();
            E.DepartureFunctionMatrix.at(0).at(1) = fresh;
            E.DepartureFunctionMatrix.at(1).at(0) = fresh;
        });
    }
}

TEST_CASE("HEOS fast_evaluate follows the gas-constant configuration", "[density_batch][fast_evaluate][mixture]") {
    struct Restore
    {
        bool normalize = get_config_bool(NORMALIZE_GAS_CONSTANTS);
        double R = get_config_double(R_U_CODATA);
        Restore() = default;
        Restore(const Restore&) = delete;
        Restore& operator=(const Restore&) = delete;
        Restore(Restore&&) = delete;
        Restore& operator=(Restore&&) = delete;
        ~Restore() {
            set_config_bool(NORMALIZE_GAS_CONSTANTS, normalize);
            set_config_double(R_U_CODATA, R);
        }
    } restore;
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Methane&Water")), ref(AbstractState::factory("HEOS", "Methane&Water"));
    for (AbstractState* A : {AS.get(), ref.get()})
        A->set_mole_fractions({0.4, 0.6});
    set_config_bool(NORMALIZE_GAS_CONSTANTS, true);
    check_mixture(*AS, *ref, 1e-11);  // caches the gas constant
    const double before = evaluate(*AS, {9000}, {700}, {iP}).out[0];
    SECTION("component gas constants") {
        set_config_bool(NORMALIZE_GAS_CONSTANTS, false);
    }
    SECTION("another universal constant") {
        set_config_double(R_U_CODATA, 8.4);
    }
    CHECK(std::abs(evaluate(*AS, {9000}, {700}, {iP}).out[0] / before - 1) > 1e-9);  // the setting does something
    check_mixture(*AS, *ref, 1e-11);
    check_mixture(*AS, *ref, 1e-11);  // and again, with update() not called on AS in between
}

namespace {
/// Row k of a PT batch: p as given, the density update() found, and the other outputs those of that density.
/// `ref` holds update(PT_INPUTS) with the same phase; it is moved to the density of the batch.
void check_pt_row(const BatchResult& r, std::size_t k, AbstractState& ref, double p) {
    REQUIRE(r.status[k] == fast_evaluate_ok);
    const double T = ref.T(), rho_ref = ref.rhomolar(), rho = r.out[k * all_outputs.size() + 2];
    REQUIRE(all_outputs[2] == iDmolar);
    CHECK(r.out[k * all_outputs.size() + 1] == p);
    const double RT = ref.gas_constant() * T, slope = ref.first_partial_deriv(iP, iDmolar, iT);
    CAPTURE(T, p, rho, rho_ref, slope);
    // Rounding of p moves the density by that over the slope; update() stops at a residual of 1e-8 p, before its last step
    CHECK(std::abs(rho - rho_ref) <= 1e-10 * rho_ref + 1e-12 * (natural_scale(ref, iP) + p) / std::abs(slope));
    ref.update(DmolarT_INPUTS, rho, T);
    // The batch returns p as given, so this is the residual of its density
    CHECK(std::abs(ref.p() - p) <= 1e-12 * std::max(natural_scale(ref, iP), rho * std::abs(slope)) + 1e-12 * rho * RT);
    for (std::size_t o = 0; o < all_outputs.size(); ++o) {
        const parameters key = all_outputs[o];
        if (key == iP) continue;
        const double v = r.out[k * all_outputs.size() + o], expected = key == iQ ? -1.0 : ref.keyed_output(key);
        CAPTURE(get_parameter_information(key, "short"), v, expected);
        CHECK(std::abs(v - expected) <= 1e-11 * std::max(std::abs(expected), natural_scale(ref, key)));
    }
}
}  // namespace

TEST_CASE("HEOS fast_evaluate with PT_INPUTS matches update() for every pure fluid", "[density_batch][fast_evaluate]") {
    const std::vector<phases> kinds = {iphase_gas, iphase_liquid, iphase_supercritical, iphase_supercritical_gas, iphase_supercritical_liquid};
    std::vector<std::size_t> compared(kinds.size(), 0);
    std::size_t nfallback = 0, skipped = 0;
    for (const std::string& fluid : strsplit(get_global_param_string("FluidsList"), ',')) {
        CAPTURE(fluid);
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid)), ref(AbstractState::factory("HEOS", fluid));
        const double Tc = AS->T_critical(), pc = AS->p_critical(), Tt = std::max(AS->Ttriple(), 0.45 * Tc);
        std::vector<std::vector<double>> p(kinds.size()), T(kinds.size());
        for (const double t : {Tt + 0.1 * (Tc - Tt), Tt + 0.5 * (Tc - Tt), 0.93 * Tc, 0.99 * Tc, 1.01 * Tc, 1.1 * Tc, 1.5 * Tc}) {
            for (const double pr : {1e-5, 1e-2, 0.2, 0.7, 0.97, 1.03, 1.5, 4.0, 10.0}) {
                ref->unspecify_phase();
                try {
                    ref->update(PT_INPUTS, pr * pc, t);
                } catch (const std::exception&) {
                    ++skipped;  // e.g. above the melting line
                    continue;
                }
                const auto it = std::find(kinds.begin(), kinds.end(), ref->phase());
                REQUIRE(it != kinds.end());
                p[static_cast<std::size_t>(it - kinds.begin())].push_back(pr * pc);
                T[static_cast<std::size_t>(it - kinds.begin())].push_back(t);
            }
        }
        for (std::size_t j = 0; j < kinds.size(); ++j) {
            CAPTURE(static_cast<int>(kinds[j]));
            const BatchResult r = evaluate(*AS, p[j], T[j], all_outputs, PT_INPUTS, kinds[j]);
            const BatchResult mixed = evaluate_shuffled(*AS, p[j], T[j], all_outputs, PT_INPUTS, kinds[j]);
            const BatchResult only_rho = evaluate(*AS, p[j], T[j], {iDmolar}, PT_INPUTS, kinds[j]);
            for (std::size_t k = 0; k < p[j].size(); ++k) {
                for (const BatchResult* b : {&r, &mixed}) {
                    ref->specify_phase(kinds[j]);
                    ref->update(PT_INPUTS, p[j][k], T[j][k]);
                    check_pt_row(*b, k, *ref, p[j][k]);
                }
                CHECK(only_rho.status[k] == fast_evaluate_ok);
                CHECK(std::abs(only_rho.out[k] / r.out[k * all_outputs.size() + 2] - 1) <= 1e-12);
                ++compared[j];
            }
        }
        nfallback += dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).get_fast_evaluate_fallback_count();
    }
    for (std::size_t j = 0; j < kinds.size(); ++j) {
        CAPTURE(static_cast<int>(kinds[j]));
        CHECK(compared[j] > 400);
    }
    CAPTURE(skipped, nfallback);
    CHECK(skipped < 400);
    CHECK(nfallback < 200);  // of ~24000: otherwise it is update() that is being tested
}

TEST_CASE("HEOS fast_evaluate with PT_INPUTS does what update() does wherever the phase is imposed", "[density_batch][fast_evaluate]") {
    // Inside the dome multiparameter equations have further roots with the slope and curvature of a gas or a liquid
    std::size_t nok = 0, nfail = 0, only_batch = 0;
    for (const std::string& fluid : strsplit(get_global_param_string("FluidsList"), ',')) {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid)), ref(AbstractState::factory("HEOS", fluid));
        const double Tc = AS->T_critical(), pc = AS->p_critical(), Tt = std::max(AS->Ttriple(), 0.45 * Tc);
        std::mt19937 gen(3);  // NOLINT(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp): the same points every run
        // std::uniform_real_distribution differs between standard libraries
        const auto u = [&gen] { return static_cast<double>(gen()) / 4294967296.0; };
        std::vector<double> p, T;
        for (int i = 0; i < 40; ++i) {
            T.push_back(Tt + u() * (1.3 * Tc - Tt));
            p.push_back(pc * std::pow(10.0, -4 + 5 * u()));
        }
        for (const phases ph : {iphase_gas, iphase_liquid, iphase_supercritical, iphase_supercritical_gas, iphase_supercritical_liquid}) {
            const BatchResult r = evaluate(*AS, p, T, {iDmolar}, PT_INPUTS, ph);
            ref->specify_phase(ph);
            for (std::size_t k = 0; k < p.size(); ++k) {
                CAPTURE(fluid, static_cast<int>(ph), T[k], p[k], T[k] / Tc, p[k] / pc, r.out[k]);
                bool ok = true;
                try {
                    ref->update(PT_INPUTS, p[k], T[k]);
                } catch (const std::exception&) {
                    ok = false;
                }
                const bool batch_ok = r.status[k] == fast_evaluate_ok;
                CHECK(std::isfinite(r.out[k]) == batch_ok);
                if (batch_ok && !ok) {
                    // Near the critical temperature update() gives up on a few points that do have a root
                    ++only_batch;
                    CHECK(std::abs(T[k] / Tc - 1) < 0.02);
                    ref->update(DmolarT_INPUTS, r.out[k], T[k]);
                    CHECK(std::abs(ref->p() / p[k] - 1) < 1e-9);
                } else {
                    CHECK(batch_ok == ok);
                }
                if (ok && batch_ok) CHECK(std::abs(r.out[k] / ref->rhomolar() - 1) < 1e-7);
                ++(ok ? nok : nfail);
            }
        }
    }
    CHECK(nok > 10000);
    CHECK(only_batch <= 5);
    CHECK(nfail > 100);  // the cases this test is about do occur
}

namespace {
struct DetectionCount
{
    std::size_t ok = 0, failed = 0, only_batch = 0;
};
/// PT points without an imposed phase: update() and the batch must succeed for the same ones, with the same density
void check_detection(AbstractState& AS, AbstractState& ref, const std::vector<double>& p, const std::vector<double>& T, DetectionCount& count) {
    const double Tc = AS.T_critical(), pc = AS.p_critical();
    const BatchResult r = evaluate(AS, p, T, {iDmolar}, PT_INPUTS), mixed = evaluate_shuffled(AS, p, T, {iDmolar}, PT_INPUTS);
    for (std::size_t k = 0; k < p.size(); ++k) {
        double rho = -1;
        std::string error;
        try {
            ref.update(PT_INPUTS, p[k], T[k]);
            rho = ref.rhomolar();
        } catch (const std::exception& e) {
            error = e.what();
        }
        for (const BatchResult* b : {&r, &mixed}) {
            CAPTURE(T[k], p[k], T[k] / Tc, p[k] / pc, b->out[k], rho, error);
            const bool batch_ok = b->status[k] == fast_evaluate_ok;
            CHECK(std::isfinite(b->out[k]) == batch_ok);
            if (!error.empty() && batch_ok) {  // a few points near Tc that update() gives up on
                ++count.only_batch;
                CHECK(std::abs(T[k] / Tc - 1) < 0.02);
            } else if (error.empty()) {
                CHECK(batch_ok);
                // p and the slope instead of the density itself close to the critical point
                const double slope = std::abs(ref.first_partial_deriv(iP, iDmolar, iT));
                CHECK(std::abs(b->out[k] - rho) <= 1e-7 * rho + 1e-7 * p[k] / slope);
            }
        }
        ++(error.empty() ? count.ok : count.failed);
    }
}
}  // namespace

TEST_CASE("HEOS fast_evaluate with PT_INPUTS finds the phase update() finds", "[density_batch][fast_evaluate]") {
    DetectionCount random, saturation, cold;
    std::size_t nclear = 0, nfallback = 0;
    for (const std::string& fluid : strsplit(get_global_param_string("FluidsList"), ',')) {
        CAPTURE(fluid);
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid)), ref(AbstractState::factory("HEOS", fluid));
        auto& H = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS);
        const double Tc = AS->T_critical(), pc = AS->p_critical(), Tt = AS->Ttriple();
        std::mt19937 gen(11);  // NOLINT(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp): the same points every run
        const auto u = [&gen] { return static_cast<double>(gen()) / 4294967296.0; };
        {
            std::vector<double> p, T;
            for (int i = 0; i < 150; ++i) {
                T.push_back(Tt + u() * (1.5 * Tc - Tt));
                p.push_back(pc * std::pow(10.0, -5 + 6.3 * u()));
            }
            const std::size_t before = H.get_fast_evaluate_fallback_count();
            const DetectionCount c0 = random;
            check_detection(*AS, *ref, p, T, random);
            nclear += 2 * (random.ok - c0.ok);
            nfallback += H.get_fast_evaluate_fallback_count() - before;
        }
        {  // both sides of saturation, as close as update() goes and where the tables stop deciding
            std::vector<double> p, T;
            for (int i = 0; i < 25; ++i) {
                const double t = Tt + (0.999 * Tc - Tt) * (i == 0 ? 0 : u());
                for (const int Q : {0, 1}) {
                    double ps = 0;
                    try {
                        ref->update(QT_INPUTS, Q, t);
                        ps = ref->p();
                    } catch (const std::exception&) {
                        continue;
                    }
                    for (const double e : {3e-7, 1e-5, 1e-4, 1e-3, 1e-2, 0.05}) {
                        p.insert(p.end(), {ps * (1 - e), ps * (1 + e)});
                        T.insert(T.end(), 2, t);
                    }
                }
            }
            check_detection(*AS, *ref, p, T, saturation);
        }
        {  // around the triple point, and along the melting line
            std::vector<double> p, T;
            const double ptriple = H.get_components().at(0).EOS().ptriple;
            for (const double t : {0.8, 0.91, 0.95, 0.999, 1 - 1e-5, 1.0, 1 + 1e-5, 1.001, 1.02}) {
                for (const double pr : {0.1, 0.99, 0.99995, 1.0, 1.0005, 1.01, 3.0, 1e3}) {
                    T.push_back(t * Tt);
                    p.push_back(pr * ptriple);
                }
                for (const double pr : {0.5, 0.9995, 1.0, 1.0005, 2.0}) {
                    T.push_back(t * Tt);
                    p.push_back(pr * pc);
                }
            }
            if (AS->has_melting_line()) {
                const double p0 = std::max(1.0, AS->melting_line(iP_min, iT, 0)), p1 = AS->melting_line(iP_max, iT, 0);
                for (int i = 0; i < 40; ++i) {
                    const double pm = p0 * std::pow(p1 / p0, i == 0 ? 0 : 1.02 * u());
                    double Tm = Tt;
                    try {
                        Tm = AS->melting_line(iT, iP, pm);
                    } catch (const std::exception&) {  // between its parts or past its end: update() fails at any T
                        Tm = Tt;
                    }
                    for (const double t : {Tm - 1, Tm - 0.002, Tm, Tm + 0.01, Tm * 1.0019, Tm * 1.0021, Tm * 1.2}) {
                        if (pm > 20 * pc) continue;  // far outside of most equations, where several roots exist
                        T.push_back(t);
                        p.push_back(pm);
                    }
                }
            }
            check_detection(*AS, *ref, p, T, cold);
        }
    }
    CAPTURE(random.ok, random.failed, random.only_batch, saturation.ok, saturation.failed, saturation.only_batch, cold.ok, cold.failed,
            cold.only_batch, nclear, nfallback);
    CHECK(random.ok > 15000);
    CHECK(saturation.ok > 30000);
    CHECK(saturation.failed > 1000);
    CHECK(cold.ok > 5000);
    CHECK(cold.failed > 1000);
    CHECK(random.only_batch + saturation.only_batch + cold.only_batch < 60);
    // The random points are nearly all decided by the tables.  The ones that update() rejects also count here.
    CHECK(nfallback < 2 * random.failed + nclear / 50);
}

TEST_CASE("HEOS fast_evaluate with PT_INPUTS: detected phases, all outputs", "[density_batch][fast_evaluate]") {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Water")), ref(AbstractState::factory("HEOS", "Water"));
    AS->update(PT_INPUTS, 1e5, 300);
    const double h = AS->hmolar();
    std::vector<double> p, T;
    for (const double t : {275.0, 300.0, 450.0, 600.0, 640.0, 650.0, 900.0}) {
        for (const double pr : {1e2, 1e5, 1e6, 1.5e7, 3e7, 1e8}) {
            T.push_back(t);
            p.push_back(pr);
        }
    }
    for (const phases ph : {iphase_not_imposed, iphase_unknown}) {
        const BatchResult r = evaluate(*AS, p, T, all_outputs, PT_INPUTS, ph), mixed = evaluate_shuffled(*AS, p, T, all_outputs, PT_INPUTS, ph);
        for (std::size_t k = 0; k < p.size(); ++k) {
            for (const BatchResult* b : {&r, &mixed}) {
                ref->update(PT_INPUTS, p[k], T[k]);
                check_pt_row(*b, k, *ref, p[k]);
            }
        }
    }
    CHECK(AS->T() == 300);
    CHECK(AS->hmolar() == h);
    SECTION("an unknown phase as the argument overrides a phase specified before, also where update() is used") {
        AS->specify_phase(iphase_gas);
        AS->update(QT_INPUTS, 0, 400);
        const double ps = AS->p();
        for (const double e : {1e-5, 0.1}) {
            const BatchResult r = evaluate(*AS, {ps * (1 + e)}, {400}, {iDmolar}, PT_INPUTS, iphase_unknown);
            REQUIRE(r.status[0] == fast_evaluate_ok);
            CHECK(r.out[0] > 5e4);  // the liquid
        }
    }
}

TEST_CASE("HEOS fast_evaluate with PT_INPUTS: phase tables follow the EOS and the configuration", "[density_batch][fast_evaluate]") {
    class Restore
    {
        configuration_keys key;
        bool value;

       public:
        explicit Restore(configuration_keys key) : key(key), value(get_config_bool(key)) {}
        Restore(const Restore&) = delete;
        Restore& operator=(const Restore&) = delete;
        Restore(Restore&&) = delete;
        Restore& operator=(Restore&&) = delete;
        ~Restore() {
            set_config_bool(key, value);
        }
    };
    DetectionCount count;
    std::vector<double> p, T;
    for (const double t : {200.0, 250.0, 300.0, 340.0, 360.0, 373.0, 400.0}) {
        for (int i = 0; i < 25; ++i) {
            T.push_back(t);
            p.push_back(1e3 * std::pow(1.5, i));
        }
    }
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "R134a")), ref(AbstractState::factory("HEOS", "R134a"));
    check_detection(*AS, *ref, p, T, count);
    SECTION("another EOS, whose saturation pressures differ and which has no superancillary") {
        AS->change_EOS(0, "SRK");
        ref->change_EOS(0, "SRK");
        check_detection(*AS, *ref, p, T, count);
    }
    SECTION("superancillaries off") {
        const Restore restore(ENABLE_SUPERANCILLARIES);
        set_config_bool(ENABLE_SUPERANCILLARIES, false);
        check_detection(*AS, *ref, p, T, count);
    }
    SECTION("no check of the melting line") {
        std::shared_ptr<AbstractState> W(AbstractState::factory("HEOS", "Water")), Wref(AbstractState::factory("HEOS", "Water"));
        const std::vector<double> pw = {1e5, 1e6, 5e7, 1e8}, Tw = {265, 270, 262, 255};
        DetectionCount frozen, metastable;
        check_detection(*W, *Wref, pw, Tw, frozen);
        CHECK(frozen.failed > 0);
        const Restore restore(DONT_CHECK_PROPERTY_LIMITS);
        set_config_bool(DONT_CHECK_PROPERTY_LIMITS, true);
        check_detection(*W, *Wref, pw, Tw, metastable);
        CHECK(metastable.ok > frozen.ok);
    }
    SECTION("melting line checked again after tables were built without the check") {
        // Without the check a Simon curve of several parts is extrapolated from its first part
        std::shared_ptr<AbstractState> P(AbstractState::factory("HEOS", "ParaHydrogen")), Pref(AbstractState::factory("HEOS", "ParaHydrogen"));
        std::vector<double> ps, Ts;
        for (const double pm : {1.2e8, 1.6e8, 1.94e8}) {
            const double Tm = P->melting_line(iT, iP, pm);
            for (const double t : {0.97, 0.99, 0.999, 1.01}) {
                ps.push_back(pm);
                Ts.push_back(t * Tm);
            }
        }
        {
            const Restore restore(DONT_CHECK_PROPERTY_LIMITS);
            set_config_bool(DONT_CHECK_PROPERTY_LIMITS, true);
            evaluate(*P, ps, Ts, {iDmolar}, PT_INPUTS);
        }
        DetectionCount checked;
        check_detection(*P, *Pref, ps, Ts, checked);
        CHECK(checked.failed == 9);
        CHECK(checked.ok == 3);
    }
    SECTION("superancillaries off, at the stored triple-point pressure") {
        // Where that is not quite on the saturation curve, update() takes a liquid just above it
        const Restore restore(ENABLE_SUPERANCILLARIES);
        set_config_bool(ENABLE_SUPERANCILLARIES, false);
        for (const char* fluid : {"Fluorine", "Helium", "R1132(E)"}) {
            std::shared_ptr<AbstractState> A(AbstractState::factory("HEOS", fluid)), Aref(AbstractState::factory("HEOS", fluid));
            const double ptriple = dynamic_cast<HelmholtzEOSMixtureBackend&>(*A).get_components().at(0).EOS().ptriple;
            std::vector<double> ps, Ts;
            for (const double t : {1.01, 1.03, 1.05, 1.1, 1.15}) {
                for (const double pr : {0.99, 0.99995, 1.00007, 1.001, 1.003, 1.02}) {
                    Ts.push_back(t * A->Ttriple());
                    ps.push_back(pr * ptriple);
                }
            }
            check_detection(*A, *Aref, ps, Ts, count);
        }
    }
    CHECK(count.ok > 100);
}

TEST_CASE("HEOS fast_evaluate with PT_INPUTS never takes a short step for a root", "[density_batch][fast_evaluate]") {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Water")), ref(AbstractState::factory("HEOS", "Water"));
    struct Point
    {
        double T, p;
        phases phase;
    };
    // Each once gave a density far from p: the curvature of the non-analytic terms at the critical density, and a
    // slope that vanishes at the spinodal
    for (const Point& x : {Point{295.2680015, 440102876.8, iphase_supercritical}, Point{295.2680015, 440102876.8, iphase_supercritical_gas},
                           Point{582.38639999998861, 17313216.624839507, iphase_gas}}) {
        CAPTURE(x.T, x.p, static_cast<int>(x.phase));
        const BatchResult r = evaluate(*AS, {x.p}, {x.T}, {iDmolar}, PT_INPUTS, x.phase);
        REQUIRE(r.status[0] == fast_evaluate_ok);
        ref->specify_phase(iphase_gas);  // homogeneous, whatever the density
        ref->update(DmolarT_INPUTS, r.out[0], x.T);
        CHECK(std::abs(ref->p() / x.p - 1) < 1e-7);
    }
}

TEST_CASE("HEOS fast_evaluate with PT_INPUTS and no ancillary fails or falls back point by point", "[density_batch][fast_evaluate]") {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "R134a"));
    auto& anc = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).get_components().at(0).ancillaries;
    anc.rhoL = SaturationAncillaryFunction();
    anc.rhoV = SaturationAncillaryFunction();
    BatchResult r;
    REQUIRE_NOTHROW(r = evaluate(*AS, {3e6, 3e6}, {300, 310}, {iDmolar}, PT_INPUTS, iphase_liquid));
    CHECK(r.status == std::vector<int>(2, fast_evaluate_out_of_range));
    REQUIRE_NOTHROW(r = evaluate(*AS, {1e5, 1e5}, {300, 310}, {iDmolar}, PT_INPUTS, iphase_gas));
    CHECK(r.status == std::vector<int>(2, fast_evaluate_ok));
}

TEST_CASE("HEOS fast_evaluate: a saturation density is not in the dome", "[density_batch][fast_evaluate]") {
    // One rounding on the way to the vapor fraction is enough to put it there, and cp, cv and w are then NaN
    const std::vector<parameters> outputs = {iQ, iCpmolar};
    std::size_t compared = 0;
    for (const std::string& fluid : strsplit(get_global_param_string("FluidsList"), ',')) {
        CAPTURE(fluid);
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
        if (!dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).is_pure()) continue;
        const double Tc = AS->T_critical(), Tt = std::max(AS->Ttriple(), 0.45 * Tc);
        std::vector<double> rho, T;
        for (int i = 1; i < 40; ++i) {
            const double t = Tt + (0.98 * Tc - Tt) * i / 40;
            AS->update(QT_INPUTS, 0, t);
            rho.push_back(AS->saturated_liquid_keyed_output(iDmolar));
            rho.push_back(AS->saturated_vapor_keyed_output(iDmolar));
            T.insert(T.end(), 2, t);
        }
        for (const BatchResult& r : {evaluate(*AS, rho, T, outputs), evaluate_shuffled(*AS, rho, T, outputs)}) {
            for (std::size_t k = 0; k < rho.size(); ++k) {
                CAPTURE(T[k], rho[k]);
                CHECK(r.status[k] == fast_evaluate_ok);
                CHECK(r.out[2 * k] == -1);
                CHECK(std::isfinite(r.out[2 * k + 1]));
                ++compared;
            }
        }
    }
    CHECK(compared > 15000);
}

TEST_CASE("HEOS fast_evaluate with PT_INPUTS: batch sizes, bad points and state", "[density_batch][fast_evaluate]") {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Water")), ref(AbstractState::factory("HEOS", "Water"));
    const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
    AS->update(PT_INPUTS, 1e5, 300);
    const double h = AS->hmolar(), rho = AS->rhomolar();
    AS->specify_phase(iphase_liquid);  // the phase can come from here
    ref->specify_phase(iphase_liquid);
    for (const bool one_T : {true, false}) {
        for (const std::size_t N : {1, 2, 7, 8, 9, 16, 17, 127, 128, 129, 300}) {
            std::vector<double> p(N), T(N);
            for (std::size_t k = 0; k < N; ++k) {
                p[k] = 2e6 + 5e4 * static_cast<double>(k);
                T[k] = one_T ? 400.0 : 300.0 + 0.5 * static_cast<double>(k);
                if (N > 16 && k % 9 == 4) p[k] = std::vector<double>{nan, 0.0, -1e5, inf}[k % 4];
                if (!one_T && N > 16 && k % 10 == 7) T[k] = std::vector<double>{nan, 0.0, -300, inf}[k % 4];
            }
            const BatchResult r = evaluate(*AS, p, T, all_outputs, PT_INPUTS);
            for (std::size_t k = 0; k < N; ++k) {
                CAPTURE(one_T, N, k, p[k], T[k]);
                if (std::isfinite(p[k]) && p[k] > 0 && std::isfinite(T[k]) && T[k] > 0) {
                    ref->update(PT_INPUTS, p[k], T[k]);
                    check_pt_row(r, k, *ref, p[k]);
                } else {
                    CHECK(r.status[k] == fast_evaluate_out_of_range);
                    for (std::size_t o = 0; o < all_outputs.size(); ++o)
                        CHECK(std::isnan(r.out[k * all_outputs.size() + o]));
                }
            }
        }
    }
    CHECK(AS->T() == 300);
    CHECK(AS->p() == 1e5);
    CHECK(AS->rhomolar() == rho);
    CHECK(AS->hmolar() == h);
}

TEST_CASE("HEOS fast_evaluate with PT_INPUTS falls back to update() without touching the state", "[density_batch][fast_evaluate]") {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Water")), ref(AbstractState::factory("HEOS", "Water"));
    auto& H = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS);
    const double Tc = AS->T_critical(), pc = AS->p_critical();
    AS->update(PT_INPUTS, 1e5, 300);
    const double h = AS->hmolar(), rho = AS->rhomolar();
    SECTION("the critical point, where update() returns the critical density") {
        const BatchResult r = evaluate(*AS, {1.2 * pc, pc, 1.3 * pc}, {1.1 * Tc, Tc, 1.1 * Tc}, {iDmolar}, PT_INPUTS, iphase_supercritical);
        REQUIRE(r.status == std::vector<int>(3, fast_evaluate_ok));
        CHECK(r.out[1] == AS->rhomolar_critical());
        CHECK(H.get_fast_evaluate_fallback_count() == 1);
    }
    SECTION("an imposed phase that does not exist there: what update() does") {
        // Liquid far above psat is no gas; gas far below psat is no liquid
        const std::vector<double> p = {5e7, 1e6, 5e7}, T = {400, 500, 450};
        const BatchResult r = evaluate(*AS, p, T, {iDmolar}, PT_INPUTS, iphase_gas);
        ref->specify_phase(iphase_gas);
        for (std::size_t k = 0; k < p.size(); ++k) {
            CAPTURE(k);
            bool ok = true;
            try {
                ref->update(PT_INPUTS, p[k], T[k]);
            } catch (const std::exception&) {
                ok = false;
            }
            CHECK((r.status[k] == fast_evaluate_ok) == ok);
            if (ok) {
                CHECK(std::abs(r.out[k] / ref->rhomolar() - 1) < 1e-8);
            } else {
                CHECK(std::isnan(r.out[k]));
            }
        }
        CHECK(H.get_fast_evaluate_fallback_count() >= 2);
    }
    SECTION("near the critical point") {
        ref->specify_phase(iphase_supercritical);
        for (const double e : {1e-3, 1e-5, 1e-7}) {
            const std::vector<double> p = {pc * (1 + e), pc * (1 + 20 * e)}, T = {Tc * (1 + e), Tc * (1 + 2 * e)};
            const BatchResult r = evaluate(*AS, p, T, {iDmolar}, PT_INPUTS, iphase_supercritical);
            for (std::size_t k = 0; k < p.size(); ++k) {
                CAPTURE(e, k);
                REQUIRE(r.status[k] == fast_evaluate_ok);
                // p hardly depends on the density here, so p is what can be checked, to what update() itself achieves
                ref->update(DmolarT_INPUTS, r.out[k], T[k]);
                CHECK(std::abs(ref->p() / p[k] - 1) < 1e-8);
            }
        }
    }
    CHECK(AS->T() == 300);
    CHECK(AS->p() == 1e5);
    CHECK(AS->rhomolar() == rho);
    CHECK(AS->hmolar() == h);
}

TEST_CASE("HEOS fast_evaluate with PT_INPUTS follows changes to the EOS", "[density_batch][fast_evaluate]") {
    const std::vector<double> p = {1e6, 3e7, 5e7}, T = {800, 820, 820};
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Water")), ref(AbstractState::factory("HEOS", "Water"));
    const double before = evaluate(*AS, p, T, {iDmolar}, PT_INPUTS, iphase_supercritical).out[1];
    const auto both = [&](auto&& change) {
        change(*AS);
        change(*ref);
        ref->specify_phase(iphase_supercritical);
        const BatchResult r = evaluate(*AS, p, T, all_outputs, PT_INPUTS, iphase_supercritical);
        CHECK(std::abs(r.out[all_outputs.size() + 2] / before - 1) > 1e-6);
        for (std::size_t k = 0; k < p.size(); ++k) {
            ref->update(PT_INPUTS, p[k], T[k]);
            check_pt_row(r, k, *ref, p[k]);
        }
    };
    SECTION("one coefficient edited in place") {
        both([](AbstractState& A) {
            auto& G = dynamic_cast<HelmholtzEOSMixtureBackend&>(A).get_components().at(0).EOS().alphar.GenExp;
            G.elements.at(0).n *= 1.01;
            G.finish();
        });
    }
    SECTION("replaced by a cubic, which has no SIMD kernel") {
        both([](AbstractState& A) { A.change_EOS(0, "SRK"); });
        CHECK(dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).get_density_batch() == nullptr);
    }
}

TEST_CASE("HEOS fast_evaluate rejects misuse", "[density_batch][fast_evaluate]") {
    const double rho = 100, T = 500;
    const parameters P = iP, visc = iviscosity;
    double out = 0;
    int st = 0;
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Water"));
    CHECK_THROWS_AS(AS->fast_evaluate(HmolarP_INPUTS, &rho, &T, 1, &P, 1, &out, 1, &st, 1), ValueError);
    CHECK_THROWS_AS(AS->fast_evaluate(DmolarT_INPUTS, &rho, &T, 1, &visc, 1, &out, 1, &st, 1), ValueError);
    CHECK_THROWS_AS(AS->fast_evaluate(DmolarT_INPUTS, &rho, &T, 1, &P, 1, &out, 0, &st, 1), ValueError);
    CHECK_THROWS_AS(AS->fast_evaluate(DmolarT_INPUTS, &rho, &T, 1, &P, 1, &out, 1, &st, 0), ValueError);
    CHECK_THROWS_AS(AS->fast_evaluate(DmolarT_INPUTS, nullptr, &T, 1, &P, 1, &out, 1, &st, 1), ValueError);
    CHECK_NOTHROW(AS->fast_evaluate(DmolarT_INPUTS, nullptr, nullptr, 0, &P, 1, nullptr, 0, nullptr, 0));

    std::shared_ptr<AbstractState> mix(AbstractState::factory("HEOS", "Methane&Ethane"));
    CHECK_THROWS_AS(mix->fast_evaluate(DmolarT_INPUTS, &rho, &T, 1, &P, 1, &out, 1, &st, 1, iphase_gas), ValueError);  // no composition
    mix->set_mole_fractions({0.5, 0.5});
    for (const phases ph : {iphase_not_imposed, iphase_twophase, iphase_unknown})
        CHECK_THROWS_AS(mix->fast_evaluate(DmolarT_INPUTS, &rho, &T, 1, &P, 1, &out, 1, &st, 1, ph), ValueError);
    CHECK_NOTHROW(mix->fast_evaluate(DmolarT_INPUTS, &rho, &T, 1, &P, 1, &out, 1, &st, 1, iphase_gas));
    CHECK_THROWS_AS(mix->fast_evaluate(PT_INPUTS, &rho, &T, 1, &P, 1, &out, 1, &st, 1, iphase_gas), ValueError);
    for (const phases ph : {iphase_twophase, iphase_critical_point})
        CHECK_THROWS_AS(AS->fast_evaluate(PT_INPUTS, &rho, &T, 1, &P, 1, &out, 1, &st, 1, ph), ValueError);
    CHECK_NOTHROW(AS->fast_evaluate(PT_INPUTS, &rho, &T, 1, &P, 1, &out, 1, &st, 1, iphase_gas));
    CHECK_THROWS_AS(AS->fast_evaluate(HmolarP_INPUTS, &rho, &T, 1, &P, 1, &out, 1, &st, 1, iphase_gas), ValueError);
    std::shared_ptr<AbstractState> srk(AbstractState::factory("SRK", "Water")), gerg(AbstractState::factory("GERG2008", "Methane"));
    for (const auto& A : {srk, gerg}) {
        CHECK_THROWS_AS(A->fast_evaluate(DmolarT_INPUTS, &rho, &T, 1, &P, 1, &out, 1, &st, 1), NotImplementedError);
    }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

#endif
