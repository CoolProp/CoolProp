// Accuracy check and timing for the HelmholtzDensityBatch prototype, built as COOLPROP_MY_MAIN:
//   cmake -S . -B build-batch -DCMAKE_BUILD_TYPE=Release -DCOOLPROP_MY_MAIN=<abs path to this file>
//   cmake --build build-batch --target Main
//   ./build-batch/Main           timing (pin it: taskset -c 2)
//   ./build-batch/Main mixed     timing with every state at its own temperature; checkmixed: its accuracy
//   ./build-batch/Main pt        fast_evaluate against update(), PT and DT inputs, scattered temperatures; checkpt: its densities
//   ./build-batch/Main check     compare with the scalar all() for every fluid, and with update() for some mixtures
#include "Backends/Helmholtz/HelmholtzEOSMixtureBackend.h"
#include "CoolProp/AbstractState.h"
#include "CoolProp/CoolProp.h"
#include "CoolProp/fluids/HelmholtzDensityBatch.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace CoolProp;
using Batch = HelmholtzDensityBatch;

namespace {
volatile double g_sink = 0;

const char* name(Batch::ISA i) {
    return i == Batch::ISA::avx512 ? "avx512" : i == Batch::ISA::avx2 ? "avx2" : "baseline";
}
std::vector<Batch::ISA> isas() {
    std::vector<Batch::ISA> v;
    for (auto i : {Batch::ISA::baseline, Batch::ISA::avx2, Batch::ISA::avx512})
        if (Batch::isa_available(i)) v.push_back(i);
    return v;
}

/// Best ns per call of body(), which makes `ncalls` calls
template <class F>
double best_ns(const F& body, double ncalls) {
    using clk = std::chrono::steady_clock;
    const auto once = [&](int reps) {
        const auto t0 = clk::now();
        for (int r = 0; r < reps; ++r)
            body();
        return std::chrono::duration<double, std::nano>(clk::now() - t0).count();
    };
    int reps = 1;
    while (once(reps) < 2e7)
        reps *= 2;
    double best = 1e300;
    for (int k = 0; k < 9; ++k)
        best = std::min(best, once(reps) / (reps * ncalls));
    return best;
}

struct Mixture
{
    std::string fluids{};
    std::vector<double> x{};
};
std::vector<Mixture> mixtures() {
    return {{"Methane&Ethane", {0.4, 0.6}},
            {"CarbonDioxide&Water", {0.3, 0.7}},
            {"Ammonia&R134a", {0.4, 0.6}},
            {"Methane&Nitrogen&CarbonDioxide&Ethane&n-Propane&n-Butane&IsoButane&n-Pentane&Isopentane&n-Hexane",
             {0.8, 0.02, 0.03, 0.07, 0.04, 0.01, 0.01, 0.008, 0.007, 0.005}}};
}

/// fast_evaluate (best instruction set) against update() for homogeneous mixtures: the number of bad ones
int check_mixtures() {
    int nbad = 0;
    for (const Mixture& m : mixtures()) {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", m.fluids));
        AS->set_mole_fractions(m.x);
        AS->specify_phase(iphase_gas);
        const std::vector<parameters> outs = {iP, iHmolar, iSmolar, iCvmolar};
        std::vector<double> rho, T;
        for (const double t : {1.05, 1.5, 2.5}) {
            for (int i = 1; i <= 40; ++i) {
                rho.push_back(0.06 * i * AS->rhomolar_reducing());
                T.push_back(t * AS->T_reducing());
            }
        }
        std::vector<double> out(rho.size() * outs.size());
        std::vector<int> st(rho.size());
        AS->fast_evaluate(DmolarT_INPUTS, rho.data(), T.data(), rho.size(), outs.data(), outs.size(), out.data(), out.size(), st.data(), st.size());
        double worst = 0;
        bool bad = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).get_density_batch() == nullptr;
        for (std::size_t k = 0; k < rho.size(); ++k) {
            AS->update(DmolarT_INPUTS, rho[k], T[k]);
            bad = bad || st[k] != fast_evaluate_ok;
            const double RT = AS->gas_constant() * T[k];
            const std::vector<double> scale = {rho[k] * RT * (1 + std::abs(AS->delta() * AS->dalphar_dDelta())), 30 * RT, 30 * AS->gas_constant(),
                                               AS->gas_constant()};
            for (std::size_t o = 0; o < outs.size(); ++o) {
                const double v = AS->keyed_output(outs[o]), e = std::abs(out[k * outs.size() + o] - v) / std::max(std::abs(v), scale[o]);
                bad = bad || !(e <= 1e-11);
                worst = std::max(worst, e);
            }
        }
        std::printf("mixture %-24.24s %s worst %.1e%s\n", m.fluids.c_str(), name(Batch::best_isa()), worst, bad ? "  BAD" : "");
        nbad += bad ? 1 : 0;
    }
    return nbad;
}

/// fast_evaluate against an update() loop for homogeneous mixtures, phase imposed for both
void time_mixtures() {
    for (const Mixture& m : mixtures()) {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", m.fluids));
        AS->set_mole_fractions(m.x);
        AS->specify_phase(iphase_gas);
        constexpr std::size_t Nmax = 960;
        std::vector<double> rho(Nmax);
        const std::vector<double> T(Nmax, 1.3 * AS->T_reducing());
        for (std::size_t i = 0; i < Nmax; ++i)
            rho[i] = (1e-3 + 2.5 * (static_cast<double>(i) + 0.5) / Nmax) * AS->rhomolar_reducing();
        for (const auto& outs : {std::vector<parameters>{iP}, std::vector<parameters>{iP, iHmolar, iSmolar, iCpmolar, ispeed_sound}}) {
            const double loop = best_ns(
              [&] {
                  double s = 0;
                  for (std::size_t i = 0; i < Nmax; ++i) {
                      AS->update(DmolarT_INPUTS, rho[i], T[i]);
                      for (const auto k : outs)
                          s += AS->keyed_output(k);
                  }
                  g_sink = g_sink + s;
              },
              Nmax);
            std::printf("mixture %-20.20s %zu out  update loop %9.1f ns", m.fluids.c_str(), outs.size(), loop);
            std::vector<double> out(Nmax * outs.size());
            std::vector<int> st(Nmax);
            for (const std::size_t N : {std::size_t{1}, std::size_t{8}, std::size_t{60}, Nmax}) {
                const double t = best_ns(
                  [&] {
                      AS->fast_evaluate(DmolarT_INPUTS, rho.data(), T.data(), N, outs.data(), outs.size(), out.data(), out.size(), st.data(), N);
                      g_sink = g_sink + out[0];
                  },
                  static_cast<double>(N));
                std::printf(" | N=%zu %.1f ns %.1fx", N, t, loop / t);
            }
            std::printf("\n");
        }
    }
}

/// Largest |batch-scalar| / max(|scalar|, fieldscale) per field.  fieldscale is the largest magnitude
/// of that field over the densities of the same isotherm.
int check() {
    std::stringstream ss(get_global_param_string("FluidsList"));
    std::string fluid;
    int nok = 0, nskip = 0, nbad = 0;
    while (std::getline(ss, fluid, ',')) {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
        auto& alphar = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).get_components().at(0).EOS().alphar;
        for (auto isa : isas()) {
            std::unique_ptr<Batch> B;
            try {
                B = std::make_unique<Batch>(alphar, isa);
            } catch (const NotImplementedError&) {
                ++nskip;
                std::printf("%s was skipped\n", fluid.c_str());  // the batch supports every fluid in the library
                ++nbad;
                continue;
            }
            std::vector<double> delta;
            for (double x = 1e-6; x < 1e-2; x *= 3.7)
                delta.push_back(x);
            for (int i = 1; i <= 70; ++i)
                delta.push_back(0.05 * i);
            delta.push_back(1.0);
            delta.push_back(1 + 1e-9);
            const std::size_t N = delta.size();
            std::vector<std::vector<double>> o(5, std::vector<double>(N)), s(6, std::vector<double>(N));
            double worst[11] = {}, where[11][2] = {};
            for (double tau : {0.35, 0.7, 0.96, 1.0, 1.001, 1.3, 1.9, 2.5}) {
                B->set_tau(tau, true);
                B->delta_derivatives(delta.data(), N, 4, {o[0].data(), o[1].data(), o[2].data(), o[3].data(), o[4].data()});
                B->second_order(delta.data(), N, {s[0].data(), s[1].data(), s[2].data(), s[3].data(), s[4].data(), s[5].data()});
                std::vector<std::array<double, 11>> ref(N);
                double scale[11] = {};
                for (std::size_t i = 0; i < N; ++i) {
                    const HelmholtzDerivatives d = alphar.all(tau, delta[i]);
                    ref[i] = {d.alphar,         d.dalphar_ddelta,   d.d2alphar_ddelta2, d.d3alphar_ddelta3,     d.d4alphar_ddelta4, d.alphar,
                              d.dalphar_ddelta, d.d2alphar_ddelta2, d.dalphar_dtau,     d.d2alphar_ddelta_dtau, d.d2alphar_dtau2};
                    // The critical point itself has huge 3rd/4th derivatives: it must not set the scale
                    if (std::abs(delta[i] - 1) > 1e-3)
                        for (int q = 0; q < 11; ++q)
                            scale[q] = std::max(scale[q], std::abs(ref[i][q]));
                }
                for (std::size_t i = 0; i < N; ++i)
                    for (int q = 0; q < 11; ++q) {
                        const double v = q < 5 ? o[q][i] : s[q - 5][i];
                        const double size = std::max(scale[q], std::abs(ref[i][q]));
                        // Anything that cannot be compared counts as the worst possible error
                        double e = (v == ref[i][q]) ? 0 : std::abs(v - ref[i][q]) / size;
                        if (!std::isfinite(e)) e = 1e99;
                        if (e > worst[q]) {
                            worst[q] = e;
                            where[q][0] = tau;
                            where[q][1] = delta[i];
                        }
                    }
            }
            ++nok;
            int qb = static_cast<int>(std::max_element(worst, worst + 11) - worst);
            const bool bad = worst[qb] > 1e-11;
            nbad += bad;
            if (bad || fluid == "Water" || fluid == "Ammonia") {
                std::printf("%-20s %-8s groups %zu slots %zu/%zu worst %.1e field %d at tau=%g delta=%.10g |", fluid.c_str(), name(isa),
                            B->group_count(), B->slot_count(), alphar.GenExp.elements.size(), worst[qb], qb, where[qb][0], where[qb][1]);
                for (double w : worst)
                    std::printf(" %.0e", w);
                std::printf("\n");
            }
        }
    }
    std::printf("checked %d (fluid, isa) pairs, %d above 1e-11, %d skipped (unsupported terms)\n", nok, nbad, nskip);
    nbad += check_mixtures();
    if (nok < 100) {
        std::printf("too few comparisons\n");
        return 1;
    }
    return nbad != 0 ? 1 : 0;
}
/// Sum of the sizes of the terms (exponentials in delta, at most about 1 here, left out) of the derivative of order k in delta
/// and j in tau (for the tau^t part)
double term_size(const Batch& B, double tau, double delta, int k, int jtau) {
    double sum = 0;
    for (const auto& T : B.tau_terms) {
        const double d = B.slot_d[T.slot], dt = tau - T.gamma2;
        double e = T.t * std::log(tau);
        if (T.gaob)
            e += 1 / (T.gaob_b + T.beta2 * dt * dt);
        else if (!T.pure_power)
            e -= (T.m != 0 ? T.omega * std::pow(tau, T.m) : 0.0) + T.beta1 * (tau - T.gamma1) + T.beta2 * dt * dt;
        double f = 1;
        for (int j = 0; j < k; ++j)
            f *= std::abs(d - j);
        for (int j = 0; j < jtau; ++j)
            f *= std::abs(T.t - j) / tau;
        sum += std::abs(T.n) * std::exp(e) * f * std::pow(delta, d - k);
    }
    return sum;
}

/// The mixed-temperature kernel against all() for every fluid and instruction set: the number of bad pairs.
/// The states are shuffled, so neighboring lanes have different temperatures.
int check_mixed() {
    int nbad = 0, npair = 0, ncancel = 0;
    double worst_all = 0;
    const std::array<int, 11> order = {0, 1, 2, 3, 4, 0, 1, 2, 0, 1, 0};  // of each quantity, in delta
    const std::array<int, 11> tau_order = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 2};
    for (const std::string& fluid : strsplit(get_global_param_string("FluidsList"), ',')) {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
        auto& alphar = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS).get_components().at(0).EOS().alphar;
        const std::vector<double> taus = {0.25, 0.5, 0.8, 0.97, 1.0, 1.03, 1.3, 1.7, 2.1};
        std::vector<double> deltas = {1e-8, 1e-5, 1.0, 1.000000001};
        for (int i = 1; i <= 33; ++i)
            deltas.push_back(0.1 * i);
        struct State
        {
            std::size_t t, d;
        };
        std::vector<State> st;
        for (std::size_t t = 0; t < taus.size(); ++t)
            for (std::size_t d = 0; d < deltas.size(); ++d)
                st.push_back({t, d});
        std::mt19937 gen(1);
        std::shuffle(st.begin(), st.end(), gen);
        st.resize(st.size() - 3);  // not a multiple of any block
        const std::size_t N = st.size();
        std::vector<double> tau(N), delta(N);
        std::vector<std::array<double, 11>> ref(N);
        std::vector<std::array<double, 11>> scale(taus.size(), std::array<double, 11>{});
        for (std::size_t i = 0; i < N; ++i) {
            tau[i] = taus[st[i].t];
            delta[i] = deltas[st[i].d];
            const HelmholtzDerivatives a = alphar.all(tau[i], delta[i]);
            ref[i] = {a.alphar,         a.dalphar_ddelta,   a.d2alphar_ddelta2, a.d3alphar_ddelta3,     a.d4alphar_ddelta4, a.alphar,
                      a.dalphar_ddelta, a.d2alphar_ddelta2, a.dalphar_dtau,     a.d2alphar_ddelta_dtau, a.d2alphar_dtau2};
            if (std::abs(delta[i] - 1) > 1e-6)
                for (std::size_t q = 0; q < 11; ++q)
                    scale[st[i].t][q] = std::max(scale[st[i].t][q], std::abs(ref[i][q]));
        }
        for (auto isa : isas()) {
            Batch B(alphar, isa);
            std::vector<std::vector<double>> o(11, std::vector<double>(N));
            B.mixed_delta_derivatives(tau.data(), delta.data(), N, 4, {o[0].data(), o[1].data(), o[2].data(), o[3].data(), o[4].data()});
            B.mixed_second_order(tau.data(), delta.data(), N, {o[5].data(), o[6].data(), o[7].data(), o[8].data(), o[9].data(), o[10].data()});
            double worst = 0;
            bool bad = false;
            for (std::size_t i = 0; i < N; ++i)
                for (std::size_t q = 0; q < 11; ++q) {
                    const double size = delta[i] < 1e-3 ? std::abs(ref[i][q]) : std::max(scale[st[i].t][q], std::abs(ref[i][q]));
                    const double e = std::abs(o[q][i] - ref[i][q]);
                    // Near zero density the terms can cancel almost completely (by 1e10 in the Bender-type
                    // equations, whose delta^0 terms sum to zero), in all() as much as here: allow rounding
                    // of the largest terms.  Only there, so that it cannot hide an error elsewhere.
                    const bool low = delta[i] < 1e-3;
                    const double rounding = low ? 1e-14 * term_size(B, tau[i], delta[i], order[q], tau_order[q]) : 0.0;
                    if (low && e > 1e-11 * size) ++ncancel;
                    if (!(e <= 1e-11 * size + rounding)) {
                        if (!bad)
                            std::printf("BAD %s %s tau=%g delta=%.10g q=%zu got %.15g want %.15g\n", fluid.c_str(), name(isa), tau[i], delta[i], q,
                                        o[q][i], ref[i][q]);
                        bad = true;
                    }
                    if (size > 0 && !low) worst = std::max(worst, e / size);
                }
            ++npair;
            nbad += bad ? 1 : 0;
            worst_all = std::max(worst_all, worst);
        }
    }
    std::printf("mixed temperatures: %d (fluid, isa) pairs, %d bad, worst %.1e for delta >= 1e-3; %d values near zero density "
                "differ by more than 1e-11 within the rounding of their cancelling terms\n",
                npair, nbad, worst_all, ncancel);
    return (nbad != 0 || npair < 100) ? 1 : 0;
}

/// Every state at its own temperature, 0.8 to 3 Tc
void time_mixed(const std::string& fluid) {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
    auto& H = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS);
    auto& alphar = H.get_components().at(0).EOS().alphar;
    const double Tr = AS->T_reducing(), rhor = AS->rhomolar_reducing(), R = AS->gas_constant();
    constexpr std::size_t Nmax = 960;
    std::mt19937 gen(1);
    std::uniform_real_distribution<double> uT(0.8, 3.0), ud(1e-3, 3.0);
    std::vector<double> T(Nmax), tau(Nmax), rho(Nmax), delta(Nmax), p(Nmax);
    for (std::size_t i = 0; i < Nmax; ++i) {
        T[i] = uT(gen) * Tr;
        tau[i] = Tr / T[i];
        delta[i] = ud(gen);
        rho[i] = delta[i] * rhor;
    }
    std::vector<std::vector<double>> o(6, std::vector<double>(Nmax));
    const auto row = [&](const char* what, double ns, double ref) {
        std::printf("%-12s %-44s %9.2f ns %7.2fx\n", fluid.c_str(), what, ns, ref / ns);
    };
    const auto loop = [&](auto&& f) {
        return best_ns(
          [&] {
              double s = 0;
              for (std::size_t i = 0; i < Nmax; ++i)
                  s += f(i);
              g_sink = g_sink + s;
          },
          Nmax);
    };
    const double t_p = loop([&](std::size_t i) { return H.calc_pressure_nocache(T[i], rho[i]); });
    const double t_d = loop([&](std::size_t i) { return alphar.all_deltaonly(tau[i], delta[i]).d4alphar_ddelta4; });
    const double t_a = loop([&](std::size_t i) { return alphar.all(tau[i], delta[i]).d2alphar_dtau2; });
    H.specify_phase(iphase_gas);
    const double t_u = loop([&](std::size_t i) {
        AS->update(DmolarT_INPUTS, rho[i], T[i]);
        return AS->p();
    });
    row("scalar pressure", t_p, t_p);
    row("scalar all_deltaonly()", t_d, t_d);
    row("scalar all()", t_a, t_a);
    row("update(), phase imposed, + p", t_u, t_u);
    for (auto isa : isas()) {
        Batch B(alphar, isa);
        std::printf("-- %s: %zu terms, %zu tau factors, %zu slots, %zu groups\n", name(isa), B.tau_terms.size(), B.tau_factors.size(), B.slot_count(),
                    B.group_count());
        const auto finish = [&](std::size_t i) { p[i] = rho[i] * R * T[i] * (1 + delta[i] * o[1][i]); };
        row("p, isotherm kernel, one state at a time", loop([&](std::size_t i) {
                B.set_tau(tau[i], false);
                B.delta_derivatives(&delta[i], 1, 1, {&o[0][i], &o[1][i], nullptr, nullptr, nullptr});
                finish(i);
                return p[i];
            }),
            t_p);
        for (std::size_t N : {std::size_t{1}, std::size_t{8}, std::size_t{16}, std::size_t{60}, Nmax}) {
            char buf[64];
            std::snprintf(buf, sizeof buf, "p, mixed kernel, N=%zu", N);
            row(buf,
                best_ns(
                  [&] {
                      B.mixed_delta_derivatives(tau.data(), delta.data(), N, 1, {o[0].data(), o[1].data(), nullptr, nullptr, nullptr});
                      for (std::size_t i = 0; i < N; ++i)
                          finish(i);
                      g_sink = g_sink + p[N / 2];
                  },
                  static_cast<double>(N)),
                t_p);
        }
        row("delta derivs 0-4, mixed, N=960",
            best_ns(
              [&] {
                  B.mixed_delta_derivatives(tau.data(), delta.data(), Nmax, 4, {o[0].data(), o[1].data(), o[2].data(), o[3].data(), o[4].data()});
                  g_sink = g_sink + o[4][7];
              },
              Nmax),
            t_d);
        row("2nd-order set, mixed, N=960, vs all()",
            best_ns(
              [&] {
                  B.mixed_second_order(tau.data(), delta.data(), Nmax,
                                       {o[0].data(), o[1].data(), o[2].data(), o[3].data(), o[4].data(), o[5].data()});
                  g_sink = g_sink + o[5][7];
              },
              Nmax),
            t_a);
    }
}

const char* phase_name(phases ph) {
    switch (ph) {
        case iphase_gas:
            return "gas";
        case iphase_liquid:
            return "liquid";
        case iphase_supercritical:
            return "supercritical";
        case iphase_supercritical_gas:
            return "supercritical_gas";
        case iphase_supercritical_liquid:
            return "supercritical_liquid";
        default:
            return "other";
    }
}
constexpr std::array<phases, 5> pt_phases = {iphase_gas, iphase_liquid, iphase_supercritical, iphase_supercritical_gas, iphase_supercritical_liquid};

/// Batched PT densities for every pure fluid, in the phase update(PT_INPUTS) finds: the number of wrong ones.
/// Both are judged against a root polished with scalar Newton steps.
int check_pt() {
    int nfluid = 0, nbad = 0, npseudo = 0;
    std::size_t nstate = 0, nskip = 0, nfall = 0, nscalar_off = 0;
    double worst = 0, worst_scalar = 0;
    for (const std::string& fluid : strsplit(get_global_param_string("FluidsList"), ',')) {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid)), ASb(AbstractState::factory("HEOS", fluid));
        auto& H = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS);
        if (H.get_components().at(0).EOS().pseudo_pure) {
            ++npseudo;
            continue;
        }
        ++nfluid;
        std::mt19937 gen(1);
        std::uniform_real_distribution<double> u(0, 1);
        const double Tlo = AS->Ttriple() * 1.001, Thi = AS->Tmax(), pc = AS->p_critical();
        const double plo = 1e-4 * pc, phi = std::min(AS->pmax(), 20 * pc);
        std::array<std::vector<double>, 5> P, T, ref;  // by phase
        for (int i = 0; i < 1000; ++i) {
            const double Ti = 1 / (1 / Thi + u(gen) * (1 / Tlo - 1 / Thi)), pi = plo * std::pow(phi / plo, u(gen));
            try {
                AS->unspecify_phase();
                AS->update(PT_INPUTS, pi, Ti);
                const auto it = std::find(pt_phases.begin(), pt_phases.end(), AS->phase());
                if (it == pt_phases.end()) throw ValueError("phase");
                const auto k = static_cast<std::size_t>(it - pt_phases.begin());
                AS->specify_phase(*it);
                AS->update(PT_INPUTS, pi, Ti);
                P[k].push_back(pi);
                T[k].push_back(Ti);
                ref[k].push_back(AS->rhomolar());
            } catch (const std::exception&) {
                ++nskip;
            }
        }
        const double rhor = AS->rhomolar_reducing(), R = AS->gas_constant(), Tr = AS->T_reducing();
        auto& alphar = H.get_components().at(0).EOS().alphar;
        bool shown = false;
        for (std::size_t k = 0; k < pt_phases.size(); ++k) {
            const std::size_t N = P[k].size();
            std::vector<double> rho(N);
            std::vector<int> st(N);
            const parameters D = iDmolar;
            ASb->fast_evaluate(PT_INPUTS, P[k].data(), T[k].data(), N, &D, 1, rho.data(), N, st.data(), N, pt_phases[k]);
            nstate += N;
            for (std::size_t i = 0; i < N; ++i) {
                const double tau = Tr / T[k][i], y = P[k][i] / (R * T[k][i] * rhor);
                double d = ref[k][i] / rhor, slope = 1;
                for (int it = 0; it < 4; ++it) {
                    const auto a = alphar.all_deltaonly(tau, d);
                    slope = 1 + d * (2 * a.dalphar_ddelta + d * a.d2alphar_ddelta2);
                    d -= (d * (1 + d * a.dalphar_ddelta) - y) / slope;
                }
                // Rounding of p (its terms are of size delta and delta^2*alphar_d) moves the root by that over the slope
                const auto a = alphar.all_deltaonly(tau, d);
                const double cond = (d + d * d * std::abs(a.dalphar_ddelta) + y) / (std::abs(slope) * d);
                const double tol = 1e-11 + 1e-13 * cond;
                const double e = std::abs(rho[i] / rhor - d) / d, es = std::abs(ref[k][i] / rhor - d) / d;
                worst = std::max(worst, std::isfinite(e) ? e / tol : 1e300);
                worst_scalar = std::max(worst_scalar, es);
                if (!(es < 1e-6)) ++nscalar_off;  // update() itself is not at the polished root
                if (!(e <= tol)) {
                    if (!shown)
                        std::printf("BAD %s %s T=%.10g p=%.10g batch %.12g polished %.12g update %.12g slope %.2e\n", fluid.c_str(),
                                    phase_name(pt_phases[k]), T[k][i], P[k][i], rho[i], d * rhor, ref[k][i], slope);
                    shown = true;
                    ++nbad;
                }
            }
        }
        nfall += dynamic_cast<HelmholtzEOSMixtureBackend&>(*ASb).get_fast_evaluate_fallback_count();
    }
    std::printf("PT: %d pure fluids (%d pseudo-pure left out), %zu solves, %d bad, worst %.2g of tolerance; %zu states skipped (update() failed), "
                "%zu fell back to update()\n",
                nfluid, npseudo, nstate, nbad, worst, nskip, nfall);
    std::printf("    update() against the polished root: worst %.1e, %zu off by more than 1e-6\n", worst_scalar, nscalar_off);
    // Many skipped states or fallbacks would mean that update() was compared with itself
    const bool empty = nfluid < 100 || nstate < 100000 || nskip * 20 > nstate || nfall * 100 > nstate || nscalar_off != 0;
    if (empty) std::printf("    BAD: too few states were really compared\n");
    return (nbad != 0 || empty) ? 1 : 0;
}

/// fast_evaluate against an update() loop with PT and DT inputs, phase imposed or detected
void time_pt(const std::string& fluid) {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
    auto& H = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS);
    constexpr std::size_t Nmax = 960;
    const double Tc = AS->T_critical(), pc = AS->p_critical(), Tlo = std::max(AS->Ttriple() * 1.01, 0.6 * Tc);
    struct Region
    {
        phases phase = iphase_not_imposed;
        double T0 = 0, T1 = 0;
    };
    for (const Region& reg :
         {Region{iphase_gas, Tlo, 0.99 * Tc}, Region{iphase_liquid, Tlo, 0.99 * Tc}, Region{iphase_supercritical, 1.02 * Tc, 2 * Tc}}) {
        std::mt19937 gen(1);
        std::uniform_real_distribution<double> u(0, 1);
        std::vector<double> T(Nmax), p(Nmax), T1(Nmax, 0.5 * (reg.T0 + reg.T1)), p1(Nmax), rho(Nmax);
        const auto pressure = [&](double Ti) {
            if (reg.phase == iphase_supercritical) return pc * (1.01 + 4 * u(gen));
            const double ps = H.get_components().at(0).ancillaries.pV.evaluate(Ti);
            return reg.phase == iphase_gas ? ps * (0.05 + 0.9 * u(gen)) : 1.02 * ps + (pc - 1.02 * ps) * u(gen);
        };
        for (std::size_t i = 0; i < Nmax; ++i) {
            T[i] = reg.T0 + (reg.T1 - reg.T0) * u(gen);
            p[i] = pressure(T[i]);
            p1[i] = pressure(T1[i]);
        }
        const auto row = [&](const std::string& what, double ns, double ref) {
            std::printf("%-10s %-14s %-54s %9.1f ns %7.2fx\n", fluid.c_str(), phase_name(reg.phase), what.c_str(), ns, ref / ns);
        };
        H.specify_phase(reg.phase);
        std::vector<double> r(Nmax), r1(Nmax);  // the densities, as the inputs of DT
        std::vector<int> st(Nmax);
        const parameters D = iDmolar;
        AS->fast_evaluate(PT_INPUTS, p.data(), T.data(), Nmax, &D, 1, r.data(), Nmax, st.data(), Nmax);
        AS->fast_evaluate(PT_INPUTS, p1.data(), T1.data(), Nmax, &D, 1, r1.data(), Nmax, st.data(), Nmax);
        // The phase is imposed on both, or found by both
        for (const int kind : {0, 1, 2}) {
            const bool PT = kind != 2;
            const input_pairs pair = PT ? PT_INPUTS : DmolarT_INPUTS;
            if (kind == 1)
                H.unspecify_phase();
            else
                H.specify_phase(reg.phase);
            for (const bool many : {false, true}) {
                const std::vector<parameters> outs = many ? std::vector<parameters>{PT ? iDmolar : iP, iHmolar, iSmolar, iCpmolar, ispeed_sound}
                                                          : std::vector<parameters>{PT ? iDmolar : iP};
                std::vector<double> out(Nmax * outs.size());
                const std::string label = std::string(kind == 0   ? "PT"
                                                      : kind == 1 ? "PT, phase found"
                                                                  : "DT")
                                          + (many ? ", 5 outputs" : ", 1 output");
                for (const bool one_T : {false, true}) {
                    const std::vector<double>&x = PT ? (one_T ? p1 : p) : (one_T ? r1 : r), &t = one_T ? T1 : T;
                    const double t_u = best_ns(
                      [&] {
                          double sum = 0;
                          for (std::size_t i = 0; i < Nmax; ++i) {
                              AS->update(pair, x[i], t[i]);
                              for (const auto key : outs)
                                  sum += AS->keyed_output(key);
                          }
                          g_sink = g_sink + sum;
                      },
                      Nmax);
                    row(label + (one_T ? ", one T, update()" : ", scattered T, update()"), t_u, t_u);
                    for (const std::size_t N : {std::size_t{1}, std::size_t{8}, std::size_t{16}, std::size_t{60}, Nmax}) {
                        if (one_T && N != 60) continue;
                        // All the states every time, N at a time, so that each N sees the same ones
                        row(label + (one_T ? ", one T, N=" : ", scattered T, N=") + std::to_string(N),
                            best_ns(
                              [&] {
                                  for (std::size_t i = 0; i < Nmax; i += N)
                                      AS->fast_evaluate(pair, &x[i], &t[i], N, outs.data(), outs.size(), out.data(), out.size(), st.data(), N);
                                  g_sink = g_sink + out[0];
                              },
                              Nmax),
                            t_u);
                    }
                }
            }
        }
        H.unspecify_phase();
    }
}
}  // namespace

int main(int argc, char** argv) {
    if (argc > 1 && std::strcmp(argv[1], "checkmixed") == 0) return check_mixed();
    if (argc > 1 && std::strcmp(argv[1], "checkpt") == 0) return check_pt();
    if (argc > 1 && std::strcmp(argv[1], "pt") == 0) {
        std::vector<std::string> names(argv + 2, argv + argc);
        if (names.empty()) names = {"Water", "R134a", "n-Propane", "CarbonDioxide"};
        for (const std::string& f : names)
            time_pt(f);
        return 0;
    }
    if (argc > 1 && std::strcmp(argv[1], "mixed") == 0) {
        std::vector<std::string> names(argv + 2, argv + argc);
        if (names.empty()) names = {"Water", "CarbonDioxide", "R134a", "n-Propane", "Ammonia", "R125"};
        for (const std::string& f : names)
            time_mixed(f);
        return 0;
    }
    if (argc > 1 && std::strcmp(argv[1], "check") == 0) return check();
    // Names of pure fluids to time, and "mixtures" for the built-in mixtures; everything by default
    std::vector<std::string> fluids(argv + 1, argv + argc);
    if (fluids.empty()) fluids = {"Water", "CarbonDioxide", "R134a", "n-Propane", "Ammonia", "mixtures"};
    const auto last = std::remove(fluids.begin(), fluids.end(), "mixtures");
    const bool mixtures_too = last != fluids.end();
    fluids.erase(last, fluids.end());
    for (const std::string& fluid : fluids) {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
        auto& H = dynamic_cast<HelmholtzEOSMixtureBackend&>(*AS);
        auto& alphar = H.get_components().at(0).EOS().alphar;
        const double Tr = AS->T_reducing(), rhor = AS->rhomolar_reducing(), R = AS->gas_constant(), T = 1.1 * Tr, tau = Tr / T;
        constexpr std::size_t Nmax = 960;
        std::vector<double> delta(Nmax), rho(Nmax), p(Nmax);
        for (std::size_t i = 0; i < Nmax; ++i) {
            delta[i] = 1e-3 + 3.0 * (i + 0.5) / Nmax;
            rho[i] = delta[i] * rhor;
        }
        std::vector<std::vector<double>> o(6, std::vector<double>(Nmax));
        const auto row = [&](const char* what, double ns, double ref) {
            std::printf("%-14s %-34s %9.2f ns %7.1fx\n", fluid.c_str(), what, ns, ref / ns);
        };

        const double t_donly = best_ns(
          [&] {
              double s = 0;
              for (double d : delta)
                  s += alphar.all_deltaonly(tau, d).d4alphar_ddelta4;
              g_sink = g_sink + s;
          },
          Nmax);
        const double t_all = best_ns(
          [&] {
              double s = 0;
              for (double d : delta)
                  s += alphar.all(tau, d).d2alphar_dtau2;
              g_sink = g_sink + s;
          },
          Nmax);
        const double t_pnc = best_ns(
          [&] {
              double s = 0;
              for (double r : rho)
                  s += H.calc_pressure_nocache(T, r);
              g_sink = g_sink + s;
          },
          Nmax);
        H.specify_phase(iphase_gas);  // no phase determination: the cheapest single-state update
        const double t_upd = best_ns(
          [&] {
              double s = 0;
              for (double r : rho) {
                  AS->update(DmolarT_INPUTS, r, T);
                  s += AS->p();
              }
              g_sink = g_sink + s;
          },
          Nmax);
        row("scalar all_deltaonly()", t_donly, t_donly);
        row("scalar all()", t_all, t_all);
        row("calc_pressure_nocache(T,rho)", t_pnc, t_pnc);
        row("update(DmolarT), phase imposed + p", t_upd, t_upd);
        for (auto isa : isas()) {
            Batch B(alphar, isa);
            const auto pressure = [&](std::size_t N) {
                B.set_tau(tau, false);
                B.delta_derivatives(delta.data(), N, 1, {o[0].data(), o[1].data(), nullptr, nullptr, nullptr});
                for (std::size_t i = 0; i < N; ++i)
                    p[i] = rho[i] * R * T * (1 + delta[i] * o[1][i]);
                g_sink = g_sink + p[N / 2];
            };
            std::printf("-- %s: %zu terms -> %zu slots in %zu groups\n", name(isa), alphar.GenExp.elements.size(), B.slot_count(), B.group_count());
            row("set_tau (per isotherm)",
                best_ns(
                  [&] {
                      B.set_tau(tau, false);
                      g_sink = g_sink + B.coef[0];
                  },
                  1),
                0);
            row("set_tau, 2nd order (per isotherm)",
                best_ns(
                  [&] {
                      B.set_tau(tau, true);
                      g_sink = g_sink + B.coef[0];
                  },
                  1),
                0);
            for (std::size_t N : {std::size_t{1}, std::size_t{8}, std::size_t{60}, Nmax}) {
                char buf[64];
                std::snprintf(buf, sizeof buf, "p, N=%zu, incl. set_tau vs nocache", N);
                row(buf, best_ns([&] { pressure(N); }, static_cast<double>(N)), t_pnc);
            }
            B.set_tau(tau, true);
            row("delta derivs 0-4 vs all_deltaonly",
                best_ns(
                  [&] {
                      B.delta_derivatives(delta.data(), Nmax, 4, {o[0].data(), o[1].data(), o[2].data(), o[3].data(), o[4].data()});
                      g_sink = g_sink + o[4][7];
                  },
                  Nmax),
                t_donly);
            row("2nd-order set vs all() (4th order)",
                best_ns(
                  [&] {
                      B.second_order(delta.data(), Nmax, {o[0].data(), o[1].data(), o[2].data(), o[3].data(), o[4].data(), o[5].data()});
                      g_sink = g_sink + o[5][7];
                  },
                  Nmax),
                t_all);
        }
        // End to end through AbstractState, phase detected by both, on an isotherm at 1.1*Tc and one that crosses the dome
        H.unspecify_phase();
        const std::vector<parameters> ponly = {iP}, props = {iP, iHmolar, iSmolar, iCpmolar, ispeed_sound};
        std::printf("-- AbstractState, best ISA (%s)\n", name(Batch::best_isa()));
        for (const double t : {1.1, 0.9}) {
            const std::vector<double> Tv(Nmax, t * Tr);
            for (const auto* outs : {&ponly, &props}) {
                if (t < 1 && outs == &props) continue;  // cp and w are undefined in the dome
                const double t_loop = best_ns(
                  [&] {
                      double s = 0;
                      for (std::size_t i = 0; i < Nmax; ++i) {
                          AS->update(DmolarT_INPUTS, rho[i], Tv[i]);
                          for (const auto k : *outs)
                              s += AS->keyed_output(k);
                      }
                      g_sink = g_sink + s;
                  },
                  Nmax);
                char buf[64];
                std::snprintf(buf, sizeof buf, "update loop, %zu out, T=%.1fTc", outs->size(), t);
                row(buf, t_loop, t_loop);
                std::vector<double> out(Nmax * outs->size());
                std::vector<int> st(Nmax);
                for (std::size_t N : {std::size_t{1}, std::size_t{8}, std::size_t{60}, Nmax}) {
                    std::snprintf(buf, sizeof buf, "fast_evaluate, N=%zu", N);
                    row(buf,
                        best_ns(
                          [&] {
                              AS->fast_evaluate(DmolarT_INPUTS, rho.data(), Tv.data(), N, outs->data(), outs->size(), out.data(), out.size(),
                                                st.data(), N);
                              g_sink = g_sink + out[0];
                          },
                          static_cast<double>(N)),
                        t_loop);
                }
            }
        }
    }
    if (mixtures_too) time_mixtures();
    return 0;
}
