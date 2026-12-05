// ResidualHelmholtzGeneralizedExponential::all() against independent references.
//
// all() evaluates the Power, Exponential, Lemmon2005 and double-exponential terms through a kernel
// precomputed in finish() (the delta factors B_k as polynomials in y = c*delta^l, the tau factors as
// polynomials in z = omega*tau^m) and the Gaussian terms term by term.  Two references, neither of
// which shares that algebra:
//
//   * Multicomplex differentiation of one_mcx(), on a (tau, delta) grid down to delta = 1e-3.  It
//     catches structural errors: a wrong coefficient, a mis-classified or dropped term.  It is not
//     an accuracy reference, because multicomplex inherits the cancellation of the expression it
//     differentiates.  one_mcx forms integer powers by multiplication (with exp(d ln delta) the 4th
//     derivative at delta = 1e-3 was off ~1e-7 relative), but its product rule still cancels where
//     a B factor vanishes: Water's d = l = 6, t = 50 term is ~3e18 at tau = 2.5, and at delta = 1
//     its B_1 = 6 - 6*delta^6 = 0 comes out as 6/e - 6/e, a few ulps of 2e19.  So its tolerance is
//     scaled by piece_scale(): the size of the pieces any evaluation of that field forms.
//   * 50-digit mpmath values at delta = 1e-3 and 0.05 (dev/scripts/gen_genexp_reference.py; the
//     same table to all 17 printed digits at 80 digits), with a tight tolerance: 1e-12 relative
//     plus 1e-14 of the same derivative with every n_i replaced by |n_i|.  This is the accuracy
//     check.  There the delta factors of the Power terms nearly cancel, and the former
//     term-by-term chain lost up to ~8 digits of the third and fourth delta-derivatives (R134a
//     d4alphar_ddelta4: 2e-8 relative); master fails it.

#include "CoolProp/AbstractState.h"
#include "Backends/Helmholtz/HelmholtzEOSMixtureBackend.h"
#include "CoolProp/CoolPropFluid.h"
#include "CoolProp/CoolProp.h"
#include "CoolProp/fluids/Helmholtz.h"

#if defined(ENABLE_CATCH)
#    include <catch2/catch_all.hpp>

#    include <array>
#    include <chrono>
#    include <cmath>
#    include <cstdio>
#    include <functional>
#    include <memory>
#    include <string>
#    include <vector>

using namespace CoolProp;

namespace {

ResidualHelmholtzGeneralizedExponential genexp_of(const std::string& fluid) {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
    auto* heos = dynamic_cast<HelmholtzEOSMixtureBackend*>(AS.get());
    REQUIRE(heos != nullptr);
    return heos->get_components().at(0).EOS().alphar.GenExp;  // a copy, finished
}

struct Field
{
    const char* name;
    int ntau, ndelta;
    CoolPropDbl HelmholtzDerivatives::*member;
};
const std::array<Field, 15> fields = {{
  {"alphar", 0, 0, &HelmholtzDerivatives::alphar},
  {"dalphar_ddelta", 0, 1, &HelmholtzDerivatives::dalphar_ddelta},
  {"dalphar_dtau", 1, 0, &HelmholtzDerivatives::dalphar_dtau},
  {"d2alphar_ddelta2", 0, 2, &HelmholtzDerivatives::d2alphar_ddelta2},
  {"d2alphar_ddelta_dtau", 1, 1, &HelmholtzDerivatives::d2alphar_ddelta_dtau},
  {"d2alphar_dtau2", 2, 0, &HelmholtzDerivatives::d2alphar_dtau2},
  {"d3alphar_ddelta3", 0, 3, &HelmholtzDerivatives::d3alphar_ddelta3},
  {"d3alphar_ddelta2_dtau", 1, 2, &HelmholtzDerivatives::d3alphar_ddelta2_dtau},
  {"d3alphar_ddelta_dtau2", 2, 1, &HelmholtzDerivatives::d3alphar_ddelta_dtau2},
  {"d3alphar_dtau3", 3, 0, &HelmholtzDerivatives::d3alphar_dtau3},
  {"d4alphar_ddelta4", 0, 4, &HelmholtzDerivatives::d4alphar_ddelta4},
  {"d4alphar_ddelta3_dtau", 1, 3, &HelmholtzDerivatives::d4alphar_ddelta3_dtau},
  {"d4alphar_ddelta2_dtau2", 2, 2, &HelmholtzDerivatives::d4alphar_ddelta2_dtau2},
  {"d4alphar_ddelta_dtau3", 3, 1, &HelmholtzDerivatives::d4alphar_ddelta_dtau3},
  {"d4alphar_dtau4", 4, 0, &HelmholtzDerivatives::d4alphar_dtau4},
}};

ResidualHelmholtzGeneralizedExponential with_abs_n(ResidualHelmholtzGeneralizedExponential phi) {
    for (auto& el : phi.elements) {
        el.n = std::abs(el.n);
    }
    phi.finish();
    return phi;
}

/// Size of the largest pieces any evaluation of the (ntau, ndelta) field forms, in that field's units:
/// sum over terms of |term| * (Pd/delta)^ndelta * (Pt/tau)^ntau, where Pd and Pt bound the
/// delta- and tau-factors' parts (|d| + |l*y|*max(1, l) + the Gaussian parts, and likewise in tau).
/// Rounding in a correct evaluation is a few eps of this; a structural error is far larger.
double piece_scale(const ResidualHelmholtzGeneralizedExponential& phi, double tau, double delta, int ntau, int ndelta) {
    double S = 0;
    for (const auto& el : phi.elements) {
        double u = 0, Pd = 1 + std::abs(el.d), Pt = 1 + std::abs(el.t);
        if (el.l_double > 0) {
            const double y = el.c * std::pow(delta, el.l_double);
            u -= y;
            Pd += std::abs(el.l_double * y) * std::max(1.0, std::abs(el.l_double));
        }
        if (el.m_double != 0) {
            const double z = el.omega * std::pow(tau, el.m_double);
            u -= z;
            Pt += std::abs(el.m_double * z) * std::max(1.0, std::abs(el.m_double));
        }
        u -= el.eta1 * (delta - el.epsilon1) + el.eta2 * (delta - el.epsilon2) * (delta - el.epsilon2) + el.beta1 * (tau - el.gamma1)
             + el.beta2 * (tau - el.gamma2) * (tau - el.gamma2);
        Pd += std::abs(el.eta1) * delta + 2 * std::abs(el.eta2) * delta * (std::abs(delta - el.epsilon2) + delta);
        Pt += std::abs(el.beta1) * tau + 2 * std::abs(el.beta2) * tau * (std::abs(tau - el.gamma2) + tau);
        const double term = std::abs(el.n) * std::pow(delta, el.d) * std::pow(tau, el.t) * std::exp(u);
        S += term * std::pow(Pd / delta, ndelta) * std::pow(Pt / tau, ntau);
    }
    return S;
}

bool close(double got, double ref, double magnitude) {
    return std::abs(got - ref) <= 1e-12 * std::abs(ref) + 1e-14 * std::abs(magnitude);  // a NaN fails
}

// One fluid per term kind the kernel has to classify, with how many terms must stay generic.
struct GenExpFluid
{
    std::string name;
    std::size_t generic_terms;
};
const std::vector<GenExpFluid> genexp_fluids = {
  {"R134a", 0},     // Power only (l = 0..3)
  {"Water", 3},     // Power + 3 Gaussians (the generic path)
  {"R125", 0},      // Lemmon2005 only (tau^m in u for some terms)
  {"Methanol", 0},  // Exponential (g != 1) + double-exponential (tau in u)
  {"Fluorine", 0},  // Power + Exponential
};

struct Anchor
{
    const char* fluid;
    double tau, delta;
    std::array<double, 15> value;  // in the order of `fields`
};
// Generated by dev/scripts/gen_genexp_reference.py
const std::vector<Anchor> anchors = {
  {"R134a",
   1.3,
   0.001,
   {-2.699150417309164e-3, -2.6985574810104316, -5.5763315129058382e-3, 1.1770534201005725, -5.5755819362075455, -8.3757084789998629e-3,
    -2.6456613585845515e+1, 1.3437771183067891, -8.3797339789915571, -1.3725231751876998e-2, 3.6799507437254749, -4.6612562037237489e+2,
    -1.0595313379680592e+1, -1.3785868047042217e+1, -4.1750008064197533e-2}},
  {"R134a",
   0.8,
   0.05,
   {-3.6289525480081486e-2, -7.1595455742698788e-1, -1.3127459713038276e-1, 3.9144643265384715e-1, -2.6002582877902666, -1.8678438768539016e-1,
    -1.0683151269994823e-1, 1.0140822610023343, -3.6587516141994981, -3.404480289078572e-1, 9.3258231169706436e-1, 3.043999310998532e-1,
    3.1937600588554113, -6.7551410636127207, -4.5944660225003783e-1}},
  {"Water",
   1.3,
   0.001,
   {-3.0755166430019579e-3, -3.078905302058129, -7.1118795932795864e-3, -6.7519345031515137, -7.1406546728826444, -1.3850336714583322e-2,
    7.5975343238326016e+1, -5.7341670421782934e+1, -1.4059248835428411e+1, -3.3436417597220812e-2, -7.0463454312848717e+2, 6.2280782280796513e+2,
    -4.1612344755225018e+2, -3.4760494924787968e+1, -1.0561235637850019e-1}},
  {"Water",
   0.8,
   0.05,
   {-3.7746454042680241e-2, -7.5135524502064932e-1, -1.4226052564961534e-1, 1.6657255156540646e-1, -2.8363971334381932, -2.6557071518939264e-1,
    1.3460509736864564, 4.8735717413144454e-1, -5.3887676839161659, -4.9178871498646133e-1, -5.5953645564859132, 7.6650465914753088,
    -1.9364706463152747, -1.1332906113532912e+1, -1.7746396337780647}},
  {"R125",
   1.3,
   0.001,
   {-2.4644092778302472e-3, -2.4641939560968896, -4.8595347902706346e-3, 4.3302080767677969e-1, -4.8596776267157699, -6.736219007229674e-3,
    7.1209793788657185, -2.6781940226361358e-1, -6.7369054906373022, -7.6349505564398169e-3, -4.4133419751475159e+1, 5.3516733273064404e+1,
    -1.3172009899925924, -7.6397431096061328, -2.3451919109207236e-4}},
  {"R125",
   0.8,
   0.05,
   {-3.5446540719686066e-2, -6.9832255574730304e-1, -1.2093305206424061e-1, 4.1999798179811388e-1, -2.4083338373410697, -1.5449641239575028e-1,
    -2.7644711596737432e-1, 4.5162194526251788e-1, -3.0993189455768051, -3.3036248635674955e-1, -1.0432866154766688, 2.1034114617395835,
    9.2268826231586263e-2, -6.578197935784732, -2.719043939247098e-1}},
  {"Methanol",
   1.3,
   0.001,
   {-3.7981986214504703e-3, -3.8034669655848189, -1.212105568022901e-2, -1.1486326965835912e+1, -1.2164029751564866e+1, -3.5389722014241388e-2,
    -2.8484573319541164e+3, -1.0832875878901736e+2, -3.5993026645315594e+1, -1.1685652259856225e-1, 2.2249967397758544e+3, -6.7132593183220417e+4,
    -1.7252154828689928e+3, -1.2912428773133618e+2, -7.6707616655344657e-1}},
  {"Methanol",
   0.8,
   0.05,
   {-4.3284712252696582e-2, -8.5836325946792677e-1, -5.3532256657409592e-2, 3.9451242108849894e-1, -1.2256194699719464, -8.4889680492902799e-1,
    6.0421126626034165, -5.7778793479087889, -1.7015856457389721e+1, -8.365248195401959e-1, -1.3284494122345637e+1, 2.6522140365811358e+1,
    2.3259145066866605, -1.8421873786061438e+1, 9.7806513402181056e-1}},
  {"Fluorine",
   1.3,
   0.001,
   {-2.0511361906927584e-3, -2.0505397160400589, -3.4287164366691976e-3, 1.1910444981357907, -3.4255772303261574, -3.2887761944250734e-3,
    -5.7146528248262792, 6.2552198586451235, -3.2805618370526193, -1.4184038580344335e-3, -8.5374645557075303e-1, -6.9521435965204866e+1,
    1.6321554288315978e+1, -1.42174142119966, 1.9864887891292387e-3}},
  {"Fluorine",
   0.8,
   0.05,
   {-3.5644293852795648e-2, -7.1259328449718443e-1, -1.0092086687200937e-1, 7.9273019708929417e-2, -2.0144140065529465, -1.0319695205262001e-1,
    3.6093162882101482, 1.6725656252328421e-1, -1.9744875912074023, -1.3983269446969773e-1, -3.3583236844706639e+1, 5.2789211868693919e-1,
    3.2848454270721917, -2.0039661880716417, 4.5458000619456326e-1}},
};

}  // namespace

TEST_CASE("Generalized-exponential alphar derivatives match multicomplex differentiation", "[helmholtz][genexp]") {
    for (const auto& gf : genexp_fluids) {
        const std::string& fluid = gf.name;
        ResidualHelmholtzGeneralizedExponential phi = genexp_of(fluid);
        CAPTURE(fluid, phi.generic_terms.size(), phi.power_exp.n.size(), phi.power_exp_tau.n.size());
        REQUIRE(phi.generic_terms.size() + phi.power_exp.n.size() + phi.power_exp_tau.n.size() == phi.elements.size());
        // Classification: a term wrongly sent to the kernel gives wrong values (caught below), one
        // wrongly left generic only loses speed -- this catches that.
        CHECK(phi.generic_terms.size() == gf.generic_terms);

        using fcn_t = std::function<mcx::MultiComplex<double>(const std::vector<mcx::MultiComplex<double>>&)>;
        const fcn_t f = [&phi](const std::vector<mcx::MultiComplex<double>>& x) { return phi.one_mcx(x.at(0), x.at(1)); };

        for (double tau : {0.5, 1.0, 1.3974358974358974, 2.5}) {
            for (double delta : {1e-3, 0.05, 0.5, 1.0, 2.0, 3.0}) {
                HelmholtzDerivatives got;
                phi.all(tau, delta, got);
                for (const Field& fd : fields) {
                    // diff_mcxN needs at least one derivative (order 0 gives a one-coefficient number it cannot index).
                    const double ref = (fd.ntau + fd.ndelta == 0)
                                         ? phi.one_mcx(tau, delta).real()
                                         : mcx::diff_mcxN(f, std::vector<double>{tau, delta}, std::vector<int>{fd.ntau, fd.ndelta});
                    const auto g = static_cast<double>(got.*fd.member);
                    const double S = piece_scale(phi, tau, delta, fd.ntau, fd.ndelta);
                    CAPTURE(tau, delta, fd.name, g, ref, S);
                    REQUIRE(std::isfinite(g));
                    REQUIRE(std::isfinite(ref));
                    REQUIRE(std::isfinite(S));
                    // A few eps of the piece size covers rounding in either evaluation (written so a NaN fails).
                    CHECK(std::abs(g - ref) <= 1e-12 * std::abs(ref) + 1e-15 * S);
                }
            }
        }
    }
}

TEST_CASE("Generalized-exponential alphar derivatives at low delta match 50-digit references", "[helmholtz][genexp]") {
    std::size_t checked = 0;
    for (const auto& gf : genexp_fluids) {
        const std::string& fluid = gf.name;
        ResidualHelmholtzGeneralizedExponential phi = genexp_of(fluid);
        ResidualHelmholtzGeneralizedExponential phi_abs = with_abs_n(phi);
        for (const Anchor& a : anchors) {
            if (fluid != a.fluid) continue;
            HelmholtzDerivatives got, mag;
            phi.all(a.tau, a.delta, got);
            phi_abs.all(a.tau, a.delta, mag);
            for (std::size_t q = 0; q < fields.size(); ++q) {
                const Field& fd = fields.at(q);
                const auto g = static_cast<double>(got.*fd.member);
                const auto m = static_cast<double>(mag.*fd.member);
                const double ref = a.value.at(q);
                CAPTURE(fluid, a.tau, a.delta, fd.name, g, ref, m);
                CHECK(close(g, ref, m));
                ++checked;
            }
        }
    }
    CHECK(checked == anchors.size() * fields.size());  // every anchor row matched a fluid
}

TEST_CASE("Generalized-exponential delta-only path matches all() on the precomputed kernel", "[helmholtz][genexp][deltaonly]") {
    // Same tolerance as the reference tests: the DeltaOnly and full instantiations are separately
    // compiled and may contract FMAs differently (COO-182), and at delta = 1e-3 the third and fourth
    // delta-sums cancel, so a pure relative tolerance could flake near a zero crossing.
    for (const std::string fluid : {"R134a", "R125", "Methanol", "Water"}) {
        ResidualHelmholtzGeneralizedExponential phi = genexp_of(fluid);
        ResidualHelmholtzGeneralizedExponential phi_abs = with_abs_n(phi);
        for (double tau : {0.7, 1.6}) {
            for (double delta : {1e-3, 0.4, 2.2}) {
                HelmholtzDerivatives full, donly, mag;
                phi.all(tau, delta, full);
                phi.all_deltaonly(tau, delta, donly);
                phi_abs.all(tau, delta, mag);
                CAPTURE(fluid, tau, delta);
                for (const Field& fd : fields) {
                    if (fd.ntau != 0) continue;
                    const auto a = static_cast<double>(full.*fd.member);
                    const auto b = static_cast<double>(donly.*fd.member);
                    const auto m = static_cast<double>(mag.*fd.member);
                    CAPTURE(fd.name, a, b, m);
                    CHECK(close(b, a, m));
                }
            }
        }
    }
}

// Terms added after finish() must not be lost: add_* clears `finished`, so the next all() rebuilds.
TEST_CASE("Generalized-exponential kernel picks up terms added after finish()", "[helmholtz][genexp]") {
    ResidualHelmholtzGeneralizedExponential phi;
    phi.add_Power({0.5}, {1}, {0.25}, {0});
    phi.finish();
    HelmholtzDerivatives one;
    phi.all(1.2, 0.8, one);
    phi.add_Power({0.3}, {2}, {1.5}, {1});  // after finish()
    HelmholtzDerivatives two;
    phi.all(1.2, 0.8, two);
    const double expected = 0.5 * 0.8 * std::pow(1.2, 0.25) + 0.3 * 0.8 * 0.8 * std::pow(1.2, 1.5) * std::exp(-0.8);
    CHECK(std::abs(static_cast<double>(two.alphar) - expected) <= 1e-15 * std::abs(expected));
    CHECK(static_cast<double>(two.alphar) != static_cast<double>(one.alphar));
}

// Timing harness, hidden.  ./CatchTestRunner "[genexp_bench]"
TEST_CASE("Generalized-exponential all() timing", "[genexp_bench][.]") {
    for (const std::string fluid : {"Water", "R134a", "Methane", "CarbonDioxide", "n-Propane"}) {
        ResidualHelmholtzGeneralizedExponential phi = genexp_of(fluid);
        std::vector<std::pair<double, double>> pts;
        for (int i = 0; i < 40; ++i)
            for (int j = 0; j < 40; ++j)
                pts.emplace_back(0.5 + 2.5 * i / 39.0, 1e-3 + 3.5 * j / 39.0);
        auto time_it = [&](bool deltaonly) {
            double best = 1e300, sink = 0;
            for (int trial = 0; trial < 5; ++trial) {
                const auto t0 = std::chrono::steady_clock::now();
                for (int r = 0; r < 100; ++r)
                    for (const auto& p : pts) {
                        HelmholtzDerivatives D;
                        if (deltaonly)
                            phi.all_deltaonly(p.first, p.second, D);
                        else
                            phi.all(p.first, p.second, D);
                        sink += static_cast<double>(D.alphar + D.d4alphar_ddelta4);
                    }
                const double ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / (100.0 * pts.size());
                best = std::min(best, ns);
            }
            CHECK(std::isfinite(sink));
            return best;
        };
        const double t_all = time_it(false), t_do = time_it(true);

        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
        const double rhoc = AS->rhomolar_critical(), Tc = AS->T_critical();
        double best_upd = 1e300, sink = 0;
        for (int trial = 0; trial < 5; ++trial) {
            const auto t0 = std::chrono::steady_clock::now();
            const int n = 20000;
            for (int i = 0; i < n; ++i) {
                AS->update(DmolarT_INPUTS, rhoc * (0.5 + 1e-6 * i), 1.2 * Tc);
                sink += AS->p() + AS->hmolar() + AS->cpmolar();
            }
            best_upd = std::min(best_upd, std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / n);
        }
        CHECK(std::isfinite(sink));
        // NOLINTNEXTLINE(cppcoreguidelines-pro-type-vararg) -- timing report of a hidden test
        std::printf("%-14s N=%2zu  all() %6.1f ns  all_deltaonly() %6.1f ns  update(DmolarT)+p+h+cp %7.1f ns\n", fluid.c_str(), phi.elements.size(),
                    t_all, t_do, best_upd);
    }
}

#endif
