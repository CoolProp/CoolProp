// Exact virial coefficients (COO-8, GH #2991): B, C and their first and second temperature
// derivatives from the zero-density Taylor coefficients of the residual Helmholtz energy,
// c1 = dar/ddelta|_0 and c2 = (1/2) d2ar/ddelta2|_0, with no delta = 1e-12 evaluation.
// References: live multicomplex at exactly delta = 0 (delta^d by repeated multiplication, so
// it is exact there), finite differences for the T-derivatives, REFPROP where available, and
// 50-digit mpmath anchors (dev/scripts/gen_genexp_reference.py --virial).

#include "CoolProp/AbstractState.h"
#include "CoolProp/CoolProp.h"
#include "CoolProp/DataStructures.h"
#include "Backends/Cubics/CubicBackend.h"
#include "Backends/Helmholtz/HelmholtzEOSMixtureBackend.h"
#include "Backends/Helmholtz/ExcessHEFunction.h"
#include "CoolProp/fluids/Helmholtz.h"

#if defined(ENABLE_CATCH)
#    include <catch2/catch_all.hpp>

#    include <algorithm>
#    include <array>
#    include <cmath>
#    include <functional>
#    include <memory>
#    include <string>
#    include <utility>
#    include <vector>

using CoolProp::Skip_if_No_REFPROP;

namespace {
// Zero-density Taylor coefficients of ar, obtained from LIVE multicomplex
// autodiff at EXACTLY delta=0 -- the absolute oracle for the virial path
// (CoolProp-dr3, GH #2991).  G2 == 2*c2 == d^2(ar)/ddelta^2|_0 ;
// c1 == d(ar)/ddelta|_0 ; the d?c*_dtau* members are the 1st/2nd tau-derivatives.
// operator+= / operator* let the mixture reference be assembled as the
// composition-weighted sum of per-component + per-departure contributions.
struct VirialRefMcx
{
    double c1 = 0, G2 = 0, dc1_dtau = 0, dG2_dtau = 0, d2c1_dtau2 = 0, d2G2_dtau2 = 0;
    VirialRefMcx& operator+=(const VirialRefMcx& o) {
        c1 += o.c1;
        G2 += o.G2;
        dc1_dtau += o.dc1_dtau;
        dG2_dtau += o.dG2_dtau;
        d2c1_dtau2 += o.d2c1_dtau2;
        d2G2_dtau2 += o.d2G2_dtau2;
        return *this;
    }
    VirialRefMcx operator*(double s) const {
        return {c1 * s, G2 * s, dc1_dtau * s, dG2_dtau * s, d2c1_dtau2 * s, d2G2_dtau2 * s};
    }
};

// Integer power via repeated multiplication -- unlike pow(delta, d), which is
// exp(d*ln delta), this has no log(delta), so it (and its delta-derivatives)
// are finite AT delta=0.
inline mcx::MultiComplex<double> mcx_ipow(const mcx::MultiComplex<double>& x, int n) {
    mcx::MultiComplex<double> r = 1.0 + 0.0 * x;
    for (int i = 0; i < n; ++i)
        r = r * x;
    return r;
}

// Reproduce the generalized-exponential term ar = sum n*tau^t*delta^d*exp(u) in
// a delta=0-evaluable form: delta^d is built with mcx_ipow (integer power)
// instead of the exp(d*ln delta) that one_mcx uses.  The u-term guards mirror
// one_mcx()/all() exactly.  Differentiating THIS at exactly delta=0 gives the
// virial coefficients to machine precision (no small-delta / Taylor / roundoff
// floor) -- and, being an independent autodiff of the same ar, it is a genuine
// cross-check of the analytic add_virial_coeffs closed form.
std::function<mcx::MultiComplex<double>(const std::vector<mcx::MultiComplex<double>>&)>
  make_genexp_fcn(const CoolProp::ResidualHelmholtzGeneralizedExponential& g) {
    using MC = mcx::MultiComplex<double>;
    return [&g](const std::vector<MC>& x) -> MC {
        const MC &tau = x.at(0), &delta = x.at(1);
        MC sum = 0.0 * tau * delta;
        for (const auto& el : g.elements) {
            MC u = 0.0 * tau * delta;
            if (g.delta_li_in_u && ValidNumber(el.l_double) && el.l_double > 0 && std::abs(el.c) > DBL_EPSILON)
                u = u - el.c * mcx_ipow(delta, static_cast<int>(std::lround(el.l_double)));
            if (g.tau_mi_in_u && std::abs(el.m_double) > 0) u = u - el.omega * pow(tau, el.m_double);
            if (g.eta1_in_u && ValidNumber(el.eta1)) u = u - el.eta1 * (delta - el.epsilon1);
            if (g.eta2_in_u && ValidNumber(el.eta2)) u = u - el.eta2 * (delta - el.epsilon2) * (delta - el.epsilon2);
            if (g.beta1_in_u && ValidNumber(el.beta1)) u = u - el.beta1 * (tau - el.gamma1);
            if (g.beta2_in_u && ValidNumber(el.beta2)) u = u - el.beta2 * (tau - el.gamma2) * (tau - el.gamma2);
            sum = sum + el.n * pow(tau, el.t) * mcx_ipow(delta, static_cast<int>(std::lround(el.d))) * exp(u);
        }
        return sum;
    };
}

using virial_fcn_t = std::function<mcx::MultiComplex<double>(const std::vector<mcx::MultiComplex<double>>&)>;

// Zero-density coefficients (and their 1st/2nd tau-derivatives) of a single
// delta=0-evaluable functor, from multicomplex autodiff AT delta=0.
VirialRefMcx virial_ref_of_fcn(const virial_fcn_t& f, double tau) {
    auto D = [&](int nt, int nd) { return mcx::diff_mcxN(f, std::vector<double>{tau, 0.0}, std::vector<int>{nt, nd}); };
    return {D(0, 1), D(0, 2), D(1, 1), D(1, 2), D(2, 1), D(2, 2)};
}

// Zero-density Taylor coefficients of ONE residual container (GenExp via the
// delta=0-evaluable functor + NonAnalytic via its already-delta=0-safe one_mcx),
// at the given tau.  GaoB is excluded -- its one_mcx codes pow(delta,d), whose
// diff_mcxN overflows near delta=0 (GaoB is covered by its own dedicated test).
VirialRefMcx virial_ref_container(CoolProp::ResidualHelmholtzContainer& al, double tau) {
    using MC = mcx::MultiComplex<double>;
    VirialRefMcx r;
    r += virial_ref_of_fcn(make_genexp_fcn(al.GenExp), tau);
    r += virial_ref_of_fcn([&al](const std::vector<MC>& x) { return al.NonAnalytic.one_mcx(x.at(0), x.at(1)); }, tau);
    return r;
}

// Live multicomplex reference for the full residual (pure OR mixture), evaluated
// at EXACTLY delta=0 (machine precision, no Taylor correction).  Mirrors the
// mixture structure of the production path:
//   corresponding states: sum_i x_i * (component i container virials)
//   excess/departure:      sum_{i<j} x_i x_j F_ij * (departure_ij GenExp virials)
// all at the mixture reducing tau = AS.tau().
VirialRefMcx virial_ref_mcx(CoolProp::AbstractState& AS) {
    auto& be = dynamic_cast<CoolProp::HelmholtzEOSMixtureBackend&>(AS);
    const double tau = AS.tau();
    const std::vector<CoolPropDbl>& x = be.get_mole_fractions();
    VirialRefMcx r;
    // Corresponding-states contribution.
    for (std::size_t i = 0; i < x.size(); ++i) {
        r += virial_ref_container(be.get_components().at(i).EOS().alphar, tau) * static_cast<double>(x.at(i));
    }
    // Excess (departure) contribution -- departure functions are GenExp (phi).
    CoolProp::ExcessTerm& ex = be.residual_helmholtz->Excess;
    for (std::size_t i = 0; i + 1 < ex.N; ++i) {
        for (std::size_t j = i + 1; j < ex.N; ++j) {
            const double w = static_cast<double>(x.at(i) * x.at(j)) * ex.F.at(i).at(j);
            r += virial_ref_of_fcn(make_genexp_fcn(ex.DepartureFunctionMatrix.at(i).at(j)->phi), tau) * w;
        }
    }
    return r;
}

// Check all six virial accessors against the delta=0 mcx reference.  With
// tau = T_r/T: dtau/dT = -T_r/T^2, d2tau/dT2 = 2*T_r/T^3.  The reference is
// evaluated at EXACTLY delta=0, so it carries no small-delta / Taylor /
// roundoff error and the exact analytic path agrees to a few ULP -- the 1e-12
// tolerance is pure platform-rounding margin (measured ~1e-15).
void check_virials_vs_mcx(CoolProp::AbstractState& AS, double T) {
    const VirialRefMcx ref = virial_ref_mcx(AS);
    const double rr = AS.rhomolar_reducing(), Tr = AS.T_reducing();
    const double tau_T = -Tr / (T * T), tau_TT = 2.0 * Tr / (T * T * T);
    CHECK(AS.Bvirial() == Catch::Approx(ref.c1 / rr).epsilon(1e-12));
    CHECK(AS.Cvirial() == Catch::Approx(ref.G2 / (rr * rr)).epsilon(1e-12));
    CHECK(AS.dBvirial_dT() == Catch::Approx(ref.dc1_dtau * tau_T / rr).epsilon(1e-12));
    CHECK(AS.dCvirial_dT() == Catch::Approx(ref.dG2_dtau * tau_T / (rr * rr)).epsilon(1e-12));
    CHECK(AS.d2Bvirial_dT2() == Catch::Approx((ref.d2c1_dtau2 * tau_T * tau_T + ref.dc1_dtau * tau_TT) / rr).epsilon(1e-12));
    CHECK(AS.d2Cvirial_dT2() == Catch::Approx((ref.d2G2_dtau2 * tau_T * tau_T + ref.dG2_dtau * tau_TT) / (rr * rr)).epsilon(1e-12));
}
}  // namespace

TEST_CASE("Virials match live multicomplex derivatives (pure)", "[virial]") {
    // Absolute oracle: the six public virial accessors (B, C, and their 1st/2nd
    // T-derivatives) must agree with the zero-density Taylor coefficients of ar
    // from live multicomplex autodiff at exactly delta=0 -- NOT frozen
    // delta=1e-12 constants (the fudge being removed).
    struct Row
    {
        const char* fluid;
        double T;
    };
    for (const auto& r : {Row{"Nitrogen", 300}, Row{"CarbonDioxide", 300}, Row{"Methane", 250}, Row{"Propane", 300}, Row{"Water", 500}}) {
        CAPTURE(r.fluid, r.T);
        std::shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory("HEOS", r.fluid));
        AS->update(CoolProp::DmolarT_INPUTS, 1e-10, r.T);
        check_virials_vs_mcx(*AS, r.T);
    }
}

TEST_CASE("Virials match live multicomplex derivatives (mixtures)", "[virial]") {
    // CI-runnable machine-precision check of the mixture virial path
    // (corresponding-states + excess/departure), which is otherwise only
    // covered by the REFPROP cross-check that skips without REFPROP.
    struct M
    {
        const char* names;
        std::vector<double> z;
    };
    for (const auto& mix :
         {M{"Methane&Ethane", {0.7, 0.3}}, M{"Nitrogen&CarbonDioxide", {0.5, 0.5}}, M{"Methane&Nitrogen&CarbonDioxide", {0.8, 0.1, 0.1}},
          // CarbonDioxide-Water's departure function has a d = 0 Exponential term, which reaches B.
          M{"CarbonDioxide&Water", {0.6, 0.4}}}) {
        CAPTURE(mix.names);
        std::shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory("HEOS", mix.names));
        AS->set_mole_fractions(mix.z);
        for (double T : {250.0, 300.0, 400.0}) {
            CAPTURE(T);
            AS->update(CoolProp::DmolarT_INPUTS, 1e-10, T);
            check_virials_vs_mcx(*AS, T);
        }
    }
}

TEST_CASE("virial T-derivatives match a finite difference", "[virial]") {
    // Independent check of the temperature-derivative wiring (dtau/dT chain,
    // including d2tau/dT2 for the second derivatives): the analytic dB/dT,
    // dC/dT and d2B/dT2, d2C/dT2 must match central finite differences of the
    // exact B(T), C(T) and of dB/dT, dC/dT.  Covers GenExp (Methane/CO2/Water),
    // GaoB (Ammonia) and the cubics.
    using Case = std::pair<const char*, const char*>;
    for (const auto& [backend, f] : {Case{"HEOS", "Methane"}, Case{"HEOS", "CarbonDioxide"}, Case{"HEOS", "Water"}, Case{"HEOS", "Ammonia"},
                                     Case{"SRK", "Methane"}, Case{"PR", "Propane"}}) {
        CAPTURE(std::string(backend), std::string(f));
        std::shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory(backend, f));
        const double T = 320.0, h = 1e-2;
        auto at = [&](double TT) {
            AS->update(CoolProp::DmolarT_INPUTS, 1e-10, TT);
            return AS.get();
        };
        const double dBdT_fd = (at(T + h)->Bvirial() - at(T - h)->Bvirial()) / (2 * h);
        const double dCdT_fd = (at(T + h)->Cvirial() - at(T - h)->Cvirial()) / (2 * h);
        const double d2BdT2_fd = (at(T + h)->dBvirial_dT() - at(T - h)->dBvirial_dT()) / (2 * h);
        const double d2CdT2_fd = (at(T + h)->dCvirial_dT() - at(T - h)->dCvirial_dT()) / (2 * h);
        AS->update(CoolProp::DmolarT_INPUTS, 1e-10, T);
        CHECK(AS->dBvirial_dT() == Catch::Approx(dBdT_fd).epsilon(1e-6));
        CHECK(AS->dCvirial_dT() == Catch::Approx(dCdT_fd).epsilon(1e-5));
        CHECK(AS->d2Bvirial_dT2() == Catch::Approx(d2BdT2_fd).epsilon(1e-6));
        CHECK(AS->d2Cvirial_dT2() == Catch::Approx(d2CdT2_fd).epsilon(1e-5));
    }
}

TEST_CASE("virial second T-derivatives are PropsSI outputs", "[virial]") {
    shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory("HEOS", "Nitrogen"));
    AS->update(CoolProp::DmolarT_INPUTS, 1.0, 300.0);
    CHECK(CoolProp::PropsSI("d2Bvirial_dT2", "Dmolar", 1.0, "T", 300.0, "Nitrogen") == AS->d2Bvirial_dT2());
    CHECK(CoolProp::PropsSI("d2Cvirial_dT2", "Dmolar", 1.0, "T", 300.0, "Nitrogen") == AS->d2Cvirial_dT2());
}

TEST_CASE("GaoB exact virials match multicomplex at delta=0", "[virial]") {
    // GaoB's one_mcx codes pow(delta,d), whose diff_mcxN overflows near delta=0,
    // so the main mcx oracle excludes it and REFPROP covers it (locally).  This
    // gives GaoB a CI-runnable machine-precision check: build the term AND an
    // independent delta=0-evaluable functor from the same parameters (Ammonia's
    // GaoB EOS) and confirm the analytic add_virial_coeffs matches the autodiff.
    using MC = mcx::MultiComplex<double>;
    const std::vector<double> n = {-1.6909858, 0.93739074}, t = {4.3315, 4.015}, d = {1, 1}, eta = {-2.8452, -2.8342}, beta = {0.3696, 0.2962},
                              gamma = {1.108, 1.313}, epsilon = {0.4478, 0.44689}, b = {1.244, 0.6826};
    const std::vector<CoolPropDbl> nc(n.begin(), n.end()), tc(t.begin(), t.end()), dc(d.begin(), d.end()), etac(eta.begin(), eta.end()),
      betac(beta.begin(), beta.end()), gammac(gamma.begin(), gamma.end()), epsc(epsilon.begin(), epsilon.end()), bc(b.begin(), b.end());
    CoolProp::ResidualHelmholtzGaoB gaob(nc, tc, dc, etac, betac, gammac, epsc, bc);

    // ar = sum n*tau^t*exp(1/(b+beta*(tau-gam)^2)) * delta^d*exp(eta*(delta-eps)^2)
    // with delta^d built by repeated multiplication so it is finite at delta=0.
    std::function<MC(const std::vector<MC>&)> f = [&](const std::vector<MC>& x) -> MC {
        const MC &tau = x.at(0), &delta = x.at(1);
        MC sum = 0.0 * tau * delta;
        for (std::size_t i = 0; i < n.size(); ++i) {
            const MC q = b.at(i) + beta.at(i) * (tau - gamma.at(i)) * (tau - gamma.at(i));
            const MC ftau = pow(tau, t.at(i)) * exp(1.0 / q);
            const MC fdelta =
              mcx_ipow(delta, static_cast<int>(std::lround(d.at(i)))) * exp(eta.at(i) * (delta - epsilon.at(i)) * (delta - epsilon.at(i)));
            sum = sum + n.at(i) * ftau * fdelta;
        }
        return sum;
    };
    for (double tau : {0.9, 1.16, 1.4}) {
        CAPTURE(tau);
        CoolProp::VirialCoeffs vc;
        REQUIRE(gaob.add_virial_coeffs(tau, vc));
        auto D = [&](int nt, int nd) { return mcx::diff_mcxN(f, std::vector<double>{tau, 0.0}, std::vector<int>{nt, nd}); };
        CHECK(vc.c1 == Catch::Approx(D(0, 1)).epsilon(1e-12));
        CHECK(2.0 * vc.c2 == Catch::Approx(D(0, 2)).epsilon(1e-12));
        CHECK(vc.dc1_dtau == Catch::Approx(D(1, 1)).epsilon(1e-12));
        CHECK(2.0 * vc.dc2_dtau == Catch::Approx(D(1, 2)).epsilon(1e-12));
        CHECK(vc.d2c1_dtau2 == Catch::Approx(D(2, 1)).epsilon(1e-12));
        CHECK(2.0 * vc.d2c2_dtau2 == Catch::Approx(D(2, 2)).epsilon(1e-12));
    }
}

TEST_CASE("SAFT associating term evaluates at exactly delta=0", "[virial]") {
    // The SAFT associating term is a backup EOS (e.g. Methanol's second EOS),
    // so it is exercised by the virial_coeffs_of() fallback, which now reads the
    // coefficients at exactly delta=0.  SAFT has no one_mcx (no mcx oracle), so
    // verify directly that all(tau, 0) is finite and equals the delta->0 limit.
    // Params are Methanol's ResidualHelmholtzAssociating EOS (a,m,eps,vbarn,kappa).
    CoolProp::ResidualHelmholtzSAFTAssociating saft(2.0, 0.977118832, 5.46341463, 0.204481952, 0.00148852832);
    const double tau = 1.2;
    CoolProp::HelmholtzDerivatives d0;
    saft.all(tau, 0.0, d0);
    // Every coefficient the virial path reads must be finite at delta=0.
    CHECK(ValidNumber(d0.dalphar_ddelta));
    CHECK(ValidNumber(d0.d2alphar_ddelta2));
    CHECK(ValidNumber(d0.d2alphar_ddelta_dtau));
    CHECK(ValidNumber(d0.d3alphar_ddelta2_dtau));
    // SAFT genuinely contributes to B and C (nonzero c1, c2).
    CHECK(std::abs(d0.dalphar_ddelta) > 1e-6);
    CHECK(std::abs(d0.d2alphar_ddelta2) > 1e-6);
    // delta=0 must equal the delta->0 limit: dar/ddelta(delta) = c1 + 2*c2*delta,
    // so all(tau,delta_small).dalphar_ddelta -> all(tau,0).dalphar_ddelta.
    for (double dd : {1e-6, 1e-7, 1e-8}) {
        CoolProp::HelmholtzDerivatives ds;
        saft.all(tau, dd, ds);
        CHECK(ds.dalphar_ddelta == Catch::Approx(d0.dalphar_ddelta).epsilon(1e-4));
        CHECK(ds.d2alphar_ddelta2 == Catch::Approx(d0.d2alphar_ddelta2).epsilon(1e-4));
    }
    // The term has no d4alphar_ddelta2_dtau2: d2C/dT2 is an error, not NaN; the others still work.
    CoolProp::HelmholtzEOSMixtureBackend AS(std::vector<std::string>{"Methanol"});
    AS.get_components().at(0).EOS().alphar.SAFT = saft;
    AS.update(CoolProp::DmolarT_INPUTS, 1e-10, 320.0);
    CHECK(ValidNumber(AS.dCvirial_dT()));
    CHECK(ValidNumber(AS.d2Bvirial_dT2()));
    CHECK_THROWS_AS(AS.d2Cvirial_dT2(), CoolProp::NotImplementedError);
}

TEST_CASE("Cubic-backend virials are nonzero (CubicResidualHelmholtz override)", "[virial]") {
    // Regression guard: CubicResidualHelmholtz overrides all() but not the
    // CS/Excess containers, so it must override virial_coeffs() too -- otherwise
    // the dedicated virial path returns exactly 0 for every cubic backend.
    for (const char* backend : {"SRK", "PR"}) {
        CAPTURE(backend);
        std::shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory(backend, "Methane"));
        AS->update(CoolProp::DmolarT_INPUTS, 1e-10, 300.0);
        const double B = AS->Bvirial(), C = AS->Cvirial();
        // A cubic EOS has a finite, nonzero second/third virial; the pre-fix
        // regression made both identically 0.
        CHECK(ValidNumber(B));
        CHECK(ValidNumber(C));
        CHECK(std::abs(B) > 1e-9);
        // Reconstruct B directly from the cubic residual derivative at delta->0
        // (the path the accessor now uses) as an independent consistency check.
        auto& be = dynamic_cast<CoolProp::HelmholtzEOSMixtureBackend&>(*AS);
        const double c1 = be.calc_alphar_deriv_nocache(0, 1, be.get_mole_fractions(), AS->tau(), 1e-12);
        CHECK(B == Catch::Approx(c1 / AS->rhomolar_reducing()).epsilon(1e-10));
    }
}

TEST_CASE("Bvirial/Cvirial vs REFPROP (pure incl. GaoB)", "[virial][refprop]") {
    // Independent cross-check of the exact virial path against REFPROP's
    // VIRBdll/VIRCdll.  Ammonia is the GaoB fluid -- the only end-to-end check
    // of ResidualHelmholtzGaoB::add_virial_coeffs, since GaoB's one_mcx
    // overflows under diff_mcxN so the mcx oracle above cannot cover it.
    Skip_if_No_REFPROP();
    struct Row
    {
        const char* fluid;
        double T;
    };
    // Same EOS in both codes, and REFPROP's B and C are exact for these (checked against 50-digit
    // mpmath: Nitrogen, Methane, Propane to ~1e-16, Water to ~1e-12), so the two must agree to rounding.
    for (const auto& r : {Row{"Nitrogen", 300}, Row{"Methane", 250}, Row{"Propane", 300}, Row{"Water", 500}, Row{"Ammonia", 350}}) {
        CAPTURE(r.fluid, r.T);
        std::shared_ptr<CoolProp::AbstractState> H(CoolProp::AbstractState::factory("HEOS", r.fluid));
        std::shared_ptr<CoolProp::AbstractState> R(CoolProp::AbstractState::factory("REFPROP", r.fluid));
        H->update(CoolProp::DmolarT_INPUTS, 1e-10, r.T);
        R->update(CoolProp::DmolarT_INPUTS, 1e-10, r.T);
        CHECK(H->Bvirial() == Catch::Approx(R->Bvirial()).epsilon(1e-11));
        CHECK(H->Cvirial() == Catch::Approx(R->Cvirial()).epsilon(1e-11));
    }
    // CO2: REFPROP's own virials are the less accurate side, because they leave out the non-analytic
    // terms.  Those are not zero in the zero-density limit: their damping leaves a factor exp(-C), with
    // C = 10 and 12.5 for CO2 (28 and 32 for Water, where it is negligible).  At 300 K that is
    // 1.9e-4 cm^3/mol in B and 0.37 cm^6/mol^2 in C (1.6e-6 and 7.9e-5 relative).  With the terms added to
    // REFPROP's values, the two must agree like the fluids above.
    {
        CoolProp::HelmholtzEOSMixtureBackend H(std::vector<std::string>{"CarbonDioxide"});
        std::shared_ptr<CoolProp::AbstractState> R(CoolProp::AbstractState::factory("REFPROP", "CarbonDioxide"));
        auto& nonanalytic = H.get_components().at(0).EOS().alphar.NonAnalytic;
        const double rho_r = H.rhomolar_reducing();
        for (double T : {250.0, 290.0, 300.0, 304.0, 310.0, 330.0, 400.0}) {
            CAPTURE(T);
            H.update(CoolProp::DmolarT_INPUTS, 1e-10, T);
            R->update(CoolProp::DmolarT_INPUTS, 1e-10, T);
            CoolProp::HelmholtzDerivatives na;
            nonanalytic.all(H.tau(), 0.0, na);
            CHECK(H.Bvirial() == Catch::Approx(R->Bvirial() + na.dalphar_ddelta / rho_r).epsilon(1e-10));
            CHECK(H.Cvirial() == Catch::Approx(R->Cvirial() + na.d2alphar_ddelta2 / (rho_r * rho_r)).epsilon(1e-10));
        }
    }
}
TEST_CASE("Bvirial/Cvirial vs REFPROP (mixtures)", "[virial][refprop]") {
    // Mixtures exercise the corresponding-states + excess/departure virial
    // plumbing (per the explicit mixture request in GH #2991).
    Skip_if_No_REFPROP();
    struct M
    {
        const char* names;
        std::vector<double> z;
    };
    for (const auto& mix :
         {M{"Methane&Ethane", {0.7, 0.3}}, M{"Nitrogen&CarbonDioxide", {0.5, 0.5}}, M{"Methane&Nitrogen&CarbonDioxide", {0.8, 0.1, 0.1}}}) {
        CAPTURE(mix.names);
        std::shared_ptr<CoolProp::AbstractState> H(CoolProp::AbstractState::factory("HEOS", mix.names));
        std::shared_ptr<CoolProp::AbstractState> R(CoolProp::AbstractState::factory("REFPROP", mix.names));
        H->set_mole_fractions(mix.z);
        R->set_mole_fractions(mix.z);
        for (double T : {250.0, 300.0, 400.0}) {
            CAPTURE(T);
            H->update(CoolProp::DmolarT_INPUTS, 1e-10, T);
            R->update(CoolProp::DmolarT_INPUTS, 1e-10, T);
            // Measured agreement is B ~1e-8, C ~1e-6.  Pure same-EOS fluids agree to 1e-12 (above), so
            // this is the two codes' mixture models (reducing parameters, departure functions, and
            // REFPROP's CO2 virials for the CO2 mixtures), not the virial evaluation.
            CHECK(H->Bvirial() == Catch::Approx(R->Bvirial()).epsilon(1e-6));
            CHECK(H->Cvirial() == Catch::Approx(R->Cvirial()).epsilon(5e-5));
        }
    }
}

namespace {
struct VirialAnchor
{
    const char* fluid;
    double tau;
    std::array<double, 6> value;  // c1, c2, dc1/dtau, dc2/dtau, d2c1/dtau2, d2c2/dtau2
};
// Generated by dev/scripts/gen_genexp_reference.py --virial
const std::vector<VirialAnchor> virial_anchors = {
  {"R134a",
   0.6,
   {-2.7327638326836974e-1, 1.2609894935140402e-1, -2.0120872305297842, 2.3615949229973901e-1, -2.6544995244091497, 1.2113926517069147}},
  {"R134a", 1.0, {-1.3516610359999999, 3.2797148599999999e-1, -3.5598592599999999, 7.8621736999999995e-1, -5.32878504, 1.3409460174999999}},
  {"R134a",
   1.7,
   {-5.8222754049712705, 4.2339259248223259e-1, -1.0887510219122055e+1, -3.535768031301729, -2.1860727404485097e+1, -2.8823312670723735e+1}},
  {"Methane",
   0.6,
   {-3.6541979719445229e-1, 1.1974125914780942e-1, -1.7555445796813592, 2.3283259430954895e-1, -1.1847585517274753, 3.950460577465623e-1}},
  {"Methane",
   1.0,
   {-1.1649948660299999, 2.0484100109097209e-1, -2.2552420032399999, 2.6778472296213855e-2, -1.3792525888650004, -2.2336158191849212}},
  {"Methane",
   1.7,
   {-3.1670840272969824, -2.839686627687524, -3.6321686782510473, -1.6943376011590836e+1, -2.8232750371529765, -8.2603211245990903e+1}},
  {"n-Propane",
   0.6,
   {-3.2187220200740418e-1, 1.2734249827684945e-1, -1.9491977175587456, 2.9426785238136836e-1, -1.334137200313585, 7.9924851923669644e-1}},
  {"n-Propane",
   1.0,
   {-1.2287908750662506, 2.5849107248153814e-1, -2.6715914230167758, 1.9420012965523127e-1, -2.5399902500970301, -1.5986317844674025}},
  {"n-Propane",
   1.7,
   {-3.8886739932809146, -5.6330255552345613e-1, -5.1307143351312715, -3.5856837594739256, -4.1827789615816715, -9.5331140994927389}},
  {"Hydrogen",
   0.6,
   {-4.1169528028013374e-1, 5.6138347805427317e-2, -1.5278325328648314, 1.4965908736001583e-1, -6.4863003003584528e-1, 5.5443317519836682e-1}},
  {"Hydrogen",
   1.0,
   {-1.0681553062868737, 1.5038588499001191e-1, -1.7373282655190061, 2.7007243957855604e-1, -3.9081060458414295e-1, -2.4958409896849931e-1}},
  {"Hydrogen",
   1.7,
   {-2.3510563983803457, -1.9350486874679691e-1, -1.9124441988765058, -2.2306585894214423, -2.7555834057955773e-1, -8.5392576280909208}},
  {"Nitrogen",
   0.6,
   {-3.4493002775229326e-1, 1.1384932790482661e-1, -1.7489965067664537, 1.8549275261768521e-1, -1.2089013034432191, 4.3004269572383876e-1}},
  {"Nitrogen",
   1.0,
   {-1.144958767013124, 1.9427697522644271e-1, -2.2672578413436419, 1.0239992377465011e-1, -1.4432333492788726, -1.3232291500149069}},
  {"Nitrogen",
   1.7,
   {-3.1538314329228085, -8.8902891510510615e-1, -3.5866520265316568, -5.0042374410404566, -2.4203771465352753, -1.7208303389334578e+1}},
  {"n-Decane",
   0.6,
   {-2.4547005602695959e-1, 3.5122900945507908e-1, -2.0679506715812993, 4.0266619309584461e-2, -3.3565932788875597, -7.713262733741887e-1}},
  {"n-Decane",
   1.0,
   {-1.4264300000000001, 3.1598999999999999e-1, -4.0800512500000002, -1.9684874999999999e-1, -6.9864201562500003, -4.6840265624999998e-1}},
  {"n-Decane",
   1.7,
   {-6.6983052698234959, 8.2178703620047794e-2, -1.2088124961380212e+1, -4.5094991659596464e-1, -1.6446850677897164e+1, -2.8970144693308598e-1}},
  {"R125",
   0.6,
   {-2.8713792652099727e-1, 1.7218375930399879e-1, -1.9352399230640672, 2.5807094936060944e-1, -1.9316450039299306, -1.7773129668452856e-1}},
  {"R125",
   1.0,
   {-1.2757152279999998, 2.3396215672814434e-1, -3.1798194434000002, 1.9089107638803323e-2, -4.4752601745860009, -6.6417074068169377e-1}},
  {"R125", 1.7, {-5.028627728814138, 2.0344821050038528e-2, -8.1637961122992931, -1.0710364430041698, -9.7813117757763685, -4.7871186148529632}},
  {"Methanol",
   0.6,
   {-1.0028623261067398, 6.8806382188383901e-1, 2.0891561392197951, -2.9866872717859681, -1.2604392174677614e+1, -2.4959814067496898}},
  {"Methanol",
   1.0,
   {-1.4068749581267984, -8.2379533286048036e-1, -4.5495504641294952, -5.8336163317598796, -1.9692186316585783e+1, -2.1906736748304396e+1}},
  {"Methanol",
   1.7,
   {-1.362754706396727e+1, -2.315602389953736e+1, -4.6240519300670149e+1, -8.5008083844110855e+1, -1.7980447310797154e+2, -2.5628738066393548e+2}},
  {"Water",
   0.6,
   {-2.8231893971305454e-1, 2.0187488194345414e-2, -1.9470323956012057, 1.1637471379838626e-1, -3.9468262378528513, 7.4260326399572192e-1}},
  {"Water", 1.0, {-1.444253145402172, -9.2096315511620047e-2, -4.0823749162227628, -2.0810784526903102, -7.2888968060624182, -2.3558556806591958e+1}},
  {"Water",
   1.7,
   {-7.4748752167147865, -5.8124492603090567e+1, -1.6558035396841513e+1, -3.5329560474183744e+2, -3.8587737393473107e+1, -1.9244608390552717e+3}},
  {"CarbonDioxide",
   0.6,
   {-3.1067919445455946e-1, 1.4262780395922846e-1, -1.8951156689492432, 2.4499947634357134e-1, -1.8805591873672596, 3.4892595849760117e-1}},
  {"CarbonDioxide",
   1.0,
   {-1.248569420666186, 2.6181369707580522e-1, -2.8813592724183457, 3.0869597408115289e-1, -3.18942581791877, -3.2832602891572053e-1}},
  {"CarbonDioxide",
   1.7,
   {-4.3768118241042218, -1.2816100126529437e-1, -6.6721332675302745, -2.7510969757532208, -8.5561232556042808, -1.2275448386526952e+1}},
  {"R123", 0.6, {-1.7910586392773969e-1, -9.1674371668376143e-2, -2.4113364681861825, 6.010662653601896e-1, -1.1264472284527331, 2.7313792404663464}},
  {"R123", 1.0, {-1.2843272162801134, 2.7343758657010234e-1, -3.2834462587029862, 9.3690220541438318e-1, -3.5930019793637791, -1.582490565800946}},
  {"R123", 1.7, {-4.9702983682563784, -5.0126922120998717e-1, -8.0093460766402323, -4.92430759267716, -1.008704539943344e+1, -1.6787839408949085e+1}},
  {"R13", 0.6, {-2.8519267614719033e-1, 9.1910556201877491e-2, -1.881559337904736, 1.139382750672494e-2, -1.5023696470956799, 1.1274787279616664}},
  {"R13", 1.0, {-1.206138214786, 1.7812490415435401e-1, -2.835978834404, 3.3494426154014231e-1, -3.194526833816, -2.1781614236898916e-1}},
  {"R13", 1.7, {-4.1553653825756801, -6.9226663384402656e-1, -5.8091999073825478, -5.1811723509001363, -5.0700874501983199, -2.0839351472641105e+1}},
};
}  // namespace

TEST_CASE("Exact virial Taylor coefficients match 50-digit references", "[virial]") {
    // The anchors (mpmath, exactly at delta = 0) are the whole residual: generalized-exponential terms
    // of every kind (including the BWR-style d = 0 terms of R123 and R13), and for Water and CO2 the
    // non-analytic terms, which the virial path evaluates at exactly delta = 0.
    REQUIRE(virial_anchors.size() == 36);  // 12 fluids x 3 tau: a short generated table fails here
    for (const VirialAnchor& a : virial_anchors) {
        std::shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory("HEOS", a.fluid));
        auto* heos = dynamic_cast<CoolProp::HelmholtzEOSMixtureBackend*>(AS.get());
        REQUIRE(heos != nullptr);
        const CoolProp::VirialCoeffs vc = heos->get_components().at(0).EOS().alphar.virial_coeffs(a.tau);
        const std::array<double, 6> got = {vc.c1, vc.c2, vc.dc1_dtau, vc.dc2_dtau, vc.d2c1_dtau2, vc.d2c2_dtau2};
        const double scale = std::abs(a.value.at(0)) + std::abs(a.value.at(1));
        for (std::size_t q = 0; q < 6; ++q) {
            CAPTURE(a.fluid, a.tau, q, got.at(q), a.value.at(q));
            CHECK(std::abs(got.at(q) - a.value.at(q)) <= 1e-13 * std::abs(a.value.at(q)) + 1e-15 * scale);  // a NaN fails
        }
        // And through the public API: B = c1/rho_r, C = 2 c2/rho_r^2 at T = T_r/tau.
        AS->update(CoolProp::DmolarT_INPUTS, 1e-10, heos->T_reducing() / a.tau);
        const double rr = AS->rhomolar_reducing();
        CHECK(AS->Bvirial() == Catch::Approx(a.value.at(0) / rr).epsilon(1e-13));
        CHECK(AS->Cvirial() == Catch::Approx(2 * a.value.at(1) / (rr * rr)).epsilon(1e-13).margin(1e-15 * scale / (rr * rr)));
    }
}

TEST_CASE("Virials of every fluid match the ordinary alphar derivatives extrapolated to zero density", "[virial]") {
    // For every fluid in the library, so a new fluid is covered too: the closed-form virials of its
    // generalized-exponential and GaoB terms against the finite-density alphar derivatives.  (Other
    // kinds of term use the same code on both sides; the 50-digit anchors cover the non-analytic ones.)
    const std::vector<std::string> fluids = strsplit(CoolProp::get_global_param_string("fluids_list"), ',');
    REQUIRE(fluids.size() > 100);
    for (const std::string& fluid : fluids) {
        std::shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory("HEOS", fluid));
        AS->specify_phase(CoolProp::iphase_gas);
        CAPTURE(fluid);
        const double Tr = AS->T_reducing(), rr = AS->rhomolar_reducing();
        for (const double Tred : {0.7, 1.0, 1.5}) {
            const double T = Tr * Tred, tau = 1 / Tred;
            // d(alphar)/d(delta) and its tau-derivatives, then d2(alphar)/d(delta)2 and its tau-derivatives
            constexpr std::size_t levels = 5;
            std::array<std::array<double, 6>, levels> a{};
            for (std::size_t i = 0; i < levels; ++i) {
                AS->update(CoolProp::DmolarT_INPUTS, 5e-4 / static_cast<double>(1U << i) * rr, T);
                a.at(i) = {AS->dalphar_dDelta(),   AS->d2alphar_dDelta_dTau(),  AS->d3alphar_dDelta_dTau2(),
                           AS->d2alphar_dDelta2(), AS->d3alphar_dDelta2_dTau(), AS->d4alphar_dDelta2_dTau2()};
            }
            // Richardson extrapolation to delta = 0, halving delta at each level
            for (std::size_t k = 1; k < levels; ++k) {
                const auto w = static_cast<double>(1U << k);
                for (std::size_t i = 0; i + k < levels; ++i) {
                    for (std::size_t q = 0; q < 6; ++q) {
                        a.at(i).at(q) = (w * a.at(i + 1).at(q) - a.at(i).at(q)) / (w - 1);
                    }
                }
            }
            const std::array<double, 6>& d = a.at(0);
            // Dimensionless: T dX/dT = -tau X_tau and T^2 d2X/dT2 = tau^2 X_tautau + 2 tau X_tau
            const std::array<double, 6> want = {d.at(0), -tau * d.at(1), tau * tau * d.at(2) + 2 * tau * d.at(1),
                                                d.at(3), -tau * d.at(4), tau * tau * d.at(5) + 2 * tau * d.at(4)};
            const std::array<double, 6> got = {AS->Bvirial() * rr,      AS->dBvirial_dT() * T * rr,      AS->d2Bvirial_dT2() * T * T * rr,
                                               AS->Cvirial() * rr * rr, AS->dCvirial_dT() * T * rr * rr, AS->d2Cvirial_dT2() * T * T * rr * rr};
            for (std::size_t q = 0; q < 6; ++q) {
                CAPTURE(Tred, q, got.at(q), want.at(q));
                // Worst measured: 2.9e-11 (d2B/dT2 of Water at Tred = 0.7), from the extrapolation
                CHECK(std::abs(got.at(q) - want.at(q)) <= 1e-9 * std::max(std::abs(want.at(q)), 1.0));  // a NaN fails
            }
        }
    }
}

TEST_CASE("Cubic mixture virials match their closed forms and mixing rule", "[virial]") {
    // SRK and PR: B = b - a/(RT) and C = b^2 + (Delta_1 + Delta_2) a b/(RT), with the mixture a and b.
    // With van der Waals mixing B is also exactly quadratic in composition.  (Not true of HEOS mixtures.)
    const std::string backend = GENERATE("SRK", "PR");
    const std::string names = GENERATE("Methane&Ethane", "Nitrogen&CarbonDioxide");
    CAPTURE(backend, names);
    const double sum_Delta = (backend == "SRK") ? 1 : 2;  // SRK: 1 + 0;  PR: (1 + sqrt 2) + (1 - sqrt 2)
    const double T = 350;
    std::shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory(backend, names));
    auto* ACB = dynamic_cast<CoolProp::AbstractCubicBackend*>(AS.get());
    REQUIRE(ACB != nullptr);
    std::array<double, 5> B{};
    for (std::size_t i = 0; i < 5; ++i) {
        const double x = 0.25 * static_cast<double>(i);
        CAPTURE(x);
        const std::vector<double> z = {x, 1 - x};
        AS->set_mole_fractions(z);
        AS->update(CoolProp::DmolarT_INPUTS, 1e-6, T);
        auto& cubic = ACB->get_cubic();
        const double b = cubic->bm_term(z), a_RT = cubic->am_term(AS->tau(), z, 0) / (cubic->get_R_u() * T);
        B.at(i) = AS->Bvirial();
        CHECK(B.at(i) == Catch::Approx(b - a_RT).epsilon(1e-12));
        CHECK(AS->Cvirial() == Catch::Approx(b * b + sum_Delta * a_RT * b).epsilon(1e-12));
    }
    // The cross-virial B12 from B = x^2 B11 + 2 x (1-x) B12 + (1-x)^2 B22 is the same at every composition
    const auto B12 = [&B](std::size_t i) {
        const double x = 0.25 * static_cast<double>(i);
        return (B.at(i) - x * x * B.at(4) - (1 - x) * (1 - x) * B.at(0)) / (2 * x * (1 - x));
    };
    CHECK(B12(1) == Catch::Approx(B12(2)).epsilon(1e-11));
    CHECK(B12(3) == Catch::Approx(B12(2)).epsilon(1e-11));
}

TEST_CASE("Exact virials refuse terms with no finite zero-density limit", "[virial]") {
    using CoolProp::ResidualHelmholtzGeneralizedExponential;
    CoolProp::VirialCoeffs vc;
    {  // non-integer density power below 2: B or C diverges
        ResidualHelmholtzGeneralizedExponential phi;
        phi.add_Power({0.1}, {1.5}, {1.0}, {0});
        phi.finish();
        CHECK_THROWS_AS(phi.add_virial_coeffs(1.0, vc), CoolProp::ValueError);
    }
    {  // negative density power: diverges at zero density
        ResidualHelmholtzGeneralizedExponential phi;
        phi.add_Power({0.1}, {-1}, {1.0}, {0});
        phi.finish();
        CHECK_THROWS_AS(phi.add_virial_coeffs(1.0, vc), CoolProp::ValueError);
    }
    {  // d = 0 with delta^l, non-integer l < 1: the first derivative (B) diverges
        ResidualHelmholtzGeneralizedExponential phi;
        phi.add_Exponential({0.1}, {0}, {1.0}, {1.0}, {0.5});
        phi.finish();
        CHECK_THROWS_AS(phi.add_virial_coeffs(1.0, vc), CoolProp::ValueError);
    }
    {  // d = 0 with delta^l, non-integer 1 < l < 2: the second derivative diverges
        ResidualHelmholtzGeneralizedExponential phi;
        phi.add_Exponential({0.1}, {0}, {1.0}, {1.0}, {1.5});
        phi.finish();
        CHECK_THROWS_AS(phi.add_virial_coeffs(1.0, vc), CoolProp::ValueError);
    }
    {  // d = 1 with delta^l, l < 1: C diverges
        ResidualHelmholtzGeneralizedExponential phi;
        phi.add_Exponential({0.1}, {1}, {1.0}, {1.0}, {0.5});
        phi.finish();
        CHECK_THROWS_AS(phi.add_virial_coeffs(1.0, vc), CoolProp::ValueError);
    }
    {  // non-integer d above 2, and d = 1 with l > 1: finite, no contribution / no u'(0) part
        ResidualHelmholtzGeneralizedExponential phi;
        phi.add_Power({0.1}, {2.5}, {1.0}, {0});
        phi.add_Exponential({0.2}, {1}, {1.0}, {1.0}, {1.5});
        phi.finish();
        CoolProp::VirialCoeffs ok;
        CHECK_NOTHROW(phi.add_virial_coeffs(1.0, ok));
        CHECK(ok.c1 == Catch::Approx(0.2));  // only the d = 1 term, e^0 at delta = 0
        CHECK(ok.c2 == 0.0);
    }
}

#endif
