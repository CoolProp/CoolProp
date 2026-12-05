#include <cmath>
#include "CoolProp/fluids/Helmholtz.h"
#include "Backends/Cubics/GeneralizedCubic.h"

#ifdef __ANDROID__
#    undef _A
#    undef _B
#    undef _C
#    undef _D
#endif

namespace CoolProp {

CoolPropDbl kahanSum(const std::vector<CoolPropDbl>& x) {
    CoolPropDbl sum = x[0], y = NAN, t = NAN;
    CoolPropDbl c = 0.0;  //A running compensation for lost low-order bits.
    for (std::size_t i = 1; i < x.size(); ++i) {
        y = x[i] - c;       //So far, so good: c is zero.
        t = sum + y;        //Alas, sum is big, y small, so low-order digits of y are lost.
        c = (t - sum) - y;  //(t - sum) recovers the high-order part of y; subtracting y recovers -(low part of y)
        sum = t;            //Algebraically, c should always be zero. Beware eagerly optimising compilers!
    }
    return sum;
}
bool wayToSort(CoolPropDbl i, CoolPropDbl j) {
    return std::abs(i) > std::abs(j);
}

// define function to be applied coefficient-wise
double ramp(double x) {
    if (x > 0)
        return x;
    else
        return 0;
}

/*
void ResidualHelmholtzGeneralizedExponential::allEigen(const CoolPropDbl &tau, const CoolPropDbl &delta, HelmholtzDerivatives &derivs) throw()
{
    double log_tau = log(tau), log_delta = log(delta),
           one_over_delta = 1/delta, one_over_tau = 1/tau; // division is much slower than multiplication, so do one division here

    Eigen::Map<Eigen::ArrayXd> nE(&(n[0]), elements.size());
    Eigen::Map<Eigen::ArrayXd> dE(&(d[0]), elements.size());
    Eigen::Map<Eigen::ArrayXd> tE(&(t[0]), elements.size());
    Eigen::Map<Eigen::ArrayXd> cE(&(c[0]), elements.size());
    Eigen::Map<Eigen::ArrayXi> l_intE(&(l_int[0]), elements.size());
    Eigen::Map<Eigen::ArrayXd> l_doubleE(&(l_double[0]), elements.size());
    Eigen::Map<Eigen::ArrayXd> eta1E(&(eta1[0]), elements.size());
    Eigen::Map<Eigen::ArrayXd> eta2E(&(eta2[0]), elements.size());
    Eigen::Map<Eigen::ArrayXd> epsilon1E(&(epsilon1[0]), elements.size());
    Eigen::Map<Eigen::ArrayXd> epsilon2E(&(epsilon2[0]), elements.size());
    Eigen::Map<Eigen::ArrayXd> beta1E(&(beta1[0]), elements.size());
    Eigen::Map<Eigen::ArrayXd> beta2E(&(beta2[0]), elements.size());
    Eigen::Map<Eigen::ArrayXd> gamma1E(&(gamma1[0]), elements.size());
    Eigen::Map<Eigen::ArrayXd> gamma2E(&(gamma2[0]), elements.size());

    // ****************************************
    // The u part in exp(u) and its derivatives
    // ****************************************

    #if defined(EIGEN_VECTORIZE_SSE2)
        //std::cout << "EIGEN_VECTORIZE_SSE2" << std::endl;
    #endif

    // Set the u part of exp(u) to zero
    uE.fill(0);
    du_ddeltaE.fill(0);
    du_dtauE.fill(0);
    d2u_ddelta2E.fill(0);
    d2u_dtau2E.fill(0);
    d3u_ddelta3E.fill(0);
    d3u_dtau3E.fill(0);

    if (delta_li_in_u){
        Eigen::ArrayXd u_increment = -cE*(log_delta*l_doubleE).exp(); //pow(delta,L) -> exp(L*log(delta))
        uE += u_increment;
        du_ddeltaE += l_doubleE*u_increment*one_over_delta;
        d2u_ddelta2E += (l_doubleE-1)*l_doubleE*u_increment*one_over_delta*one_over_delta;
        d3u_ddelta3E += (l_doubleE-2)*(l_doubleE-1)*l_doubleE*u_increment*one_over_delta*one_over_delta*one_over_delta;
    }

//    if (tau_mi_in_u){
//        CoolPropDbl omegai = el.omega, m_double = el.m_double;
//        if (std::abs(m_double) > 0){
//            CoolPropDbl u_increment = -omegai*pow(tau, m_double);
//            CoolPropDbl du_dtau_increment = m_double*u_increment*one_over_tau;
//            CoolPropDbl d2u_dtau2_increment = (m_double-1)*du_dtau_increment*one_over_tau;
//            CoolPropDbl d3u_dtau3_increment = (m_double-2)*d2u_dtau2_increment*one_over_tau;
//            u += u_increment;
//            du_dtau += du_dtau_increment;
//            d2u_dtau2 += d2u_dtau2_increment;
//            d3u_dtau3 += d3u_dtau3_increment;
//        }
//    }
    if (eta1_in_u){
        uE += -eta1E*(delta-epsilon1E);
        du_ddeltaE += -eta1E;
    }
    if (eta2_in_u){
        uE += -eta2E*POW2(delta-epsilon2E);
        du_ddeltaE += -2*eta2E*(delta-epsilon2E);
        d2u_ddelta2E += -2*eta2E;
    }
    if (beta1_in_u){
        uE += -beta1E*(tau-gamma1E);
        du_dtauE += -beta1E;
    }
    if (beta2_in_u){
        uE += -beta2E*POW2(tau-gamma2E);
        du_dtauE += -2*beta2E*(tau-gamma2E);
        d2u_dtau2E += -2*beta2E;
    }

    Eigen::ArrayXd ndteuE = nE*exp(tE*log_tau + dE*log_delta + uE);
    Eigen::ArrayXd B_deltaE = delta*du_ddeltaE + dE;
    Eigen::ArrayXd B_tauE = tau*du_dtauE + tE;
    Eigen::ArrayXd B_delta2E = POW2(delta)*(d2u_ddelta2E + du_ddeltaE.square()) + 2*dE*delta*du_ddeltaE + dE*(dE-1);
    Eigen::ArrayXd B_tau2E = POW2(tau)*(d2u_dtau2E + du_dtauE.square()) + 2*tE*tau*du_dtauE + tE*(tE-1);
    Eigen::ArrayXd B_delta3E = POW3(delta)*d3u_ddelta3E + 3*dE*POW2(delta)*d2u_ddelta2E+3*POW3(delta)*d2u_ddelta2E*du_ddeltaE+3*dE*POW2(delta*du_ddeltaE)+3*dE*(dE-1)*delta*du_ddeltaE+dE*(dE-1)*(dE-2)+POW3(delta*du_ddeltaE);
    Eigen::ArrayXd B_tau3E = POW3(tau)*d3u_dtau3E + 3*tE*POW2(tau)*d2u_dtau2E+3*POW3(tau)*d2u_dtau2E*du_dtauE+3*tE*POW2(tau*du_dtauE)+3*tE*(tE-1)*tau*du_dtauE+tE*(tE-1)*(tE-2)+POW3(tau*du_dtauE);

    derivs.alphar                +=  ndteuE.sum();
    derivs.dalphar_ddelta        += (ndteuE*B_deltaE).sum()*one_over_delta;
    derivs.dalphar_dtau          += (ndteuE*B_tauE).sum()*one_over_tau;
    derivs.d2alphar_ddelta2      += (ndteuE*B_delta2E).sum()*POW2(one_over_delta);
    derivs.d2alphar_dtau2        += (ndteuE*B_tau2E).sum()*POW2(one_over_tau);
    derivs.d2alphar_ddelta_dtau  += (ndteuE*B_deltaE*B_tauE).sum()*one_over_delta*one_over_tau;

    derivs.d3alphar_ddelta3      += (ndteuE*B_delta3E).sum()*POW3(one_over_delta);
    derivs.d3alphar_dtau3        += (ndteuE*B_tau3E).sum()*POW3(one_over_tau);
    derivs.d3alphar_ddelta2_dtau += (ndteuE*B_delta2E*B_tauE).sum()*POW2(one_over_delta)*one_over_tau;
    derivs.d3alphar_ddelta_dtau2 += (ndteuE*B_deltaE*B_tau2E).sum()*one_over_delta*POW2(one_over_tau);

    return;
};
*/
// An exponent coefficient that adds nothing to u: its gate in all() is off, it is not a finite
// number (all() skips those), or it is exactly zero with a finite partner (-0*(x - finite) == -0).
// In CoolPropDbl: a long double coefficient beyond double's range is still "present" here, so the
// term goes to the generic path, which then applies its own (double) ValidNumber gate.
static bool u_contribution_absent(bool flag, CoolPropDbl coeff, CoolPropDbl partner) {
    return !flag || !std::isfinite(coeff) || (coeff == 0 && std::isfinite(partner));
}

namespace {
using PowerExpTerms = ResidualHelmholtzGeneralizedExponential::PowerExpTerms;

/// x^k in CoolPropDbl, by the same left-to-right products as powInt (which takes double), so a
/// double build gives the bits the generic path's powInt gives; a negative k is 1/x^|k|, as in powInt.
CoolPropDbl power_int(CoolPropDbl x, int k) {
    if (k == 0) {
        return 1;
    }
    // Magnitude as unsigned, so k = INT_MIN does not overflow on negation.
    const unsigned int m = (k < 0) ? 0U - static_cast<unsigned int>(k) : static_cast<unsigned int>(k);
    const CoolPropDbl base = (k < 0) ? 1 / x : x;
    CoolPropDbl product = base;
    for (unsigned int i = 1; i < m; ++i) {
        product = product * base;
    }
    return product;
}

/// Scaled-derivative factors B_1..B_4 of x^p e^{u(x)}, B_k = x^k (x^p e^u)^(k) / (x^p e^u), given
/// x_j = x^j u^(j).  Product rule: B_k = sum_i C(k,i) p(p-1)...(p-i+1) E_{k-i}, where
/// E_m = x^m (e^u)^(m) / e^u is the complete Bell polynomial Y_m(x_1, ..., x_m).  The falling
/// factorials are exact (0 for non-negative integer p < i) and E_m is built from products of the x_j, so a small
/// B_k (x -> 0, or a vanishing x_j) is never formed by subtracting O(1) numbers (see dev/agent-notes.md).
std::array<CoolPropDbl, 4> scaled_factors(CoolPropDbl p, CoolPropDbl x1, CoolPropDbl x2, CoolPropDbl x3, CoolPropDbl x4) {
    const CoolPropDbl E1 = x1;
    const CoolPropDbl E2 = x1 * x1 + x2;
    const CoolPropDbl E3 = x1 * x1 * x1 + 3 * x1 * x2 + x3;
    const CoolPropDbl E4 = x1 * x1 * x1 * x1 + 6 * x1 * x1 * x2 + 4 * x1 * x3 + 3 * x2 * x2 + x4;
    const CoolPropDbl F1 = p, F2 = F1 * (p - 1), F3 = F2 * (p - 2), F4 = F3 * (p - 3);
    return {F1 + E1, F2 + 2 * F1 * E1 + E2, F3 + 3 * F2 * E1 + 3 * F1 * E2 + E3, F4 + 4 * F3 * E1 + 6 * F2 * E2 + 4 * F1 * E3 + E4};
}

/// Slot of exponent (value, as_int, is_int) in `e`, or max_distinct_exponents if it has none yet.
/// Slot 0 is exponent 0 (the part is absent from u), which every absent term shares; it exists once
/// the table is non-empty (the kernel build seeds it).
std::size_t find_exponent_slot(const PowerExpTerms::Exponents& e, CoolPropDbl value, int as_int, bool is_int) {
    // Exact comparison on purpose: two terms share a slot only if their exponents are the same number.
    // A tolerance would merge distinct exponents and change the result.
    for (std::size_t k = 0; k < e.value.size(); ++k) {
        if (e.is_int.at(k) == static_cast<char>(is_int) && (is_int ? e.as_int.at(k) == as_int : e.value.at(k) == value)) {
            return k;
        }
    }
    return PowerExpTerms::max_distinct_exponents;
}
/// Append exponent (value, as_int, is_int) to `e` and return its slot; the caller checks there is room.
std::size_t add_exponent_slot(PowerExpTerms::Exponents& e, CoolPropDbl value, int as_int, bool is_int) {
    e.value.push_back(value);
    e.as_int.push_back(as_int);
    e.is_int.push_back(is_int ? 1 : 0);
    return e.value.size() - 1;
}

/// Coefficients of B_1..B_4 as polynomials in w = g*x^L for the factor x^D e^{-w}, appended to
/// coef[0..13] (layout of PowerExpTerms::a).  B_{k+1} = x dB_k/dx + (B_1 - k) B_k, B_1 = D - L w,
/// x d(w^j)/dx = j L w^j.  L = 0 gives the falling factorials of D.
void append_B_polynomials(std::array<std::vector<CoolPropDbl>, 14>& coef, CoolPropDbl D, CoolPropDbl L) {
    CoolPropDbl a[5][5] = {};
    a[0][0] = 1;
    for (int k = 0; k < 4; ++k) {
        for (int j = 0; j <= k + 1; ++j) {
            const CoolPropDbl cur = (j <= k) ? a[k][j] : 0.0, prev = (j >= 1) ? a[k][j - 1] : 0.0;
            a[k + 1][j] = (j * L + (D - k)) * cur - L * prev;
        }
    }
    std::size_t q = 0;
    for (int k = 1; k <= 4; ++k) {
        for (int j = 0; j <= k; ++j) {
            coef.at(q++).push_back(a[k][j]);
        }
    }
}
}  // namespace

void ResidualHelmholtzGeneralizedExponential::build_power_exp_kernel() {
    power_exp = PowerExpTerms();
    power_exp_tau = PowerExpTerms();
    generic_terms.clear();

    for (std::size_t i = 0; i < elements.size(); ++i) {
        const ResidualHelmholtzGeneralizedExponentialElement& el = elements.at(i);
        // Same gates as the generic path in all(): which parts of u this term really has.
        const bool has_delta_l = delta_li_in_u && ValidNumber(el.l_double) && el.l_double > 0 && std::abs(el.c) > DBL_EPSILON;
        const bool has_tau_m = tau_mi_in_u && std::abs(el.m_double) > 0;
        const bool power_exp_form = u_contribution_absent(eta1_in_u, el.eta1, el.epsilon1) && u_contribution_absent(eta2_in_u, el.eta2, el.epsilon2)
                                    && u_contribution_absent(beta1_in_u, el.beta1, el.gamma1)
                                    && u_contribution_absent(beta2_in_u, el.beta2, el.gamma2);
        if (!power_exp_form) {
            generic_terms.push_back(i);
            continue;
        }
        PowerExpTerms& P = has_tau_m ? power_exp_tau : power_exp;
        for (PowerExpTerms::Exponents* tab : {&P.l, &P.m}) {
            if (tab->value.empty()) add_exponent_slot(*tab, 0, 0, true);  // slot 0: exponent 0
        }
        // delta^l is formed from (l_is_int, l_int / l_double) as in the generic path; tau^m always as exp(m ln tau).
        const CoolPropDbl lval = has_delta_l ? el.l_double : 0, mval = has_tau_m ? el.m_double : 0;
        const int lint = has_delta_l ? el.l_int : 0;
        const bool lisint = has_delta_l ? el.l_is_int : true, misint = !has_tau_m;
        constexpr std::size_t full = PowerExpTerms::max_distinct_exponents;
        std::size_t ls = find_exponent_slot(P.l, lval, lint, lisint), ms = find_exponent_slot(P.m, mval, 0, misint);
        // Check both tables before adding to either, so a term that goes generic reserves no slot.
        if ((ls == full && P.l.value.size() == full) || (ms == full && P.m.value.size() == full)) {
            generic_terms.push_back(i);  // out of exponent slots: still correct, just not precomputed
            continue;
        }
        if (ls == full) ls = add_exponent_slot(P.l, lval, lint, lisint);
        if (ms == full) ms = add_exponent_slot(P.m, mval, 0, misint);
        P.n.push_back(el.n);
        P.d.push_back(el.d);
        P.t.push_back(el.t);
        P.c.push_back(has_delta_l ? el.c : 0.0);
        P.omega.push_back(has_tau_m ? el.omega : 0.0);
        P.l_slot.push_back(ls);
        P.m_slot.push_back(ms);
        append_B_polynomials(P.a, el.d, has_delta_l ? el.l_double : 0.0);
        append_B_polynomials(P.b, el.t, has_tau_m ? el.m_double : 0.0);
    }
}

namespace {
/// Add the power-exponential terms' contributions to `derivs`, UNSCALED: field X_{k,j} gets
/// sum_i n_i delta^d tau^t e^{-y-z} B_k T_j, which all()/all_deltaonly() then multiply by
/// delta^-k tau^-j together with the generic terms' contributions.  TauPoly: the terms have a
/// tau^m part (power_exp_tau), so T_j are polynomials in z; otherwise z = 0 and T_j = b_j0.
template <bool DeltaOnly, bool TauPoly>
void accumulate_power_exp(const PowerExpTerms& P, CoolPropDbl delta, CoolPropDbl log_tau, CoolPropDbl log_delta, HelmholtzDerivatives& derivs) {
    const std::size_t N = P.n.size();
    if (N == 0) {
        return;
    }
    // delta^l and tau^m once per distinct exponent, formed exactly as the generic path forms them.
    std::array<CoolPropDbl, PowerExpTerms::max_distinct_exponents> delta_l{}, tau_m{};
    for (std::size_t k = 0; k < P.l.value.size(); ++k) {
        delta_l.at(k) = P.l.is_int.at(k) ? power_int(delta, P.l.as_int.at(k)) : std::exp(P.l.value.at(k) * log_delta);
    }
    if (TauPoly) {
        for (std::size_t k = 0; k < P.m.value.size(); ++k) {
            tau_m.at(k) = (k == 0) ? static_cast<CoolPropDbl>(1) : std::exp(P.m.value.at(k) * log_tau);
        }
    }
    const CoolPropDbl *n = P.n.data(), *d = P.d.data(), *t = P.t.data(), *c = P.c.data(), *omega = P.omega.data();
    const std::size_t *lslot = P.l_slot.data(), *mslot = P.m_slot.data();
    const CoolPropDbl *dl = delta_l.data(), *tm = tau_m.data();
    const CoolPropDbl *a10 = P.a.at(0).data(), *a11 = P.a.at(1).data(), *a20 = P.a.at(2).data(), *a21 = P.a.at(3).data(), *a22 = P.a.at(4).data(),
                      *a30 = P.a.at(5).data(), *a31 = P.a.at(6).data(), *a32 = P.a.at(7).data(), *a33 = P.a.at(8).data(), *a40 = P.a.at(9).data(),
                      *a41 = P.a.at(10).data(), *a42 = P.a.at(11).data(), *a43 = P.a.at(12).data(), *a44 = P.a.at(13).data();
    const CoolPropDbl *b10 = P.b.at(0).data(), *b11 = P.b.at(1).data(), *b20 = P.b.at(2).data(), *b21 = P.b.at(3).data(), *b22 = P.b.at(4).data(),
                      *b30 = P.b.at(5).data(), *b31 = P.b.at(6).data(), *b32 = P.b.at(7).data(), *b33 = P.b.at(8).data(), *b40 = P.b.at(9).data(),
                      *b41 = P.b.at(10).data(), *b42 = P.b.at(11).data(), *b43 = P.b.at(12).data(), *b44 = P.b.at(13).data();

    CoolPropDbl s00 = 0, s10 = 0, s20 = 0, s30 = 0, s40 = 0;                                               // delta-only fields
    CoolPropDbl s01 = 0, s02 = 0, s03 = 0, s04 = 0, s11 = 0, s21 = 0, s31 = 0, s12 = 0, s22 = 0, s13 = 0;  // tau / mixed

    // Three passes per block -- exponent, exp, accumulate -- so the exp() is isolated in a plain
    // elementwise loop (a vector exp can take it over) and the accumulation is branch-free.
    constexpr std::size_t block = 64;
    CoolPropDbl y[block], z[block], e[block];
    for (std::size_t i0 = 0; i0 < N; i0 += block) {
        const std::size_t len = std::min(block, N - i0);
        for (std::size_t j = 0; j < len; ++j) {
            const std::size_t i = i0 + j;
            y[j] = c[i] * dl[lslot[i]];
            z[j] = TauPoly ? omega[i] * tm[mslot[i]] : 0.0;
            e[j] = t[i] * log_tau + d[i] * log_delta - y[j] - z[j];
        }
        for (std::size_t j = 0; j < len; ++j) {
            e[j] = n[i0 + j] * std::exp(e[j]);
        }
        for (std::size_t j = 0; j < len; ++j) {
            const std::size_t i = i0 + j;
            const CoolPropDbl yi = y[j], ei = e[j];
            const CoolPropDbl B1 = a10[i] + yi * a11[i];
            const CoolPropDbl B2 = a20[i] + yi * (a21[i] + yi * a22[i]);
            const CoolPropDbl B3 = a30[i] + yi * (a31[i] + yi * (a32[i] + yi * a33[i]));
            const CoolPropDbl B4 = a40[i] + yi * (a41[i] + yi * (a42[i] + yi * (a43[i] + yi * a44[i])));
            s00 += ei;
            s10 += ei * B1;
            s20 += ei * B2;
            s30 += ei * B3;
            s40 += ei * B4;
            if (!DeltaOnly) {
                CoolPropDbl T1 = b10[i], T2 = b20[i], T3 = b30[i], T4 = b40[i];
                if (TauPoly) {
                    const CoolPropDbl zi = z[j];
                    T1 += zi * b11[i];
                    T2 += zi * (b21[i] + zi * b22[i]);
                    T3 += zi * (b31[i] + zi * (b32[i] + zi * b33[i]));
                    T4 += zi * (b41[i] + zi * (b42[i] + zi * (b43[i] + zi * b44[i])));
                }
                const CoolPropDbl eT1 = ei * T1, eT2 = ei * T2, eT3 = ei * T3;
                s01 += eT1;
                s02 += eT2;
                s03 += eT3;
                s04 += ei * T4;
                s11 += eT1 * B1;
                s21 += eT1 * B2;
                s31 += eT1 * B3;
                s12 += eT2 * B1;
                s22 += eT2 * B2;
                s13 += eT3 * B1;
            }
        }
    }
    derivs.alphar += s00;
    derivs.dalphar_ddelta += s10;
    derivs.d2alphar_ddelta2 += s20;
    derivs.d3alphar_ddelta3 += s30;
    derivs.d4alphar_ddelta4 += s40;
    if (!DeltaOnly) {
        derivs.dalphar_dtau += s01;
        derivs.d2alphar_dtau2 += s02;
        derivs.d3alphar_dtau3 += s03;
        derivs.d4alphar_dtau4 += s04;
        derivs.d2alphar_ddelta_dtau += s11;
        derivs.d3alphar_ddelta2_dtau += s21;
        derivs.d4alphar_ddelta3_dtau += s31;
        derivs.d3alphar_ddelta_dtau2 += s12;
        derivs.d4alphar_ddelta2_dtau2 += s22;
        derivs.d4alphar_ddelta_dtau3 += s13;
    }
}
}  // namespace

void ResidualHelmholtzGeneralizedExponential::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) {
    // Defense-in-depth: finish() populates SoA arrays (n, d, t, ...) and sets
    // per-term l_is_int flags used below for the powInt fast path.  All
    // properly-constructed subclasses of DepartureFunction call finish() in
    // their ctor; the lazy auto-call here covers any future subclass that
    // forgets.  Cost: one well-predicted branch per call after first.
    if (!finished) finish();

    CoolPropDbl log_tau = std::log(tau), log_delta = std::log(delta), ndteu = NAN, one_over_delta = 1 / delta,
                one_over_tau = 1 / tau;  // division is much slower than multiplication, so do one division here

    // Power-exponential terms (Power, Exponential, Lemmon2005, double-exponential) through the precomputed kernel;
    // the rest term by term below.  Both add unscaled sums; the scaling at the end covers both.
    accumulate_power_exp<false, false>(power_exp, delta, log_tau, log_delta, derivs);
    accumulate_power_exp<false, true>(power_exp_tau, delta, log_tau, log_delta, derivs);
    for (const std::size_t i : generic_terms) {
        const ResidualHelmholtzGeneralizedExponentialElement& el = elements.at(i);
        CoolPropDbl ni = el.n, di = el.d, ti = el.t;

        // Set the u part of exp(u) to zero
        CoolPropDbl u = 0;
        CoolPropDbl du_ddelta = 0;
        CoolPropDbl du_dtau = 0;
        CoolPropDbl d2u_ddelta2 = 0;
        CoolPropDbl d2u_dtau2 = 0;
        CoolPropDbl d3u_ddelta3 = 0;
        CoolPropDbl d3u_dtau3 = 0;
        CoolPropDbl d4u_ddelta4 = 0;
        CoolPropDbl d4u_dtau4 = 0;

        if (delta_li_in_u) {
            CoolPropDbl ci = el.c, l_double = el.l_double;
            if (ValidNumber(l_double) && l_double > 0 && std::abs(ci) > DBL_EPSILON) {
                const CoolPropDbl u_increment = (el.l_is_int) ? -ci * powInt(delta, el.l_int) : -ci * exp(l_double * log_delta);
                const CoolPropDbl du_ddelta_increment = l_double * u_increment * one_over_delta;
                const CoolPropDbl d2u_ddelta2_increment = (l_double - 1) * du_ddelta_increment * one_over_delta;
                const CoolPropDbl d3u_ddelta3_increment = (l_double - 2) * d2u_ddelta2_increment * one_over_delta;
                const CoolPropDbl d4u_ddelta4_increment = (l_double - 3) * d3u_ddelta3_increment * one_over_delta;
                u += u_increment;
                du_ddelta += du_ddelta_increment;
                d2u_ddelta2 += d2u_ddelta2_increment;
                d3u_ddelta3 += d3u_ddelta3_increment;
                d4u_ddelta4 += d4u_ddelta4_increment;
            }
        }
        if (tau_mi_in_u) {
            CoolPropDbl omegai = el.omega, m_double = el.m_double;
            if (std::abs(m_double) > 0) {
                const CoolPropDbl u_increment = -omegai * exp(m_double * log_tau);
                const CoolPropDbl du_dtau_increment = m_double * u_increment * one_over_tau;
                const CoolPropDbl d2u_dtau2_increment = (m_double - 1) * du_dtau_increment * one_over_tau;
                const CoolPropDbl d3u_dtau3_increment = (m_double - 2) * d2u_dtau2_increment * one_over_tau;
                const CoolPropDbl d4u_dtau4_increment = (m_double - 3) * d3u_dtau3_increment * one_over_tau;
                u += u_increment;
                du_dtau += du_dtau_increment;
                d2u_dtau2 += d2u_dtau2_increment;
                d3u_dtau3 += d3u_dtau3_increment;
                d4u_dtau4 += d4u_dtau4_increment;
            }
        }
        if (eta1_in_u) {
            CoolPropDbl eta1 = el.eta1, epsilon1 = el.epsilon1;
            if (ValidNumber(eta1)) {
                u += -eta1 * (delta - epsilon1);
                du_ddelta += -eta1;
            }
        }
        if (eta2_in_u) {
            CoolPropDbl eta2 = el.eta2, epsilon2 = el.epsilon2;
            if (ValidNumber(eta2)) {
                u += -eta2 * POW2(delta - epsilon2);
                du_ddelta += -2 * eta2 * (delta - epsilon2);
                d2u_ddelta2 += -2 * eta2;
            }
        }
        if (beta1_in_u) {
            CoolPropDbl beta1 = el.beta1, gamma1 = el.gamma1;
            if (ValidNumber(beta1)) {
                u += -beta1 * (tau - gamma1);
                du_dtau += -beta1;
            }
        }
        if (beta2_in_u) {
            CoolPropDbl beta2 = el.beta2, gamma2 = el.gamma2;
            if (ValidNumber(beta2)) {
                u += -beta2 * POW2(tau - gamma2);
                du_dtau += -2 * beta2 * (tau - gamma2);
                d2u_dtau2 += -2 * beta2;
            }
        }

        ndteu = ni * exp(ti * log_tau + di * log_delta + u);

        // Scaled factors by the product rule (scaled_factors): no cancellation at small delta.
        // x_j = delta^j u^(j), multiplied up from the derivative so a zero derivative stays zero even
        // where delta^j itself would overflow.
        const auto [B_delta, B_delta2, B_delta3, B_delta4] =
          scaled_factors(di, delta * du_ddelta, delta * (delta * d2u_ddelta2), delta * (delta * (delta * d3u_ddelta3)),
                         delta * (delta * (delta * (delta * d4u_ddelta4))));
        const auto [B_tau, B_tau2, B_tau3, B_tau4] =
          scaled_factors(ti, tau * du_dtau, tau * (tau * d2u_dtau2), tau * (tau * (tau * d3u_dtau3)), tau * (tau * (tau * (tau * d4u_dtau4))));

        derivs.alphar += ndteu;

        derivs.dalphar_ddelta += ndteu * B_delta;
        derivs.dalphar_dtau += ndteu * B_tau;

        derivs.d2alphar_ddelta2 += ndteu * B_delta2;
        derivs.d2alphar_ddelta_dtau += ndteu * B_delta * B_tau;
        derivs.d2alphar_dtau2 += ndteu * B_tau2;

        derivs.d3alphar_ddelta3 += ndteu * B_delta3;
        derivs.d3alphar_ddelta2_dtau += ndteu * B_delta2 * B_tau;
        derivs.d3alphar_ddelta_dtau2 += ndteu * B_delta * B_tau2;
        derivs.d3alphar_dtau3 += ndteu * B_tau3;

        derivs.d4alphar_ddelta4 += ndteu * B_delta4;
        derivs.d4alphar_ddelta3_dtau += ndteu * B_delta3 * B_tau;
        derivs.d4alphar_ddelta2_dtau2 += ndteu * B_delta2 * B_tau2;
        derivs.d4alphar_ddelta_dtau3 += ndteu * B_delta * B_tau3;
        derivs.d4alphar_dtau4 += ndteu * B_tau4;
    }
    derivs.dalphar_ddelta *= one_over_delta;
    derivs.dalphar_dtau *= one_over_tau;
    derivs.d2alphar_ddelta2 *= POW2(one_over_delta);
    derivs.d2alphar_dtau2 *= POW2(one_over_tau);
    derivs.d2alphar_ddelta_dtau *= one_over_delta * one_over_tau;

    derivs.d3alphar_ddelta3 *= POW3(one_over_delta);
    derivs.d3alphar_dtau3 *= POW3(one_over_tau);
    derivs.d3alphar_ddelta2_dtau *= POW2(one_over_delta) * one_over_tau;
    derivs.d3alphar_ddelta_dtau2 *= one_over_delta * POW2(one_over_tau);

    derivs.d4alphar_ddelta4 *= POW4(one_over_delta);
    derivs.d4alphar_dtau4 *= POW4(one_over_tau);
    derivs.d4alphar_ddelta3_dtau *= POW3(one_over_delta) * one_over_tau;
    derivs.d4alphar_ddelta2_dtau2 *= POW2(one_over_delta) * POW2(one_over_tau);
    derivs.d4alphar_ddelta_dtau3 *= one_over_delta * POW3(one_over_tau);

    return;
};

// Delta-only, low-order (<=4) evaluation used by the density-root residuals (pressure, dp/drho,
// d2p/drho2, d3p/drho3), which never need tau-derivatives.  This is `all()` with every
// tau-derivative and mixed term removed: the power-exponential kernel with DeltaOnly = true (same
// exponent, same delta polynomials), and for the generic terms the u-value (all six contributions,
// so ndteu is identical), the delta-derivatives of u up to 4th order, the product-rule factors B_delta..B_delta4, and the
// alphar / dalphar_ddelta / d2alphar_ddelta2 / d3alphar_ddelta3 / d4alphar_ddelta4 accumulation +
// scaling -- all expressions are term-for-term identical to all().  The results agree to rounding,
// NOT bit-for-bit: two separately compiled bodies may contract a*b+c into FMAs differently, and on
// the ubuntu-26.04 GitHub runners (GCC 15.2 defaulting to -march=x86-64-v3) they do, at order 2 as
// well (COO-182).  "HEOS all_deltaonly agrees
// with full all() on the delta-derivatives" in src/Tests/CoolProp-Tests-DeltaOnly.cpp holds the
// line at 1e-12, scaled per field.  The tau/mixed fields of `derivs` are left untouched and must
// not be read.
void ResidualHelmholtzGeneralizedExponential::all_deltaonly(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) {
    if (!finished) finish();

    CoolPropDbl log_tau = std::log(tau), log_delta = std::log(delta), ndteu = NAN, one_over_delta = 1 / delta;

    accumulate_power_exp<true, false>(power_exp, delta, log_tau, log_delta, derivs);
    accumulate_power_exp<true, true>(power_exp_tau, delta, log_tau, log_delta, derivs);
    for (const std::size_t i : generic_terms) {
        const ResidualHelmholtzGeneralizedExponentialElement& el = elements.at(i);
        CoolPropDbl ni = el.n, di = el.d, ti = el.t;

        CoolPropDbl u = 0;
        CoolPropDbl du_ddelta = 0;
        CoolPropDbl d2u_ddelta2 = 0;
        CoolPropDbl d3u_ddelta3 = 0;
        CoolPropDbl d4u_ddelta4 = 0;

        if (delta_li_in_u) {
            CoolPropDbl ci = el.c, l_double = el.l_double;
            if (ValidNumber(l_double) && l_double > 0 && std::abs(ci) > DBL_EPSILON) {
                const CoolPropDbl u_increment = (el.l_is_int) ? -ci * powInt(delta, el.l_int) : -ci * exp(l_double * log_delta);
                const CoolPropDbl du_ddelta_increment = l_double * u_increment * one_over_delta;
                const CoolPropDbl d2u_ddelta2_increment = (l_double - 1) * du_ddelta_increment * one_over_delta;
                const CoolPropDbl d3u_ddelta3_increment = (l_double - 2) * d2u_ddelta2_increment * one_over_delta;
                const CoolPropDbl d4u_ddelta4_increment = (l_double - 3) * d3u_ddelta3_increment * one_over_delta;
                u += u_increment;
                du_ddelta += du_ddelta_increment;
                d2u_ddelta2 += d2u_ddelta2_increment;
                d3u_ddelta3 += d3u_ddelta3_increment;
                d4u_ddelta4 += d4u_ddelta4_increment;
            }
        }
        if (tau_mi_in_u) {
            CoolPropDbl omegai = el.omega, m_double = el.m_double;
            if (std::abs(m_double) > 0) {
                u += -omegai * exp(m_double * log_tau);  // contributes to the u value only (its delta-derivatives are zero)
            }
        }
        if (eta1_in_u) {
            CoolPropDbl eta1 = el.eta1, epsilon1 = el.epsilon1;
            if (ValidNumber(eta1)) {
                u += -eta1 * (delta - epsilon1);
                du_ddelta += -eta1;
            }
        }
        if (eta2_in_u) {
            CoolPropDbl eta2 = el.eta2, epsilon2 = el.epsilon2;
            if (ValidNumber(eta2)) {
                u += -eta2 * POW2(delta - epsilon2);
                du_ddelta += -2 * eta2 * (delta - epsilon2);
                d2u_ddelta2 += -2 * eta2;
            }
        }
        if (beta1_in_u) {
            CoolPropDbl beta1 = el.beta1, gamma1 = el.gamma1;
            if (ValidNumber(beta1)) {
                u += -beta1 * (tau - gamma1);  // u value only
            }
        }
        if (beta2_in_u) {
            CoolPropDbl beta2 = el.beta2, gamma2 = el.gamma2;
            if (ValidNumber(beta2)) {
                u += -beta2 * POW2(tau - gamma2);  // u value only
            }
        }

        ndteu = ni * exp(ti * log_tau + di * log_delta + u);

        // Same product-rule factors as all() (scaled_factors).
        const auto [B_delta, B_delta2, B_delta3, B_delta4] =
          scaled_factors(di, delta * du_ddelta, delta * (delta * d2u_ddelta2), delta * (delta * (delta * d3u_ddelta3)),
                         delta * (delta * (delta * (delta * d4u_ddelta4))));

        derivs.alphar += ndteu;
        derivs.dalphar_ddelta += ndteu * B_delta;
        derivs.d2alphar_ddelta2 += ndteu * B_delta2;
        derivs.d3alphar_ddelta3 += ndteu * B_delta3;
        derivs.d4alphar_ddelta4 += ndteu * B_delta4;
    }
    derivs.dalphar_ddelta *= one_over_delta;
    derivs.d2alphar_ddelta2 *= POW2(one_over_delta);
    derivs.d3alphar_ddelta3 *= POW3(one_over_delta);
    derivs.d4alphar_ddelta4 *= POW4(one_over_delta);

    return;
};

// Exact zero-density Taylor coefficients of the generalized-exponential term.
//
// Each element is ar_elem = n*tau^t*delta^d*exp(u), with
//   u = -c*delta^l - omega*tau^m - eta1*(delta-eps1) - eta2*(delta-eps2)^2
//         - beta1*(tau-gam1) - beta2*(tau-gam2)^2.
// About delta = 0, u = u0 + u1*delta + u2*delta^2 + ..., with
//   u0 = -omega*tau^m + eta1*eps1 - eta2*eps2^2 - beta1*(tau-gam1) - beta2*(tau-gam2)^2
//   u1 = -c*[l==1] - eta1 + 2*eta2*eps2        (tau-independent)
//   u2 = -c*[l==2] - eta2                      (tau-independent)
// so exp(u) = e^{u0} * (1 + u1*delta + (u2 + u1^2/2)*delta^2 + ...).  With E := n*tau^t*e^{u0}:
//   d=0 : c1 += u1*E,   c2 += (u2 + u1^2/2)*E     (BWR-style R123, R13, R21, ...; Methane; CO2-Water)
//   d=1 : c1 += E,      c2 += u1*E
//   d=2 :               c2 += E
//   d>=3: nothing.
// The tau-derivatives carry through E alone, since u1 and u2 do not depend on tau.  The gates mirror
// all() and one_mcx(), so this is the analytic delta->0 limit of the same ar.  Inputs with no finite
// limit throw: d < 0; a non-integer d below 2; a non-integer l with d + l < 2.
// (GH #2991, COO-8, derivations §3.)
bool ResidualHelmholtzGeneralizedExponential::add_virial_coeffs(const CoolPropDbl& tau, VirialCoeffs& vc) const {
    for (const ResidualHelmholtzGeneralizedExponentialElement& el : elements) {
        const CoolPropDbl d_round = std::round(el.d);
        if (std::abs(el.d - d_round) > 1e-14) {
            // A non-integer density power is non-analytic at delta = 0: above 2 it reaches neither c1
            // nor c2 (its first and second delta-derivatives vanish there), below 2 one of them has no
            // finite limit.  No fluid file has one; refuse rather than round it.
            if (el.d > 2) continue;
            throw ValueError(format("exact virial coefficients: density exponent d = %g is not an integer, so B or C has no finite "
                                    "zero-density limit",
                                    static_cast<double>(el.d)));
        }
        const int di = static_cast<int>(d_round);
        if (di < 0) {
            throw ValueError(format("exact virial coefficients: density exponent d = %d < 0 diverges at zero density", di));
        }
        if (di >= 3) {
            continue;  // delta^d with d >= 3 reaches neither c1 nor c2
        }
        CoolPropDbl u0 = 0.0, du0_dtau = 0.0, d2u0_dtau2 = 0.0, u1 = 0.0, u2 = 0.0;
        if (delta_li_in_u && ValidNumber(el.l_double) && el.l_double > 0 && std::abs(el.c) > DBL_EPSILON) {
            const CoolPropDbl l = el.l_double;
            if (std::abs(l - std::round(l)) > 1e-14) {
                // delta^(d+l) with non-integer d + l < 2: its first or second derivative diverges at 0.
                if (di + l < 2) {
                    throw ValueError(format("exact virial coefficients: delta^l with non-integer l = %g on a d = %d term has no finite "
                                            "zero-density limit",
                                            static_cast<double>(l), di));
                }
            } else if (std::round(l) == 1) {
                u1 += -el.c;
            } else if (std::round(l) == 2) {
                u2 += -el.c;
            }
        }
        if (tau_mi_in_u && std::abs(el.m_double) > 0) {
            u0 += -el.omega * pow(tau, el.m_double);
            du0_dtau += -el.omega * el.m_double * pow(tau, el.m_double - 1.0);
            d2u0_dtau2 += -el.omega * el.m_double * (el.m_double - 1.0) * pow(tau, el.m_double - 2.0);
        }
        if (eta1_in_u && ValidNumber(el.eta1)) {
            u0 += el.eta1 * el.epsilon1;  // -eta1*(0 - eps1)
            u1 += -el.eta1;
        }
        if (eta2_in_u && ValidNumber(el.eta2)) {
            u0 += -el.eta2 * POW2(el.epsilon2);  // -eta2*(0 - eps2)^2
            u1 += 2.0 * el.eta2 * el.epsilon2;
            u2 += -el.eta2;
        }
        if (beta1_in_u && ValidNumber(el.beta1)) {
            u0 += -el.beta1 * (tau - el.gamma1);
            du0_dtau += -el.beta1;
        }
        if (beta2_in_u && ValidNumber(el.beta2)) {
            u0 += -el.beta2 * POW2(tau - el.gamma2);
            du0_dtau += -2.0 * el.beta2 * (tau - el.gamma2);
            d2u0_dtau2 += -2.0 * el.beta2;
        }
        // E = n*tau^t*e^{u0}; L = d(ln E)/dtau; dL_dtau = d^2(ln E)/dtau^2.
        const CoolPropDbl E = el.n * pow(tau, el.t) * exp(u0);
        const CoolPropDbl L = el.t / tau + du0_dtau;
        const CoolPropDbl dL_dtau = -el.t / POW2(tau) + d2u0_dtau2;
        const CoolPropDbl dE_dtau = E * L;
        const CoolPropDbl d2E_dtau2 = E * (L * L + dL_dtau);
        // Coefficients of delta^1 and delta^2 in delta^d * exp(u - u0).
        const CoolPropDbl f1 = (di == 0) ? u1 : (di == 1 ? 1.0 : 0.0);
        const CoolPropDbl f2 = (di == 0) ? u2 + 0.5 * u1 * u1 : (di == 1 ? u1 : 1.0);
        vc.c1 += f1 * E;
        vc.dc1_dtau += f1 * dE_dtau;
        vc.d2c1_dtau2 += f1 * d2E_dtau2;
        vc.c2 += f2 * E;
        vc.dc2_dtau += f2 * dE_dtau;
        vc.d2c2_dtau2 += f2 * d2E_dtau2;
    }
    return true;
}

#if ENABLE_CATCH
namespace {
/// True, with k set, if v is an integer in [0, 64]: a power small enough to form by multiplication.
bool small_nonneg_int(double v, int& k) {
    if (v >= 0 && v <= 64 && v == std::floor(v)) {
        k = static_cast<int>(v);
        return true;
    }
    return false;
}
/// x^v.  For a small non-negative integer v by repeated multiplication, which carries the
/// derivatives exactly; exp(v ln x) would not at small x: its chain rule builds the n-th derivative
/// from pieces of order x^(v-n) that must cancel, leaving ~eps*x^(v-n) (at x = 1e-3 the 4th
/// derivative of x^1 comes out 1e-6 instead of 0).
mcx::MultiComplex<double> mcx_pow(const mcx::MultiComplex<double>& x, double v) {
    int k = 0;
    if (!small_nonneg_int(v, k)) {
        return exp(v * log(x));
    }
    mcx::MultiComplex<double> r = 0.0 * x;
    r += 1.0;
    for (int i = 0; i < k; ++i) {
        r = r * x;
    }
    return r;
}
}  // namespace

mcx::MultiComplex<double> ResidualHelmholtzGeneralizedExponential::one_mcx(const mcx::MultiComplex<double>& tau,
                                                                           const mcx::MultiComplex<double>& delta) const {
    // Integer powers by multiplication (mcx_pow) so this stays a reference for the derivatives at
    // small delta; see mcx_pow.  MultiComplex is double-only, so coefficients are taken as double.
    mcx::MultiComplex<double> sum00 = 0.0 * tau * delta;
    const std::size_t N = elements.size();
    for (std::size_t i = 0; i < N; ++i) {
        const ResidualHelmholtzGeneralizedExponentialElement& el = elements[i];

        mcx::MultiComplex<double> u = 0.0 * tau * delta;
        if (delta_li_in_u) {
            const auto ci = static_cast<double>(el.c);
            const auto l_double = static_cast<double>(el.l_double);
            if (ValidNumber(l_double) && l_double > 0 && std::abs(ci) > DBL_EPSILON) {
                const auto u_increment = -ci * mcx_pow(delta, l_double);
                u += u_increment;
            }
        }
        if (tau_mi_in_u) {
            const auto omegai = static_cast<double>(el.omega);
            const auto m_double = static_cast<double>(el.m_double);
            if (std::abs(m_double) > 0) {
                const auto u_increment = -omegai * mcx_pow(tau, m_double);
                u += u_increment;
            }
        }
        if (eta1_in_u) {
            const auto eta1 = static_cast<double>(el.eta1);
            const auto epsilon1 = static_cast<double>(el.epsilon1);
            if (ValidNumber(eta1)) {
                u += -eta1 * (delta - epsilon1);
            }
        }
        if (eta2_in_u) {
            const auto eta2 = static_cast<double>(el.eta2);
            const auto epsilon2 = static_cast<double>(el.epsilon2);
            if (ValidNumber(eta2)) {
                u += -eta2 * POW2(delta - epsilon2);
            }
        }
        if (beta1_in_u) {
            const auto beta1 = static_cast<double>(el.beta1);
            const auto gamma1 = static_cast<double>(el.gamma1);
            if (ValidNumber(beta1)) {
                u += -beta1 * (tau - gamma1);
            }
        }
        if (beta2_in_u) {
            const auto beta2 = static_cast<double>(el.beta2);
            const auto gamma2 = static_cast<double>(el.gamma2);
            if (ValidNumber(beta2)) {
                u += -beta2 * POW2(tau - gamma2);
            }
        }
        sum00 += static_cast<double>(el.n) * mcx_pow(tau, static_cast<double>(el.t)) * mcx_pow(delta, static_cast<double>(el.d)) * exp(u);
    }
    return sum00;
}
#endif

void ResidualHelmholtzNonAnalytic::all(const CoolPropDbl& tau_in, const CoolPropDbl& delta_in, HelmholtzDerivatives& derivs) {
    if (N == 0) {
        return;
    }

    // Here we want to hack this function just a tiny bit to avoid evaluation AT the critical point
    // If we are VERY close to the critical point, just offset us a tiny bit away
    CoolPropDbl tau = tau_in, delta = delta_in;
    if (std::abs(tau_in - 1) < 10 * DBL_EPSILON) {
        tau = 1.0 + 10 * DBL_EPSILON;
    }
    if (std::abs(delta_in - 1) < 10 * DBL_EPSILON) {
        delta = 1.0 + 10 * DBL_EPSILON;
    }

    for (unsigned int i = 0; i < N; ++i) {
        const ResidualHelmholtzNonAnalyticElement& el = elements[i];
        const CoolPropDbl ni = el.n, ai = el.a, bi = el.b, betai = el.beta;
        const CoolPropDbl Ai = el.A, Bi = el.B, Ci = el.C, Di = el.D;

        // Derivatives of theta (all others are zero) (OK - checked)
        // Do not factor because then when delta = 1 you are dividing by 0
        const CoolPropDbl theta = (1.0 - tau) + Ai * pow(POW2(delta - 1.0), 1.0 / (2.0 * betai));
        const CoolPropDbl dtheta_dTau = -1;
        const CoolPropDbl dtheta_dDelta = Ai / (betai)*pow(POW2(delta - 1), 1 / (2 * betai) - 1) * (delta - 1);

        const CoolPropDbl d2theta_dDelta2 = Ai / betai * (1 / betai - 1) * pow(POW2(delta - 1), 1 / (2 * betai) - 1);
        const CoolPropDbl d3theta_dDelta3 = Ai / betai * (2 - 3 / betai + 1 / POW2(betai)) * pow(POW2(delta - 1), 1 / (2 * betai)) / POW3(delta - 1);
        const CoolPropDbl d4theta_dDelta4 =
          Ai / betai * (-6 + 11 / betai - 6 / POW2(betai) + 1 / POW3(betai)) * pow(POW2(delta - 1), 1 / (2 * betai) - 2);

        // Derivatives of PSI (OK - checked)
        const CoolPropDbl PSI = exp(-Ci * POW2(delta - 1.0) - Di * POW2(tau - 1.0));
        const CoolPropDbl dPSI_dDelta_over_PSI = -2.0 * Ci * (delta - 1.0);
        const CoolPropDbl dPSI_dDelta = dPSI_dDelta_over_PSI * PSI;
        const CoolPropDbl dPSI_dTau_over_PSI = -2.0 * Di * (tau - 1.0);
        const CoolPropDbl dPSI_dTau = dPSI_dTau_over_PSI * PSI;
        const CoolPropDbl d2PSI_dDelta2_over_PSI = (2.0 * Ci * POW2(delta - 1.0) - 1.0) * 2.0 * Ci;
        const CoolPropDbl d2PSI_dDelta2 = d2PSI_dDelta2_over_PSI * PSI;
        const CoolPropDbl d3PSI_dDelta3 = 2 * Ci * PSI * (-4 * Ci * Ci * POW3(delta - 1) + 6 * Ci * (delta - 1));
        const CoolPropDbl d4PSI_dDelta4 = 4 * Ci * Ci * PSI * (4 * Ci * Ci * POW4(delta - 1) - 12 * Ci * POW2(delta - 1) + 3);
        const CoolPropDbl d2PSI_dTau2 = (2.0 * Di * POW2(tau - 1.0) - 1.0) * 2.0 * Di * PSI;
        const CoolPropDbl d3PSI_dTau3 = 2.0 * Di * PSI * (-4 * Di * Di * POW3(tau - 1) + 6 * Di * (tau - 1));
        const CoolPropDbl d4PSI_dTau4 = 4 * Di * Di * PSI * (4 * Di * Di * POW4(tau - 1) - 12 * Di * POW2(tau - 1) + 3);
        const CoolPropDbl d2PSI_dDelta_dTau = dPSI_dDelta * dPSI_dTau_over_PSI;
        const CoolPropDbl d3PSI_dDelta2_dTau = d2PSI_dDelta2 * dPSI_dTau_over_PSI;
        const CoolPropDbl d3PSI_dDelta_dTau2 = d2PSI_dTau2 * dPSI_dDelta_over_PSI;
        const CoolPropDbl d4PSI_dDelta_dTau3 = d3PSI_dTau3 * dPSI_dDelta_over_PSI;
        const CoolPropDbl d4PSI_dDelta2_dTau2 = d2PSI_dTau2 * d2PSI_dDelta2_over_PSI;
        const CoolPropDbl d4PSI_dDelta3_dTau = d3PSI_dDelta3 * dPSI_dTau_over_PSI;

        // Derivatives of DELTA (OK - Checked)
        const CoolPropDbl DELTA = POW2(theta) + Bi * pow(POW2(delta - 1.0), ai);
        const CoolPropDbl dDELTA_dTau = 2 * theta * dtheta_dTau;
        const CoolPropDbl dDELTA_dDelta = 2 * theta * dtheta_dDelta + 2 * Bi * ai * pow(POW2(delta - 1.0), ai - 1.0) * (delta - 1);
        const CoolPropDbl d2DELTA_dTau2 = 2;                                      // d2theta_dTau2 is zero and (dtheta_dtau)^2 = 1
        const CoolPropDbl d2DELTA_dDelta_dTau = 2 * dtheta_dTau * dtheta_dDelta;  // d2theta_dDelta2 is zero
        const CoolPropDbl d2DELTA_dDelta2 =
          2 * (theta * d2theta_dDelta2 + POW2(dtheta_dDelta) + Bi * (2 * ai * ai - ai) * pow(POW2(delta - 1.0), ai - 1.0));
        const CoolPropDbl d3DELTA_dTau3 = 0;
        const CoolPropDbl d3DELTA_dDelta_dTau2 = 0;
        const CoolPropDbl d3DELTA_dDelta2_dTau = 2 * dtheta_dTau * d2theta_dDelta2;
        const CoolPropDbl d3DELTA_dDelta3 = 2
                                            * (theta * d3theta_dDelta3 + 3 * dtheta_dDelta * d2theta_dDelta2
                                               + 2 * Bi * ai * (2 * ai * ai - 3 * ai + 1) * pow(POW2(delta - 1.0), ai - 1.0) / (delta - 1));

        const CoolPropDbl d4DELTA_dTau4 = 0;
        const CoolPropDbl d4DELTA_dDelta_dTau3 = 0;
        const CoolPropDbl d4DELTA_dDelta2_dTau2 = 0;
        const CoolPropDbl d4DELTA_dDelta3_dTau = 2 * dtheta_dTau * d3theta_dDelta3;
        const CoolPropDbl d4DELTA_dDelta4 = 2
                                            * (theta * d4theta_dDelta4 + 4 * dtheta_dDelta * d3theta_dDelta3 + 3 * POW2(d2theta_dDelta2)
                                               + 2 * Bi * ai * (4 * ai * ai * ai - 12 * ai * ai + 11 * ai - 3) * pow(POW2(delta - 1.0), ai - 2.0));

        const CoolPropDbl dDELTAbi_dDelta = bi * pow(DELTA, bi - 1.0) * dDELTA_dDelta;
        const CoolPropDbl dDELTAbi_dTau = -2.0 * theta * bi * pow(DELTA, bi - 1.0);
        const CoolPropDbl d2DELTAbi_dDelta2 = bi * (pow(DELTA, bi - 1) * d2DELTA_dDelta2 + (bi - 1.0) * pow(DELTA, bi - 2.0) * pow(dDELTA_dDelta, 2));
        const CoolPropDbl d3DELTAbi_dDelta3 =
          bi
          * (pow(DELTA, bi - 1) * d3DELTA_dDelta3 + d2DELTA_dDelta2 * (bi - 1) * pow(DELTA, bi - 2) * dDELTA_dDelta
             + (bi - 1)
                 * (pow(DELTA, bi - 2) * 2 * dDELTA_dDelta * d2DELTA_dDelta2
                    + pow(dDELTA_dDelta, 2) * (bi - 2) * pow(DELTA, bi - 3) * dDELTA_dDelta));
        const CoolPropDbl d2DELTAbi_dDelta_dTau =
          -Ai * bi * 2.0 / betai * pow(DELTA, bi - 1.0) * (delta - 1.0) * pow(pow(delta - 1.0, 2), 1.0 / (2.0 * betai) - 1.0)
          - 2.0 * theta * bi * (bi - 1.0) * pow(DELTA, bi - 2.0) * dDELTA_dDelta;
        const CoolPropDbl d2DELTAbi_dTau2 = 2.0 * bi * pow(DELTA, bi - 1.0) + 4.0 * pow(theta, 2) * bi * (bi - 1.0) * pow(DELTA, bi - 2.0);
        const CoolPropDbl d3DELTAbi_dTau3 =
          -12.0 * theta * bi * (bi - 1.0) * pow(DELTA, bi - 2) - 8 * pow(theta, 3) * bi * (bi - 1) * (bi - 2) * pow(DELTA, bi - 3);
        const CoolPropDbl d3DELTAbi_dDelta_dTau2 = 2 * bi * (bi - 1) * pow(DELTA, bi - 2) * dDELTA_dDelta
                                                   + 4 * pow(theta, 2) * bi * (bi - 1) * (bi - 2) * pow(DELTA, bi - 3) * dDELTA_dDelta
                                                   + 8 * theta * bi * (bi - 1) * pow(DELTA, bi - 2) * dtheta_dDelta;
        const CoolPropDbl d3DELTAbi_dDelta2_dTau =
          bi
          * ((bi - 1) * pow(DELTA, bi - 2) * dDELTA_dTau * d2DELTA_dDelta2 + pow(DELTA, bi - 1) * d3DELTA_dDelta2_dTau
             + (bi - 1)
                 * ((bi - 2) * pow(DELTA, bi - 3) * dDELTA_dTau * pow(dDELTA_dDelta, 2)
                    + pow(DELTA, bi - 2) * 2 * dDELTA_dDelta * d2DELTA_dDelta_dTau));

        // Fourth partials
        const CoolPropDbl DELTA_bi = pow(DELTA, bi);
        const CoolPropDbl d4DELTAbi_dTau4 =
          bi * DELTA_bi / DELTA
          * ((POW3(bi) - 6 * POW2(bi) + 11 * bi - 6) * POW4(dDELTA_dTau) / POW3(DELTA)
             + 6 * (bi * bi - 3 * bi + 2) * POW2(dDELTA_dTau / DELTA) * d2DELTA_dTau2 + 4 * (bi - 1) * dDELTA_dTau / DELTA * d3DELTA_dTau3
             + 3 * (bi - 1) * POW2(d2DELTA_dTau2) / DELTA + d4DELTA_dTau4);
        const CoolPropDbl d4DELTAbi_dDelta4 =
          bi * DELTA_bi / DELTA
          * ((POW3(bi) - 6 * POW2(bi) + 11 * bi - 6) * POW4(dDELTA_dDelta) / POW3(DELTA)
             + 6 * (bi * bi - 3 * bi + 2) * POW2(dDELTA_dDelta / DELTA) * d2DELTA_dDelta2 + 4 * (bi - 1) * dDELTA_dDelta / DELTA * d3DELTA_dDelta3
             + 3 * (bi - 1) * POW2(d2DELTA_dDelta2) / DELTA + d4DELTA_dDelta4);
        const CoolPropDbl d4DELTAbi_dDelta_dTau3 =
          bi * (bi - 1) * DELTA_bi / POW2(DELTA) * dDELTA_dDelta
            * ((bi - 1) * (bi - 2) * POW3(dDELTA_dTau) / POW2(DELTA) + 3 * (bi - 1) * dDELTA_dTau / DELTA * d2DELTA_dTau2 + d3DELTA_dTau3)
          + bi * DELTA_bi / DELTA
              * ((bi - 1) * (bi - 2)
                   * (3 * POW2(dDELTA_dTau) / POW2(DELTA) * d2DELTA_dDelta_dTau - 2 * POW3(dDELTA_dTau) / POW3(DELTA) * dDELTA_dDelta)
                 + 3 * (bi - 1)
                     * (dDELTA_dTau / DELTA * d3DELTA_dDelta_dTau2 + d2DELTA_dTau2 / DELTA * d2DELTA_dDelta_dTau
                        - dDELTA_dDelta / POW2(DELTA) * dDELTA_dTau * d2DELTA_dTau2)
                 + d4DELTA_dDelta_dTau3);
        const CoolPropDbl d4DELTAbi_dDelta3_dTau =
          bi * (bi - 1) * DELTA_bi / POW2(DELTA) * dDELTA_dTau
            * ((bi - 1) * (bi - 2) * POW3(dDELTA_dDelta) / POW2(DELTA) + 3 * (bi - 1) * dDELTA_dDelta / DELTA * d2DELTA_dDelta2 + d3DELTA_dDelta3)
          + bi * DELTA_bi / DELTA
              * ((bi - 1) * (bi - 2)
                   * (3 * POW2(dDELTA_dDelta) / POW2(DELTA) * d2DELTA_dDelta_dTau - 2 * POW3(dDELTA_dDelta) / POW3(DELTA) * dDELTA_dTau)
                 + 3 * (bi - 1)
                     * (dDELTA_dDelta / DELTA * d3DELTA_dDelta2_dTau + d2DELTA_dDelta2 / DELTA * d2DELTA_dDelta_dTau
                        - dDELTA_dTau / POW2(DELTA) * dDELTA_dDelta * d2DELTA_dDelta2)
                 + d4DELTA_dDelta3_dTau);
        const CoolPropDbl d4DELTAbi_dDelta2_dTau2 = bi * DELTA_bi / POW4(DELTA)
                                                    * ((POW3(bi) - 6 * bi * bi + 11 * bi - 6) * POW2(dDELTA_dDelta) * POW2(dDELTA_dTau)  // Yellow
                                                       + (bi - 1) * (bi - 2) * DELTA * POW2(dDELTA_dDelta) * d2DELTA_dTau2               // Orange
                                                       + (bi - 1) * (bi - 2) * DELTA * POW2(dDELTA_dTau) * d2DELTA_dDelta2               // Pink
                                                       + 4 * (bi - 1) * (bi - 2) * DELTA * dDELTA_dDelta * dDELTA_dTau * d2DELTA_dDelta_dTau  // Green
                                                       + 2 * (bi - 1) * POW2(DELTA * d2DELTA_dDelta_dTau)                   // Blue hi
                                                       + 2 * (bi - 1) * POW2(DELTA) * dDELTA_dTau * d3DELTA_dDelta2_dTau    // Blue sharp
                                                       + 2 * (bi - 1) * POW2(DELTA) * dDELTA_dDelta * d3DELTA_dDelta_dTau2  // Red sharp
                                                       + (bi - 1) * POW2(DELTA) * d2DELTA_dDelta2 * d2DELTA_dTau2           // black sharp
                                                       + POW3(DELTA) * d4DELTA_dDelta2_dTau2);

        derivs.alphar += delta * ni * DELTA_bi * PSI;

        // First partials
        derivs.dalphar_dtau += ni * delta * (DELTA_bi * dPSI_dTau + dDELTAbi_dTau * PSI);
        derivs.dalphar_ddelta += ni * (DELTA_bi * (PSI + delta * dPSI_dDelta) + dDELTAbi_dDelta * delta * PSI);

        // Second partials
        derivs.d2alphar_dtau2 += ni * delta * (d2DELTAbi_dTau2 * PSI + 2 * dDELTAbi_dTau * dPSI_dTau + DELTA_bi * d2PSI_dTau2);
        derivs.d2alphar_ddelta_dtau += ni
                                       * (DELTA_bi * (dPSI_dTau + delta * d2PSI_dDelta_dTau) + delta * dDELTAbi_dDelta * dPSI_dTau
                                          + dDELTAbi_dTau * (PSI + delta * dPSI_dDelta) + d2DELTAbi_dDelta_dTau * delta * PSI);
        derivs.d2alphar_ddelta2 += ni
                                   * (DELTA_bi * (2.0 * dPSI_dDelta + delta * d2PSI_dDelta2) + 2.0 * dDELTAbi_dDelta * (PSI + delta * dPSI_dDelta)
                                      + d2DELTAbi_dDelta2 * delta * PSI);

        // Third partials
        derivs.d3alphar_dtau3 +=
          ni * delta * (d3DELTAbi_dTau3 * PSI + 3 * d2DELTAbi_dTau2 * dPSI_dTau + 3 * dDELTAbi_dTau * d2PSI_dTau2 + DELTA_bi * d3PSI_dTau3);
        derivs.d3alphar_ddelta_dtau2 +=
          ni * delta
            * (d2DELTAbi_dTau2 * dPSI_dDelta + d3DELTAbi_dDelta_dTau2 * PSI + 2 * dDELTAbi_dTau * d2PSI_dDelta_dTau
               + 2.0 * d2DELTAbi_dDelta_dTau * dPSI_dTau + DELTA_bi * d3PSI_dDelta_dTau2 + dDELTAbi_dDelta * d2PSI_dTau2)
          + ni * (d2DELTAbi_dTau2 * PSI + 2.0 * dDELTAbi_dTau * dPSI_dTau + DELTA_bi * d2PSI_dTau2);
        derivs.d3alphar_ddelta3 +=
          ni
          * (DELTA_bi * (3 * d2PSI_dDelta2 + delta * d3PSI_dDelta3) + 3 * dDELTAbi_dDelta * (2 * dPSI_dDelta + delta * d2PSI_dDelta2)
             + 3 * d2DELTAbi_dDelta2 * (PSI + delta * dPSI_dDelta) + d3DELTAbi_dDelta3 * PSI * delta);
        CoolPropDbl Line1 =
          DELTA_bi * (2 * d2PSI_dDelta_dTau + delta * d3PSI_dDelta2_dTau) + dDELTAbi_dTau * (2 * dPSI_dDelta + delta * d2PSI_dDelta2);
        CoolPropDbl Line2 = 2 * dDELTAbi_dDelta * (dPSI_dTau + delta * d2PSI_dDelta_dTau) + 2 * d2DELTAbi_dDelta_dTau * (PSI + delta * dPSI_dDelta);
        CoolPropDbl Line3 = d2DELTAbi_dDelta2 * delta * dPSI_dTau + d3DELTAbi_dDelta2_dTau * delta * PSI;
        derivs.d3alphar_ddelta2_dtau += ni * (Line1 + Line2 + Line3);

        // Fourth partials
        derivs.d4alphar_dtau4 += ni * delta
                                 * (DELTA_bi * d4PSI_dTau4 + 4 * dDELTAbi_dTau * d3PSI_dTau3 + 6 * d2DELTAbi_dTau2 * d2PSI_dTau2
                                    + 4 * d3DELTAbi_dTau3 * dPSI_dTau + PSI * d4DELTAbi_dTau4);
        derivs.d4alphar_ddelta4 +=
          ni
          * (delta * DELTA_bi * d4PSI_dDelta4 + delta * PSI * d4DELTAbi_dDelta4 + 4 * delta * dDELTAbi_dDelta * d3PSI_dDelta3
             + 4 * delta * dPSI_dDelta * d3DELTAbi_dDelta3 + 6 * delta * d2DELTAbi_dDelta2 * d2PSI_dDelta2 + 4 * DELTA_bi * d3PSI_dDelta3
             + 4 * PSI * d3DELTAbi_dDelta3 + 12 * dDELTAbi_dDelta * d2PSI_dDelta2 + 12 * dPSI_dDelta * d2DELTAbi_dDelta2);

        derivs.d4alphar_ddelta_dtau3 +=
          ni
          * (delta * DELTA_bi * d4PSI_dDelta_dTau3 + delta * PSI * d4DELTAbi_dDelta_dTau3 + delta * dDELTAbi_dDelta * d3PSI_dTau3
             + 3 * delta * dDELTAbi_dTau * d3PSI_dDelta_dTau2 + delta * dPSI_dDelta * d3DELTAbi_dTau3 + 3 * delta * dPSI_dTau * d3DELTAbi_dDelta_dTau2
             + 3 * delta * d2DELTAbi_dDelta_dTau * d2PSI_dTau2 + 3 * delta * d2DELTAbi_dTau2 * d2PSI_dDelta_dTau + DELTA_bi * d3PSI_dTau3
             + PSI * d3DELTAbi_dTau3 + 3 * dDELTAbi_dTau * d2PSI_dTau2 + 3 * dPSI_dTau * d2DELTAbi_dTau2);
        derivs.d4alphar_ddelta3_dtau +=
          ni
          * (delta * DELTA_bi * d4PSI_dDelta3_dTau + delta * PSI * d4DELTAbi_dDelta3_dTau + 3 * delta * dDELTAbi_dDelta * d3PSI_dDelta2_dTau
             + delta * dDELTAbi_dTau * d3PSI_dDelta3 + 3 * delta * dPSI_dDelta * d3DELTAbi_dDelta2_dTau + delta * dPSI_dTau * d3DELTAbi_dDelta3
             + 3 * delta * d2DELTAbi_dDelta2 * d2PSI_dDelta_dTau + 3 * delta * d2DELTAbi_dDelta_dTau * d2PSI_dDelta2
             + 3 * DELTA_bi * d3PSI_dDelta2_dTau + 3 * PSI * d3DELTAbi_dDelta2_dTau + 6 * dDELTAbi_dDelta * d2PSI_dDelta_dTau
             + 3 * dDELTAbi_dTau * d2PSI_dDelta2 + 6 * dPSI_dDelta * d2DELTAbi_dDelta_dTau + 3 * dPSI_dTau * d2DELTAbi_dDelta2);
        derivs.d4alphar_ddelta2_dtau2 +=
          ni
          * (delta * DELTA_bi * d4PSI_dDelta2_dTau2 + delta * PSI * d4DELTAbi_dDelta2_dTau2 + 2 * delta * dDELTAbi_dDelta * d3PSI_dDelta_dTau2
             + 2 * delta * dDELTAbi_dTau * d3PSI_dDelta2_dTau + 2 * delta * dPSI_dDelta * d3DELTAbi_dDelta_dTau2
             + 2 * delta * dPSI_dTau * d3DELTAbi_dDelta2_dTau + delta * d2DELTAbi_dDelta2 * d2PSI_dTau2
             + 4 * delta * d2DELTAbi_dDelta_dTau * d2PSI_dDelta_dTau + delta * d2DELTAbi_dTau2 * d2PSI_dDelta2 + 2 * DELTA_bi * d3PSI_dDelta_dTau2
             + 2 * PSI * d3DELTAbi_dDelta_dTau2 + 2 * dDELTAbi_dDelta * d2PSI_dTau2 + 4 * dDELTAbi_dTau * d2PSI_dDelta_dTau
             + 2 * dPSI_dDelta * d2DELTAbi_dTau2 + 4 * dPSI_dTau * d2DELTAbi_dDelta_dTau);
    }
}

// Delta-only (<=4) evaluation used by the density-root residuals (see BaseHelmholtzTerm::all_deltaonly).
// This is all() with every tau-derivative and mixed term removed: the same critical-point guard, the
// delta-derivatives of theta / PSI / DELTA / DELTA^bi, and the five delta-accumulations of alphar --
// each expression copied verbatim from all().  The five delta-fields agree with all() to rounding and
// must not be assumed bit-for-bit equal: this is a separate function, so the compiler may round it
// differently.  d3alphar_ddelta3 and d4alphar_ddelta4 divide by DELTA^2 / DELTA^3, which amplifies a
// sub-ULP perturbation of an intermediate into the low mantissa bits near the critical point.
// Historically, on arm64 (Apple clang -O3), they differed by 1 to 3 ULP at tau = 0.96 only, and
// rebuilding THIS FILE with -ffp-contract=off made them bit-exact, which identified FMA contraction
// as the mechanism there.  On the ubuntu-26.04 GitHub runners (COO-182) order 2 differs too, for
// this term and for the generalized-exponential one, by the same mechanism: that image's GCC 15.2
// defaults to -march=x86-64-v3, so FMA contraction is on.
// src/Tests/CoolProp-Tests-DeltaOnly.cpp records the bound.
// The tau/mixed fields of `derivs` are left untouched and must not be read.
void ResidualHelmholtzNonAnalytic::all_deltaonly(const CoolPropDbl& tau_in, const CoolPropDbl& delta_in, HelmholtzDerivatives& derivs) {
    if (N == 0) {
        return;
    }

    // Same hack as all(): avoid evaluating AT the critical point by offsetting a tiny bit away.
    CoolPropDbl tau = tau_in, delta = delta_in;
    if (std::abs(tau_in - 1) < 10 * DBL_EPSILON) {
        tau = 1.0 + 10 * DBL_EPSILON;
    }
    if (std::abs(delta_in - 1) < 10 * DBL_EPSILON) {
        delta = 1.0 + 10 * DBL_EPSILON;
    }

    for (unsigned int i = 0; i < N; ++i) {
        const ResidualHelmholtzNonAnalyticElement& el = elements[i];
        const CoolPropDbl ni = el.n, ai = el.a, bi = el.b, betai = el.beta;
        const CoolPropDbl Ai = el.A, Bi = el.B, Ci = el.C, Di = el.D;

        // Derivatives of theta w.r.t. delta (tau-derivatives skipped)
        const CoolPropDbl theta = (1.0 - tau) + Ai * pow(POW2(delta - 1.0), 1.0 / (2.0 * betai));
        const CoolPropDbl dtheta_dDelta = Ai / (betai)*pow(POW2(delta - 1), 1 / (2 * betai) - 1) * (delta - 1);
        const CoolPropDbl d2theta_dDelta2 = Ai / betai * (1 / betai - 1) * pow(POW2(delta - 1), 1 / (2 * betai) - 1);
        const CoolPropDbl d3theta_dDelta3 = Ai / betai * (2 - 3 / betai + 1 / POW2(betai)) * pow(POW2(delta - 1), 1 / (2 * betai)) / POW3(delta - 1);
        const CoolPropDbl d4theta_dDelta4 =
          Ai / betai * (-6 + 11 / betai - 6 / POW2(betai) + 1 / POW3(betai)) * pow(POW2(delta - 1), 1 / (2 * betai) - 2);

        // Derivatives of PSI w.r.t. delta
        const CoolPropDbl PSI = exp(-Ci * POW2(delta - 1.0) - Di * POW2(tau - 1.0));
        const CoolPropDbl dPSI_dDelta_over_PSI = -2.0 * Ci * (delta - 1.0);
        const CoolPropDbl dPSI_dDelta = dPSI_dDelta_over_PSI * PSI;
        const CoolPropDbl d2PSI_dDelta2_over_PSI = (2.0 * Ci * POW2(delta - 1.0) - 1.0) * 2.0 * Ci;
        const CoolPropDbl d2PSI_dDelta2 = d2PSI_dDelta2_over_PSI * PSI;
        const CoolPropDbl d3PSI_dDelta3 = 2 * Ci * PSI * (-4 * Ci * Ci * POW3(delta - 1) + 6 * Ci * (delta - 1));
        const CoolPropDbl d4PSI_dDelta4 = 4 * Ci * Ci * PSI * (4 * Ci * Ci * POW4(delta - 1) - 12 * Ci * POW2(delta - 1) + 3);

        // Derivatives of DELTA w.r.t. delta
        const CoolPropDbl DELTA = POW2(theta) + Bi * pow(POW2(delta - 1.0), ai);
        const CoolPropDbl dDELTA_dDelta = 2 * theta * dtheta_dDelta + 2 * Bi * ai * pow(POW2(delta - 1.0), ai - 1.0) * (delta - 1);
        const CoolPropDbl d2DELTA_dDelta2 =
          2 * (theta * d2theta_dDelta2 + POW2(dtheta_dDelta) + Bi * (2 * ai * ai - ai) * pow(POW2(delta - 1.0), ai - 1.0));
        const CoolPropDbl d3DELTA_dDelta3 = 2
                                            * (theta * d3theta_dDelta3 + 3 * dtheta_dDelta * d2theta_dDelta2
                                               + 2 * Bi * ai * (2 * ai * ai - 3 * ai + 1) * pow(POW2(delta - 1.0), ai - 1.0) / (delta - 1));
        const CoolPropDbl d4DELTA_dDelta4 = 2
                                            * (theta * d4theta_dDelta4 + 4 * dtheta_dDelta * d3theta_dDelta3 + 3 * POW2(d2theta_dDelta2)
                                               + 2 * Bi * ai * (4 * ai * ai * ai - 12 * ai * ai + 11 * ai - 3) * pow(POW2(delta - 1.0), ai - 2.0));

        // Derivatives of DELTA^bi w.r.t. delta
        const CoolPropDbl DELTA_bi = pow(DELTA, bi);
        const CoolPropDbl dDELTAbi_dDelta = bi * pow(DELTA, bi - 1.0) * dDELTA_dDelta;
        const CoolPropDbl d2DELTAbi_dDelta2 = bi * (pow(DELTA, bi - 1) * d2DELTA_dDelta2 + (bi - 1.0) * pow(DELTA, bi - 2.0) * pow(dDELTA_dDelta, 2));
        const CoolPropDbl d3DELTAbi_dDelta3 =
          bi
          * (pow(DELTA, bi - 1) * d3DELTA_dDelta3 + d2DELTA_dDelta2 * (bi - 1) * pow(DELTA, bi - 2) * dDELTA_dDelta
             + (bi - 1)
                 * (pow(DELTA, bi - 2) * 2 * dDELTA_dDelta * d2DELTA_dDelta2
                    + pow(dDELTA_dDelta, 2) * (bi - 2) * pow(DELTA, bi - 3) * dDELTA_dDelta));
        const CoolPropDbl d4DELTAbi_dDelta4 =
          bi * DELTA_bi / DELTA
          * ((POW3(bi) - 6 * POW2(bi) + 11 * bi - 6) * POW4(dDELTA_dDelta) / POW3(DELTA)
             + 6 * (bi * bi - 3 * bi + 2) * POW2(dDELTA_dDelta / DELTA) * d2DELTA_dDelta2 + 4 * (bi - 1) * dDELTA_dDelta / DELTA * d3DELTA_dDelta3
             + 3 * (bi - 1) * POW2(d2DELTA_dDelta2) / DELTA + d4DELTA_dDelta4);

        derivs.alphar += delta * ni * DELTA_bi * PSI;
        derivs.dalphar_ddelta += ni * (DELTA_bi * (PSI + delta * dPSI_dDelta) + dDELTAbi_dDelta * delta * PSI);
        derivs.d2alphar_ddelta2 += ni
                                   * (DELTA_bi * (2.0 * dPSI_dDelta + delta * d2PSI_dDelta2) + 2.0 * dDELTAbi_dDelta * (PSI + delta * dPSI_dDelta)
                                      + d2DELTAbi_dDelta2 * delta * PSI);
        derivs.d3alphar_ddelta3 +=
          ni
          * (DELTA_bi * (3 * d2PSI_dDelta2 + delta * d3PSI_dDelta3) + 3 * dDELTAbi_dDelta * (2 * dPSI_dDelta + delta * d2PSI_dDelta2)
             + 3 * d2DELTAbi_dDelta2 * (PSI + delta * dPSI_dDelta) + d3DELTAbi_dDelta3 * PSI * delta);
        derivs.d4alphar_ddelta4 +=
          ni
          * (delta * DELTA_bi * d4PSI_dDelta4 + delta * PSI * d4DELTAbi_dDelta4 + 4 * delta * dDELTAbi_dDelta * d3PSI_dDelta3
             + 4 * delta * dPSI_dDelta * d3DELTAbi_dDelta3 + 6 * delta * d2DELTAbi_dDelta2 * d2PSI_dDelta2 + 4 * DELTA_bi * d3PSI_dDelta3
             + 4 * PSI * d3DELTAbi_dDelta3 + 12 * dDELTAbi_dDelta * d2PSI_dDelta2 + 12 * dPSI_dDelta * d2DELTAbi_dDelta2);
    }
}

#if ENABLE_CATCH
mcx::MultiComplex<double> ResidualHelmholtzNonAnalytic::one_mcx(const mcx::MultiComplex<double>& tau, const mcx::MultiComplex<double>& delta) const {

    mcx::MultiComplex<double> sum00 = 0.0 * tau * delta;
    for (unsigned int i = 0; i < N; ++i) {
        const ResidualHelmholtzNonAnalyticElement& el = elements[i];
        const CoolPropDbl ni = el.n, ai = el.a, bi = el.b, betai = el.beta;
        const CoolPropDbl Ai = el.A, Bi = el.B, Ci = el.C, Di = el.D;

        const auto theta = (1.0 - tau) + Ai * pow(POW2(delta - 1.0), 1.0 / (2.0 * betai));
        const auto PSI = exp(-Ci * POW2(delta - 1.0) - Di * POW2(tau - 1.0));
        const auto DELTA = POW2(theta) + Bi * pow(POW2(delta - 1.0), ai);
        const auto DELTA_bi = pow(DELTA, bi);

        sum00 += delta * ni * DELTA_bi * PSI;
    }
    return sum00;
}
#endif

void ResidualHelmholtzGeneralizedCubic::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) throw() {
    if (!enabled) {
        return;
    }

    derivs.alphar += m_abstractcubic->alphar(tau, delta, z, 0, 0);

    derivs.dalphar_ddelta += m_abstractcubic->alphar(tau, delta, z, 0, 1);
    derivs.dalphar_dtau += m_abstractcubic->alphar(tau, delta, z, 1, 0);

    derivs.d2alphar_ddelta2 += m_abstractcubic->alphar(tau, delta, z, 0, 2);
    derivs.d2alphar_ddelta_dtau += m_abstractcubic->alphar(tau, delta, z, 1, 1);
    derivs.d2alphar_dtau2 += m_abstractcubic->alphar(tau, delta, z, 2, 0);

    derivs.d3alphar_ddelta3 += m_abstractcubic->alphar(tau, delta, z, 0, 3);
    derivs.d3alphar_ddelta2_dtau += m_abstractcubic->alphar(tau, delta, z, 1, 2);
    derivs.d3alphar_ddelta_dtau2 += m_abstractcubic->alphar(tau, delta, z, 2, 1);
    derivs.d3alphar_dtau3 += m_abstractcubic->alphar(tau, delta, z, 3, 0);

    derivs.d4alphar_ddelta4 += m_abstractcubic->alphar(tau, delta, z, 0, 4);
    derivs.d4alphar_ddelta3_dtau += m_abstractcubic->alphar(tau, delta, z, 1, 3);
    derivs.d4alphar_ddelta2_dtau2 += m_abstractcubic->alphar(tau, delta, z, 2, 2);
    derivs.d4alphar_ddelta_dtau3 += m_abstractcubic->alphar(tau, delta, z, 3, 1);
    derivs.d4alphar_dtau4 += m_abstractcubic->alphar(tau, delta, z, 4, 0);
}

/**

Sympy code:

import sympy as sy
n,t,d,eta,beta,gamma,epsilon,b,tau,delta = sy.symbols('n,t,d,eta,beta,gamma,epsilon,b,tau,delta')
Fdelta = delta**d*sy.exp(eta*(delta-epsilon)**2)
Ftau = tau**t*sy.exp(1/(beta*(tau-gamma)**2+b))

alphar = n*Ftau*Fdelta
display(sy.ccode(Ftau))
display(sy.ccode(Fdelta))

display(sy.ccode(sy.simplify(sy.diff(Fdelta, delta, 1)*delta**1)))
display(sy.ccode(sy.simplify(sy.diff(Fdelta, delta, 2)*delta**2)))
display(sy.ccode(sy.simplify(sy.diff(Fdelta, delta, 3)*delta**3)))
display(sy.ccode(sy.simplify(sy.diff(Fdelta, delta, 4)*delta**4)))

display(sy.ccode(sy.simplify(sy.diff(Ftau, tau, 1)*tau**1)))
display(sy.ccode(sy.simplify(sy.diff(Ftau, tau, 2)*tau**2)))
display(sy.ccode(sy.simplify(sy.diff(Ftau, tau, 3)*tau**3)))
display(sy.ccode(sy.simplify(sy.diff(Ftau, tau, 4)*tau**4)))

*/
void ResidualHelmholtzGaoB::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) {
    if (!enabled) {
        return;
    }

    CoolPropDbl Ftau = 0, Fdelta = 0, taudFtaudtau = 0, tau2d2Ftaudtau2 = 0, tau3d3Ftaudtau3 = 0, tau4d4Ftaudtau4 = 0, deltadFdeltaddelta = 0,
                delta2d2Fdeltaddelta2 = 0, delta3d3Fdeltaddelta3 = 0, delta4d4Fdeltaddelta4 = 0;

    for (int i = 0; i < static_cast<int>(n.size()); ++i) {

        const CoolPropDbl n = this->n[i], t = this->t[i], d = this->d[i], eta = this->eta[i], beta = this->beta[i], gamma = this->gamma[i],
                          epsilon = this->epsilon[i], b = this->b[i];

        Ftau = pow(tau, t) * exp(1.0 / (b + beta * pow(-gamma + tau, 2)));
        Fdelta = pow(delta, d) * exp(eta * pow(delta - epsilon, 2));
        taudFtaudtau = (2 * beta * pow(tau, t + 1) * (gamma - tau) + t * pow(tau, t) * pow(b + beta * pow(gamma - tau, 2), 2))
                       * exp(1.0 / (b + beta * pow(gamma - tau, 2))) / pow(b + beta * pow(gamma - tau, 2), 2);
        tau2d2Ftaudtau2 = pow(tau, t)
                          * (4 * beta * t * tau * pow(b + beta * pow(gamma - tau, 2), 2) * (gamma - tau)
                             + 2 * beta * pow(tau, 2)
                                 * (4 * beta * (b + beta * pow(gamma - tau, 2)) * pow(gamma - tau, 2) + 2 * beta * pow(gamma - tau, 2)
                                    - pow(b + beta * pow(gamma - tau, 2), 2))
                             + t * pow(b + beta * pow(gamma - tau, 2), 4) * (t - 1))
                          * exp(1.0 / (b + beta * pow(gamma - tau, 2))) / pow(b + beta * pow(gamma - tau, 2), 4);
        tau3d3Ftaudtau3 =
          pow(tau, t)
          * (4 * pow(beta, 2) * pow(tau, 3) * (gamma - tau)
               * (12 * beta * (b + beta * pow(gamma - tau, 2)) * pow(gamma - tau, 2) + 2 * beta * pow(gamma - tau, 2)
                  - 6 * pow(b + beta * pow(gamma - tau, 2), 3) + pow(b + beta * pow(gamma - tau, 2), 2) * (12 * beta * pow(gamma - tau, 2) - 3))
             + 6 * beta * t * pow(tau, 2) * pow(b + beta * pow(gamma - tau, 2), 2)
                 * (4 * beta * (b + beta * pow(gamma - tau, 2)) * pow(gamma - tau, 2) + 2 * beta * pow(gamma - tau, 2)
                    - pow(b + beta * pow(gamma - tau, 2), 2))
             + 6 * beta * t * tau * pow(b + beta * pow(gamma - tau, 2), 4) * (gamma - tau) * (t - 1)
             + t * pow(b + beta * pow(gamma - tau, 2), 6) * (pow(t, 2) - 3 * t + 2))
          * exp(1.0 / (b + beta * pow(gamma - tau, 2))) / pow(b + beta * pow(gamma - tau, 2), 6);
        tau4d4Ftaudtau4 =
          pow(tau, t)
          * (16 * pow(beta, 2) * t * pow(tau, 3) * pow(b + beta * pow(gamma - tau, 2), 2) * (gamma - tau)
               * (12 * beta * (b + beta * pow(gamma - tau, 2)) * pow(gamma - tau, 2) + 2 * beta * pow(gamma - tau, 2)
                  - 6 * pow(b + beta * pow(gamma - tau, 2), 3) + pow(b + beta * pow(gamma - tau, 2), 2) * (12 * beta * pow(gamma - tau, 2) - 3))
             + pow(beta, 2) * pow(tau, 4)
                 * (pow(beta, 2) * (192 * b + 192 * beta * pow(gamma - tau, 2)) * pow(gamma - tau, 4) + 16 * pow(beta, 2) * pow(gamma - tau, 4)
                    + 96 * beta * pow(b + beta * pow(gamma - tau, 2), 3) * pow(gamma - tau, 2) * (4 * beta * pow(gamma - tau, 2) - 3)
                    + 48 * beta * pow(b + beta * pow(gamma - tau, 2), 2) * pow(gamma - tau, 2) * (12 * beta * pow(gamma - tau, 2) - 1)
                    + 24 * pow(b + beta * pow(gamma - tau, 2), 5) + pow(b + beta * pow(gamma - tau, 2), 4) * (-288 * beta * pow(gamma - tau, 2) + 12))
             + 12 * beta * t * pow(tau, 2) * pow(b + beta * pow(gamma - tau, 2), 4) * (t - 1)
                 * (4 * beta * (b + beta * pow(gamma - tau, 2)) * pow(gamma - tau, 2) + 2 * beta * pow(gamma - tau, 2)
                    - pow(b + beta * pow(gamma - tau, 2), 2))
             + 8 * beta * t * tau * pow(b + beta * pow(gamma - tau, 2), 6) * (gamma - tau) * (pow(t, 2) - 3 * t + 2)
             + t * pow(b + beta * pow(gamma - tau, 2), 8) * (pow(t, 3) - 6 * pow(t, 2) + 11 * t - 6))
          * exp(1.0 / (b + beta * pow(gamma - tau, 2))) / pow(b + beta * pow(gamma - tau, 2), 8);
        deltadFdeltaddelta = (d * pow(delta, d) + 2 * pow(delta, d + 1) * eta * (delta - epsilon)) * exp(eta * pow(delta - epsilon, 2));
        delta2d2Fdeltaddelta2 =
          pow(delta, d) * (4 * d * delta * eta * (delta - epsilon) + d * (d - 1) + 2 * pow(delta, 2) * eta * (2 * eta * pow(delta - epsilon, 2) + 1))
          * exp(eta * pow(delta - epsilon, 2));
        delta3d3Fdeltaddelta3 =
          pow(delta, d)
          * (6 * d * pow(delta, 2) * eta * (2 * eta * pow(delta - epsilon, 2) + 1) + 6 * d * delta * eta * (d - 1) * (delta - epsilon)
             + d * (pow(d, 2) - 3 * d + 2) + 4 * pow(delta, 3) * pow(eta, 2) * (delta - epsilon) * (2 * eta * pow(delta - epsilon, 2) + 3))
          * exp(eta * pow(delta - epsilon, 2));
        delta4d4Fdeltaddelta4 =
          pow(delta, d)
          * (16 * d * pow(delta, 3) * pow(eta, 2) * (delta - epsilon) * (2 * eta * pow(delta - epsilon, 2) + 3)
             + 12 * d * pow(delta, 2) * eta * (d - 1) * (2 * eta * pow(delta - epsilon, 2) + 1)
             + 8 * d * delta * eta * (delta - epsilon) * (pow(d, 2) - 3 * d + 2) + d * (pow(d, 3) - 6 * pow(d, 2) + 11 * d - 6)
             + pow(delta, 4) * pow(eta, 2) * (16 * pow(eta, 2) * pow(delta - epsilon, 4) + 48 * eta * pow(delta - epsilon, 2) + 12))
          * exp(eta * pow(delta - epsilon, 2));

        derivs.alphar += n * Ftau * Fdelta;

        derivs.dalphar_ddelta += n * Ftau * deltadFdeltaddelta / delta;
        derivs.dalphar_dtau += n * Fdelta * taudFtaudtau / tau;

        derivs.d2alphar_ddelta2 += n * Ftau * delta2d2Fdeltaddelta2 / POW2(delta);
        derivs.d2alphar_ddelta_dtau += n * taudFtaudtau * deltadFdeltaddelta / tau / delta;
        derivs.d2alphar_dtau2 += n * Fdelta * tau2d2Ftaudtau2 / POW2(tau);

        derivs.d3alphar_ddelta3 += n * Ftau * delta3d3Fdeltaddelta3 / POW3(delta);
        derivs.d3alphar_ddelta2_dtau += n * taudFtaudtau * delta2d2Fdeltaddelta2 / POW2(delta) / tau;
        derivs.d3alphar_ddelta_dtau2 += n * tau2d2Ftaudtau2 * deltadFdeltaddelta / POW2(tau) / delta;
        derivs.d3alphar_dtau3 += n * Fdelta * tau3d3Ftaudtau3 / POW3(tau);

        derivs.d4alphar_ddelta4 += n * Ftau * delta4d4Fdeltaddelta4 / POW4(delta);
        derivs.d4alphar_ddelta3_dtau += n * taudFtaudtau * delta3d3Fdeltaddelta3 / POW3(delta) / tau;
        derivs.d4alphar_ddelta2_dtau2 += n * tau2d2Ftaudtau2 * delta2d2Fdeltaddelta2 / POW2(delta) / POW2(tau);
        derivs.d4alphar_ddelta_dtau3 += n * tau3d3Ftaudtau3 * deltadFdeltaddelta / POW3(tau) / delta;
        derivs.d4alphar_dtau4 += n * Fdelta * tau4d4Ftaudtau4 / POW4(tau);
    }
}

// Exact zero-density Taylor coefficients of the Gao-B term (derivations §5).
//
// Each element is ar_elem = n*tau^t*exp(1/(b+beta*(tau-gam)^2)) *
//                           delta^d*exp(eta*(delta-eps)^2).
// The tau-part is delta-independent; expanding the delta-part about delta=0,
// delta^d*exp(eta*(delta-eps)^2) = e^{eta*eps^2}*delta^d*(1 - 2*eta*eps*delta +
// ...).  With E := n*tau^t*exp(w), w := eta*eps^2 + 1/(b+beta*(tau-gam)^2):
//   d=0 : c1 += u1*E, c2 += (u2 + u1^2/2)*E, with u1 = -2*eta*eps, u2 = eta
//   d=1 : c1 += E,   c2 += (-2*eta*eps)*E
//   d=2 : c2 += E
//   d>=3: nothing.
// dw/dtau = -2*beta*(tau-gam)/(b+beta*(tau-gam)^2)^2, and -2*eta*eps is
// tau-independent, so the c2 factor carries straight through to dc2/dtau.
// (GH #2991, CoolProp-dr3.)
bool ResidualHelmholtzGaoB::add_virial_coeffs(const CoolPropDbl& tau, VirialCoeffs& vc) const {
    for (std::size_t i = 0; i < n.size(); ++i) {
        const CoolPropDbl d_round = std::round(d.at(i));
        if (std::abs(d.at(i) - d_round) > 1e-14) {
            // Non-integer density power: see ResidualHelmholtzGeneralizedExponential::add_virial_coeffs.
            if (d.at(i) > 2) continue;
            throw ValueError(format("exact virial coefficients: GaoB density exponent d = %g is not an integer", static_cast<double>(d.at(i))));
        }
        const int di = static_cast<int>(d_round);
        if (di < 0) {
            throw ValueError(format("exact virial coefficients: GaoB density exponent d = %d < 0 diverges at zero density", di));
        }
        if (di >= 3) {
            continue;
        }
        const CoolPropDbl q = b.at(i) + beta.at(i) * POW2(tau - gamma.at(i));
        const CoolPropDbl w = eta.at(i) * POW2(epsilon.at(i)) + 1.0 / q;
        const CoolPropDbl E = n.at(i) * pow(tau, t.at(i)) * exp(w);
        // w = eta*eps^2 + 1/q, q = b + beta*(tau-gam)^2:
        //   dw/dtau  = -2*beta*(tau-gam)/q^2
        //   d2w/dtau2 = -2*beta/q^2 + 8*beta^2*(tau-gam)^2/q^3
        const CoolPropDbl dw_dtau = -2.0 * beta.at(i) * (tau - gamma.at(i)) / POW2(q);
        const CoolPropDbl d2w_dtau2 = -2.0 * beta.at(i) / POW2(q) + 8.0 * POW2(beta.at(i)) * POW2(tau - gamma.at(i)) / POW3(q);
        const CoolPropDbl L = t.at(i) / tau + dw_dtau;
        const CoolPropDbl dL_dtau = -t.at(i) / POW2(tau) + d2w_dtau2;
        const CoolPropDbl dE_dtau = E * L;
        const CoolPropDbl d2E_dtau2 = E * (L * L + dL_dtau);
        // delta-part exp(eta*(delta-eps)^2) = e^{eta*eps^2} * exp(u1*delta + u2*delta^2) with
        // u1 = -2*eta*eps, u2 = eta (both tau-independent); f1, f2 are the delta^1, delta^2
        // coefficients of delta^d * exp(u1*delta + u2*delta^2), as for the generalized-exponential term.
        const CoolPropDbl u1 = -2.0 * eta.at(i) * epsilon.at(i), u2 = eta.at(i);
        const CoolPropDbl f1 = (di == 0) ? u1 : (di == 1 ? 1.0 : 0.0);
        const CoolPropDbl f2 = (di == 0) ? u2 + 0.5 * u1 * u1 : (di == 1 ? u1 : 1.0);
        vc.c1 += f1 * E;
        vc.dc1_dtau += f1 * dE_dtau;
        vc.d2c1_dtau2 += f1 * d2E_dtau2;
        vc.c2 += f2 * E;
        vc.dc2_dtau += f2 * dE_dtau;
        vc.d2c2_dtau2 += f2 * d2E_dtau2;
    }
    return true;
}

#if ENABLE_CATCH
mcx::MultiComplex<double> ResidualHelmholtzGaoB::one_mcx(const mcx::MultiComplex<double>& tau, const mcx::MultiComplex<double>& delta) const {
    mcx::MultiComplex<double> sum00 = 0.0;
    for (std::size_t i = 0; i < static_cast<int>(n.size()); ++i) {
        auto u = b[i] + beta[i] * (tau - gamma[i]) * (tau - gamma[i]);
        auto Ftau = pow(tau, t[i]) * exp(1.0 / u);
        auto Fdelta = pow(delta, d[i]) * exp(eta[i] * pow(delta - epsilon[i], 2));
        sum00 += n[i] * Ftau * Fdelta;
    }
    return sum00;
}
#endif

ResidualHelmholtzXiangDeiters::ResidualHelmholtzXiangDeiters(const CoolPropDbl Tc, const CoolPropDbl pc, const CoolPropDbl rhomolarc,
                                                             const CoolPropDbl acentric, const CoolPropDbl R)
  : enabled(true), Tc(Tc), pc(pc), rhomolarc(rhomolarc), acentric(acentric), R(R) {
    double Zc = pc / (R * Tc * rhomolarc);
    theta = POW2(Zc - 0.29);

    // From Xiang & Deiters, doi:10.1016/j.ces.2007.11.029
    double _d[] = {1, 1, 1, 2, 3, 7, 1, 1, 2, 5, 1, 1, 4, 2};
    std::vector<CoolPropDbl> d(_d, _d + sizeof(_d) / sizeof(double));
    double _t[] = {0.25, 1.25, 1.5, 1.375, 0.25, 0.875, 0, 2.375, 2, 2.125, 3.5, 6.5, 4.75, 12.5};
    std::vector<CoolPropDbl> t(_t, _t + sizeof(_t) / sizeof(double));
    double _l[] = {0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 3};
    std::vector<CoolPropDbl> l(_l, _l + sizeof(_l) / sizeof(double));
    double _g[] = {0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1};
    std::vector<CoolPropDbl> g(_g, _g + sizeof(_g) / sizeof(double));
    double _a0[] = {8.5740489E-01,  -3.2863233E+00, 1.6480939E+00,  -5.4524817E-02, 6.1623592E-02, 2.7389266E-04,  -6.0655087E-02,
                    -3.1811852E-02, -1.1550422E-01, -1.8610466E-02, -1.8348671E-01, 5.5071325E-03, -1.2268039E-02, -5.0433436E-03};
    std::vector<CoolPropDbl> a0(_a0, _a0 + sizeof(_a0) / sizeof(double));
    double _a1[] = {5.6200117E-01, 3.2439544E+00, -4.9628768E+00, -2.2132851E-01, 9.3388356E-02, 2.4940171E-05,  -1.7519204E-01,
                    8.9325660E-01, 2.9886613E+00, 1.0881387E-01,  -6.7166746E-01, 1.4477326E-01, -2.8716809E-01, -1.1478402E-01};
    std::vector<CoolPropDbl> a1(_a1, _a1 + sizeof(_a1) / sizeof(double));
    double _a2[] = {-8.1680511E+01, 4.6384732E+02,  -2.7970850E+02, 2.9317364E+01, -2.2324825E+01, -5.0932691E-02, -7.2836590E+00,
                    -2.2063100E+02, -3.0435126E+02, 5.8514719E+00,  1.7995451E+02, -1.0178400E+02, 4.0848053E+01,  1.2411984E+01};
    std::vector<CoolPropDbl> a2(_a2, _a2 + sizeof(_a2) / sizeof(double));

    phi0.add_Exponential(a0, d, t, g, l);
    phi1.add_Exponential(a1, d, t, g, l);
    phi2.add_Exponential(a2, d, t, g, l);
};

void ResidualHelmholtzXiangDeiters::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) {
    if (!enabled) {
        return;
    }

    HelmholtzDerivatives derivs0, derivs1, derivs2;

    // Calculate each of the derivative terms
    phi0.all(tau, delta, derivs0);
    phi1.all(tau, delta, derivs1);
    phi2.all(tau, delta, derivs2);

    // Add up the contributions
    derivs = derivs + derivs0 + derivs1 * acentric + derivs2 * theta;
}
// Xiang-Deiters is phi0 + acentric*phi1 + theta*phi2, each phi_k a GenExp, so
// its virial coefficients are the same linear combination of the (exact)
// per-sub-term GenExp virial coefficients -- mirrors all() above.  (Routing the
// sub-terms through GenExp's exact form is what derivations §3/§9 prescribe, so
// this avoids the delta=1e-12 fudge a whole-term fallback would incur.)
bool ResidualHelmholtzXiangDeiters::add_virial_coeffs(const CoolPropDbl& tau, VirialCoeffs& vc) const {
    if (!enabled) {
        return true;
    }
    VirialCoeffs v0, v1, v2;
    phi0.add_virial_coeffs(tau, v0);
    phi1.add_virial_coeffs(tau, v1);
    phi2.add_virial_coeffs(tau, v2);
    vc += v0;
    vc += v1 * acentric;
    vc += v2 * theta;
    return true;
}
#if ENABLE_CATCH
mcx::MultiComplex<double> ResidualHelmholtzXiangDeiters::one_mcx(const mcx::MultiComplex<double>& tau, const mcx::MultiComplex<double>& delta) const {

    return phi0.one_mcx(tau, delta) + phi1.one_mcx(tau, delta) * acentric + phi2.one_mcx(tau, delta) * theta;
}
#endif

CoolPropDbl ResidualHelmholtzSAFTAssociating::Deltabar(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    return this->g(this->eta(delta)) * (exp(this->epsilonbar * tau) - 1) * this->kappabar;
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::dDeltabar_ddelta__consttau(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    return this->dg_deta(this->eta(delta)) * (exp(this->epsilonbar * tau) - 1) * this->kappabar * this->vbarn;
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d2Deltabar_ddelta2__consttau(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    return this->d2g_deta2(this->eta(delta)) * (exp(this->epsilonbar * tau) - 1) * this->kappabar * pow(this->vbarn, (int)2);
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::dDeltabar_dtau__constdelta(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    return this->g(this->eta(delta)) * this->kappabar * exp(this->epsilonbar * tau) * this->epsilonbar;
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d2Deltabar_dtau2__constdelta(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    return this->g(this->eta(delta)) * this->kappabar * exp(this->epsilonbar * tau) * pow(this->epsilonbar, (int)2);
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d2Deltabar_ddelta_dtau(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    return this->dg_deta(this->eta(delta)) * exp(this->epsilonbar * tau) * this->epsilonbar * this->kappabar * this->vbarn;
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d3Deltabar_dtau3__constdelta(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    return this->g(this->eta(delta)) * this->kappabar * exp(this->epsilonbar * tau) * pow(this->epsilonbar, (int)3);
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d3Deltabar_ddelta_dtau2(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    return this->dg_deta(this->eta(delta)) * this->kappabar * exp(this->epsilonbar * tau) * pow(this->epsilonbar, (int)2) * this->vbarn;
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d3Deltabar_ddelta2_dtau(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    return this->d2g_deta2(this->eta(delta)) * exp(this->epsilonbar * tau) * this->epsilonbar * this->kappabar * pow(this->vbarn, (int)2);
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d3Deltabar_ddelta3__consttau(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    return this->d3g_deta3(this->eta(delta)) * (exp(this->epsilonbar * tau) - 1) * this->kappabar * pow(this->vbarn, (int)3);
}

CoolPropDbl ResidualHelmholtzSAFTAssociating::X(const CoolPropDbl& delta, const CoolPropDbl& Deltabar) const {
    return 2 / (sqrt(1 + 4 * Deltabar * delta) + 1);
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::dX_dDeltabar__constdelta(const CoolPropDbl& delta, const CoolPropDbl& Deltabar) const {
    CoolPropDbl X = this->X(delta, Deltabar);
    return -delta * X * X / (2 * Deltabar * delta * X + 1);
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::dX_ddelta__constDeltabar(const CoolPropDbl& delta, const CoolPropDbl& Deltabar) const {
    CoolPropDbl X = this->X(delta, Deltabar);
    return -Deltabar * X * X / (2 * Deltabar * delta * X + 1);
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::dX_dtau(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    CoolPropDbl Deltabar = this->Deltabar(tau, delta);
    return this->dX_dDeltabar__constdelta(delta, Deltabar) * this->dDeltabar_dtau__constdelta(tau, delta);
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::dX_ddelta(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    CoolPropDbl Deltabar = this->Deltabar(tau, delta);
    return (this->dX_ddelta__constDeltabar(delta, Deltabar)
            + this->dX_dDeltabar__constdelta(delta, Deltabar) * this->dDeltabar_ddelta__consttau(tau, delta));
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d2X_dtau2(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    CoolPropDbl Deltabar = this->Deltabar(tau, delta);
    CoolPropDbl X = this->X(delta, Deltabar);
    CoolPropDbl beta = this->dDeltabar_dtau__constdelta(tau, delta);
    CoolPropDbl d_dXdtau_dbeta = -delta * X * X / (2 * Deltabar * delta * X + 1);
    CoolPropDbl d_dXdtau_dDeltabar = 2 * delta * delta * X * X * X / pow(2 * Deltabar * delta * X + 1, 2) * beta;
    CoolPropDbl d_dXdtau_dX = -2 * beta * delta * X * (Deltabar * delta * X + 1) / pow(2 * Deltabar * delta * X + 1, 2);
    CoolPropDbl dbeta_dtau = this->d2Deltabar_dtau2__constdelta(tau, delta);
    CoolPropDbl dX_dDeltabar = this->dX_dDeltabar__constdelta(delta, Deltabar);
    return d_dXdtau_dX * dX_dDeltabar * beta + d_dXdtau_dDeltabar * beta + d_dXdtau_dbeta * dbeta_dtau;
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d2X_ddeltadtau(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    CoolPropDbl Deltabar = this->Deltabar(tau, delta);
    CoolPropDbl X = this->X(delta, Deltabar);
    CoolPropDbl alpha = this->dDeltabar_ddelta__consttau(tau, delta);
    CoolPropDbl beta = this->dDeltabar_dtau__constdelta(tau, delta);
    CoolPropDbl dalpha_dtau = this->d2Deltabar_ddelta_dtau(tau, delta);
    CoolPropDbl d_dXddelta_dDeltabar = X * X * (2 * delta * delta * X * alpha - 1) / pow(2 * Deltabar * delta * X + 1, 2);
    CoolPropDbl d_dXddelta_dalpha = -delta * X * X / (2 * Deltabar * delta * X + 1);
    CoolPropDbl d_dXddelta_dX = -(Deltabar + delta * alpha) * 2 * (Deltabar * delta * X * X + X) / pow(2 * Deltabar * delta * X + 1, 2);
    CoolPropDbl dX_dDeltabar = this->dX_dDeltabar__constdelta(delta, Deltabar);
    return d_dXddelta_dX * dX_dDeltabar * beta + d_dXddelta_dDeltabar * beta + d_dXddelta_dalpha * dalpha_dtau;
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d2X_ddelta2(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    CoolPropDbl Deltabar = this->Deltabar(tau, delta);
    CoolPropDbl X = this->X(delta, Deltabar);
    CoolPropDbl alpha = this->dDeltabar_ddelta__consttau(tau, delta);
    CoolPropDbl dalpha_ddelta = this->d2Deltabar_ddelta2__consttau(tau, delta);

    CoolPropDbl dX_ddelta_constall = X * X * (2 * Deltabar * Deltabar * X - alpha) / pow(2 * Deltabar * delta * X + 1, 2);
    CoolPropDbl d_dXddelta_dX = -(Deltabar + delta * alpha) * 2 * (Deltabar * delta * X * X + X) / pow(2 * Deltabar * delta * X + 1, 2);
    CoolPropDbl d_dXddelta_dDeltabar = X * X * (2 * delta * delta * X * alpha - 1) / pow(2 * Deltabar * delta * X + 1, 2);
    CoolPropDbl d_dXddelta_dalpha = -delta * X * X / (2 * Deltabar * delta * X + 1);

    CoolPropDbl dX_dDeltabar = this->dX_dDeltabar__constdelta(delta, Deltabar);
    CoolPropDbl dX_ddelta = this->dX_ddelta__constDeltabar(delta, Deltabar);

    CoolPropDbl val = (dX_ddelta_constall + d_dXddelta_dX * dX_ddelta + d_dXddelta_dX * dX_dDeltabar * alpha + d_dXddelta_dDeltabar * alpha
                       + d_dXddelta_dalpha * dalpha_ddelta);
    return val;
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d3X_dtau3(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    CoolPropDbl Delta = this->Deltabar(tau, delta);
    CoolPropDbl X = this->X(delta, Delta);
    CoolPropDbl dX_dDelta = this->dX_dDeltabar__constdelta(delta, Delta);
    CoolPropDbl Delta_t = this->dDeltabar_dtau__constdelta(tau, delta);
    CoolPropDbl Delta_tt = this->d2Deltabar_dtau2__constdelta(tau, delta);
    CoolPropDbl Delta_ttt = this->d3Deltabar_dtau3__constdelta(tau, delta);
    CoolPropDbl dXtt_dX = 2 * X * delta
                          * (-6 * Delta * pow(Delta_t, 2) * pow(X, 2) * pow(delta, 2) * (Delta * X * delta + 1)
                             + 3 * pow(Delta_t, 2) * X * delta * (2 * Delta * X * delta + 1) - Delta_tt * pow(2 * Delta * X * delta + 1, 3)
                             + X * delta * (Delta * Delta_tt + 3 * pow(Delta_t, 2)) * pow(2 * Delta * X * delta + 1, 2))
                          / pow(2 * Delta * X * delta + 1, 4);
    CoolPropDbl dXtt_dDelta = 2 * pow(X, 3) * pow(delta, 2)
                              * (-6 * pow(Delta_t, 2) * X * delta * (Delta * X * delta + 1)
                                 - 3 * pow(Delta_t, 2) * X * delta * (2 * Delta * X * delta + 1) + Delta_tt * pow(2 * Delta * X * delta + 1, 2))
                              / pow(2 * Delta * X * delta + 1, 4);
    CoolPropDbl dXtt_dDelta_t = 4 * Delta_t * pow(X, 3) * pow(delta, 2) * (3 * Delta * X * delta + 2) / pow(2 * Delta * X * delta + 1, 3);
    CoolPropDbl dXtt_dDelta_tt = -pow(X, 2) * delta / (2 * Delta * X * delta + 1);
    return dXtt_dX * dX_dDelta * Delta_t + dXtt_dDelta * Delta_t + dXtt_dDelta_t * Delta_tt + dXtt_dDelta_tt * Delta_ttt;
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d3X_ddeltadtau2(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    CoolPropDbl Delta = this->Deltabar(tau, delta);
    CoolPropDbl X = this->X(delta, Delta);
    CoolPropDbl dX_ddelta = this->dX_ddelta__constDeltabar(delta, Delta);
    CoolPropDbl dX_dDelta = this->dX_dDeltabar__constdelta(delta, Delta);
    CoolPropDbl Delta_t = this->dDeltabar_dtau__constdelta(tau, delta);
    CoolPropDbl Delta_d = this->dDeltabar_ddelta__consttau(tau, delta);
    CoolPropDbl Delta_dt = this->d2Deltabar_ddelta_dtau(tau, delta);
    CoolPropDbl Delta_tt = this->d2Deltabar_dtau2__constdelta(tau, delta);
    CoolPropDbl Delta_dtt = this->d3Deltabar_ddelta_dtau2(tau, delta);
    CoolPropDbl dXtt_ddelta =
      pow(X, 2)
      * (-12 * Delta * pow(Delta_t, 2) * pow(X, 2) * pow(delta, 2) * (Delta * X * delta + 1)
         + 2 * pow(Delta_t, 2) * X * delta * (-Delta * X * delta + 2) * (2 * Delta * X * delta + 1) - Delta_tt * pow(2 * Delta * X * delta + 1, 3)
         + 2 * X * delta * (Delta * Delta_tt + 2 * pow(Delta_t, 2)) * pow(2 * Delta * X * delta + 1, 2))
      / pow(2 * Delta * X * delta + 1, 4);
    CoolPropDbl dXtt_dX = 2 * X * delta
                          * (-6 * Delta * pow(Delta_t, 2) * pow(X, 2) * pow(delta, 2) * (Delta * X * delta + 1)
                             + 3 * pow(Delta_t, 2) * X * delta * (2 * Delta * X * delta + 1) - Delta_tt * pow(2 * Delta * X * delta + 1, 3)
                             + X * delta * (Delta * Delta_tt + 3 * pow(Delta_t, 2)) * pow(2 * Delta * X * delta + 1, 2))
                          / pow(2 * Delta * X * delta + 1, 4);
    CoolPropDbl dXtt_dDelta = 2 * pow(X, 3) * pow(delta, 2)
                              * (-6 * pow(Delta_t, 2) * X * delta * (Delta * X * delta + 1)
                                 - 3 * pow(Delta_t, 2) * X * delta * (2 * Delta * X * delta + 1) + Delta_tt * pow(2 * Delta * X * delta + 1, 2))
                              / pow(2 * Delta * X * delta + 1, 4);
    CoolPropDbl dXtt_dDelta_t = 4 * Delta_t * pow(X, 3) * pow(delta, 2) * (3 * Delta * X * delta + 2) / pow(2 * Delta * X * delta + 1, 3);
    CoolPropDbl dXtt_dDelta_tt = -pow(X, 2) * delta / (2 * Delta * X * delta + 1);
    return dXtt_ddelta + dXtt_dX * dX_ddelta + dXtt_dX * dX_dDelta * Delta_d + dXtt_dDelta * Delta_d + dXtt_dDelta_t * Delta_dt
           + dXtt_dDelta_tt * Delta_dtt;
}

CoolPropDbl ResidualHelmholtzSAFTAssociating::d3X_ddelta2dtau(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    CoolPropDbl Delta = this->Deltabar(tau, delta);
    CoolPropDbl X = this->X(delta, Delta);
    CoolPropDbl dX_dDelta = this->dX_dDeltabar__constdelta(delta, Delta);
    CoolPropDbl Delta_t = this->dDeltabar_dtau__constdelta(tau, delta);
    CoolPropDbl Delta_d = this->dDeltabar_ddelta__consttau(tau, delta);
    CoolPropDbl Delta_dd = this->d2Deltabar_ddelta2__consttau(tau, delta);
    CoolPropDbl Delta_dt = this->d2Deltabar_ddelta_dtau(tau, delta);
    CoolPropDbl Delta_ddt = this->d3Deltabar_ddelta2_dtau(tau, delta);
    CoolPropDbl dXdd_dX =
      2 * X
      * (-6 * Delta * pow(X, 2) * delta * pow(Delta + Delta_d * delta, 2) * (Delta * X * delta + 1)
         - Delta_dd * delta * pow(2 * Delta * X * delta + 1, 3)
         + 2 * X * (2 * Delta * X * delta + 1)
             * (-Delta * Delta_d * delta * (2 * Delta_d * X * pow(delta, 2) - 1) - Delta * delta * (2 * pow(Delta, 2) * X - Delta_d)
                + Delta * (Delta + Delta_d * delta) * (Delta * X * delta + 1) + Delta_d * delta * (Delta + Delta_d * delta) * (Delta * X * delta + 1))
         + pow(2 * Delta * X * delta + 1, 2)
             * (3 * pow(Delta, 2) * X + Delta * Delta_dd * X * pow(delta, 2) + Delta * X * (Delta + Delta_d * delta)
                + pow(Delta_d, 2) * X * pow(delta, 2) + Delta_d * X * delta * (Delta + Delta_d * delta)
                + Delta_d * (2 * Delta_d * X * pow(delta, 2) - 1) - Delta_d))
      / pow(2 * Delta * X * delta + 1, 4);
    CoolPropDbl dXdd_dDelta = pow(X, 3)
                              * (-8 * pow(Delta, 2) * Delta_d * pow(X, 2) * pow(delta, 3) + 8 * pow(Delta, 2) * Delta_dd * pow(X, 2) * pow(delta, 4)
                                 + 10 * pow(Delta, 2) * X * delta - 24 * Delta * pow(Delta_d, 2) * pow(X, 2) * pow(delta, 4)
                                 + 8 * Delta * Delta_d * X * pow(delta, 2) + 8 * Delta * Delta_dd * X * pow(delta, 3) + 8 * Delta
                                 - 18 * pow(Delta_d, 2) * X * pow(delta, 3) + 12 * Delta_d * delta + 2 * Delta_dd * pow(delta, 2))
                              / (16 * pow(Delta, 4) * pow(X, 4) * pow(delta, 4) + 32 * pow(Delta, 3) * pow(X, 3) * pow(delta, 3)
                                 + 24 * pow(Delta, 2) * pow(X, 2) * pow(delta, 2) + 8 * Delta * X * delta + 1);
    CoolPropDbl dXdd_dDelta_d =
      2 * pow(X, 2)
      * (2 * X * delta * (Delta + Delta_d * delta) * (Delta * X * delta + 1) + (2 * Delta * X * delta + 1) * (2 * Delta_d * X * pow(delta, 2) - 1))
      / pow(2 * Delta * X * delta + 1, 3);
    CoolPropDbl dXdd_dDelta_dd = -pow(X, 2) * delta / (2 * Delta * X * delta + 1);

    return dXdd_dX * dX_dDelta * Delta_t + dXdd_dDelta * Delta_t + dXdd_dDelta_d * Delta_dt + dXdd_dDelta_dd * Delta_ddt;
}

double Xdd(double X, double delta, double Delta, double Delta_d, double Delta_dd) {
    return Delta * pow(X, 2) * (2 * Delta + 2 * Delta_d * delta) * (Delta * pow(X, 2) * delta + X) / pow(2 * Delta * X * delta + 1, 3)
           + Delta_d * pow(X, 2) * delta * (2 * Delta + 2 * Delta_d * delta) * (Delta * pow(X, 2) * delta + X) / pow(2 * Delta * X * delta + 1, 3)
           + Delta_d * pow(X, 2) * (2 * Delta_d * X * pow(delta, 2) - 1) / pow(2 * Delta * X * delta + 1, 2)
           - Delta_dd * pow(X, 2) * delta / (2 * Delta * X * delta + 1)
           + pow(X, 2) * (2 * pow(Delta, 2) * X - Delta_d) / pow(2 * Delta * X * delta + 1, 2);
}

CoolPropDbl ResidualHelmholtzSAFTAssociating::d3X_ddelta3(const CoolPropDbl& tau, const CoolPropDbl& delta) const {
    CoolPropDbl Delta = this->Deltabar(tau, delta);
    CoolPropDbl X = this->X(delta, Delta);
    CoolPropDbl dX_ddelta = this->dX_ddelta__constDeltabar(delta, Delta);
    CoolPropDbl dX_dDelta = this->dX_dDeltabar__constdelta(delta, Delta);
    CoolPropDbl Delta_d = this->dDeltabar_ddelta__consttau(tau, delta);
    CoolPropDbl Delta_dd = this->d2Deltabar_ddelta2__consttau(tau, delta);
    CoolPropDbl Delta_ddd = this->d3Deltabar_ddelta3__consttau(tau, delta);

    CoolPropDbl dXdd_dX =
      2 * X
      * (-6 * Delta * pow(X, 2) * delta * pow(Delta + Delta_d * delta, 2) * (Delta * X * delta + 1)
         - Delta_dd * delta * pow(2 * Delta * X * delta + 1, 3)
         + 2 * X * (2 * Delta * X * delta + 1)
             * (-Delta * Delta_d * delta * (2 * Delta_d * X * pow(delta, 2) - 1) - Delta * delta * (2 * pow(Delta, 2) * X - Delta_d)
                + Delta * (Delta + Delta_d * delta) * (Delta * X * delta + 1) + Delta_d * delta * (Delta + Delta_d * delta) * (Delta * X * delta + 1))
         + pow(2 * Delta * X * delta + 1, 2)
             * (3 * pow(Delta, 2) * X + Delta * Delta_dd * X * pow(delta, 2) + Delta * X * (Delta + Delta_d * delta)
                + pow(Delta_d, 2) * X * pow(delta, 2) + Delta_d * X * delta * (Delta + Delta_d * delta)
                + Delta_d * (2 * Delta_d * X * pow(delta, 2) - 1) - Delta_d))
      / pow(2 * Delta * X * delta + 1, 4);
    CoolPropDbl dXdd_ddelta = pow(X, 2)
                              * (-24 * pow(Delta, 4) * pow(X, 3) * delta - 8 * pow(Delta, 3) * Delta_d * pow(X, 3) * pow(delta, 2)
                                 - 18 * pow(Delta, 3) * pow(X, 2) + 8 * pow(Delta, 2) * Delta_d * pow(X, 2) * delta
                                 - 4 * pow(Delta, 2) * Delta_dd * pow(X, 2) * pow(delta, 2) + 10 * Delta * pow(Delta_d, 2) * pow(X, 2) * pow(delta, 2)
                                 + 12 * Delta * Delta_d * X - 4 * Delta * Delta_dd * X * delta + 8 * pow(Delta_d, 2) * X * delta - Delta_dd)
                              / (16 * pow(Delta, 4) * pow(X, 4) * pow(delta, 4) + 32 * pow(Delta, 3) * pow(X, 3) * pow(delta, 3)
                                 + 24 * pow(Delta, 2) * pow(X, 2) * pow(delta, 2) + 8 * Delta * X * delta + 1);
    CoolPropDbl dXdd_dDelta = pow(X, 3)
                              * (-8 * pow(Delta, 2) * Delta_d * pow(X, 2) * pow(delta, 3) + 8 * pow(Delta, 2) * Delta_dd * pow(X, 2) * pow(delta, 4)
                                 + 10 * pow(Delta, 2) * X * delta - 24 * Delta * pow(Delta_d, 2) * pow(X, 2) * pow(delta, 4)
                                 + 8 * Delta * Delta_d * X * pow(delta, 2) + 8 * Delta * Delta_dd * X * pow(delta, 3) + 8 * Delta
                                 - 18 * pow(Delta_d, 2) * X * pow(delta, 3) + 12 * Delta_d * delta + 2 * Delta_dd * pow(delta, 2))
                              / (16 * pow(Delta, 4) * pow(X, 4) * pow(delta, 4) + 32 * pow(Delta, 3) * pow(X, 3) * pow(delta, 3)
                                 + 24 * pow(Delta, 2) * pow(X, 2) * pow(delta, 2) + 8 * Delta * X * delta + 1);
    CoolPropDbl dXdd_dDelta_d =
      2 * pow(X, 2)
      * (2 * X * delta * (Delta + Delta_d * delta) * (Delta * X * delta + 1) + (2 * Delta * X * delta + 1) * (2 * Delta_d * X * pow(delta, 2) - 1))
      / pow(2 * Delta * X * delta + 1, 3);
    CoolPropDbl dXdd_dDelta_dd = -pow(X, 2) * delta / (2 * Delta * X * delta + 1);

    return dXdd_ddelta + dXdd_dX * (dX_ddelta + dX_dDelta * Delta_d) + dXdd_dDelta * Delta_d + dXdd_dDelta_d * Delta_dd + dXdd_dDelta_dd * Delta_ddd;
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::g(const CoolPropDbl& eta) const {
    return 0.5 * (2 - eta) / pow(1 - eta, (int)3);
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::dg_deta(const CoolPropDbl& eta) const {
    return 0.5 * (5 - 2 * eta) / pow(1 - eta, (int)4);
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d2g_deta2(const CoolPropDbl& eta) const {
    return 3 * (3 - eta) / pow(1 - eta, (int)5);
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::d3g_deta3(const CoolPropDbl& eta) const {
    return 6 * (7 - 2 * eta) / pow(1 - eta, (int)6);
}
CoolPropDbl ResidualHelmholtzSAFTAssociating::eta(const CoolPropDbl& delta) const {
    return this->vbarn * delta;
}

void ResidualHelmholtzSAFTAssociating::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& deriv) throw() {
    if (disabled) {
        return;
    }
    CoolPropDbl X = this->X(delta, this->Deltabar(tau, delta));
    CoolPropDbl X_t = this->dX_dtau(tau, delta);
    CoolPropDbl X_d = this->dX_ddelta(tau, delta);
    CoolPropDbl X_tt = this->d2X_dtau2(tau, delta);
    CoolPropDbl X_dd = this->d2X_ddelta2(tau, delta);
    CoolPropDbl X_dt = this->d2X_ddeltadtau(tau, delta);
    CoolPropDbl X_ttt = this->d3X_dtau3(tau, delta);
    CoolPropDbl X_dtt = this->d3X_ddeltadtau2(tau, delta);
    CoolPropDbl X_ddt = this->d3X_ddelta2dtau(tau, delta);
    CoolPropDbl X_ddd = this->d3X_ddelta3(tau, delta);

    deriv.alphar += this->m * this->a * ((log(X) - X / 2.0 + 0.5));
    deriv.dalphar_ddelta += this->m * this->a * (1 / X - 0.5) * this->dX_ddelta(tau, delta);
    deriv.dalphar_dtau += this->m * this->a * (1 / X - 0.5) * this->dX_dtau(tau, delta);
    deriv.d2alphar_dtau2 += this->m * this->a * ((1 / X - 0.5) * X_tt - pow(X_t / X, 2));
    deriv.d2alphar_ddelta2 += this->m * this->a * ((1 / X - 0.5) * X_dd - pow(X_d / X, 2));
    deriv.d2alphar_ddelta_dtau += this->m * this->a * ((-X_t / X / X) * X_d + X_dt * (1 / X - 0.5));
    deriv.d3alphar_dtau3 += this->m * this->a
                            * ((1 / X - 1.0 / 2.0) * X_ttt + (-X_t / pow(X, (int)2)) * X_tt
                               - 2 * (pow(X, (int)2) * (X_t * X_tt) - pow(X_t, (int)2) * (X * X_t)) / pow(X, (int)4));
    deriv.d3alphar_ddelta_dtau2 += this->m * this->a
                                   * ((1 / X - 1.0 / 2.0) * X_dtt - X_d / pow(X, (int)2) * X_tt
                                      - 2 * (pow(X, (int)2) * (X_t * X_dt) - pow(X_t, (int)2) * (X * X_d)) / pow(X, (int)4));
    deriv.d3alphar_ddelta2_dtau += this->m * this->a
                                   * ((1 / X - 1.0 / 2.0) * X_ddt - X_t / pow(X, (int)2) * X_dd
                                      - 2 * (pow(X, (int)2) * (X_d * X_dt) - pow(X_d, (int)2) * (X * X_t)) / pow(X, (int)4));
    deriv.d3alphar_ddelta3 += this->m * this->a
                              * ((1 / X - 1.0 / 2.0) * X_ddd - X_d / pow(X, (int)2) * X_dd
                                 - 2 * (pow(X, (int)2) * (X_d * X_dd) - pow(X_d, (int)2) * (X * X_d)) / pow(X, (int)4));
}

#if ENABLE_CATCH
mcx::MultiComplex<double> IdealHelmholtzCP0PolyT::one_mcx(const mcx::MultiComplex<double>& tau, const mcx::MultiComplex<double>& delta) const {
    mcx::MultiComplex<double> sum = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        if (std::abs(t[i]) < 10 * DBL_EPSILON) {
            sum += c[i] - c[i] * tau / tau0 + c[i] * log(tau / tau0);
        } else if (std::abs(t[i] + 1) < 10 * DBL_EPSILON) {
            sum += c[i] * tau / Tc * log(tau0 / tau) + c[i] / Tc * (tau - tau0);
        } else {
            sum += -c[i] * pow(Tc, t[i]) * pow(tau, -t[i]) / (t[i] * (t[i] + 1)) - c[i] * pow(T0, t[i] + 1) * tau / (Tc * (t[i] + 1))
                   + c[i] * pow(T0, t[i]) / t[i];
        }
    }
    return sum;
}
#endif

void IdealHelmholtzLead::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) throw() {
    if (!enabled) {
        return;
    }
    derivs.alphar += log(delta) + a1 + a2 * tau;
    derivs.dalphar_ddelta += 1.0 / delta;
    derivs.dalphar_dtau += a2;
    derivs.d2alphar_ddelta2 += -1.0 / delta / delta;
    derivs.d3alphar_ddelta3 += 2 / delta / delta / delta;
    derivs.d4alphar_ddelta4 += -6 / POW4(delta);
}
void IdealHelmholtzEnthalpyEntropyOffset::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) throw() {
    if (!enabled) {
        return;
    }
    derivs.alphar += a1 + a2 * tau;
    derivs.dalphar_dtau += a2;
}
void IdealHelmholtzLogTau::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) throw() {

    if (!enabled) {
        return;
    }
    derivs.alphar += a1 * log(tau);
    derivs.dalphar_dtau += a1 / tau;
    derivs.d2alphar_dtau2 += -a1 / tau / tau;
    derivs.d3alphar_dtau3 += 2 * a1 / tau / tau / tau;
    derivs.d4alphar_dtau4 += -6 * a1 / POW4(tau);
}
void IdealHelmholtzPower::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) throw() {
    if (!enabled) {
        return;
    }
    {
        CoolPropDbl s = 0;
        for (std::size_t i = 0; i < N; ++i) {
            s += n[i] * pow(tau, t[i]);
        }
        derivs.alphar += s;
    }
    {
        CoolPropDbl s = 0;
        for (std::size_t i = 0; i < N; ++i) {
            s += n[i] * t[i] * pow(tau, t[i] - 1);
        }
        derivs.dalphar_dtau += s;
    }
    {
        CoolPropDbl s = 0;
        for (std::size_t i = 0; i < N; ++i) {
            s += n[i] * t[i] * (t[i] - 1) * pow(tau, t[i] - 2);
        }
        derivs.d2alphar_dtau2 += s;
    }
    {
        CoolPropDbl s = 0;
        for (std::size_t i = 0; i < N; ++i) {
            s += n[i] * t[i] * (t[i] - 1) * (t[i] - 2) * pow(tau, t[i] - 3);
        }
        derivs.d3alphar_dtau3 += s;
    }
    {
        CoolPropDbl s = 0;
        for (std::size_t i = 0; i < N; ++i) {
            s += n[i] * t[i] * (t[i] - 1) * (t[i] - 2) * (t[i] - 3) * pow(tau, t[i] - 4);
        }
        derivs.d4alphar_dtau4 += s;
    }
}
void IdealHelmholtzPlanckEinsteinGeneralized::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) throw() {

    if (!enabled) {
        return;
    }

    CoolPropDbl s00 = 0, s01 = 0, s02 = 0, s03 = 0, s04 = 0;

    for (std::size_t i = 0; i < N; ++i) {
        const CoolPropDbl expthetataui = exp(theta[i] * tau);
        const CoolPropDbl para = c[i] + d[i] * expthetataui;

        s00 += n[i] * log(para);
        s01 += n[i] * theta[i] * d[i] * expthetataui / para;
        s02 += n[i] * POW2(theta[i]) * c[i] * d[i] * expthetataui / POW2(para);
        s03 += n[i] * POW3(theta[i]) * c[i] * d[i] * (c[i] - d[i] * expthetataui) * expthetataui / POW3(para);
        const CoolPropDbl bracket =
          6 * POW3(d[i]) * POW3(expthetataui) - 12 * d[i] * d[i] * para * POW2(expthetataui) + 7 * d[i] * POW2(para) * expthetataui - POW3(para);
        s04 += -n[i] * d[i] * POW4(theta[i]) * bracket * expthetataui / POW4(para);
    }
    derivs.alphar += s00;
    derivs.dalphar_dtau += s01;
    derivs.d2alphar_dtau2 += s02;
    derivs.d3alphar_dtau3 += s03;
    derivs.d4alphar_dtau4 += s04;
}
void IdealHelmholtzCP0Constant::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) throw() {
    if (!enabled) {
        return;
    }
    derivs.alphar += cp_over_R - cp_over_R * tau / tau0 + cp_over_R * log(tau / tau0);
    derivs.dalphar_dtau += cp_over_R / tau - cp_over_R / tau0;
    derivs.d2alphar_dtau2 += -cp_over_R / (tau * tau);
    derivs.d3alphar_dtau3 += 2 * cp_over_R / (tau * tau * tau);
    derivs.d4alphar_dtau4 += -6 * cp_over_R / POW4(tau);
}
void IdealHelmholtzCP0PolyT::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) {
    if (!enabled) {
        return;
    }
    {
        double sum = 0;
        for (std::size_t i = 0; i < N; ++i) {
            if (std::abs(t[i]) < 10 * DBL_EPSILON) {
                sum += c[i] - c[i] * tau / tau0 + c[i] * log(tau / tau0);
            } else if (std::abs(t[i] + 1) < 10 * DBL_EPSILON) {
                sum += c[i] * tau / Tc * log(tau0 / tau) + c[i] / Tc * (tau - tau0);
            } else {
                sum += -c[i] * pow(Tc, t[i]) * pow(tau, -t[i]) / (t[i] * (t[i] + 1)) - c[i] * pow(T0, t[i] + 1) * tau / (Tc * (t[i] + 1))
                       + c[i] * pow(T0, t[i]) / t[i];
            }
        }
        derivs.alphar += sum;
    }
    {
        double sum = 0;
        for (std::size_t i = 0; i < N; ++i) {
            if (std::abs(t[i]) < 10 * DBL_EPSILON) {
                sum += c[i] / tau - c[i] / tau0;
            } else if (std::abs(t[i] + 1) < 10 * DBL_EPSILON) {
                sum += c[i] / Tc * log(tau0 / tau);
            } else {
                sum += c[i] * pow(Tc, t[i]) * pow(tau, -t[i] - 1) / (t[i] + 1) - c[i] * pow(Tc, t[i]) / (pow(tau0, t[i] + 1) * (t[i] + 1));
            }
        }
        derivs.dalphar_dtau += sum;
    }
    {
        double sum = 0;
        for (std::size_t i = 0; i < N; ++i) {
            if (std::abs(t[i]) < 10 * DBL_EPSILON) {
                sum += -c[i] / (tau * tau);
            } else if (std::abs(t[i] + 1) < 10 * DBL_EPSILON) {
                sum += -c[i] / (tau * Tc);
            } else {
                sum += -c[i] * pow(Tc / tau, t[i]) / (tau * tau);
            }
        }
        derivs.d2alphar_dtau2 += sum;
    }
    {
        double sum = 0;
        for (std::size_t i = 0; i < N; ++i) {
            if (std::abs(t[i]) < 10 * DBL_EPSILON) {
                sum += 2 * c[i] / (tau * tau * tau);
            } else if (std::abs(t[i] + 1) < 10 * DBL_EPSILON) {
                sum += c[i] / (tau * tau * Tc);
            } else {
                sum += c[i] * pow(Tc / tau, t[i]) * (t[i] + 2) / (tau * tau * tau);
            }
        }
        derivs.d3alphar_dtau3 += sum;
    }
    {
        double sum = 0;
        for (std::size_t i = 0; i < N; ++i) {
            if (std::abs(t[i]) < 10 * DBL_EPSILON) {
                sum += -6 * c[i] / POW4(tau);
            } else if (std::abs(t[i] + 1) < 10 * DBL_EPSILON) {
                sum += -3 * c[i] / (POW3(tau) * Tc);
            } else {
                sum += -c[i] * (t[i] + 2) * (t[i] + 3) * pow(Tc / tau, t[i]) / (tau * tau * tau * tau);
            }
        }
        derivs.d4alphar_dtau4 += sum;
    }
}

void IdealHelmholtzGERG2004Sinh::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) {
    if (!enabled) {
        return;
    }
    // Check that the reducing temperature value is provided
    CoolPropDbl T_red = _HUGE;
    if (ValidNumber(_Tr)) {
        T_red = _Tr;  // Primarily useful for testing
    } else if (ValidNumber(derivs.T_red)) {
        T_red = derivs.T_red;
    } else {
        throw ValueError("T_red needs to be stored somewhere for GERG2004Sinh");
    }
    CoolPropDbl Tci_over_Tr = Tc / T_red;

    double sum00 = 0, sum10 = 0, sum20 = 0, sum30 = 0, sum40 = 0;
    for (std::size_t i = 0; i < N; ++i) {
        CoolPropDbl t = theta[i] * Tci_over_Tr;
        sum00 += n[i] * log(std::abs(sinh(t * tau)));
        sum10 += n[i] * t / tanh(t * tau);
        sum20 += -n[i] * POW2(t) / POW2(sinh(t * tau));
        sum30 += -2 * n[i] * POW3(t) * (1 / tanh(t * tau) - 1 / POW3(tanh(t * tau)));
        sum40 += -2 * n[i] * POW4(t) * (1 - 4 / POW2(tanh(t * tau)) + 3 / POW4(tanh(t * tau)));
    }
    derivs.alphar += sum00;
    derivs.dalphar_dtau += sum10;
    derivs.d2alphar_dtau2 += sum20;
    derivs.d3alphar_dtau3 += sum30;
    derivs.d4alphar_dtau4 += sum40;
}

#if ENABLE_CATCH
mcx::MultiComplex<double> IdealHelmholtzGERG2004Sinh::one_mcx(const mcx::MultiComplex<double>& tau, const mcx::MultiComplex<double>& delta) const {
    // Check that the reducing temperature value is provided in the derivs structure
    CoolPropDbl T_red = _HUGE;
    if (ValidNumber(_Tr)) {
        T_red = _Tr;  // Primarily useful for testing
    } else {
        throw ValueError("T_red needs to be stored somewhere for GERG2004Cosh");
    }
    auto Tci_over_Tr = Tc / T_red;
    auto diff_abs = [](const mcx::MultiComplex<double>& x) { return sqrt(x * x); };  // differentiable absolute value

    mcx::MultiComplex<double> sum00 = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        auto t = theta[i] * Tci_over_Tr;
        sum00 += n[i] * log(diff_abs(sinh(t * tau)));
    }
    return sum00;
}
#endif

void IdealHelmholtzGERG2004Cosh::all(const CoolPropDbl& tau, const CoolPropDbl& delta, HelmholtzDerivatives& derivs) {
    if (!enabled) {
        return;
    }
    // Check that the reducing temperature value is provided in the derivs structure
    CoolPropDbl T_red = _HUGE;
    if (ValidNumber(_Tr)) {
        T_red = _Tr;  // Primarily useful for testing
    } else if (ValidNumber(derivs.T_red)) {
        T_red = derivs.T_red;
    } else {
        throw ValueError("T_red needs to be stored somewhere for GERG2004Cosh");
    }
    CoolPropDbl Tci_over_Tr = Tc / T_red;

    double sum00 = 0, sum10 = 0, sum20 = 0, sum30 = 0, sum40 = 0;
    for (std::size_t i = 0; i < N; ++i) {
        CoolPropDbl t = theta[i] * Tci_over_Tr;
        sum00 += -n[i] * log(std::abs(cosh(t * tau)));
        sum10 += -n[i] * t * tanh(t * tau);
        sum20 += -n[i] * POW2(t) / POW2(cosh(t * tau));
        sum30 += -2 * n[i] * POW3(t) * (POW3(tanh(t * tau)) - tanh(t * tau));
        sum40 += 2 * n[i] * POW4(t) * (3 * POW4(tanh(t * tau)) - 4 * POW2(tanh(t * tau)) + 1);
    }
    derivs.alphar += sum00;
    derivs.dalphar_dtau += sum10;
    derivs.d2alphar_dtau2 += sum20;
    derivs.d3alphar_dtau3 += sum30;
    derivs.d4alphar_dtau4 += sum40;
}

#if ENABLE_CATCH
mcx::MultiComplex<double> IdealHelmholtzGERG2004Cosh::one_mcx(const mcx::MultiComplex<double>& tau, const mcx::MultiComplex<double>& delta) const {
    // Check that the reducing temperature value is provided in the derivs structure
    CoolPropDbl T_red = _HUGE;
    if (ValidNumber(_Tr)) {
        T_red = _Tr;  // Primarily useful for testing
    } else {
        throw ValueError("T_red needs to be stored somewhere for GERG2004Cosh");
    }
    auto Tci_over_Tr = Tc / T_red;
    auto diff_abs = [](const mcx::MultiComplex<double>& x) { return sqrt(x * x); };  // differentiable absolute value

    mcx::MultiComplex<double> sum00 = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        auto t = theta[i] * Tci_over_Tr;
        sum00 += -n[i] * log(diff_abs(cosh(t * tau)));
    }
    return sum00;
}
#endif

//CoolPropDbl IdealHelmholtzCP0AlyLee::base(const CoolPropDbl &tau, const CoolPropDbl &delta) throw()
//{
//    if (!enabled){ return 0.0;}
//    return -tau*(anti_deriv_cp0_tau2(tau)-anti_deriv_cp0_tau2(tau0))+(anti_deriv_cp0_tau(tau)-anti_deriv_cp0_tau(tau0));
//}
//CoolPropDbl IdealHelmholtzCP0AlyLee::dTau(const CoolPropDbl &tau, const CoolPropDbl &delta) throw()
//{
//    if (!enabled){ return 0.0;}
//    return -(anti_deriv_cp0_tau2(tau) - anti_deriv_cp0_tau2(tau0));
//}
//CoolPropDbl IdealHelmholtzCP0AlyLee::anti_deriv_cp0_tau2(const CoolPropDbl &tau)
//{
//    return -c[0]/tau + 2*c[1]*c[2]/Tc/(exp(-2*c[2]*tau/Tc)-1) - 2*c[3]*c[4]/Tc*(exp(2*c[4]*tau/Tc)+1);
//}
//CoolPropDbl IdealHelmholtzCP0AlyLee::anti_deriv_cp0_tau(const CoolPropDbl &tau)
//{
//    CoolPropDbl term1 = c[0]*log(tau);
//    CoolPropDbl term2 = 2*c[1]*c[2]*tau/(-Tc + Tc*exp(-2*c[2]*tau/Tc)) + c[1]*log(-1 + exp(-2*c[2]*tau/Tc)) + 2*c[1]*c[2]*tau/Tc;
//    CoolPropDbl term3 = -c[3]*(Tc*exp(2*c[4]*tau/Tc)*log(exp(2*c[4]*tau/Tc) + 1) + Tc*log(exp(2*c[4]*tau/Tc) + 1) - 2*c[4]*tau*exp(2*c[4]*tau/Tc))/(Tc*(exp(2*c[4]*tau/Tc) + 1));
//    return term1 + term2 + term3;
//}
//CoolPropDbl IdealHelmholtzCP0AlyLee::dTau2(const CoolPropDbl &tau, const CoolPropDbl &delta) throw()
//{
//    if (!enabled){ return 0.0;}
//    return -c[0]/pow(tau,2) - c[1]*pow(c[2]/Tc/sinh(c[2]*tau/Tc),2) - c[3]*pow(c[4]/Tc/cosh(c[4]*tau/Tc),2);
//}
//CoolPropDbl IdealHelmholtzCP0AlyLee::dTau3(const CoolPropDbl &tau, const CoolPropDbl &delta) throw()
//{
//    if (!enabled){ return 0.0;}
//    return 2*c[0]/pow(tau,3) + 2*c[1]*pow(c[2]/Tc,3)*cosh(c[2]*tau/Tc)/pow(sinh(c[2]*tau/Tc),3) + 2*c[3]*pow(c[4]/Tc,3)*sinh(c[4]*tau/Tc)/pow(cosh(c[4]*tau/Tc),3);
//}

}; /* namespace CoolProp */

/*
IdealHelmholtzEnthalpyEntropyOffset EnthalpyEntropyOffset;
*/

#ifdef ENABLE_CATCH
#    include <math.h>
#    include <catch2/catch_all.hpp>
#    include <memory>
using std::shared_ptr;

class HelmholtzConsistencyFixture
{
   public:
    CoolPropDbl numerical, analytic;

    shared_ptr<CoolProp::BaseHelmholtzTerm> PlanckEinstein, Lead, LogTau, IGPower, CP0Constant, CP0PolyT, SAFT, NonAnalytic, Soave, PR, XiangDeiters,
      GaoB, GERG2004Cosh, GERG2004Sinh;
    shared_ptr<CoolProp::ResidualHelmholtzGeneralizedExponential> Gaussian, Lemmon2005, Exponential, GERG2008, Power;

    HelmholtzConsistencyFixture() {
        // Construct as the derived type, then implicit upcast to the base
        // shared_ptr<AbstractCubic>. Single allocation; the control block
        // tracks the derived type so ~SRK() / ~PengRobinson() are called
        // correctly via the virtual destructor on AbstractCubic.
        auto _SRK_derived = std::make_shared<SRK>(300, 4e6, 0.3, 8.314461);
        _SRK_derived->set_Tr(300);
        _SRK_derived->set_rhor(4000);
        shared_ptr<AbstractCubic> _SRK = _SRK_derived;
        Soave = std::make_shared<CoolProp::ResidualHelmholtzGeneralizedCubic>(_SRK);

        auto _PR_derived = std::make_shared<PengRobinson>(300, 4e6, 0.3, 8.314461);
        _PR_derived->set_Tr(300);
        _PR_derived->set_rhor(4000);
        shared_ptr<AbstractCubic> _PR = _PR_derived;
        PR = std::make_shared<CoolProp::ResidualHelmholtzGeneralizedCubic>(_PR);

        {
            // Signs of eta are flipped relative to paper from Gao et al., implemented with opposite sign in CoolProp
            std::vector<CoolPropDbl> beta = {0.3696, 0.2962}, epsilon = {0.4478, 0.44689}, eta = {-2.8452, -2.8342}, gamma = {1.108, 1.313},
                                     n = {-1.6909858, 0.93739074}, t = {4.3315, 4.015}, d = {1, 1}, b = {1.244, 0.6826};
            GaoB = std::make_shared<CoolProp::ResidualHelmholtzGaoB>(n, t, d, eta, beta, gamma, epsilon, b);
        }

        XiangDeiters = std::make_shared<CoolProp::ResidualHelmholtzXiangDeiters>(300, 4e6, 4000, 0.3, 8.3144621);

        Lead = std::make_shared<CoolProp::IdealHelmholtzLead>(1, 3);
        LogTau = std::make_shared<CoolProp::IdealHelmholtzLogTau>(1.5);
        {
            std::vector<CoolPropDbl> n(4, 0), t(4, 1);
            n[0] = -0.1;
            n[2] = 0.1;
            t[1] = -1;
            t[2] = -2;
            t[3] = 2;
            IGPower = std::make_shared<CoolProp::IdealHelmholtzPower>(n, t);
        }
        {
            std::vector<CoolPropDbl> n(4, 0), t(4, 1), c(4, 1), d(4, -1);
            n[0] = 0.1;
            n[2] = 0.5;
            t[0] = -1.5;
            t[1] = -1;
            t[2] = -2;
            t[3] = -2;
            PlanckEinstein = std::make_shared<CoolProp::IdealHelmholtzPlanckEinsteinGeneralized>(n, t, c, d);
        }
        {
            std::vector<CoolPropDbl> c(3, 1), t(3, 0);
            t[1] = 1;
            t[2] = 2;
            c[1] = 2;
            c[2] = 3;
            CoolPropDbl T0 = 273.15, Tc = 345.857;
            CP0PolyT = std::make_shared<CoolProp::IdealHelmholtzCP0PolyT>(c, t, Tc, T0);
        }
        CP0Constant = std::make_shared<CoolProp::IdealHelmholtzCP0Constant>(4 / 8.314472, 300, 250);
        {
            // Nitrogen
            std::vector<CoolPropDbl> n(2, 0.0);
            n[0] = 0.137320000;
            n[1] = 0.900660000;
            std::vector<CoolPropDbl> theta(2, 0.0);
            theta[0] = 5.251822620;
            theta[1] = 13.788988208;
            CoolPropDbl rhomolar_crit = 11183.900000, T_crit = 126.192000000;
            GERG2004Cosh = std::make_shared<CoolProp::IdealHelmholtzGERG2004Cosh>(n, theta, T_crit);
            static_cast<CoolProp::IdealHelmholtzGERG2004Cosh*>(GERG2004Cosh.get())->set_Tred(T_crit * 1.3);
        }
        {
            // Nitrogen
            std::vector<CoolPropDbl> n(1, 0.0);
            n[0] = -0.146600000;
            std::vector<CoolPropDbl> theta(1, 0.0);
            theta[0] = -5.393067706;
            CoolPropDbl rhomolar_crit = 11183.900000, T_crit = 126.192000000;
            GERG2004Sinh = std::make_shared<CoolProp::IdealHelmholtzGERG2004Sinh>(n, theta, T_crit);
            static_cast<CoolProp::IdealHelmholtzGERG2004Sinh*>(GERG2004Sinh.get())->set_Tred(T_crit * 1.3);
        }

        {
            CoolPropDbl beta[] = {1.24, 0.821, 15.45, 2.21, 437, 0.743}, d[] = {1, 1, 2, 2, 3, 3},
                        epsilon[] = {0.6734, 0.9239, 0.8636, 1.0507, 0.8482, 0.7522}, eta[] = {0.9667, 1.5154, 1.0591, 1.6642, 12.4856, 0.9662},
                        gamma[] = {1.2827, 0.4317, 1.1217, 1.1871, 1.1243, 0.4203},
                        n[] = {1.2198, -0.4883, -0.0033293, -0.0035387, -0.51172, -0.16882}, t[] = {1, 2.124, 0.4, 3.5, 0.5, 2.7};
            Gaussian = std::make_shared<CoolProp::ResidualHelmholtzGeneralizedExponential>();
            Gaussian->add_Gaussian(
              std::vector<CoolPropDbl>(n, n + sizeof(n) / sizeof(n[0])), std::vector<CoolPropDbl>(d, d + sizeof(d) / sizeof(d[0])),
              std::vector<CoolPropDbl>(t, t + sizeof(t) / sizeof(t[0])), std::vector<CoolPropDbl>(eta, eta + sizeof(eta) / sizeof(eta[0])),
              std::vector<CoolPropDbl>(epsilon, epsilon + sizeof(epsilon) / sizeof(epsilon[0])),
              std::vector<CoolPropDbl>(beta, beta + sizeof(beta) / sizeof(beta[0])),
              std::vector<CoolPropDbl>(gamma, gamma + sizeof(gamma) / sizeof(gamma[0])));
        }
        {
            CoolPropDbl d[] = {1, 1, 1, 2, 4, 1, 1, 2, 2, 3, 4, 5, 1, 5, 1, 2, 3, 5}, l[] = {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 2, 2, 3, 2, 3, 3},
                        m[] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.7, 7, 6},
                        n[] = {5.28076,   -8.67658,   0.7501127,   0.7590023,   0.01451899, 4.777189,    -3.330988, 3.775673,    -2.290919,
                               0.8888268, -0.6234864, -0.04127263, -0.08455389, -0.1308752, 0.008344962, -1.532005, -0.05883649, 0.02296658},
                        t[] = {0.669, 1.05, 2.75, 0.956, 1, 2, 2.75, 2.38, 3.37, 3.47, 2.63, 3.45, 0.72, 4.23, 0.2, 4.5, 29, 24};
            Lemmon2005 = std::make_shared<CoolProp::ResidualHelmholtzGeneralizedExponential>();
            Lemmon2005->add_Lemmon2005(
              std::vector<CoolPropDbl>(n, n + sizeof(n) / sizeof(n[0])), std::vector<CoolPropDbl>(d, d + sizeof(d) / sizeof(d[0])),
              std::vector<CoolPropDbl>(t, t + sizeof(t) / sizeof(t[0])), std::vector<CoolPropDbl>(l, l + sizeof(l) / sizeof(l[0])),
              std::vector<CoolPropDbl>(m, m + sizeof(m) / sizeof(m[0])));
        }
        {
            CoolPropDbl d[] = {1, 1, 1, 3, 7, 1, 2, 5, 1, 1, 4, 2}, l[] = {0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 3},
                        n[] = {1.0038, -2.7662, 0.42921, 0.081363, 0.00024174, 0.48246, 0.75542, -0.00743, -0.4146, -0.016558, -0.10644, -0.021704},
                        t[] = {0.25, 1.25, 1.5, 0.25, 0.875, 2.375, 2, 2.125, 3.5, 6.5, 4.75, 12.5};
            Power = std::make_shared<CoolProp::ResidualHelmholtzGeneralizedExponential>();
            Power->add_Power(std::vector<CoolPropDbl>(n, n + sizeof(n) / sizeof(n[0])), std::vector<CoolPropDbl>(d, d + sizeof(d) / sizeof(d[0])),
                             std::vector<CoolPropDbl>(t, t + sizeof(t) / sizeof(t[0])), std::vector<CoolPropDbl>(l, l + sizeof(l) / sizeof(l[0])));
        }
        {

            CoolPropDbl a = 1, epsilonbar = 12.2735737, kappabar = 1.09117041e-05, m = 1.01871348, vbarn = 0.0444215309;
            SAFT = std::make_shared<CoolProp::ResidualHelmholtzSAFTAssociating>(a, m, epsilonbar, vbarn, kappabar);
        }
        {
            CoolPropDbl n[] = {-0.666422765408, 0.726086323499, 0.0550686686128}, A[] = {0.7, 0.7, 0.7}, B[] = {0.3, 0.3, 1}, C[] = {10, 10, 12.5},
                        D[] = {275, 275, 275}, a[] = {3.5, 3.5, 3}, b[] = {0.875, 0.925, 0.875}, beta[] = {0.3, 0.3, 0.3};
            NonAnalytic = std::make_shared<CoolProp::ResidualHelmholtzNonAnalytic>(
              std::vector<CoolPropDbl>(n, n + sizeof(n) / sizeof(n[0])), std::vector<CoolPropDbl>(a, a + sizeof(a) / sizeof(a[0])),
              std::vector<CoolPropDbl>(b, b + sizeof(b) / sizeof(b[0])), std::vector<CoolPropDbl>(beta, beta + sizeof(beta) / sizeof(beta[0])),
              std::vector<CoolPropDbl>(A, A + sizeof(A) / sizeof(A[0])), std::vector<CoolPropDbl>(B, B + sizeof(B) / sizeof(B[0])),
              std::vector<CoolPropDbl>(C, C + sizeof(C) / sizeof(C[0])), std::vector<CoolPropDbl>(D, D + sizeof(D) / sizeof(D[0])));
        }
        {
            CoolPropDbl d[] = {2, 2, 2, 0, 0, 0}, g[] = {1.65533788, 1.65533788, 1.65533788, 1.65533788, 1.65533788, 1.65533788},
                        l[] = {2, 2, 2, 2, 2, 2},
                        n[] = {-3.821884669859, 8.30345065618981, -4.4832307260286, -1.02590136933231, 2.20786016506394, -1.07889905203761},
                        t[] = {3, 4, 5, 3, 4, 5};
            Exponential = std::make_shared<CoolProp::ResidualHelmholtzGeneralizedExponential>();
            Exponential->add_Exponential(
              std::vector<CoolPropDbl>(n, n + sizeof(n) / sizeof(n[0])), std::vector<CoolPropDbl>(d, d + sizeof(d) / sizeof(n[0])),
              std::vector<CoolPropDbl>(t, t + sizeof(t) / sizeof(d[0])), std::vector<CoolPropDbl>(g, g + sizeof(g) / sizeof(t[0])),
              std::vector<CoolPropDbl>(l, l + sizeof(l) / sizeof(l[0])));
        }
        {
            CoolPropDbl d[] = {1, 4, 1, 2, 2, 2, 2, 2, 3}, t[] = {0.0, 1.85, 7.85, 5.4, 0.0, 0.75, 2.8, 4.45, 4.25},
                        n[] = {-0.0098038985517335, 0.00042487270143005, -0.034800214576142, -0.13333813013896, -0.011993694974627,
                               0.069243379775168,   -0.31022508148249,   0.24495491753226,   0.22369816716981},
                        eta[] = {0.0, 0.0, 1.0, 1.0, 0.25, 0.0, 0.0, 0.0, 0.0}, epsilon[] = {0.0, 0.0, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5},
                        beta[] = {0.0, 0.0, 1.0, 1.0, 2.5, 3.0, 3.0, 3.0, 3.0}, gamma[] = {0.0, 0.0, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5};
            GERG2008 = std::make_shared<CoolProp::ResidualHelmholtzGeneralizedExponential>();
            GERG2008->add_GERG2008Gaussian(
              std::vector<CoolPropDbl>(n, n + sizeof(n) / sizeof(n[0])), std::vector<CoolPropDbl>(d, d + sizeof(d) / sizeof(n[0])),
              std::vector<CoolPropDbl>(t, t + sizeof(t) / sizeof(d[0])), std::vector<CoolPropDbl>(eta, eta + sizeof(eta) / sizeof(eta[0])),
              std::vector<CoolPropDbl>(epsilon, epsilon + sizeof(epsilon) / sizeof(epsilon[0])),
              std::vector<CoolPropDbl>(beta, beta + sizeof(beta) / sizeof(beta[0])),
              std::vector<CoolPropDbl>(gamma, gamma + sizeof(gamma) / sizeof(gamma[0])));
        }
    }
    void call(const std::string& d, const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl ddelta) {
        if (!d.compare("dTau")) {
            return dTau(term, tau, delta, ddelta);
        } else if (!d.compare("dTau2")) {
            return dTau2(term, tau, delta, ddelta);
        } else if (!d.compare("dTau3")) {
            return dTau3(term, tau, delta, ddelta);
        } else if (!d.compare("dTau4")) {
            return dTau4(term, tau, delta, ddelta);
        } else if (!d.compare("dDelta")) {
            return dDelta(term, tau, delta, ddelta);
        } else if (!d.compare("dDelta2")) {
            return dDelta2(term, tau, delta, ddelta);
        } else if (!d.compare("dDelta3")) {
            return dDelta3(term, tau, delta, ddelta);
        } else if (!d.compare("dDelta4")) {
            return dDelta4(term, tau, delta, ddelta);
        } else if (!d.compare("dDelta_dTau")) {
            return dDelta_dTau(term, tau, delta, ddelta);
        } else if (!d.compare("dDelta_dTau2")) {
            return dDelta_dTau2(term, tau, delta, ddelta);
        } else if (!d.compare("dDelta2_dTau")) {
            return dDelta2_dTau(term, tau, delta, ddelta);
        } else if (!d.compare("dDelta3_dTau")) {
            return dDelta3_dTau(term, tau, delta, ddelta);
        } else if (!d.compare("dDelta2_dTau2")) {
            return dDelta2_dTau2(term, tau, delta, ddelta);
        } else if (!d.compare("dDelta_dTau3")) {
            return dDelta_dTau3(term, tau, delta, ddelta);
        } else {
            throw CoolProp::ValueError("don't understand deriv type");
        }
    }
    shared_ptr<CoolProp::BaseHelmholtzTerm> get(const std::string& t) {
        if (!t.compare("Lead")) {
            return Lead;
        } else if (!t.compare("LogTau")) {
            return LogTau;
        } else if (!t.compare("IGPower")) {
            return IGPower;
        } else if (!t.compare("PlanckEinstein")) {
            return PlanckEinstein;
        } else if (!t.compare("CP0Constant")) {
            return CP0Constant;
        } else if (!t.compare("CP0PolyT")) {
            return CP0PolyT;
        } else if (!t.compare("GERG2004Cosh")) {
            return GERG2004Cosh;
        } else if (!t.compare("GERG2004Sinh")) {
            return GERG2004Sinh;
        } else if (!t.compare("SRK")) {
            return Soave;
        } else if (!t.compare("PengRobinson")) {
            return PR;
        } else if (!t.compare("XiangDeiters")) {
            return XiangDeiters;
        } else if (!t.compare("GaoB")) {
            return GaoB;
        }

        else if (!t.compare("Gaussian")) {
            return Gaussian;
        } else if (!t.compare("Lemmon2005")) {
            return Lemmon2005;
        } else if (!t.compare("Power")) {
            return Power;
        } else if (!t.compare("SAFT")) {
            return SAFT;
        } else if (!t.compare("NonAnalytic")) {
            return NonAnalytic;
        } else if (!t.compare("Exponential")) {
            return Exponential;
        } else if (!t.compare("GERG2008")) {
            return GERG2008;
        } else {
            throw CoolProp::ValueError(format("don't understand helmholtz type: %s", t.c_str()));
        }
    }
    void dTau(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl dtau) {
        CoolPropDbl term_plus = term->base(tau + dtau, delta);
        CoolPropDbl term_minus = term->base(tau - dtau, delta);
        numerical = (term_plus - term_minus) / (2 * dtau);
        analytic = term->dTau(tau, delta);
    };
    void dTau2(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl dtau) {
        CoolPropDbl term_plus = term->dTau(tau + dtau, delta);
        CoolPropDbl term_minus = term->dTau(tau - dtau, delta);
        numerical = (term_plus - term_minus) / (2 * dtau);
        analytic = term->dTau2(tau, delta);
    };
    void dTau3(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl dtau) {
        CoolPropDbl term_plus = term->dTau2(tau + dtau, delta);
        CoolPropDbl term_minus = term->dTau2(tau - dtau, delta);
        numerical = (term_plus - term_minus) / (2 * dtau);
        analytic = term->dTau3(tau, delta);
    };
    void dTau4(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl dtau) {
        CoolPropDbl term_plus = term->dTau3(tau + dtau, delta);
        CoolPropDbl term_minus = term->dTau3(tau - dtau, delta);
        numerical = (term_plus - term_minus) / (2 * dtau);
        analytic = term->dTau4(tau, delta);
    };
    void dDelta(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl ddelta) {
        CoolPropDbl term_plus = term->base(tau, delta + ddelta);
        CoolPropDbl term_minus = term->base(tau, delta - ddelta);
        numerical = (term_plus - term_minus) / (2 * ddelta);
        analytic = term->dDelta(tau, delta);
    };
    void dDelta2(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl ddelta) {
        CoolPropDbl term_plus = term->dDelta(tau, delta + ddelta);
        CoolPropDbl term_minus = term->dDelta(tau, delta - ddelta);
        numerical = (term_plus - term_minus) / (2 * ddelta);
        analytic = term->dDelta2(tau, delta);
    };
    void dDelta3(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl ddelta) {
        CoolPropDbl term_plus = term->dDelta2(tau, delta + ddelta);
        CoolPropDbl term_minus = term->dDelta2(tau, delta - ddelta);
        numerical = (term_plus - term_minus) / (2 * ddelta);
        analytic = term->dDelta3(tau, delta);
    };
    void dDelta4(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl ddelta) {
        CoolPropDbl term_plus = term->dDelta3(tau, delta + ddelta);
        CoolPropDbl term_minus = term->dDelta3(tau, delta - ddelta);
        numerical = (term_plus - term_minus) / (2 * ddelta);
        analytic = term->dDelta4(tau, delta);
    };
    void dDelta_dTau(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl ddelta) {
        CoolPropDbl term_plus = term->dTau(tau, delta + ddelta);
        CoolPropDbl term_minus = term->dTau(tau, delta - ddelta);
        numerical = (term_plus - term_minus) / (2 * ddelta);
        analytic = term->dDelta_dTau(tau, delta);
    };
    void dDelta_dTau2(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl ddelta) {
        CoolPropDbl term_plus = term->dTau2(tau, delta + ddelta);
        CoolPropDbl term_minus = term->dTau2(tau, delta - ddelta);
        numerical = (term_plus - term_minus) / (2 * ddelta);
        analytic = term->dDelta_dTau2(tau, delta);
    };
    void dDelta2_dTau(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl ddelta) {
        CoolPropDbl term_plus = term->dDelta_dTau(tau, delta + ddelta);
        CoolPropDbl term_minus = term->dDelta_dTau(tau, delta - ddelta);
        numerical = (term_plus - term_minus) / (2 * ddelta);
        analytic = term->dDelta2_dTau(tau, delta);
    };
    void dDelta3_dTau(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl ddelta) {
        CoolPropDbl term_plus = term->dDelta2_dTau(tau, delta + ddelta);
        CoolPropDbl term_minus = term->dDelta2_dTau(tau, delta - ddelta);
        numerical = (term_plus - term_minus) / (2 * ddelta);
        analytic = term->dDelta3_dTau(tau, delta);
    };
    void dDelta2_dTau2(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl ddelta) {
        CoolPropDbl term_plus = term->dDelta_dTau2(tau, delta + ddelta);
        CoolPropDbl term_minus = term->dDelta_dTau2(tau, delta - ddelta);
        numerical = (term_plus - term_minus) / (2 * ddelta);
        analytic = term->dDelta2_dTau2(tau, delta);
    };
    void dDelta_dTau3(const shared_ptr<CoolProp::BaseHelmholtzTerm>& term, CoolPropDbl tau, CoolPropDbl delta, CoolPropDbl ddelta) {
        CoolPropDbl term_plus = term->dTau3(tau, delta + ddelta);
        CoolPropDbl term_minus = term->dTau3(tau, delta - ddelta);
        numerical = (term_plus - term_minus) / (2 * ddelta);
        analytic = term->dDelta_dTau3(tau, delta);
    };
    double get_analytic_mcx(shared_ptr<CoolProp::BaseHelmholtzTerm> term, CoolPropDbl tau, CoolPropDbl delta, int ntau, int ndelta) {
        try {
            using fcn_t = std::function<mcx::MultiComplex<double>(const std::vector<mcx::MultiComplex<double>>&)>;
            fcn_t f = [&term](const std::vector<mcx::MultiComplex<double>>& x) { return term->one_mcx(x[0], x[1]); };
            return mcx::diff_mcxN(f, std::vector<double>{tau, delta}, std::vector<int>{ntau, ndelta});
        } catch (CoolProp::NotImplementedError e) {
            return _HUGE;
        }
    }
    double err(double v1, double v2) {
        if (std::abs(v2) > 1e-15) {
            return std::abs((v1 - v2) / v2);
        } else {
            return std::abs(v1 - v2);
        }
    }
};

std::string terms[] = {"Lead",         "LogTau",       "IGPower", "PlanckEinstein", "CP0Constant", "CP0PolyT", "Gaussian",
                       "Lemmon2005",   "Power",        "SAFT",    "NonAnalytic",    "Exponential", "GERG2008", "SRK",
                       "PengRobinson", "XiangDeiters", "GaoB",    "GERG2004Cosh",   "GERG2004Sinh"};
const std::vector<std::string> derivs = {"dTau",         "dTau2",        "dTau3", "dDelta",       "dDelta2",       "dDelta3",      "dDelta_dTau",
                                         "dDelta_dTau2", "dDelta2_dTau", "dTau4", "dDelta_dTau3", "dDelta2_dTau2", "dDelta3_dTau", "dDelta4"};
std::map<std::string, std::tuple<int, int>> counts = {
  {"dTau", {1, 0}},         {"dTau2", {2, 0}},        {"dTau3", {3, 0}},         {"dTau4", {4, 0}},        {"dDelta", {0, 1}},
  {"dDelta2", {0, 2}},      {"dDelta3", {0, 3}},      {"dDelta4", {0, 4}},       {"dDelta_dTau", {1, 1}},  {"dDelta_dTau2", {2, 1}},
  {"dDelta2_dTau", {1, 2}}, {"dDelta_dTau3", {3, 1}}, {"dDelta2_dTau2", {2, 2}}, {"dDelta3_dTau", {1, 3}},
};

TEST_CASE_METHOD(HelmholtzConsistencyFixture, "Helmholtz energy derivatives", "[helmholtz]") {
    shared_ptr<CoolProp::BaseHelmholtzTerm> term;
    std::size_t n = sizeof(terms) / sizeof(terms[0]);
    for (std::size_t i = 0; i < n; ++i) {
        term = get(terms[i]);
        for (const auto& deriv : derivs) {
            if (terms[i] == "SAFT"
                && (deriv == "dTau4" || deriv == "dDelta_dTau3" || deriv == "dDelta2_dTau2" || deriv == "dDelta3_dTau" || deriv == "dDelta4")) {
                continue;
            }
            double tau = 1.3, delta = 0.9;
            call(deriv, term, tau, delta, 1e-5);
            double alphar = term->base(tau, delta);

            // Do calculations with multicomplex, if the one_mcx function has been implemented
            auto [ntau, ndelta] = counts.at(deriv);
            double numerical_mcx = _HUGE;
            double alphar_mcx = _HUGE;
            try {
                numerical_mcx = get_analytic_mcx(term, tau, delta, ntau, ndelta);
                alphar_mcx = term->one_mcx(tau, delta).real();
            } catch (std::exception& /* e */) {  // NOLINT(bugprone-empty-catch)
                // one_mcx isn't implemented for every term; leave
                // numerical_mcx/alphar_mcx at _HUGE so the CAPTURE
                // below shows the gap rather than aborting the test.
                //std::cout << e.what() << std::endl;
            }
            CAPTURE(alphar_mcx);
            CAPTURE(numerical_mcx);

            CAPTURE(deriv);
            CAPTURE(alphar);
            double numerical_finitediff = numerical;
            CAPTURE(numerical_finitediff);
            CAPTURE(analytic);
            CAPTURE(terms[i]);
            double deriv_tolerance = 1e-9;
            if (terms[i] == "GERG2004Cosh" || terms[i] == "GERG2004Sinh" || terms[i] == "CP0PolyT") {
                deriv_tolerance = 1e-7;  // due to, I think, a loss in precision in the log function of multicomplex
            }
            double val_tolerance = 1e-14;
            if (terms[i] == "CP0PolyT") {
                val_tolerance = 1e-10;  // due to, I think, a loss in precision in the log function of multicomplex
            }
            if (terms[i] == "GaoB") {
                val_tolerance = 1e-12;  // due to, I think, a loss in precision in the log function of multicomplex
            }

            if (std::isfinite(numerical_mcx)) {
                CHECK(err(analytic, numerical_mcx) < deriv_tolerance);
                CHECK(err(alphar, alphar_mcx) < val_tolerance);
            } else {
                CHECK(err(analytic, numerical_finitediff) < deriv_tolerance);
            }
        }
    }
}

#endif
