// Prototype: densities of a pure fluid for many (p, T) at once, in one imposed homogeneous phase.
// On top of HelmholtzDensityBatch; not part of the library.
#ifndef DENSITY_BATCH_PT_BATCH_PROTOTYPE_H
#define DENSITY_BATCH_PT_BATCH_PROTOTYPE_H

#include "Backends/Helmholtz/HelmholtzEOSMixtureBackend.h"
#include "CoolProp/fluids/HelmholtzDensityBatch.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

/// Halley or Householder iteration on all unconverged states together, at each state's own temperature.  States that do
/// not reach a root with the slope and curvature of the imposed phase are solved by update(PT_INPUTS).
class PTBatch
{
   public:
    std::size_t evaluations = 0;  ///< states evaluated by the kernel, over all calls
    std::size_t fallbacks = 0;    ///< states left to update(), over all calls
    int order = 3;                ///< 3: Halley (up to d2p/drho2); 4: Householder (up to d3p/drho3)

    PTBatch(CoolProp::HelmholtzEOSMixtureBackend& H, CoolProp::HelmholtzDensityBatch::ISA isa)
      : H(H),
        batch(H.get_components().at(0).EOS().alphar, isa),
        Tr(H.T_reducing()),
        rhor(H.rhomolar_reducing()),
        R(H.gas_constant()),
        Tc(H.T_critical()),
        pc(H.p_critical()),
        omega(H.acentric_factor()) {
        // Saturated-liquid density against s = sqrt(1 - T/Tc), the seed for liquids
        const double Tmin = H.Ttriple();
        smax = std::sqrt(std::max(0.0, 1 - Tmin / Tc));
        for (int i = 0; i <= NTAB; ++i) {
            const double s = smax * i / NTAB, T = std::min(Tc * (1 - s * s), Tc * (1 - 1e-9));
            rhoL[i] = H.get_components().at(0).ancillaries.rhoL.evaluate(T) / rhor;
        }
    }

    /// rho[i] for p[i], T[i]; NaN where there is no answer.  one_T: every T is T[0], and the isotherm kernel is used.
    void solve(CoolProp::phases phase, const double* p, const double* T, std::size_t N, double* rho, bool one_T = false) {
        if (N == 0) return;
        const bool liquid = phase == CoolProp::iphase_liquid || phase == CoolProp::iphase_supercritical_liquid;
        const bool gas = phase == CoolProp::iphase_gas;
        for (auto* v : {&tau, &delta, &target})
            v->resize(N);
        for (auto& v : a)
            v.resize(N);
        idx.resize(N);
        retry.clear();
        // Seeds, in reduced density; target is p/(R*T*rhor)
        for (std::size_t i = 0; i < N; ++i) {
            tau[i] = Tr / T[i];
            target[i] = p[i] / (R * T[i] * rhor);
            idx[i] = i;
        }
        if (liquid) {
            for (std::size_t i = 0; i < N; ++i) {
                const double x = std::sqrt(std::max(0.0, 1 - T[i] / Tc)) / smax * NTAB;
                const double k = std::min(std::floor(x), NTAB - 1.0);  // NaN ends up here as NaN, caught below
                const int j = (k >= 0) ? static_cast<int>(k) : 0;
                delta[i] = rhoL[j] + (x - j) * (rhoL[j + 1] - rhoL[j]);
            }
        } else {
            // Largest root of the SRK cubic in Z by Newton from 1+B, which lies above it: monotone, no branches
            const double m = 0.480 + omega * (1.574 - 0.176 * omega);
            for (std::size_t i = 0; i < N; ++i) {
                const double al = 1 + m * (1 - std::sqrt(T[i] / Tc)), t = Tc / T[i], pr = p[i] / pc;
                const double A = 0.42748023354 * al * al * pr * t * t, B = 0.08664034997 * pr * t, c1 = A - B - B * B, c0 = A * B;
                double Z = 1 + B;
                for (int k = 0; k < 5; ++k)
                    Z -= (((Z - 1) * Z + c1) * Z - c0) / ((3 * Z - 2) * Z + c1);
                delta[i] = target[i] / Z;
            }
        }
        std::size_t n = 0;  // states still iterating, always packed at the front
        for (std::size_t i = 0; i < N; ++i) {
            rho[i] = std::numeric_limits<double>::quiet_NaN();
            if (!(p[i] > 0) || !(T[i] > 0) || !std::isfinite(p[i]) || !std::isfinite(T[i])) continue;  // no answer at all
            if (!(delta[i] > 1e-300) || !std::isfinite(delta[i])) {
                retry.push_back(i);
                continue;
            }
            move(i, n++);
        }
        if (one_T && n > 0) batch.set_tau(tau[0], false);
        for (int pass = 0; n > 0 && pass < MAXPASS; ++pass) {
            const std::array<double*, 5> out = {a[0].data(), a[1].data(), a[2].data(), a[3].data(), a[4].data()};
            if (one_T)
                batch.delta_derivatives(delta.data(), n, order, out);
            else
                batch.mixed_delta_derivatives(tau.data(), delta.data(), n, order, out);
            evaluations += n;
            std::size_t keep = 0;
            for (std::size_t i = 0; i < n; ++i) {
                const double d = delta[i], a1 = a[1][i], a2 = a[2][i], a3 = a[3][i];
                // y = p/(R*T*rhor) and its derivatives in delta
                const double f = d * (1 + d * a1) - target[i], f1 = 1 + d * (2 * a1 + d * a2), f2 = 2 * a1 + d * (4 * a2 + d * a3);
                double step = 0;
                bool trusted = f1 > 0;
                if (trusted) {
                    double num = f * f1, den = f1 * f1 - 0.5 * f * f2;
                    if (order == 4) {
                        const double f3 = 6 * a2 + d * (6 * a3 + d * a[4][i]);
                        num = f * den;
                        den = f1 * (f1 * f1 - f * f2) + f * f * f3 / 6;
                    }
                    step = -num / den;
                    // Too far for the high-order step to mean anything: a limited Newton step
                    if (!(den > 0) || !(std::abs(step) < 0.3 * d)) {
                        step = std::max(-0.3 * d, std::min(0.3 * d, -f / f1));
                        trusted = false;
                    }
                } else {
                    step = (liquid ? 0.1 : -0.2) * d;  // inside the spinodal: move to the imposed phase's side
                }
                if (trusted && std::abs(step) < 1e-6 * d) {  // the error after a third-order step is far below rounding
                    if ((liquid && !(f2 > 0)) || (gas && !(f2 < 0)))
                        retry.push_back(idx[i]);  // the curvature of the other phase, as solver_rho_Tp checks it
                    else
                        rho[idx[i]] = (d + step) * rhor;
                    continue;
                }
                if (!std::isfinite(step)) {
                    retry.push_back(idx[i]);
                    continue;
                }
                delta[i] = d + step;
                move(i, keep++);
            }
            n = keep;
        }
        for (std::size_t i = 0; i < n; ++i)
            retry.push_back(idx[i]);
        if (retry.empty()) return;
        fallbacks += retry.size();
        H.specify_phase(phase);
        for (const std::size_t i : retry) {
            try {
                H.update(CoolProp::PT_INPUTS, p[i], T[i]);
                rho[i] = H.rhomolar();
            } catch (const std::exception&) {
                rho[i] = std::numeric_limits<double>::quiet_NaN();
            }
        }
    }

   private:
    static constexpr int NTAB = 256, MAXPASS = 15;
    CoolProp::HelmholtzEOSMixtureBackend& H;
    CoolProp::HelmholtzDensityBatch batch;
    double Tr, rhor, R, Tc, pc, omega, smax = 0;
    std::array<double, NTAB + 1> rhoL{};
    std::vector<double> tau, delta, target;
    std::array<std::vector<double>, 5> a;
    std::vector<std::size_t> idx, retry;

    void move(std::size_t from, std::size_t to) {
        tau[to] = tau[from];
        delta[to] = delta[from];
        target[to] = target[from];
        idx[to] = idx[from];
    }
};

#endif
