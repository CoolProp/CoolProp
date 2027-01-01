// HelmholtzEOSMixtureBackend::fast_evaluate: batch evaluation on top of HelmholtzDensityBatch

#include "HelmholtzEOSMixtureBackend.h"
#include "CoolProp/DataStructures.h"
#include "CoolProp/Exceptions.h"

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <optional>

namespace CoolProp {

namespace {
/// What an output of HelmholtzEOSMixtureBackend::fast_evaluate needs
enum class BatchOutput : unsigned char
{
    unsupported,
    pressure_only,  ///< nothing beyond dalphar/ddelta
    lever_rule,     ///< second-order set; blended with Q inside the dome
    homogeneous     ///< second-order set; undefined (NaN) inside the dome
};
BatchOutput classify_batch_output(parameters key) {
    switch (key) {
        case iT:
        case iP:
        case iDmolar:
        case iDmass:
        case iQ:
            return BatchOutput::pressure_only;
        case iHmolar:
        case iHmass:
        case iSmolar:
        case iSmass:
        case iUmolar:
        case iUmass:
        case iGmolar:
        case iGmass:
        case iHelmholtzmolar:
        case iHelmholtzmass:
            return BatchOutput::lever_rule;
        case iCpmolar:
        case iCpmass:
        case iCvmolar:
        case iCvmass:
        case ispeed_sound:
            return BatchOutput::homogeneous;
        default:
            return BatchOutput::unsupported;
    }
}
/// The kernel takes logarithms, which need a normal number
bool is_positive_normal(double x) {
    return x >= std::numeric_limits<double>::min() && x <= std::numeric_limits<double>::max();
}
}  // namespace

/// One call of fast_evaluate().  Points are evaluated in blocks of up to `chunk`: runs of equal
/// temperature with the isotherm kernel, and shorter runs gathered into blocks where every point has
/// a temperature of its own.
// The work arrays have `chunk` entries and every index is below n <= chunk; checked access would stop
// these loops from vectorizing.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
struct HelmholtzEOSMixtureBackend::FastEvaluate
{
    static constexpr std::size_t chunk = 128;
    using Work = std::array<double, chunk>;

    /// The caller's arrays
    struct Call
    {
        input_pairs pair;
        const double *val1, *T;
        const parameters* outputs;
        std::size_t N_outputs;
        double* out;
        int* status;
    };

    // NOLINTBEGIN(cppcoreguidelines-avoid-const-or-ref-data-members): lives for one call, never copied
    HelmholtzEOSMixtureBackend& H;
    const Call c;
    const phases phase;
    const bool impose_homogeneous, second_order, from_pressure;
    HelmholtzDensityBatch* const batch;
    const double Tr, rhor, R, M, Tcrit, to_molar;
    const double NaN = std::numeric_limits<double>::quiet_NaN();
    // NOLINTEND(cppcoreguidelines-avoid-const-or-ref-data-members)

    // The current block: n good points, entry i being point k[i] of the call
    std::size_t n = 0;
    std::array<std::size_t, chunk> k{};
    bool one_T = true;  ///< every entry has the temperature T[0], which set_tau() was called for
    Work T{}, tau{}, delta{}, lndelta{}, Q{};
    Work a0{}, a0_lndelta{}, a0t{}, a0tt{};  ///< alpha0 = a0 + a0_lndelta*ln(delta) and its tau derivatives
    std::array<Work, 6> a{};                 ///< a00, a10, a20, a01, a11, a02

    /// Saturated liquid [0] and vapor [1] values of the lever-rule properties, for points in the dome
    struct
    {
        bool filled = false;
        bool valid = false;  ///< update() would accept both saturation states
        double p = 0;
        std::array<double, 2> h{}, s{}, u{}, helm{}, gibbs{};
    } ends;

    std::unique_ptr<HelmholtzEOSMixtureBackend> spare;  ///< where update() runs, so that the state of H is left alone

    FastEvaluate(HelmholtzEOSMixtureBackend& H, const Call& c, phases phase, bool impose_homogeneous, bool second_order, const SimpleState& reducing)
      : H(H),
        c(c),
        phase(phase),
        impose_homogeneous(impose_homogeneous),
        second_order(second_order),
        from_pressure(c.pair == PT_INPUTS),
        batch(H.density_batch.get()),
        Tr(reducing.T),
        rhor(reducing.rhomolar),
        R(H.calc_gas_constant()),
        M(H.calc_molar_mass()),
        Tcrit(H.is_pure_or_pseudopure ? static_cast<double>(H.T_critical()) : 0.0),  // mixtures have an imposed phase
        to_molar(c.pair == DmassT_INPUTS ? 1 / M : 1.0) {}

    void fail(std::size_t point, int status) const {
        c.status[point] = status;
        std::fill_n(c.out + point * c.N_outputs, c.N_outputs, NaN);
    }

    void run(std::size_t N) {
        const auto end_of_run = [&](std::size_t from) {
            std::size_t to = from + 1;
            while (to < N && c.T[to] == c.T[from])
                ++to;
            return to;
        };
        // From one full block of the kernel on, sharing the temperature is faster
        const std::size_t long_run = batch != nullptr ? batch->lanes() : 1;
        for (std::size_t k0 = 0; k0 < N;) {
            const std::size_t first = end_of_run(k0);
            std::size_t k1 = first;
            if (first - k0 < long_run) {
                while (k1 < N) {
                    const std::size_t next = end_of_run(k1);
                    if (next - k1 >= long_run) break;
                    k1 = next;
                }
            }
            if (k1 == first) {
                isotherm(k0, k1);
            } else {
                for (std::size_t c0 = k0; c0 < k1; c0 += chunk)
                    mixed(c0, std::min(k1, c0 + chunk));
            }
            k0 = k1;
        }
    }

    /// Saturation state for the phase check, by the same rule as T_phase_determination_pure_or_pseudopure
    int saturation(double Ti, std::optional<SuperancSatPoint>& sat) const {
        sat.reset();
        if (from_pressure || impose_homogeneous || !(Ti < Tcrit) || std::abs(Ti - Tcrit) < 10 * DBL_EPSILON) return fast_evaluate_ok;
        try {
            sat = H.superanc_saturation_at_T(Ti);
        } catch (const std::exception&) {
            // Between the numerical critical point of the superancillary and Tcrit; update() throws here too
            return fast_evaluate_out_of_range;
        }
        return sat ? fast_evaluate_ok : fast_evaluate_unsupported_input;
    }

    /// Ideal-gas part at the temperature of entry i
    void set_ideal(std::size_t i) {
        const HelmholtzDerivatives id = H.calc_all_alpha0_derivs_nocache(H.mole_fractions, tau[i], 1.0, Tr, rhor);
        // For mixtures alpha0 is a sum of x_i*(R_i/Rmix)*alpha0_i with the cached Rmix, which is stale if the
        // gas-constant configuration changed since the last update(); put it on the R used here.
        const double scale = H.is_pure_or_pseudopure ? 1.0 : static_cast<double>(H.gas_constant()) / R;
        a0[i] = scale * id.alphar;
        a0_lndelta[i] = scale * id.dalphar_ddelta;
        a0t[i] = scale * id.dalphar_dtau;
        a0tt[i] = scale * id.d2alphar_dtau2;
    }

    /// Residual derivatives of the first m entries of `delta`
    void residual(std::size_t m) {
        if (batch != nullptr) {
            const std::array<double*, 6> all = {a[0].data(), a[1].data(), a[2].data(), a[3].data(), a[4].data(), a[5].data()};
            const std::array<double*, 5> first = {a[0].data(), a[1].data(), nullptr, nullptr, nullptr};
            if (second_order) {
                if (one_T)
                    batch->second_order(delta.data(), m, all);
                else
                    batch->mixed_second_order(tau.data(), delta.data(), m, all);
                batch->log(delta.data(), m, lndelta.data());
            } else if (one_T) {
                batch->delta_derivatives(delta.data(), m, 1, first);
            } else {
                batch->mixed_delta_derivatives(tau.data(), delta.data(), m, 1, first);
            }
            return;
        }
        for (std::size_t i = 0; i < m; ++i) {
            const double t = tau[one_T ? 0 : i];
            const HelmholtzDerivatives d = H.is_pure_or_pseudopure ? H.components[0].EOS().alphar.all(t, delta[i])
                                                                   : H.residual_helmholtz->all(H, H.mole_fractions, t, delta[i], false);
            a[0][i] = d.alphar;
            a[1][i] = d.dalphar_ddelta;
            a[2][i] = d.d2alphar_ddelta2;
            a[3][i] = d.dalphar_dtau;
            a[4][i] = d.d2alphar_ddelta_dtau;
            a[5][i] = d.d2alphar_dtau2;
            lndelta[i] = std::log(delta[i]);
        }
    }

    // Molar properties of entry i, as the calc_*molar() functions
    [[nodiscard]] double h(std::size_t i) const {
        return R * T[i] * (1 + tau[i] * (a0t[i] + a[3][i]) + delta[i] * a[1][i]);
    }
    [[nodiscard]] double s(std::size_t i) const {
        return R * (tau[i] * (a0t[i] + a[3][i]) - (a0[i] + a0_lndelta[i] * lndelta[i]) - a[0][i]);
    }
    [[nodiscard]] double u(std::size_t i) const {
        return R * T[i] * tau[i] * (a0t[i] + a[3][i]);
    }
    [[nodiscard]] double helm(std::size_t i) const {
        return R * T[i] * (a0[i] + a0_lndelta[i] * lndelta[i] + a[0][i]);
    }
    [[nodiscard]] double gibbs(std::size_t i) const {
        return R * T[i] * (1 + a0[i] + a0_lndelta[i] * lndelta[i] + a[0][i] + delta[i] * a[1][i]);
    }
    [[nodiscard]] double cv_R(std::size_t i) const {
        return -tau[i] * tau[i] * (a[5][i] + a0tt[i]);
    }
    [[nodiscard]] double dpdrho_RT(std::size_t i) const {
        return 1 + 2 * delta[i] * a[1][i] + delta[i] * delta[i] * a[2][i];
    }
    [[nodiscard]] double dpdT_rhoR(std::size_t i) const {
        return 1 + delta[i] * a[1][i] - delta[i] * tau[i] * a[4][i];
    }
    [[nodiscard]] double cp_R(std::size_t i) const {
        return cv_R(i) + dpdT_rhoR(i) * dpdT_rhoR(i) / dpdrho_RT(i);
    }

    /// Points k0..k1-1, which have the same temperature
    void isotherm(std::size_t k0, std::size_t k1) {
        const double Ti = c.T[k0], taui = Tr / Ti;
        const auto fail_all = [&](int status) {
            for (std::size_t j = k0; j < k1; ++j)
                fail(j, status);
        };
        if (!is_positive_normal(Ti) || !is_positive_normal(taui)) return fail_all(fast_evaluate_out_of_range);
        std::optional<SuperancSatPoint> sat;
        const int status = saturation(Ti, sat);
        if (status != fast_evaluate_ok) return fail_all(status);

        one_T = true;
        const std::size_t width = std::min(chunk, std::max<std::size_t>(k1 - k0, 2));  // 2 for the ends of the dome
        std::fill_n(T.begin(), width, Ti);
        std::fill_n(tau.begin(), width, taui);
        if (batch != nullptr) batch->set_tau(taui, second_order);
        if (second_order) {
            set_ideal(0);
            for (Work* w : {&a0, &a0_lndelta, &a0t, &a0tt})
                std::fill_n(w->begin() + 1, width - 1, (*w)[0]);
        }
        ends.filled = false;

        for (std::size_t c0 = k0; c0 < k1; c0 += chunk) {
            const std::size_t c1 = std::min(k1, c0 + chunk);
            n = 0;
            for (std::size_t j = c0; j < c1; ++j) {
                if (!add(j)) continue;
                if (!sat) continue;
                const double rho = c.val1[j] * to_molar;  // not delta*rhor: one rounding would move a saturation density into the dome
                const double q = (1 / rho - 1 / sat->rhomolarL) / (1 / sat->rhomolarV - 1 / sat->rhomolarL);
                if (std::isnan(q)) {
                    --n;
                    fail(j, fast_evaluate_out_of_range);
                } else if (q > 0 && q < 1) {
                    if (!ends.filled) fill_ends(*sat);
                    if (ends.valid) {
                        Q[n - 1] = q;
                    } else {
                        --n;
                        fail(j, fast_evaluate_out_of_range);
                    }
                }
            }
            finish();
        }
    }

    /// Points k0..k1-1, at most `chunk` of them, of any temperatures
    void mixed(std::size_t k0, std::size_t k1) {
        std::array<std::size_t, chunk> dome;  // NOLINT(cppcoreguidelines-pro-type-member-init): filled up to ndome
        std::size_t ndome = 0;
        std::optional<SuperancSatPoint> sat;
        double Tsat = NaN;
        int status = fast_evaluate_ok;
        n = 0;
        for (std::size_t j = k0; j < k1; ++j) {
            const double Ti = c.T[j];
            if (!is_positive_normal(Ti) || !is_positive_normal(Tr / Ti)) {
                fail(j, fast_evaluate_out_of_range);
                continue;
            }
            if (Ti != Tsat) {
                status = saturation(Ti, sat);
                Tsat = Ti;
            }
            if (status != fast_evaluate_ok) {
                fail(j, status);
                continue;
            }
            if (!add(j)) continue;
            if (sat) {
                const double rho = c.val1[j] * to_molar;  // not delta*rhor: one rounding would move a saturation density into the dome
                const double q = (1 / rho - 1 / sat->rhomolarL) / (1 / sat->rhomolarV - 1 / sat->rhomolarL);
                if (!(q <= 0 || q >= 1)) {  // in the dome, or NaN: on its own below
                    --n;
                    dome[ndome++] = j;
                    continue;
                }
            }
            const std::size_t i = n - 1;
            T[i] = Ti;
            tau[i] = Tr / Ti;
            if (!second_order) continue;
            if (i > 0 && T[i - 1] == Ti) {
                for (Work* w : {&a0, &a0_lndelta, &a0t, &a0tt})
                    (*w)[i] = (*w)[i - 1];
            } else {
                set_ideal(i);
            }
        }
        one_T = false;
        finish();
        for (std::size_t j = 0; j < ndome; ++j)
            isotherm(dome[j], dome[j] + 1);
    }

    /// Append point j to the block if its first input is usable; for a pressure, delta is solved for later
    bool add(std::size_t j) {
        const double x = from_pressure ? c.val1[j] : c.val1[j] * to_molar / rhor;
        if (!is_positive_normal(x)) {
            fail(j, fast_evaluate_out_of_range);
            return false;
        }
        k[n] = j;
        delta[n] = x;
        Q[n] = -1;
        ++n;
        return true;
    }

    /// Saturation ends of the dome.  Uses entries 0 and 1 of the property arrays, but leaves `delta` as it is.
    void fill_ends(const SuperancSatPoint& sat) {
        // Far below the triple point the extrapolated superancillary can give densities that are
        // negative or where the EOS overflows; update() throws for such a saturation state.
        const double d0 = delta[0], d1 = delta[1];
        delta[0] = sat.rhomolarL / rhor;
        delta[1] = sat.rhomolarV / rhor;
        ends.p = sat.p;
        ends.valid = std::isfinite(ends.p);
        for (std::size_t i = 0; i < 2; ++i) {
            if (!is_positive_normal(delta[i])) {
                ends.valid = false;
                delta[i] = 1.5;
            }
        }
        residual(2);
        for (std::size_t i = 0; i < 2; ++i) {
            ends.valid = ends.valid && std::isfinite(a[1][i]);
            if (!second_order) continue;
            ends.h[i] = h(i);
            ends.s[i] = s(i);
            ends.u[i] = u(i);
            ends.helm[i] = helm(i);
            ends.gibbs[i] = gibbs(i);
            ends.valid = ends.valid && std::isfinite(ends.h[i]) && std::isfinite(ends.s[i]);
        }
        ends.filled = true;
        delta[0] = d0;
        delta[1] = d1;
    }

    /// Density (if the input was pressure), residual part and outputs of the block
    void finish() {
        if (from_pressure) solve_density();
        if (n == 0) return;
        if (!from_pressure || second_order) residual(n);
        for (std::size_t i = 0; i < n; ++i)
            c.status[k[i]] = fast_evaluate_ok;
        write();
        if (from_pressure && !second_order) return;
        for (std::size_t i = 0; i < n; ++i) {
            if (Q[i] < 0 && !std::isfinite(delta[i] * rhor * R * T[i] * (1 + delta[i] * a[1][i])))
                fail(k[i], fast_evaluate_out_of_range);  // the EOS overflowed: no pressure
        }
    }

    void write() {
        const bool dense = k[n - 1] - k[0] == n - 1;  // k increases, so then it is k[0] + i
        for (std::size_t o = 0; o < c.N_outputs; ++o) {
            const auto fill = [&](const auto& value) {
                if (dense) {
                    double* const first = c.out + k[0] * c.N_outputs + o;
                    for (std::size_t i = 0; i < n; ++i)
                        first[i * c.N_outputs] = value(i);
                } else {
                    for (std::size_t i = 0; i < n; ++i)
                        c.out[k[i] * c.N_outputs + o] = value(i);
                }
            };
            const auto lever = [&](const auto& single, const std::array<double, 2>& end, double scale) {
                fill([&](std::size_t i) { return scale * (Q[i] >= 0 ? Q[i] * end[1] + (1 - Q[i]) * end[0] : single(i)); });
            };
            const auto homogeneous = [&](const auto& single) { fill([&](std::size_t i) { return Q[i] >= 0 ? NaN : single(i); }); };
            switch (c.outputs[o]) {
                case iT:
                    fill([&](std::size_t i) { return T[i]; });
                    break;
                case iP:
                    if (from_pressure)
                        fill([&](std::size_t i) { return c.val1[k[i]]; });
                    else
                        fill([&](std::size_t i) { return Q[i] >= 0 ? ends.p : delta[i] * rhor * R * T[i] * (1 + delta[i] * a[1][i]); });
                    break;
                case iDmolar:
                    if (from_pressure)
                        fill([&](std::size_t i) { return delta[i] * rhor; });
                    else
                        fill([&](std::size_t i) { return c.val1[k[i]] * to_molar; });
                    break;
                case iDmass:
                    if (from_pressure)
                        fill([&](std::size_t i) { return delta[i] * rhor * M; });
                    else
                        fill([&](std::size_t i) { return c.pair == DmassT_INPUTS ? c.val1[k[i]] : c.val1[k[i]] * M; });
                    break;
                case iQ:
                    fill([&](std::size_t i) { return Q[i]; });
                    break;
                case iHmolar:
                    lever([&](std::size_t i) { return h(i); }, ends.h, 1);
                    break;
                case iHmass:
                    lever([&](std::size_t i) { return h(i); }, ends.h, 1 / M);
                    break;
                case iSmolar:
                    lever([&](std::size_t i) { return s(i); }, ends.s, 1);
                    break;
                case iSmass:
                    lever([&](std::size_t i) { return s(i); }, ends.s, 1 / M);
                    break;
                case iUmolar:
                    lever([&](std::size_t i) { return u(i); }, ends.u, 1);
                    break;
                case iUmass:
                    lever([&](std::size_t i) { return u(i); }, ends.u, 1 / M);
                    break;
                case iGmolar:
                    lever([&](std::size_t i) { return gibbs(i); }, ends.gibbs, 1);
                    break;
                case iGmass:
                    lever([&](std::size_t i) { return gibbs(i); }, ends.gibbs, 1 / M);
                    break;
                case iHelmholtzmolar:
                    lever([&](std::size_t i) { return helm(i); }, ends.helm, 1);
                    break;
                case iHelmholtzmass:
                    lever([&](std::size_t i) { return helm(i); }, ends.helm, 1 / M);
                    break;
                case iCvmolar:
                    homogeneous([&](std::size_t i) { return R * cv_R(i); });
                    break;
                case iCvmass:
                    homogeneous([&](std::size_t i) { return R / M * cv_R(i); });
                    break;
                case iCpmolar:
                    homogeneous([&](std::size_t i) { return R * cp_R(i); });
                    break;
                case iCpmass:
                    homogeneous([&](std::size_t i) { return R / M * cp_R(i); });
                    break;
                case ispeed_sound:
                    homogeneous([&](std::size_t i) { return std::sqrt(R * T[i] / M * (dpdrho_RT(i) + dpdT_rhoR(i) * dpdT_rhoR(i) / cv_R(i))); });
                    break;
                default:  // excluded by the check before the loop
                    fill([&](std::size_t) { return NaN; });
                    break;
            }
        }
    }

    // ------------------------------------------------------------------ density from pressure (pure fluids)

    /// Where to look for the density of a point
    enum class Kind : unsigned char
    {
        unknown,  ///< left to update()
        liquid,
        dense,  ///< a liquid above the critical pressure
        gas,
        supercritical
    };
    static bool is_liquid(Kind kind) {
        return kind == Kind::liquid || kind == Kind::dense;
    }

    [[nodiscard]] Kind imposed_kind() const {
        switch (phase) {
            case iphase_liquid:
                return Kind::liquid;
            case iphase_supercritical_liquid:
                return Kind::dense;
            case iphase_gas:
                return Kind::gas;
            default:
                return Kind::supercritical;
        }
    }

    /// update() rejects T below the melting line, and pressures where that is not defined
    [[nodiscard]] bool is_molten(double Ti, double p) const {
        try {
            return !(Ti < H.calc_melting_line(iT, iP, p) - 0.001);
        } catch (const std::exception&) {
            return false;
        }
    }

    /// The phase by the rules of T_phase_determination_pure_or_pseudopure and, at low temperature,
    /// p_phase_determination_pure_or_pseudopure; `delta` holds the pressures.  Kind::unknown where the tables do not decide.
    void detect(std::array<Kind, chunk>& kind) const {
        const PhaseTable& S = H.phase_table();
        Work lnp;  // NOLINT(cppcoreguidelines-pro-type-member-init): filled up to n
        if (batch != nullptr) {
            batch->log(delta.data(), n, lnp.data());
        } else {
            for (std::size_t i = 0; i < n; ++i)
                lnp[i] = std::log(delta[i]);
        }
        const bool check_melting = S.melting && !get_config_bool(DONT_CHECK_PROPERTY_LIMITS);
        for (std::size_t i = 0; i < n; ++i) {
            const double Ti = T[i], p = delta[i];
            kind[i] = Kind::unknown;
            const bool melting_checked = check_melting && p > S.melting_pmin;
            if (melting_checked) {
                const double x = (lnp[i] - S.melting_lnp0) * S.melting_per_unit;
                const bool clear = x >= 0 && x < PhaseTable::melting_bins && Ti > S.melting_T[static_cast<std::size_t>(x)];
                if (!clear && !is_molten(Ti, p)) continue;
            }
            if (Ti >= S.Tc) {
                if (Ti > S.Tc * (1 + 1e-12)) kind[i] = Kind::supercritical;
                continue;
            }
            // So far out equations can have other roots, or none, unless the melting line says that it is a liquid (water)
            if (Ti < (melting_checked ? 0.9 : 0.98) * S.Ttriple) continue;
            // update() changes its rules at the stored triple-point pressure, which can be off the saturation curve
            if (!S.superancillary && Ti < S.T_low && std::abs(p / S.p_triple - 1) < 0.01) continue;
            if (Ti < S.T_low && p > S.pmax_lo && p < S.pmax_hi) continue;
            if (p > S.pc) {
                kind[i] = Kind::dense;
                continue;
            }
            if (Ti <= S.T_least) {
                // Tsat(p) is above the triple point for this p
                if (S.superancillary && p > 1.001 * S.p_triple && lnp[i] > S.lnpL[PhaseTable::intervals] + 1e-3) kind[i] = Kind::liquid;
                continue;
            }
            const double x = std::sqrt(1 - Ti / S.Tc) * S.per_unit;
            if (!(x < PhaseTable::intervals)) continue;
            const auto j = static_cast<std::size_t>(x);
            const double w = x - static_cast<double>(j);
            // Without a superancillary update() compares T with an approximate Tsat(p) +- 0.1 K at low temperature
            const double band = S.error[j] + (!S.superancillary && Ti < S.T_low ? 0.1 : 0.0);
            if (lnp[i] > S.lnpL[j] + w * (S.lnpL[j + 1] - S.lnpL[j]) + band) {
                // At low temperature anything below the stored triple-point pressure is a gas to update(), even if
                // that pressure is not quite the one on the saturation curve
                if (Ti >= S.T_low || p > 1.001 * S.p_triple) kind[i] = Kind::liquid;
            } else if (lnp[i] < S.lnpV[j] + w * (S.lnpV[j + 1] - S.lnpV[j]) - band) {
                kind[i] = Kind::gas;
            }
        }
    }

    /// Seeds for the points where the phase belongs; `delta` holds the pressures.  limit[i] is the least (liquid)
    /// or greatest density accepted there.  The limit is NaN where the phase does not belong, or nothing is known.
    void seed(const std::array<Kind, chunk>& kind, Work& d, Work& limit, const Work& target) const {
        const double Tc = H.T_critical(), pc = H.p_critical(), inf = std::numeric_limits<double>::infinity();
        const SaturationTable& S = H.saturation_table();
        const auto interpolate = [&](const auto& rho, double Ti) {
            const double x = std::min(std::sqrt(std::max(0.0, 1 - Ti / Tc)) * S.per_unit, S.intervals - 1e-9);
            const auto j = static_cast<std::size_t>(x);
            return (rho[j] + (x - static_cast<double>(j)) * (rho[j + 1] - rho[j])) / rhor;
        };
        // How far past the (approximate) saturation density a root is still taken
        constexpr double margin = 0.05;
        if (!std::all_of(kind.begin(), kind.begin() + static_cast<std::ptrdiff_t>(n), is_liquid)) srk_gas(d, target, Tc, pc);
        for (std::size_t i = 0; i < n; ++i) {
            limit[i] = NaN;
            switch (kind[i]) {
                case Kind::liquid:
                case Kind::dense:
                    // A liquid above the critical pressure is never near saturation, and update() looks for one
                    // only from there up.
                    d[i] = T[i] < Tc ? interpolate(S.rhoL, T[i]) : NaN;
                    limit[i] = (kind[i] == Kind::dense ? 1.0 : 1 - margin) * d[i];
                    break;
                case Kind::gas:
                    limit[i] = T[i] >= Tc ? inf : (1 + margin) * interpolate(S.rhoV, T[i]);
                    break;
                case Kind::supercritical:
                    if (T[i] >= Tc) limit[i] = inf;
                    break;
                case Kind::unknown:
                    break;
            }
        }
    }

    /// Seeds from the largest root of the SRK cubic, for all points
    void srk_gas(Work& d, const Work& target, double Tc, double pc) const {
        // Largest root of the SRK cubic in Z by Newton from 1+B, which lies above it: monotone, no branches
        const double omega = H.acentric_factor(), m = 0.480 + omega * (1.574 - 0.176 * omega);
        for (std::size_t i = 0; i < n; ++i) {
            const double al = 1 + m * (1 - std::sqrt(T[i] / Tc)), t = Tc / T[i], pr = delta[i] / pc;
            const double A = 0.42748023354 * al * al * pr * t * t, B = 0.08664034997 * pr * t, c1 = A - B - B * B, c0 = A * B;
            double Z = 1 + B;
            for (int it = 0; it < 5; ++it)
                Z -= (((Z - 1) * Z + c1) * Z - c0) / ((3 * Z - 2) * Z + c1);
            d[i] = target[i] / Z;
        }
    }

    /// Replace the pressures in `delta` by reduced densities in the phase, dropping the points without one.
    /// Halley steps on all unconverged points together.  Left to update() are the points where the phase does not belong
    /// (equations of state have further roots inside the dome, and which one update() finds depends on its path) and
    /// those that do not reach a root with the slope and curvature of the phase, the test of solver_rho_Tp.
    void solve_density() {
        if (n == 0) return;
        std::array<Kind, chunk> kind;  // NOLINT(cppcoreguidelines-pro-type-member-init): filled up to n
        if (impose_homogeneous)
            std::fill_n(kind.begin(), n, imposed_kind());
        else
            detect(kind);
        const double Tc = H.T_critical(), pc = H.p_critical();
        Work root, d, y, t, limit;             // NOLINT(cppcoreguidelines-pro-type-member-init): filled up to n
        std::array<std::size_t, chunk> entry;  // NOLINT(cppcoreguidelines-pro-type-member-init): filled up to n
        for (std::size_t i = 0; i < n; ++i)
            y[i] = delta[i] / (R * T[i] * rhor);
        seed(kind, d, limit, y);
        std::size_t m = 0;  // points still iterating, packed at the front of d, y, t and entry
        const auto keep = [&](std::size_t from, double di, std::size_t e) {
            d[m] = di;
            y[m] = y[from];
            t[m] = t[from];
            entry[m++] = e;
        };
        for (std::size_t i = 0; i < n; ++i) {
            root[i] = NaN;
            t[i] = tau[i];
            // update() returns the critical density itself this close to the critical point
            const bool critical = std::abs(T[i] / Tc - 1) < 2e-10 && std::abs(delta[i] / pc - 1) < 2e-10;
            if (!critical && !std::isnan(limit[i]) && is_positive_normal(d[i]) && is_positive_normal(y[i])) keep(i, d[i], i);
        }
        constexpr int max_passes = 15;
        for (int pass = 0; m > 0 && pass < max_passes; ++pass) {
            const std::size_t active = m;
            density_derivatives(t, d, active);
            m = 0;
            for (std::size_t i = 0; i < active; ++i) {
                const bool liquid = is_liquid(kind[entry[i]]), gas = kind[entry[i]] == Kind::gas;
                const double di = d[i], a1 = a[1][i], a2 = a[2][i], a3 = a[3][i];
                // p/(R*T*rhor) less its target, and its derivatives in delta
                const double f = di * (1 + di * a1) - y[i], f1 = 1 + di * (2 * a1 + di * a2), f2 = 2 * a1 + di * (4 * a2 + di * a3);
                double step = 0;
                bool third_order = f1 > 0;
                if (third_order) {
                    const double den = f1 * f1 - 0.5 * f * f2, newton = -f / f1;
                    step = -f * f1 / den;
                    // Too far for that: a limited Newton step.  A Halley step much shorter than Newton's comes from a
                    // vanishing slope or a huge curvature, not from a root nearby.
                    if (!(den > 0) || !(std::abs(step) < 0.3 * di) || !(std::abs(newton) <= 2 * std::abs(step))) {
                        step = std::max(-0.3 * di, std::min(0.3 * di, newton));
                        third_order = false;
                    }
                } else {
                    step = (liquid ? 0.1 : -0.2) * di;  // inside the spinodal: toward the phase
                }
                if (third_order && std::abs(step) < 1e-6 * di) {  // what is left after the step is below rounding
                    const double r = di + step;
                    const bool side = liquid ? r >= limit[entry[i]] : r <= limit[entry[i]];
                    if (side && !(liquid && !(f2 > 0)) && !(gas && !(f2 < 0))) root[entry[i]] = r;
                } else if (std::isfinite(step)) {
                    keep(i, di + step, entry[i]);
                }
            }
        }
        std::size_t good = 0;
        for (std::size_t i = 0; i < n; ++i) {
            if (std::isnan(root[i])) root[i] = fallback(delta[i], T[i]) / rhor;
            if (!is_positive_normal(root[i])) {
                fail(k[i], fast_evaluate_out_of_range);
                continue;
            }
            k[good] = k[i];
            delta[good] = root[i];
            for (Work* w : {&T, &tau, &a0, &a0_lndelta, &a0t, &a0tt})
                (*w)[good] = (*w)[i];
            ++good;
        }
        n = good;
    }

    /// dalphar/ddelta to the third order, into a[1..3]
    void density_derivatives(const Work& t, const Work& d, std::size_t m) {
        if (batch != nullptr) {
            const std::array<double*, 5> to = {a[0].data(), a[1].data(), a[2].data(), a[3].data(), nullptr};
            if (one_T)
                batch->delta_derivatives(d.data(), m, 3, to);
            else
                batch->mixed_delta_derivatives(t.data(), d.data(), m, 3, to);
            return;
        }
        for (std::size_t i = 0; i < m; ++i) {
            const HelmholtzDerivatives r = H.components[0].EOS().alphar.all(t[i], d[i]);
            a[1][i] = r.dalphar_ddelta;
            a[2][i] = r.d2alphar_ddelta2;
            a[3][i] = r.d3alphar_ddelta3;
        }
    }

    /// Molar density from update(PT_INPUTS) on a copy, or NaN if it throws
    double fallback(double p, double Ti) {
        ++H.fast_evaluate_fallback_count;
        try {
            if (!spare) {
                spare.reset(H.get_copy(!impose_homogeneous));  // finding the phase can need the saturation states
                spare->set_mole_fractions(H.mole_fractions);
                if (impose_homogeneous)
                    spare->specify_phase(phase);
                else
                    spare->unspecify_phase();
            }
            spare->update(PT_INPUTS, p, Ti);
            return spare->rhomolar();
        } catch (const std::exception&) {
            return NaN;
        }
    }
};

const HelmholtzEOSMixtureBackend::SaturationTable& HelmholtzEOSMixtureBackend::saturation_table() {
    const double Tc = T_critical(), Tt = Ttriple(), rhoc = rhomolar_critical();
    // Seeds and a coarse check of the side, so a change of the EOS that leaves these three alone may keep the old table
    if (!saturation_densities || saturation_densities->Tc != Tc || saturation_densities->Ttriple != Tt || saturation_densities->rhoc != rhoc) {
        auto L = std::make_unique<SaturationTable>();
        L->Tc = Tc;
        L->Ttriple = Tt;
        L->rhoc = rhoc;
        // Uniform in sqrt(1-T/Tc), which takes most of the curvature out near the critical point
        const double xmax = std::sqrt(std::max(1e-6, 1 - Tt / Tc));
        L->per_unit = SaturationTable::intervals / xmax;
        const auto fill = [&](auto& rho, auto& ancillary) {
            try {
                for (std::size_t i = 0; i < rho.size(); ++i) {
                    const double x = static_cast<double>(i) / L->per_unit;
                    rho[i] = ancillary.evaluate(Tc * (1 - std::max(x * x, 1e-9)));
                }
            } catch (const std::exception&) {  // no ancillary: every point that needs it is left to update()
                rho.fill(std::numeric_limits<double>::quiet_NaN());
            }
        };
        fill(L->rhoL, components[0].ancillaries.rhoL);
        fill(L->rhoV, components[0].ancillaries.rhoV);
        saturation_densities = std::move(L);
    }
    return *saturation_densities;
}

const HelmholtzEOSMixtureBackend::PhaseTable& HelmholtzEOSMixtureBackend::phase_table() {
    const double Tc = T_critical(), pc = p_critical(), Tt = Ttriple();
    const bool super = get_config_bool(ENABLE_SUPERANCILLARIES) && is_pure() && get_superanc();
    const bool limits = !get_config_bool(DONT_CHECK_PROPERTY_LIMITS);
    if (phase_detection && phase_detection->Tc == Tc && phase_detection->pc == pc && phase_detection->Ttriple == Tt
        && phase_detection->superancillary == super && phase_detection->limits_checked == limits)
        return *phase_detection;
    constexpr double NaN = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
    auto S = std::make_unique<PhaseTable>();
    S->Tc = Tc;
    S->pc = pc;
    S->Ttriple = Tt;
    S->superancillary = super;
    S->limits_checked = limits;
    S->T_low = 0.9 * Tt + 0.1 * static_cast<double>(calc_Tmax_sat());
    S->T_least = std::max(Tt, static_cast<double>(Tmin()));
    S->p_triple = components[0].EOS().ptriple;
    const double pmax_sat = calc_pmax_sat();
    S->pmax_lo = 0.999 * std::min(pc, pmax_sat);
    S->pmax_hi = 1.001 * std::max(pc, pmax_sat);

    auto& anc = components[0].ancillaries;
    const auto lnp = [&](double x) -> std::array<double, 2> {  // liquid, vapor; NaN leaves the points there to update()
        const double T = Tc * (1 - x * x);
        try {
            if (super) {
                const double value = std::log(static_cast<double>(superanc_saturation_at_T(T)->p));
                return {value, value};
            }
            return {std::log(static_cast<double>(anc.pL.evaluate(T))), std::log(static_cast<double>(anc.pV.evaluate(T)))};
        } catch (const std::exception&) {
            return {NaN, NaN};
        }
    };
    constexpr int N = PhaseTable::intervals;
    // Uniform in sqrt(1-T/Tc), as the saturation densities
    S->per_unit = N / std::sqrt(std::max(1e-6, 1 - Tt / Tc));
    for (int i = 0; i <= N; ++i) {
        const std::array<double, 2> at = lnp(i / S->per_unit);
        S->lnpL[i] = at[0];
        S->lnpV[i] = at[1];
    }
    // update() itself uses 2 % without a superancillary, and rejects 1e-6 with one
    const double least = super ? 2e-6 : 0.021;
    for (int i = 0; i < N; ++i) {
        // Largest about in the middle for so smooth a function: three times that to be safe
        const std::array<double, 2> mid = lnp((i + 0.5) / S->per_unit);
        const double eL = std::abs(mid[0] - 0.5 * (S->lnpL[i] + S->lnpL[i + 1])), eV = std::abs(mid[1] - 0.5 * (S->lnpV[i] + S->lnpV[i + 1]));
        S->error[i] = least + 3 * (eL + eV);  // NaN if either is, and then no comparison with it holds
    }

    S->melting = has_melting_line();
    if (S->melting) {
        constexpr int M = PhaseTable::melting_bins;
        S->melting_pmin = calc_melting_line(iP_min, -1, -1);
        const double p0 = std::max(S->melting_pmin, 1.0), p1 = calc_melting_line(iP_max, -1, -1);
        S->melting_T.fill(inf);
        if (p1 > p0) {
            S->melting_lnp0 = std::log(p0);
            S->melting_per_unit = M / (std::log(p1) - S->melting_lnp0);
            const auto parts = anc.melting_line.get_parts_pranges();
            for (int i = 0; i < M; ++i) {
                const double lo = std::exp(S->melting_lnp0 + i / S->melting_per_unit), hi = std::exp(S->melting_lnp0 + (i + 1) / S->melting_per_unit);
                // The line is not defined everywhere near the ends of its parts
                const bool end = std::any_of(parts.begin(), parts.end(), [&](const auto& part) {
                    const double slack = 1e-6;
                    return (part.first >= lo * (1 - slack) && part.first <= hi * (1 + slack))
                           || (part.second >= lo * (1 - slack) && part.second <= hi * (1 + slack));
                });
                if (end) continue;
                try {
                    double Tm = 0;
                    for (const double p : {lo, std::sqrt(lo * hi), hi})
                        Tm = std::max(Tm, static_cast<double>(calc_melting_line(iT, iP, p)));
                    S->melting_T[i] = std::isfinite(Tm) && Tm > 0 ? 1.002 * Tm : inf;
                } catch (const std::exception&) {
                    continue;  // stays infinite: checked point by point
                }
            }
        }
    }
    phase_detection = std::move(S);
    return *phase_detection;
}

void HelmholtzEOSMixtureBackend::fast_evaluate(CoolProp::input_pairs input_pair, const double* val1, const double* val2, std::size_t N_inputs,
                                               const CoolProp::parameters* outputs, std::size_t N_outputs, double* out_buffer,
                                               std::size_t out_buffer_size, int* status_flags, std::size_t status_flags_size,
                                               CoolProp::phases imposed_phase) {
    if (N_outputs != 0 && N_inputs > std::numeric_limits<std::size_t>::max() / N_outputs) {
        throw ValueError(format("fast_evaluate: N_inputs * N_outputs would overflow size_t (N_inputs=%zu, N_outputs=%zu)", N_inputs, N_outputs));
    }
    const std::size_t required_out = N_inputs * N_outputs;
    if (out_buffer_size < required_out) {
        throw ValueError(format("fast_evaluate: out_buffer_size=%zu < required %zu (N_inputs * N_outputs)", out_buffer_size, required_out));
    }
    if (status_flags_size < N_inputs) {
        throw ValueError(format("fast_evaluate: status_flags_size=%zu < required %zu (N_inputs)", status_flags_size, N_inputs));
    }
    if (N_inputs == 0) return;
    if (val1 == nullptr || val2 == nullptr || outputs == nullptr || out_buffer == nullptr || status_flags == nullptr) {
        throw ValueError("fast_evaluate: null pointer argument");
    }
    if (input_pair != DmolarT_INPUTS && input_pair != DmassT_INPUTS && input_pair != PT_INPUTS) {
        throw ValueError(format("fast_evaluate (HEOS): input_pair %s not supported (use DmolarT_INPUTS, DmassT_INPUTS or PT_INPUTS)",
                                get_input_pair_short_desc(input_pair).c_str()));
    }
    bool second_order = false;
    for (std::size_t o = 0; o < N_outputs; ++o) {
        const BatchOutput kind = classify_batch_output(outputs[o]);
        if (kind == BatchOutput::unsupported) {
            throw ValueError(format("fast_evaluate (HEOS): output[%zu]=%s not supported", o, get_parameter_information(outputs[o], "short").c_str()));
        }
        second_order = second_order || kind != BatchOutput::pressure_only;
    }

    const phases phase = (imposed_phase != iphase_not_imposed) ? imposed_phase : imposed_phase_index;
    const bool impose_homogeneous = phase != iphase_not_imposed && phase != iphase_twophase && phase != iphase_unknown;
    if (input_pair == PT_INPUTS) {
        if (!is_pure_or_pseudopure) throw ValueError("fast_evaluate (HEOS): PT_INPUTS is not supported for mixtures");
        if (phase == iphase_twophase || phase == iphase_critical_point) {
            throw ValueError("fast_evaluate (HEOS): the phase imposed for PT_INPUTS must be homogeneous");
        }
    }
    if (!is_pure_or_pseudopure) {
        if (mole_fractions.size() != components.size()) throw ValueError("fast_evaluate (HEOS): mole fractions must be set");
        if (!impose_homogeneous) {
            throw ValueError("fast_evaluate (HEOS): a homogeneous phase must be imposed for mixtures, whose stability is not checked");
        }
    }

    // The residual Helmholtz energy as a weighted sum of term sets, at the current composition
    density_batch_parts.clear();
    bool batchable = true;
    if (is_pure_or_pseudopure) {
        batchable = HelmholtzDensityBatch::add_part(components[0].EOS().alphar, 1.0, density_batch_parts);
    } else {
        const ExcessTerm& excess = residual_helmholtz->Excess;
        for (std::size_t i = 0; i < components.size() && batchable; ++i) {
            batchable = HelmholtzDensityBatch::add_part(components[i].EOS().alphar, mole_fractions[i], density_batch_parts);
            for (std::size_t j = i + 1; j < excess.N; ++j) {
                if (excess.F[i][j] == 0) continue;
                density_batch_parts.push_back(
                  {&excess.DepartureFunctionMatrix[i][j]->phi, nullptr, nullptr, mole_fractions[i] * mole_fractions[j] * excess.F[i][j]});
            }
        }
    }
    if (density_batch && !(batchable && density_batch->matches(density_batch_parts))) density_batch.reset();
    if (!density_batch && batchable && HelmholtzDensityBatch::supported(density_batch_parts)) {
        density_batch = std::make_unique<HelmholtzDensityBatch>(density_batch_parts);
        ++density_batch_builds;
    }
    if (density_batch) density_batch->set_weights(density_batch_parts);
    density_batch_parts.clear();  // do not keep the pointers

    FastEvaluate work(*this, {input_pair, val1, val2, outputs, N_outputs, out_buffer, status_flags}, phase, impose_homogeneous, second_order,
                      calc_reducing_state_nocache(mole_fractions));
    work.run(N_inputs);
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

}  // namespace CoolProp
