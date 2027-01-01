#include "CoolProp/fluids/HelmholtzDensityBatch.h"
#include "CoolProp/Exceptions.h"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>

// Indexes run over tables sized together by the constructor, next to or inside hot loops; the macros
// parametrize a header that is included once per instruction set, which constants cannot do.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-macro-usage)
namespace CoolProp {

namespace {
/// Upper bound on distinct powers of delta (stack table in the kernel)
constexpr std::size_t HelmholtzDensityBatch_max_columns = 64;
/// Integer powers up to this are tabulated by multiplication; above it (or negative) by exp/log
constexpr double max_tabulated_int_power = 40;
}  // namespace

// ---------------------------------------------------------------------------------------------
// One copy of the kernel per instruction set.  The pragmas (rather than per-function attributes)
// make the vector typedefs and every template instantiation belong to that instruction set.
// ---------------------------------------------------------------------------------------------
// Not on 32-bit x86: x87 excess precision would break the rounding tricks in vexp/vlog.
#if defined(__GNUC__) && !defined(__i386__)
#    define BATCH_HAVE_KERNEL 1
#    if defined(__aarch64__)
#        define BATCH_BASE_U 4  // 32 vector registers, 4 FMA pipes
#    else
#        define BATCH_BASE_U 2
#    endif
namespace batch_baseline {
namespace {
#    define BATCH_W 2
#    define BATCH_U BATCH_BASE_U
#    include "HelmholtzDensityBatchKernel.h"
#    undef BATCH_W
#    undef BATCH_U
}  // namespace
}  // namespace batch_baseline

// GCC for Windows does not align the stack to 32 or 64 bytes (GCC bug 54412), which the wider vectors
// need, so MinGW and Cygwin get the baseline kernel only.
#    if defined(__x86_64__) && (!(defined(_WIN32) || defined(__CYGWIN__)) || defined(__clang__))
#        define BATCH_X86 1
#        if defined(__clang__)
#            pragma clang attribute push(__attribute__((target("avx2,fma"))), apply_to = function)
#        else
#            pragma GCC push_options
#            pragma GCC target("avx2,fma")
#        endif
namespace batch_avx2 {
namespace {
#        define BATCH_W 4
#        define BATCH_U 2
#        include "HelmholtzDensityBatchKernel.h"
#        undef BATCH_W
#        undef BATCH_U
}  // namespace
}  // namespace batch_avx2
#        if defined(__clang__)
#            pragma clang attribute pop
#            pragma clang attribute push(__attribute__((target("avx512f,avx512dq,avx2,fma"))), apply_to = function)
#        else
#            pragma GCC pop_options
#            pragma GCC push_options
#            pragma GCC target("avx512f,avx512dq,avx2,fma")
#        endif
namespace batch_avx512 {
namespace {
#        define BATCH_W 8
#        define BATCH_U 2
#        include "HelmholtzDensityBatchKernel.h"
#        undef BATCH_W
#        undef BATCH_U
}  // namespace
}  // namespace batch_avx512
#        if defined(__clang__)
#            pragma clang attribute pop
#        else
#            pragma GCC pop_options
#        endif
#    endif
#endif

bool HelmholtzDensityBatch::isa_available(ISA isa) {
#if defined(BATCH_X86)
    switch (isa) {
        case ISA::baseline:
            return true;
        case ISA::avx2:
            return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
        case ISA::avx512:
            // The kernel is compiled for all four, and a hypervisor can mask them separately
            return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq") && __builtin_cpu_supports("avx2")
                   && __builtin_cpu_supports("fma");
    }
    return false;
#elif defined(BATCH_HAVE_KERNEL)
    return isa == ISA::baseline;
#else
    (void)isa;
    return false;
#endif
}

HelmholtzDensityBatch::ISA HelmholtzDensityBatch::best_isa() {
    for (const ISA isa : {ISA::avx512, ISA::avx2}) {
        if (isa_available(isa)) return isa;
    }
    return ISA::baseline;
}

HelmholtzDensityBatch::HelmholtzDensityBatch(const ResidualHelmholtzContainer& alphar) : HelmholtzDensityBatch(alphar, best_isa()) {}
HelmholtzDensityBatch::HelmholtzDensityBatch(const std::vector<Part>& parts) : HelmholtzDensityBatch(parts, best_isa()) {}

namespace {
std::array<bool, 6> u_flags(const ResidualHelmholtzGeneralizedExponential& G) {
    return {G.delta_li_in_u, G.tau_mi_in_u, G.eta1_in_u, G.eta2_in_u, G.beta1_in_u, G.beta2_in_u};
}
/// Bitwise, so that a NaN coefficient equals itself
bool same_bits(const std::vector<double>& x, const std::vector<double>& y) {
    return x.size() == y.size() && (x.empty() || std::memcmp(x.data(), y.data(), x.size() * sizeof(double)) == 0);
}
bool same_terms(const ResidualHelmholtzGaoB& x, const ResidualHelmholtzGaoB& y) {
    if (x.enabled != y.enabled) return false;
    return !x.enabled
           || (same_bits(x.n, y.n) && same_bits(x.t, y.t) && same_bits(x.d, y.d) && same_bits(x.eta, y.eta) && same_bits(x.beta, y.beta)
               && same_bits(x.gamma, y.gamma) && same_bits(x.epsilon, y.epsilon) && same_bits(x.b, y.b));
}
}  // namespace

bool HelmholtzDensityBatch::add_part(const ResidualHelmholtzContainer& alphar, double weight, std::vector<Part>& parts) {
    if (!alphar.SAFT.disabled || alphar.cubic.enabled || alphar.XiangDeiters.enabled) return false;
    parts.push_back({&alphar.GenExp, &alphar.NonAnalytic, &alphar.GaoB, weight});
    return true;
}

namespace {
/// The one part of a pure fluid, or nothing if the EOS has terms the batch does not know
std::vector<HelmholtzDensityBatch::Part> parts_of(const ResidualHelmholtzContainer& alphar) {
    std::vector<HelmholtzDensityBatch::Part> parts;
    HelmholtzDensityBatch::add_part(alphar, 1.0, parts);
    return parts;
}
}  // namespace

HelmholtzDensityBatch::HelmholtzDensityBatch(const ResidualHelmholtzContainer& alphar, ISA isa) : HelmholtzDensityBatch(parts_of(alphar), isa) {}

bool HelmholtzDensityBatch::supported(const ResidualHelmholtzContainer& alphar) {
    return supported(parts_of(alphar));
}
bool HelmholtzDensityBatch::supported(const std::vector<Part>& parts) {
    if (parts.empty() || !isa_available(ISA::baseline)) return false;
    // Bound on the table size: 0..40 by multiplication, plus every other distinct d and l
    std::vector<double> reals;
    for (const Part& part : parts) {
        for (const auto& el : part.genexp->elements) {
            if (!std::isfinite(el.d)) return false;
            for (const double x : {static_cast<double>(el.d), static_cast<double>(el.l_double)}) {
                if (std::isfinite(x)) column_of(x, reals);
            }
        }
        if (part.gaob != nullptr && part.gaob->enabled) {
            const ResidualHelmholtzGaoB& B = *part.gaob;  // its coefficients are public: check what only its constructor did
            for (const auto* v : {&B.t, &B.d, &B.eta, &B.beta, &B.gamma, &B.epsilon, &B.b}) {
                if (v->size() != B.n.size()) throw ValueError("HelmholtzDensityBatch: GaoB coefficients differ in length");
            }
            for (const double d : part.gaob->d) {
                if (!std::isfinite(d)) return false;
                column_of(d, reals);
            }
        }
    }
    return static_cast<std::size_t>(max_tabulated_int_power) + 1 + reals.size() <= HelmholtzDensityBatch_max_columns;
}

bool HelmholtzDensityBatch::matches(const ResidualHelmholtzContainer& alphar) const {
    return matches(parts_of(alphar));
}
bool HelmholtzDensityBatch::matches(const std::vector<Part>& parts) const {
    if (parts.size() != sources.size()) return false;
    for (std::size_t i = 0; i < parts.size(); ++i) {
        if (!matches(parts[i], sources[i])) return false;
    }
    return true;
}
bool HelmholtzDensityBatch::matches(const Part& part, const Source& source) {
    using E = ResidualHelmholtzGeneralizedExponentialElement;
    static const std::vector<ResidualHelmholtzNonAnalyticElement> no_na;
    static const ResidualHelmholtzGaoB no_gaob;
    const auto& el = part.genexp->elements;
    const auto& na = part.nonanalytic != nullptr ? part.nonanalytic->elements : no_na;
    if (el.size() != source.elements.size() || na.size() != source.na.size() || u_flags(*part.genexp) != source.flags) return false;
    if (!same_terms(part.gaob != nullptr ? *part.gaob : no_gaob, source.gaob)) return false;
    // Bitwise, so that a NaN coefficient equals itself.  The leading doubles have no padding between them.
    static_assert(offsetof(E, l_int) == 15 * sizeof(CoolPropDbl), "ResidualHelmholtzGeneralizedExponentialElement must start with 15 coefficients");
    static_assert(sizeof(ResidualHelmholtzNonAnalyticElement) == 8 * sizeof(CoolPropDbl),
                  "ResidualHelmholtzNonAnalyticElement must be 8 coefficients");
    for (std::size_t i = 0; i < el.size(); ++i) {
        if (std::memcmp(&el[i], &source.elements[i], offsetof(E, l_int)) != 0 || el[i].l_int != source.elements[i].l_int
            || el[i].l_is_int != source.elements[i].l_is_int) {
            return false;
        }
    }
    return na.empty() || std::memcmp(na.data(), source.na.data(), na.size() * sizeof(na[0])) == 0;
}

void HelmholtzDensityBatch::set_weights(const std::vector<Part>& parts) {
    if (parts.size() != weights.size()) throw ValueError("HelmholtzDensityBatch: wrong number of weights");
    for (std::size_t i = 0; i < parts.size(); ++i) {
        weights[i] = parts[i].weight;
    }
    for (std::size_t i = 0; i < na_terms.size(); ++i) {
        na_terms[i].n = na_sources[i].n * weights[na_sources[i].part];
    }
    for (TauUse& u : tau_uses) {
        u.wn = weights[tau_terms[u.term].part] * tau_terms[u.term].n;
    }
    tau_set = second_order_set = false;  // the collapsed coefficients hold the old weights
}

std::size_t HelmholtzDensityBatch::column_of(double exponent, std::vector<double>& reals) {
    if (exponent >= 0 && exponent <= max_tabulated_int_power && exponent == std::floor(exponent)) {
        return static_cast<std::size_t>(exponent);
    }
    // Real powers sit after the integer ones; the offset is added once max_int_power is known
    const auto it = std::find(reals.begin(), reals.end(), exponent);
    const auto k = static_cast<std::size_t>(it - reals.begin());
    if (it == reals.end()) reals.push_back(exponent);
    return static_cast<std::size_t>(max_tabulated_int_power) + 1 + k;
}

HelmholtzDensityBatch::HelmholtzDensityBatch(const std::vector<Part>& parts, ISA isa) : isa(isa) {
    if (!isa_available(isa)) {
        throw NotImplementedError("HelmholtzDensityBatch: instruction set not available on this CPU or in this build");
    }
    if (!supported(parts)) {
        throw NotImplementedError("HelmholtzDensityBatch: this EOS has terms the batch does not support");
    }
    for (const Part& part : parts) {
        Source src;
        src.elements = part.genexp->elements;
        src.flags = u_flags(*part.genexp);
        if (part.nonanalytic != nullptr) src.na = part.nonanalytic->elements;
        if (part.gaob != nullptr) src.gaob = *part.gaob;
        sources.push_back(std::move(src));
        weights.push_back(part.weight);
    }

    struct Slot
    {
        double d;
        std::size_t id;
    };
    std::vector<std::vector<Slot>> slots;  // per group
    std::size_t nslot = 0;
    // File a term under the group and slot of its delta part; T.slot is set here
    const auto add_term = [&](const Group& part, double d, TauTerm T) {
        std::size_t ig = 0;
        for (; ig < groups.size(); ++ig) {
            const Group& g = groups[ig];
            // Exact comparison on purpose: only identical delta parts may be merged
            if (g.c == part.c && g.l == part.l && g.eta1 == part.eta1 && g.eps1 == part.eps1 && g.eta2 == part.eta2 && g.eps2 == part.eps2) break;
        }
        if (ig == groups.size()) {
            groups.push_back(part);
            groups.back().has_exp = part.c != 0 || part.eta1 != 0 || part.eta2 != 0;
            slots.emplace_back();
        }
        auto& sl = slots[ig];
        auto it = std::find_if(sl.begin(), sl.end(), [&](const Slot& s) { return s.d == d; });
        if (it == sl.end()) {
            sl.push_back({d, nslot++});
            it = sl.end() - 1;
        }
        T.slot = it->id;
        tau_terms.push_back(T);
    };
    const auto add_genexp = [&](const ResidualHelmholtzGeneralizedExponential& G, std::size_t ipart) {
        for (const auto& el : G.elements) {
            // Same gates as ResidualHelmholtzGeneralizedExponential::all(); absent parts are normalized to
            // zero so that they compare equal.
            const auto part = [](bool flag, double coeff, double partner) {
                const bool present = flag && std::isfinite(coeff) && coeff != 0;
                return std::array<double, 2>{present ? coeff : 0.0, present ? partner : 0.0};
            };
            const bool has_l = G.delta_li_in_u && std::isfinite(el.l_double) && el.l_double > 0 && std::abs(el.c) > DBL_EPSILON;
            const bool has_m = G.tau_mi_in_u && std::abs(el.m_double) > 0;
            const double l = has_l ? (el.l_is_int ? static_cast<double>(el.l_int) : el.l_double) : 0.0, c = has_l ? el.c : 0.0;
            const auto e1 = part(G.eta1_in_u, el.eta1, el.epsilon1), e2 = part(G.eta2_in_u, el.eta2, el.epsilon2);
            const auto b1 = part(G.beta1_in_u, el.beta1, el.gamma1), b2 = part(G.beta2_in_u, el.beta2, el.gamma2);

            Group g{};
            g.c = c;
            g.l = l;
            g.eta1 = e1[0];
            g.eps1 = e1[1];
            g.eta2 = e2[0];
            g.eps2 = e2[1];
            TauTerm T{};
            T.n = el.n;
            T.t = el.t;
            T.omega = has_m ? el.omega : 0.0;
            T.m = has_m ? el.m_double : 0.0;
            T.beta1 = b1[0];
            T.gamma1 = b1[1];
            T.beta2 = b2[0];
            T.gamma2 = b2[1];
            T.pure_power = !has_m && T.beta1 == 0 && T.beta2 == 0;
            T.part = ipart;
            add_term(g, el.d, T);
        }
    };
    const auto add_gaob = [&](const ResidualHelmholtzGaoB& B, std::size_t ipart) {
        // delta^d*exp(+eta*(delta-epsilon)^2): a Gaussian with the other sign convention for eta
        for (std::size_t i = 0; i < B.n.size(); ++i) {
            Group g{};
            g.eta2 = -B.eta[i];
            g.eps2 = B.eta[i] != 0 ? B.epsilon[i] : 0.0;
            TauTerm T{};
            T.n = B.n[i];
            T.t = B.t[i];
            T.beta2 = B.beta[i];
            T.gamma2 = B.gamma[i];
            T.gaob_b = B.b[i];
            T.gaob = true;
            T.part = ipart;
            add_term(g, B.d[i], T);
        }
    };
    for (std::size_t i = 0; i < parts.size(); ++i) {
        add_genexp(*parts[i].genexp, i);
        if (sources[i].gaob.enabled) add_gaob(sources[i].gaob, i);
    }
    // Number the slots contiguously by group
    std::vector<std::size_t> renumber(nslot);
    for (std::size_t ig = 0; ig < groups.size(); ++ig) {
        groups[ig].begin = slot_column.size();
        for (const Slot& s : slots[ig]) {
            renumber[s.id] = slot_column.size();
            slot_column.push_back(column_of(s.d, real_powers));
            slot_d.push_back(s.d);
        }
        groups[ig].end = slot_column.size();
        groups[ig].l_column = column_of(groups[ig].l, real_powers);
    }
    for (TauTerm& T : tau_terms) {
        T.slot = renumber[T.slot];
    }
    // Shrink the integer table to what is used and close the gap before the real powers
    const auto first_real = static_cast<std::size_t>(max_tabulated_int_power) + 1;
    std::size_t top = 1;
    const auto visit = [&](auto&& f) {
        for (std::size_t& col : slot_column)
            f(col);
        for (Group& g : groups)
            f(g.l_column);
    };
    visit([&](std::size_t& col) {
        if (col < first_real) top = std::max(top, col);
    });
    visit([&](std::size_t& col) {
        if (col >= first_real) col = col - first_real + top + 1;
    });
    max_int_power = static_cast<int>(top);
    if (top + 1 + real_powers.size() > HelmholtzDensityBatch_max_columns) {
        throw NotImplementedError("HelmholtzDensityBatch: too many distinct powers of delta");
    }
    coef.assign(slot_column.size() * coefs_per_slot, 0.0);
    tau_work.assign((tau_terms.size() + 7) / 8 * 8, 0.0);  // whole vectors for every kernel
    build_tau_factors();

    // Non-analytic terms with the same Delta share its powers, whatever part they come from
    struct Pending
    {
        ResidualHelmholtzNonAnalyticElement el;
        std::size_t part;
    };
    std::vector<Pending> na;
    for (std::size_t i = 0; i < sources.size(); ++i) {
        for (const auto& el : sources[i].na)
            na.push_back({el, i});
    }
    while (!na.empty()) {
        const ResidualHelmholtzNonAnalyticElement h = na.front().el;
        NonAnalyticGroup g{h.A, h.B, h.a, h.beta, na_terms.size(), 0};
        std::vector<Pending> rest;
        for (const Pending& p : na) {
            if (p.el.A == h.A && p.el.B == h.B && p.el.a == h.a && p.el.beta == h.beta) {
                na_terms.push_back({p.el.n * weights[p.part], p.el.b, p.el.C, p.el.D});
                na_sources.push_back({p.el.n, p.part});
            } else {
                rest.push_back(p);
            }
        }
        g.end = na_terms.size();
        na_groups.push_back(g);
        // A NaN coefficient equals nothing, not even itself: take the term alone rather than loop forever
        if (g.end == g.begin) {
            na_terms.push_back({h.n * weights[na.front().part], h.b, h.C, h.D});
            na_sources.push_back({h.n, na.front().part});
            na_groups.back().end = na_terms.size();
            rest.erase(rest.begin());
        }
        na = std::move(rest);
    }
}

void HelmholtzDensityBatch::build_tau_factors() {
    const auto key = [](const TauTerm& T) {
        return std::array<double, 9>{T.t, T.omega, T.m, T.beta1, T.gamma1, T.beta2, T.gamma2, T.gaob_b, T.gaob ? 1.0 : 0.0};
    };
    std::vector<bool> done(tau_terms.size(), false);
    for (std::size_t i = 0; i < tau_terms.size(); ++i) {
        if (done[i]) continue;
        const TauTerm& T = tau_terms[i];
        TauFactor f{T.t, T.omega, T.m, T.beta1, T.gamma1, T.beta2, T.gamma2, T.gaob_b, T.pure_power, T.gaob, tau_uses.size(), 0};
        for (std::size_t j = i; j < tau_terms.size(); ++j) {
            // j == i on its own: a NaN coefficient does not equal itself
            if (!done[j] && (j == i || key(tau_terms[j]) == key(T))) {
                done[j] = true;
                tau_uses.push_back({weights[tau_terms[j].part] * tau_terms[j].n, tau_terms[j].slot, j});
            }
        }
        f.end = tau_uses.size();
        tau_factors.push_back(f);
    }
}

std::size_t HelmholtzDensityBatch::lanes() const {
#if defined(BATCH_X86)
    if (isa == ISA::avx512) return batch_avx512::LANES;
    if (isa == ISA::avx2) return batch_avx2::LANES;
#endif
#if defined(BATCH_HAVE_KERNEL)
    return batch_baseline::LANES;
#else
    return 1;
#endif
}

double* HelmholtzDensityBatch::mixed_scratch() {
    constexpr std::size_t max_lanes = 16, align = 8;  // doubles
    mixed_work.resize(slot_column.size() * 3 * max_lanes + align);
    void* p = mixed_work.data();
    std::size_t space = mixed_work.size() * sizeof(double);
    return static_cast<double*>(std::align(align * sizeof(double), (mixed_work.size() - align) * sizeof(double), p, space));
}

void HelmholtzDensityBatch::set_tau(double tau_in, bool second_order) {
    tau = tau_in;
    tau_set = true;
    second_order_set = second_order;
    const double lntau = std::log(tau), rtau = 1 / tau;
    for (std::size_t i = 0; i < tau_terms.size(); ++i) {
        const TauTerm& T = tau_terms[i];
        double e = T.t * lntau;
        if (T.gaob) {
            const double dt = tau - T.gamma2;
            e += 1 / (T.gaob_b + T.beta2 * dt * dt);
        } else if (!T.pure_power) {
            const double d2 = tau - T.gamma2;
            e -= (T.m != 0 ? T.omega * std::exp(T.m * lntau) : 0.0) + T.beta1 * (tau - T.gamma1) + T.beta2 * d2 * d2;
        }
        tau_work[i] = e;
    }
#if defined(BATCH_HAVE_KERNEL)
#    if defined(BATCH_X86)
    if (isa == ISA::avx512) {
        batch_avx512::exp_array(tau_work.data(), tau_work.size());
    } else if (isa == ISA::avx2) {
        batch_avx2::exp_array(tau_work.data(), tau_work.size());
    } else
#    endif
    {
        batch_baseline::exp_array(tau_work.data(), tau_work.size());
    }
#endif
    std::fill(coef.begin(), coef.end(), 0.0);
    for (std::size_t i = 0; i < tau_terms.size(); ++i) {
        const TauTerm& T = tau_terms[i];
        double* c = coef.data() + T.slot * coefs_per_slot;
        const double v = weights[T.part] * T.n * tau_work[i];
        c[0] += v;
        if (second_order) {
            double x1 = 0, x2 = 0;  // tau^j (d/dtau)^j of the exponent
            if (T.gaob) {
                const double dt = tau - T.gamma2, q = T.gaob_b + T.beta2 * dt * dt, dq = 2 * T.beta2 * dt * tau / q;  // tau*q'/q
                x1 = -dq / q;
                x2 = (2 * dq * dq - 2 * T.beta2 * tau * tau / q) / q;
            } else if (!T.pure_power) {
                const double z = (T.m != 0) ? T.omega * std::exp(T.m * lntau) : 0.0;
                x1 = -T.m * z - (T.beta1 + 2 * T.beta2 * (tau - T.gamma2)) * tau;
                x2 = -T.m * (T.m - 1) * z - 2 * T.beta2 * tau * tau;
            }
            c[5] += v * (T.t + x1) * rtau;
            c[7] += v * (T.t * (T.t - 1) + 2 * T.t * x1 + x1 * x1 + x2) * rtau * rtau;
        }
    }
    for (std::size_t s = 0; s < slot_d.size(); ++s) {
        double* c = coef.data() + s * coefs_per_slot;
        const double d = slot_d[s];
        c[1] = c[0] * d;
        c[2] = c[1] * (d - 1);
        c[3] = c[2] * (d - 2);
        c[4] = c[3] * (d - 3);
        c[6] = c[5] * d;
    }
}

namespace {
void evaluate(HelmholtzDensityBatch::ISA isa, const HelmholtzDensityBatch& P, const double* delta, const double* tau, double* coef, std::size_t N,
              int K, bool dtau, double* const* out) {
    // The tables are public: the kernel's stack array must hold them whatever was done to them
    if (static_cast<std::size_t>(P.max_int_power) + 1 + P.real_powers.size() > HelmholtzDensityBatch_max_columns) {
        throw ValueError("HelmholtzDensityBatch: too many distinct powers of delta");
    }
#if defined(BATCH_X86)
    if (isa == HelmholtzDensityBatch::ISA::avx512) return batch_avx512::dispatch(P, delta, tau, coef, N, K, dtau, out);
    if (isa == HelmholtzDensityBatch::ISA::avx2) return batch_avx2::dispatch(P, delta, tau, coef, N, K, dtau, out);
#endif
#if defined(BATCH_HAVE_KERNEL)
    (void)isa;
    batch_baseline::dispatch(P, delta, tau, coef, N, K, dtau, out);
#endif
}
}  // namespace

void HelmholtzDensityBatch::log(const double* x, std::size_t N, double* out) const {
#if defined(BATCH_X86)
    if (isa == ISA::avx512) return batch_avx512::log_array(x, N, out);
    if (isa == ISA::avx2) return batch_avx2::log_array(x, N, out);
#endif
#if defined(BATCH_HAVE_KERNEL)
    batch_baseline::log_array(x, N, out);
#endif
}

void HelmholtzDensityBatch::delta_derivatives(const double* delta, std::size_t N, int kmax, const std::array<double*, 5>& out) const {
    if (!tau_set) throw ValueError("HelmholtzDensityBatch: call set_tau first");
    if (kmax < 1 || kmax > 4) throw ValueError("HelmholtzDensityBatch: kmax must be 1 to 4");
    evaluate(isa, *this, delta, nullptr, nullptr, N, kmax, false, out.data());
}

void HelmholtzDensityBatch::second_order(const double* delta, std::size_t N, const std::array<double*, 6>& out) const {
    if (!second_order_set) throw ValueError("HelmholtzDensityBatch: call set_tau(tau, true) first");
    double* const o[coefs_per_slot] = {out[0], out[1], out[2], nullptr, nullptr, out[3], out[4], out[5]};
    evaluate(isa, *this, delta, nullptr, nullptr, N, 2, true, o);
}

void HelmholtzDensityBatch::mixed_delta_derivatives(const double* tau_in, const double* delta, std::size_t N, int kmax,
                                                    const std::array<double*, 5>& out) {
    if (kmax < 1 || kmax > 4) throw ValueError("HelmholtzDensityBatch: kmax must be 1 to 4");
    if (N == 0) return;
    if (tau_in == nullptr) throw ValueError("HelmholtzDensityBatch: tau is null");
    evaluate(isa, *this, delta, tau_in, mixed_scratch(), N, kmax, false, out.data());
}

void HelmholtzDensityBatch::mixed_second_order(const double* tau_in, const double* delta, std::size_t N, const std::array<double*, 6>& out) {
    if (N == 0) return;
    if (tau_in == nullptr) throw ValueError("HelmholtzDensityBatch: tau is null");
    double* const o[coefs_per_slot] = {out[0], out[1], out[2], nullptr, nullptr, out[3], out[4], out[5]};
    evaluate(isa, *this, delta, tau_in, mixed_scratch(), N, 2, true, o);
}

}  // namespace CoolProp
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-macro-usage)
