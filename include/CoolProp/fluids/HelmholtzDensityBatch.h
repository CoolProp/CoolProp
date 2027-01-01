#ifndef COOLPROP_HELMHOLTZ_DENSITY_BATCH_H
#define COOLPROP_HELMHOLTZ_DENSITY_BATCH_H

#include "CoolProp/fluids/Helmholtz.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace CoolProp {

/** Residual Helmholtz energy of a pure fluid, or of a mixture at fixed composition, at one tau and many deltas.
 *
 * Two things make this faster than calling all()/all_deltaonly() per density:
 *
 *  1. At fixed tau, every generalized-exponential term with the same delta part collapses into one
 *     coefficient, and terms that also share exp(-c*delta^l - eta1*(delta-eps1) - eta2*(delta-eps2)^2)
 *     form one polynomial in delta ("group").  Water's 54 terms become 7 groups, 6 of them with an exp().
 *  2. The remaining work is done on SIMD vectors of densities, in a kernel compiled for several
 *     instruction sets and picked at run time.
 *
 * The object is a snapshot of the container: matches() says whether it is still current.  set_tau()
 * writes internal tables that the evaluations read, so use one object per thread.
 */
class HelmholtzDensityBatch
{
   public:
    enum class ISA : std::uint8_t
    {
        baseline,  ///< 2 doubles per vector, whatever the library is compiled for (SSE2, NEON)
        avx2,      ///< 4 doubles, AVX2 + FMA
        avx512     ///< 8 doubles, AVX-512 F/DQ
    };

    /// The best instruction set this CPU and this build support
    static ISA best_isa();
    /// Whether a given instruction set can be used here
    static bool isa_available(ISA isa);
    /// States the kernel evaluates at a time; fewer cost as much
    [[nodiscard]] std::size_t lanes() const;

    /** One set of terms in a weighted sum sharing tau and delta.  A pure fluid is one part of weight 1; a
     * mixture has x_i for each component and x_i*x_j*F_ij for each departure function.  The pointers are
     * only read during the call they are passed to. */
    struct Part
    {
        const ResidualHelmholtzGeneralizedExponential* genexp = nullptr;
        const ResidualHelmholtzNonAnalytic* nonanalytic = nullptr;  ///< may be null
        const ResidualHelmholtzGaoB* gaob = nullptr;                ///< may be null
        double weight = 1;
    };
    /// Append a container as a part.  False, adding nothing, if it has SAFT, cubic or Xiang-Deiters terms.
    static bool add_part(const ResidualHelmholtzContainer& alphar, double weight, std::vector<Part>& parts);

    /// As below, for a weighted sum; the weights play no role in supported() and matches().
    /// Both forms of supported() throw ValueError if GaoB coefficient vectors were edited to different lengths.
    static bool supported(const std::vector<Part>& parts);
    explicit HelmholtzDensityBatch(const std::vector<Part>& parts);
    HelmholtzDensityBatch(const std::vector<Part>& parts, ISA isa);
    [[nodiscard]] bool matches(const std::vector<Part>& parts) const;
    /// Take new weights from `parts`, which must match; set_tau() is needed afterwards
    void set_weights(const std::vector<Part>& parts);

    /// Whether the constructor accepts this EOS: false if it has SAFT, cubic or Xiang-Deiters
    /// terms or too many distinct powers of delta, and always false if the compiler has no vector
    /// extensions (MSVC).
    static bool supported(const ResidualHelmholtzContainer& alphar);

    /// Throws NotImplementedError if !supported(alphar)
    explicit HelmholtzDensityBatch(const ResidualHelmholtzContainer& alphar);
    HelmholtzDensityBatch(const ResidualHelmholtzContainer& alphar, ISA isa);

    /// True if `alphar` still holds exactly the terms this object was built from
    [[nodiscard]] bool matches(const ResidualHelmholtzContainer& alphar) const;

    /// Collapse the terms at this tau.  @param second_order also prepare the tau derivatives
    void set_tau(double tau, bool second_order);

    /// alphar and its first `kmax` (1 to 4) delta derivatives; out[0..kmax] each have room for N values.
    /// Every delta must be positive and normal: this is not checked, and a negative one gives a finite, meaningless result.
    void delta_derivatives(const double* delta, std::size_t N, int kmax, const std::array<double*, 5>& out) const;

    /// All derivatives to second order, in the order a00, a10, a20, a01, a11, a02 (delta index first).
    /// Requires set_tau(tau, true).  Every delta must be positive and normal, which is not checked.
    void second_order(const double* delta, std::size_t N, const std::array<double*, 6>& out) const;

    /// As delta_derivatives() and second_order(), but state i has its own tau[i]; set_tau() is not needed.
    /// Every tau must be positive and normal too.  Costs about one exp() per distinct tau factor and state more than
    /// an isotherm, so use those where many densities share a tau.  Not thread safe (scratch in this object).
    void mixed_delta_derivatives(const double* tau, const double* delta, std::size_t N, int kmax, const std::array<double*, 5>& out);
    void mixed_second_order(const double* tau, const double* delta, std::size_t N, const std::array<double*, 6>& out);

    /// out[i] = ln(x[i]) for positive normal x
    void log(const double* x, std::size_t N, double* out) const;

    [[nodiscard]] std::size_t group_count() const {
        return groups.size();
    }
    [[nodiscard]] std::size_t slot_count() const {
        return slot_column.size();
    }

    // ---- Tables read by the kernels (HelmholtzDensityBatchKernel.h) ----

    struct Group
    {
        double c, l, eta1, eps1, eta2, eps2;
        std::size_t l_column;    ///< power-table column of delta^l; used only if c != 0
        std::size_t begin, end;  ///< slots of this group
        bool has_exp;
    };
    struct NonAnalyticGroup
    {
        double A, B, a, beta;
        std::size_t begin, end;  ///< range in na_terms
    };
    struct NonAnalyticTerm
    {
        double n, b, C, D;
    };
    /// Number of coefficients per slot: (k,j) = (0..4, 0), then (0,1), (1,1), (0,2)
    static constexpr std::size_t coefs_per_slot = 8;

    std::vector<Group> groups;
    std::vector<std::size_t> slot_column;  ///< per slot: power-table column of delta^d
    std::vector<double> slot_d;            ///< per slot: d
    std::vector<double> coef;              ///< slot*coefs_per_slot, set by set_tau
    int max_int_power = 0;                 ///< columns 0..max_int_power are delta^0.. by multiplication
    std::vector<double> real_powers;       ///< the following columns are delta^real_powers[i] by exp/log
    std::vector<NonAnalyticGroup> na_groups;
    std::vector<NonAnalyticTerm> na_terms;
    double tau = 0;

    /// One term's tau part, n*tau^t*exp(-omega*tau^m - beta1*(tau-gamma1) - beta2*(tau-gamma2)^2),
    /// or for a GaoB term n*tau^t*exp(1/(gaob_b + beta2*(tau-gamma2)^2))
    struct TauTerm
    {
        double n, t, omega, m, beta1, gamma1, beta2, gamma2, gaob_b;
        std::size_t slot, part;
        bool pure_power, gaob;
    };
    std::vector<TauTerm> tau_terms;

    /// For many tau at once: the distinct tau factors tau^t*exp(...), each with the slots it contributes to
    struct TauFactor
    {
        double t, omega, m, beta1, gamma1, beta2, gamma2, gaob_b;
        bool pure_power, gaob;
        std::size_t begin, end;  ///< range in tau_uses
    };
    struct TauUse
    {
        double wn;  ///< weight*n
        std::size_t slot, term;
    };
    std::vector<TauFactor> tau_factors;
    std::vector<TauUse> tau_uses;

   private:
    ISA isa;
    bool tau_set = false, second_order_set = false;
    std::vector<double> tau_work;
    std::vector<double> mixed_work;
    double* mixed_scratch();
    void build_tau_factors();
    // What the tables were built from, for matches()
    struct Source
    {
        std::vector<ResidualHelmholtzGeneralizedExponentialElement> elements;
        std::vector<ResidualHelmholtzNonAnalyticElement> na;
        ResidualHelmholtzGaoB gaob;
        std::array<bool, 6> flags{};
    };
    std::vector<Source> sources;
    std::vector<double> weights;  ///< per part
    /// Per entry of na_terms: its coefficient before weighting, and its part
    struct NonAnalyticSource
    {
        double n;
        std::size_t part;
    };
    std::vector<NonAnalyticSource> na_sources;
    [[nodiscard]] static bool matches(const Part& part, const Source& source);
    static std::size_t column_of(double exponent, std::vector<double>& reals);
};

}  // namespace CoolProp
#endif
