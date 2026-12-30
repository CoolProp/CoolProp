#ifndef VLEROUTINES_H
#define VLEROUTINES_H

#include "HelmholtzEOSMixtureBackend.h"

namespace CoolProp {

namespace SaturationSolvers {
struct saturation_T_pure_Akasaka_options
{
    bool use_guesses;  ///< true to start off at the values specified by rhoL, rhoV
    CoolPropDbl omega, rhoL, rhoV, pL, pV;
    saturation_T_pure_Akasaka_options(bool use_guesses = false)
      : use_guesses(use_guesses), omega(_HUGE), rhoL(_HUGE), rhoV(_HUGE), pL(_HUGE), pV(_HUGE) {}
};
struct saturation_T_pure_options
{
    CoolPropDbl omega, rhoL, rhoV, pL, pV, p, T;
    saturation_T_pure_options() : omega(_HUGE), rhoL(_HUGE), rhoV(_HUGE), pL(_HUGE), pV(_HUGE), p(_HUGE), T(_HUGE) {}
};

struct saturation_D_pure_options
{
    enum imposed_rho_options
    {
        IMPOSED_RHOL,
        IMPOSED_RHOV
    };
    bool use_guesses,  ///< True to start off at the values specified by rhoL, rhoV, T
      use_logdelta;    ///< True to use partials with respect to log(delta) rather than delta
    CoolPropDbl omega, rhoL, rhoV, pL, pV;
    int imposed_rho;
    int max_iterations;
    saturation_D_pure_options()
      : use_guesses(false),
        use_logdelta(true),
        omega(1.0),
        rhoL(_HUGE),
        rhoV(_HUGE),
        pL(_HUGE),
        pV(_HUGE),
        imposed_rho(0),
        max_iterations(200) {}  // Defaults
};

enum sstype_enum
{
    imposed_T,
    imposed_p
};
struct mixture_VLE_IO
{
    sstype_enum sstype;
    int Nstep_max;
    CoolPropDbl rhomolar_liq, rhomolar_vap, p, T, beta;
    std::vector<CoolPropDbl> x, y, K;
};

/*! Returns the natural logarithm of K for component i using the method from Wilson as in
    \f[
    \ln K_i = \ln\left(\frac{p_{c,i}}{p}\right)+5.373(1+\omega_i)\left(1-\frac{T_{c,i}}{T}\right)
    \f]
    @param HEOS The Helmholtz EOS mixture backend
    @param T Temperature [K]
    @param p Pressure [Pa]
    @param i Index of component [-]
    */
static CoolPropDbl Wilson_lnK_factor(const HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl T, CoolPropDbl p, std::size_t i) {
    const double pci = HEOS.get_fluid_constant(i, iP_critical);
    const double Tci = HEOS.get_fluid_constant(i, iT_critical);
    const double omegai = HEOS.get_fluid_constant(i, iacentric_factor);
    return log(pci / p) + 5.373 * (1 + omegai) * (1 - Tci / T);
};

void saturation_D_pure(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl rhomolar, saturation_D_pure_options& options);
void saturation_T_pure(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl T, saturation_T_pure_options& options);
void saturation_T_pure_Akasaka(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl T, saturation_T_pure_Akasaka_options& options);
void saturation_T_pure_Maxwell(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl T, saturation_T_pure_Akasaka_options& options);

struct saturation_PHSU_pure_options
{
    enum specified_variable_options
    {
        IMPOSED_HL,
        IMPOSED_HV,
        IMPOSED_PL,
        IMPOSED_PV,
        IMPOSED_SL,
        IMPOSED_SV,
        IMPOSED_UL,
        IMPOSED_UV,
        IMPOSED_INVALID_INPUT
    };
    bool use_guesses,  ///< True to start off at the values specified by rhoL, rhoV, T
      use_logdelta;    ///< True to use partials with respect to log(delta) rather than delta
    specified_variable_options specified_variable;
    CoolPropDbl omega, rhoL, rhoV, pL, pV, T, p;
    saturation_PHSU_pure_options()
      : use_guesses(true),
        use_logdelta(true),
        specified_variable(IMPOSED_INVALID_INPUT),
        omega(1.0),
        rhoL(_HUGE),
        rhoV(_HUGE),
        pL(_HUGE),
        pV(_HUGE),
        T(_HUGE),
        p(_HUGE) {}
};

#if !defined(NO_FMTLIB) && FMT_VERSION >= 90000
inline int format_as(saturation_PHSU_pure_options::specified_variable_options option) {
    return fmt::underlying(option);
}
#endif

void saturation_PHSU_pure(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl specified_value, saturation_PHSU_pure_options& options);

/* \brief This is a backup saturation_p solver for the case where the Newton solver cannot approach closely enough the solution
     *
     * This is especially a problem at low pressures where catastrophic truncation error occurs, especially in the saturated vapor side
     *
     * @param HEOS The Helmholtz EOS backend instance to be used
     * @param p Imposed pressure in kPa
     * @param options Options to be passed to the function (at least T, rhoL and rhoV must be provided)
     */
void saturation_P_pure_1D_T(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl p, saturation_PHSU_pure_options& options);

/* \brief This is a backup saturation_T solver for the case where the Newton solver cannot approach closely enough the solution
     *
     * This is especially a problem at low pressures where catastrophic truncation error occurs, especially in the saturated vapor side
     *
     * @param HEOS The Helmholtz EOS backend instance to be used
     * @param T Imposed temperature in K
     * @param options Options to be passed to the function (at least p, rhoL and rhoV must be provided)
     */
void saturation_T_pure_1D_P(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl T, saturation_T_pure_options& options);

/* \brief A robust but slow solver in the very-near-critical region
     *
     * This solver operates in the following fashion:
     * 1. Using a bounded interval for rho'':[rhoc, rhoc-??], guess a value for rho''
     * 2. For guessed value of rho'' and given value of T, calculate p
     * 3. Using a Brent solver on the other co-existing phase (rho'), calculate the (bounded) value of rho' that yields the same pressure
     * 4. Use another outer Brent solver on rho'' to enforce the same Gibbs function between liquid and vapor
     * 5. Fin.
     *
     * @param HEOS The Helmholtz EOS backend instance to be used
     * @param ykey The CoolProp::parameters key to be imposed - one of iT or iP
     * @param y The value for the imposed variable
     */
void saturation_critical(HelmholtzEOSMixtureBackend& HEOS, CoolProp::parameters ykey, CoolPropDbl y);

void successive_substitution(HelmholtzEOSMixtureBackend& HEOS, const CoolPropDbl beta, CoolPropDbl T, CoolPropDbl p,
                             const std::vector<CoolPropDbl>& z, std::vector<CoolPropDbl>& K, mixture_VLE_IO& options);
/** \brief Extract the mole fractions of liquid (x) and vapor (y) given the bulk composition (z), vapor mole fraction and K-factors
     * @param beta Vapor molar fraction [-]
     * @param K K-factors for the components [-]
     * @param z Bulk molar composition [-]
     * @param x Liquid molar composition [-]
     * @param y Vapor molar composition [-]
     */
void x_and_y_from_K(CoolPropDbl beta, const std::vector<CoolPropDbl>& K, const std::vector<CoolPropDbl>& z, std::vector<CoolPropDbl>& x,
                    std::vector<CoolPropDbl>& y);

/** \brief Imposes `ph` on `state` for its lifetime and restores the previously imposed phase on exit,
 * also when unwinding.  `ph == iphase_not_imposed` lifts any imposed phase for the scope; `active == false`
 * makes it a no-op, so a scope can be imposed conditionally.
 *
 * The SatL / SatV sub-backends are created with a liquid / gas phase imposed; a bare specify_phase() /
 * unspecify_phase() pair leaves them with NO (or, on a throw, the wrong) imposed phase, which silently
 * changes every later density solve on that backend.
 */
struct ScopedImposedPhase
{
    HelmholtzEOSMixtureBackend& state;
    const phases previous;
    const bool active;
    ScopedImposedPhase(HelmholtzEOSMixtureBackend& s, phases ph, bool active_ = true) : state(s), previous(s.imposed_phase()), active(active_) {
        if (!active) return;
        if (ph == iphase_not_imposed) {
            state.unspecify_phase();
        } else {
            state.specify_phase(ph);
        }
    }
    ~ScopedImposedPhase() {
        if (!active) return;
        if (previous == iphase_not_imposed) {
            state.unspecify_phase();
        } else {
            state.specify_phase(previous);
        }
    }
    ScopedImposedPhase(const ScopedImposedPhase&) = delete;
    ScopedImposedPhase& operator=(const ScopedImposedPhase&) = delete;
};

/** \brief solver_rho_Tp_global, guarded against a mechanically unstable root (GitHub #3448).
 *
 * If the global solver's root has dp/drho <= 0, solves both phase-specified roots and returns the
 * mechanically stable one with the lower Gibbs energy; with no such alternative, returns the global
 * root unchanged.  Throws only where solver_rho_Tp_global throws.  Leaves `phase` at the returned root.
 * Sets *replaced = true (if given) when it returned a root other than the global solver's.
 */
CoolPropDbl solve_rho_Tp_global_stable(HelmholtzEOSMixtureBackend& phase, CoolPropDbl T, CoolPropDbl p, bool* replaced = nullptr);

/** \brief Refine a two-phase guess (x, y, rhomolar_liq, rhomolar_vap) in place by
 * successive substitution at fixed (T, p): re-solve each phase density near its
 * current guess, recompute the K-factors from the fugacity-coefficient ratio, and
 * re-split via Rachford-Rice.  Stops early when max |Δln K| across components falls
 * below tol.  Used to seed the second-order (Michelsen) PT phase-split solver from a
 * cheap estimate.  (Adapted from jakobreichert's PR #2720.)
 * @param num_steps Maximum number of successive-substitution steps
 * @param tol Early-exit tolerance on max |Δln K|
 */
void successive_substitution_guessrho(HelmholtzEOSMixtureBackend& HEOS, std::vector<CoolPropDbl>& x, std::vector<CoolPropDbl>& y,
                                      CoolPropDbl& rhomolar_liq, CoolPropDbl& rhomolar_vap, const std::vector<CoolPropDbl>& z, int num_steps,
                                      double tol = 1e-6);

/** \brief Seed a two-phase guess (x, y, rhomolar_liq, rhomolar_vap) from the ideal
 * (Wilson) K-factor estimate at fixed (T, p) and refine it by successive substitution.
 * The liquid phase is seeded at the incipient (heavy-rich) composition rather than the
 * feed, so the split does not collapse to the trivial solution near the dew point.
 * Returns false when the Wilson estimate places the feed outside its bubble/dew points
 * (no two-phase Rachford-Rice root) or a phase density cannot be obtained.  Used to
 * recover a two-phase state that the TPD stability test reported as single-phase
 * (CoolProp-zgpy).
 */
bool guess_split_from_wilson(HelmholtzEOSMixtureBackend& HEOS, std::vector<CoolPropDbl>& x, std::vector<CoolPropDbl>& y, CoolPropDbl& rhomolar_liq,
                             CoolPropDbl& rhomolar_vap, const std::vector<CoolPropDbl>& z, CoolPropDbl T, CoolPropDbl p, int num_steps,
                             bool require_bracket = true);

/*! A wrapper function around the residual to find the initial guess for the bubble point temperature
    \f[
    r = \sum_i \frac{z_i(K_i-1)}{1-beta+beta*K_i}
    \f]
    */
class WilsonK_resid : public FuncWrapper1D
{
   public:
    sstype_enum input_type;
    double T, p, beta;
    const std::vector<CoolPropDbl>& z;
    std::vector<CoolPropDbl>& K;
    const HelmholtzEOSMixtureBackend& HEOS;

    WilsonK_resid(const HelmholtzEOSMixtureBackend& HEOS, double beta, double imposed_value, sstype_enum input_type,
                  const std::vector<CoolPropDbl>& z, std::vector<CoolPropDbl>& K)
      : input_type(input_type),
        T(imposed_value),
        p(imposed_value),
        beta(beta),
        z(z),
        K(K),
        HEOS(HEOS) {}  // if input_type == imposed_T -> use T, else use p; init both
    double call(double input_value) override {
        double summer = 0;
        if (input_type == imposed_T) {
            p = input_value;  // Iterate on pressure
        } else {
            T = input_value;  // Iterate on temperature, pressure imposed
        }
        for (unsigned int i = 0; i < z.size(); i++) {
            K[i] = exp(Wilson_lnK_factor(HEOS, T, p, i));
            summer += z[i] * (K[i] - 1) / (1 - beta + beta * K[i]);
        }
        return summer;
    }
};
inline double saturation_preconditioner(HelmholtzEOSMixtureBackend& HEOS, double input_value, sstype_enum input_type,
                                        const std::vector<CoolPropDbl>& z) {
    double ptriple = 0, pcrit = 0, Ttriple = 0, Tcrit = 0;

    if (HEOS.get_components().empty()) {
        return -1;
    }

    for (unsigned int i = 0; i < z.size(); i++) {
        Tcrit += HEOS.get_fluid_constant(i, iT_critical) * z[i];
        pcrit += HEOS.get_fluid_constant(i, iP_critical) * z[i];
        Ttriple += HEOS.get_fluid_constant(i, iT_triple) * z[i];
        ptriple += HEOS.get_fluid_constant(i, iP_triple) * z[i];
    }
    // Return an invalid number if either triple point temperature or pressure are not available
    if (!ValidNumber(Ttriple) || !ValidNumber(ptriple)) {
        return _HUGE;
    }

    if (input_type == imposed_T) {
        return exp(log(pcrit / ptriple) / (Tcrit - Ttriple) * (input_value - Ttriple) + log(ptriple));
    } else if (input_type == imposed_p) {
        return 1 / (1 / Tcrit - (1 / Ttriple - 1 / Tcrit) / log(pcrit / ptriple) * log(input_value / pcrit));
    } else {
        throw ValueError();
    }
}
/**
     * Wilson gives the K-factor as
     * \f[
     * \ln K_i = \ln\left(\frac{p_{c,i}}{p}\right)+5.373(1+\omega_i)\left(1-\frac{T_{c,i}}{T}\right)
     * \f]
     *
     * From Rachford-Rice:
     * \f[
     * \sum_i \frac{x_i(K_i-1)}{1 - \beta + \beta K_i} = 0
     * \f]
     * When \f$T\f$ is known for \f$\beta=0\f$, \f$p\f$ can be obtained from
     * \f[
     * -1+\sum_i K_ix_i=0,
     * \f]
     * or
     * \f[
     * p = \sum_i x_ip_{c,i}\exp(5.373(1+\omega_i)(1-T_{c,i}/T).
     * \f]
     * Or when \f$T\f$ is known for \f$\beta=1\f$, \f$p\f$can be obtained from
     * \f[
     * -1+\sum_ix_i=0,
     * \f]
     * or
     * \f[
     * p = \left[ \sum_i \frac{y_i}{p_{c,i}\exp(5.373(1+\omega_i)(1-T_{c,i}/T)} \right]^{-1}
     * \f]
     */
inline double saturation_Wilson(HelmholtzEOSMixtureBackend& HEOS, double beta, double input_value, sstype_enum input_type,
                                const std::vector<CoolPropDbl>& z, double guess) {
    double out = 0;
    std::string errstr;

    // If T is input and beta = 0 or beta = 1, explicit solution for p is possible
    if (input_type == imposed_T && (std::abs(beta) < 1e-12 || std::abs(beta - 1) < 1e-12)) {
        const std::vector<double> z = HEOS.get_mole_fractions_ref();
        bool beta0 = std::abs(beta) < 1e-12;  // True is beta is approx. zero
        for (int i = 0; i < static_cast<int>(z.size()); ++i) {
            double pci = HEOS.get_fluid_constant(i, iP_critical);
            double Tci = HEOS.get_fluid_constant(i, iT_critical);
            double omegai = HEOS.get_fluid_constant(i, iacentric_factor);
            if (beta0) {
                out += z[i] * pci * exp(5.373 * (1 + omegai) * (1 - Tci / input_value));
            } else {
                out += z[i] / (pci * exp(5.373 * (1 + omegai) * (1 - Tci / input_value)));
            }
        }
        if (!beta0) {       // beta = 1
            out = 1 / out;  // summation is for 1/p, take reciprocal to get p
        }
        std::vector<CoolPropDbl>& K = HEOS.get_K();
        for (int i = 0; i < static_cast<int>(z.size()); ++i) {
            double pci = HEOS.get_fluid_constant(i, iP_critical);
            double Tci = HEOS.get_fluid_constant(i, iT_critical);
            double omegai = HEOS.get_fluid_constant(i, iacentric_factor);
            K[i] = pci / out * exp(5.373 * (1 + omegai) * (1 - Tci / input_value));
        }
    } else {
        // Find first guess for output variable using Wilson K-factors.
        // Always try Brent (bounded) first — Secant (unbounded) can diverge
        // for multi-component mixtures at certain Q values.
        // Fix from jakobreichert PR CoolProp/CoolProp#2720.
        WilsonK_resid Resid(HEOS, beta, input_value, input_type, z, HEOS.get_K());
        try {
            if (input_type == imposed_T) {
                out = Brent(Resid, 1.0, 1e9, 1e-10, 1e-10, 100);
            } else {
                out = Brent(Resid, 50, 10000, 1e-10, 1e-10, 100);
            }
        } catch (const std::exception&) {
            // Brent failed to bracket; fall back to Secant from the provided guess
            if (!ValidNumber(guess) || guess < 0) {
                throw;
            }
            out = Secant(Resid, guess, 0.001, 1e-10, 100);
        }
        if (!ValidNumber(out)) {
            throw ValueError("saturation_p_Wilson failed to get good output value");
        }
    }
    return out;
}
struct SuccessiveSubstitutionStep
{
    CoolPropDbl T, p;
};

struct newton_raphson_twophase_options
{
    enum imposed_variable_options
    {
        NO_VARIABLE_IMPOSED = 0,
        P_IMPOSED,
        T_IMPOSED
    };
    int Nstep_max;
    std::size_t Nsteps;
    CoolPropDbl beta, omega, rhomolar_liq, rhomolar_vap, pL, pV, p, T, hmolar_liq, hmolar_vap, smolar_liq, smolar_vap;
    imposed_variable_options imposed_variable;
    std::vector<CoolPropDbl> x, y, z;
    newton_raphson_twophase_options()
      : Nstep_max(30),
        Nsteps(0),
        beta(-1),
        omega(1),
        rhomolar_liq(_HUGE),
        rhomolar_vap(_HUGE),
        pL(_HUGE),
        pV(_HUGE),
        p(_HUGE),
        T(_HUGE),
        hmolar_liq(_HUGE),
        hmolar_vap(_HUGE),
        smolar_liq(_HUGE),
        smolar_vap(_HUGE),
        imposed_variable(NO_VARIABLE_IMPOSED) {}  // Defaults
};

/** \brief A class to do newton raphson solver for mixture VLE for p,Q or T,Q
     *
     * A class is used rather than a function so that it is easier to store iteration histories, additional output values, etc.
     *
     * The independent variables are the \f$N\f$ logarithmic K-factors \f$\ln K_i\f$ and the
     * non-specified variable in p or T, for a total of \f$N+1\f$ independent variables.  The
     * compositions are RECONSTRUCTED from K rather than solved for,
     *
     * \f$D_i = (1-\beta) + \beta K_i, \quad x_i = z_i/D_i, \quad y_i = K_i x_i\f$
     *
     * so the overall mass balance \f$(1-\beta)x_i + \beta y_i = z_i\f$ holds identically at every
     * iterate.  \f$D_i\f$ is a sum of non-negative terms for \f$\beta \in [0,1]\f$ and
     * \f$K_i > 0\f$, so no cancellation is possible in it: a trace \f$x_i\f$ arrives by division
     * and a trace \f$y_i\f$ by multiplication, both at full relative precision.  Carrying x and y
     * as unknowns instead -- with or without eliminating one of them -- makes a mass-balance row
     * determine the trace composition, amplifying the relative error in \f$x_i\f$ by
     * \f$((1-\beta)/\beta)/K_i\f$, which reaches 1e13 for a heavy trace component (GH #3372).
     *
     * First N residuals are the iso-fugacity conditions in \f$\ln K\f$ form,
     *
     * \f$F_i = \ln K_i - (\ln \varphi_i^L - \ln \varphi_i^V)\f$ for \f$i = 0, ... N-1\f$
     *
     * The last residual is Rachford-Rice, which is the closure condition: combined with
     * \f$(1-\beta)\sum x + \beta\sum y = \sum z = 1\f$ it forces \f$\sum x = \sum y = 1\f$.
     *
     * \f$F_N = \sum_i z_i (K_i - 1)/D_i\f$
     *
     * The composition sensitivities are diagonal (\f$D_i\f$ depends on \f$K_i\f$ alone),
     *
     * \f$\partial x_i/\partial \ln K_j = -\delta_{ij} x_i \beta K_i / D_i\f$
     *
     * \f$\partial y_i/\partial \ln K_j = \delta_{ij} y_i (1 - \beta K_i / D_i)\f$
     *
     * \f$\partial F_N/\partial \ln K_j = z_j K_j / D_j^2\f$, and \f$\partial F_N/\partial T = 0\f$
     * because Rachford-Rice depends only on K, beta and z.
     *
     * \f$\dfrac{\partial F_k}{\partial p} = 0\f$ Because x, y and p are independent by definition of the formulation
     */
class newton_raphson_twophase
{
   public:
    HelmholtzEOSMixtureBackend* HEOS;
    newton_raphson_twophase_options::imposed_variable_options imposed_variable;
    CoolPropDbl error_rms, rhomolar_liq, rhomolar_vap, T, p, min_rel_change, beta;
    std::size_t N;
    bool logging;
    int Nsteps;
    Eigen::MatrixXd J;
    // r and err_rel hold N+1 residuals/relative-errors (see class docstring), so they MUST
    // be dynamically sized.  They were Eigen::Vector2d (fixed size 2), which overflowed for
    // every mixture and hard-crashed via out-of-bounds writes (GH #3192).
    Eigen::VectorXd r, err_rel;
    std::vector<CoolPropDbl> K, x, y, z;
    std::vector<SuccessiveSubstitutionStep> step_logger;

    newton_raphson_twophase()
      : HEOS(nullptr),
        imposed_variable(newton_raphson_twophase_options::NO_VARIABLE_IMPOSED),
        error_rms(_HUGE),
        rhomolar_liq(_HUGE),
        rhomolar_vap(_HUGE),
        T(_HUGE),
        p(_HUGE),
        min_rel_change(_HUGE),
        beta(_HUGE),
        N(0),
        logging(false),
        Nsteps(0) {};

    // Reset the state of all the internal variables
    void pre_call() {
        K.clear();
        x.clear();
        y.clear();
        step_logger.clear();
        error_rms = 1e99;
        Nsteps = 0;
        rhomolar_liq = _HUGE;
        rhomolar_vap = _HUGE;
        T = _HUGE;
        p = _HUGE;
    };

    /** \brief Call the Newton-Raphson VLE Solver
         *
         * This solver must be passed reasonable guess values for the mole fractions,
         * densities, etc.  You may want to take a few steps of successive substitution
         * before you start with Newton Raphson.
         *
         * @param HEOS HelmholtzEOSMixtureBackend instance
         * @param IO The input/output data structure
         */
    void call(HelmholtzEOSMixtureBackend& HEOS, newton_raphson_twophase_options& IO);

    /* \brief Build the arrays for the Newton-Raphson solve
         *
         */
    void build_arrays();
};

struct newton_raphson_saturation_options
{
    enum imposed_variable_options
    {
        NO_VARIABLE_IMPOSED = 0,
        P_IMPOSED,
        RHOV_IMPOSED,
        T_IMPOSED
    };
    int Nstep_max;
    bool bubble_point;
    std::size_t Nsteps;
    CoolPropDbl omega, rhomolar_liq, rhomolar_vap, pL, pV, p, T, hmolar_liq, hmolar_vap, smolar_liq, smolar_vap;
    imposed_variable_options imposed_variable;
    std::vector<CoolPropDbl> x, y;
    newton_raphson_saturation_options()
      : Nstep_max(30),
        bubble_point(false),
        Nsteps(0),
        omega(_HUGE),
        rhomolar_liq(_HUGE),
        rhomolar_vap(_HUGE),
        pL(_HUGE),
        pV(_HUGE),
        p(_HUGE),
        T(_HUGE),
        hmolar_liq(_HUGE),
        hmolar_vap(_HUGE),
        smolar_liq(_HUGE),
        smolar_vap(_HUGE),
        imposed_variable(NO_VARIABLE_IMPOSED) {}  // Defaults
};

/** \brief A class to do newton raphson solver for mixture bubble point and dew point calculations
     *
     * A class is used rather than a function so that it is easier to store iteration histories, additional output
     * values, etc.  This class is used in \ref PhaseEnvelopeRoutines for the construction of the phase envelope.
     *
     * This class only handles bubble and dew lines.  The independent variables are the first N-1 mole fractions
     * in the incipient phase along with one of T, p, or \f$\rho''\f$.
     *
     * These methods are based on the work of Gernert, FPE, 2014, the thesis of Gernert, as well as much
     * help from Andreas Jaeger of Uni. Bochum.
     *
     * There are N residuals from
     *
     * \f$F_i = \ln f_i(T, p, \mathbf{x}) - \ln f_i(T, p, \mathbf{y})\f$ for \f$i = 1, ... N\f$
     *
     * if either T or p are imposed. In this case a solver is used to find \f$\rho\f$ given \f$T\f$ and \f$p\f$.
     *
     * In the case that \f$\rho''\f$ is imposed, the case is much nicer and the first \f$N\f$ residuals are
     *
     * \f$F_i = \ln f_i(T, \rho', \mathbf{x}) - \ln f_i(T, \rho'', \mathbf{y})\f$ for \f$i = 1, ... N\f$
     *
     * which requires no iteration. A final residual is set up to ensure the same pressures in the phases:
     *
     * \f$p(T,\rho',\mathbf{x})-p(T,\rho'',\mathbf{y}) = 0\f$
     *
     * Documentation of the derivatives needed can be found in the work of Gernert, FPE, 2014
     */
class newton_raphson_saturation
{
   public:
    newton_raphson_saturation_options::imposed_variable_options imposed_variable = newton_raphson_saturation_options::NO_VARIABLE_IMPOSED;
    CoolPropDbl error_rms = _HUGE, rhomolar_liq = _HUGE, rhomolar_vap = _HUGE, T = _HUGE, p = _HUGE, min_rel_change = _HUGE;
    std::size_t N = 0;
    bool logging = false;
    bool bubble_point = false;
    int Nsteps = 0;
    Eigen::MatrixXd J;
    HelmholtzEOSMixtureBackend* HEOS = nullptr;
    CoolPropDbl dTsat_dPsat = _HUGE, dPsat_dTsat = _HUGE;
    std::vector<CoolPropDbl> K, x, y;
    Eigen::VectorXd r, err_rel;
    std::vector<SuccessiveSubstitutionStep> step_logger;

    newton_raphson_saturation() = default;

    void resize(std::size_t N);

    // Reset the state of all the internal variables
    void pre_call() {
        step_logger.clear();
        error_rms = 1e99;
        Nsteps = 0;
        rhomolar_liq = _HUGE;
        rhomolar_vap = _HUGE;
        T = _HUGE;
        p = _HUGE;
    };

    /** \brief Call the Newton-Raphson VLE Solver
         *
         * This solver must be passed reasonable guess values for the mole fractions,
         * densities, etc.  You may want to take a few steps of successive substitution
         * before you start with Newton Raphson.
         *
         * @param HEOS HelmholtzEOSMixtureBackend instance
         * @param z Bulk mole fractions [-]
         * @param z_incipient Initial guesses for the mole fractions of the incipient phase [-]
         * @param IO The input/output data structure
         */
    void call(HelmholtzEOSMixtureBackend& HEOS, const std::vector<CoolPropDbl>& z, std::vector<CoolPropDbl>& z_incipient,
              newton_raphson_saturation_options& IO);

    /** \brief Build the arrays for the Newton-Raphson solve
         *
         * This method builds the Jacobian matrix, the sensitivity matrix, etc.
         *
         */
    void build_arrays();

    /** \brief Check the derivatives in the Jacobian using numerical derivatives.
         */
    void check_Jacobian();
};

/**
 * @brief Options and results for the PT flash two-phase solver
 */
struct PTflash_twophase_options
{
    int Nstep_max;       ///< Maximum number of iterations for the solver
    std::size_t Nsteps;  ///< Number of steps actually taken
    /** Intermediate and result variables */
    CoolPropDbl omega, rhomolar_liq, rhomolar_vap, pL, pV, p, T, beta;
    std::vector<CoolPropDbl> x,  ///< Liquid mole fractions
      y,                         ///< Vapor mole fractions
      z;                         ///< Bulk mole fractions
    /** Set true when the phase-split solver throws specifically because the
     *  second-order minimization could not reach the equal-fugacity condition
     *  (GitHub #3168), as opposed to an upstream density-solve failure.  Lets
     *  the caller distinguish "no convergent split here" from "could not
     *  evaluate", and fall back to single-phase only in the former case. */
    bool nonconvergence;
    /** Optional warm-start densities for the solver's first liquid / vapor density solves (<= 0:
     *  cold start through the global solver, the default).  PT_flash_mixtures sets them from the
     *  densities the stability test recorded (trial and feed roots, or the flash-first split): the cold
     *  global search can throw for an ordinary single-root phase, e.g. a near-pure supercritical vapor
     *  (H2 at 300 K) or humid air at 360-400 K ("One stationary point"). */
    CoolPropDbl rho_warm_liq_seed, rho_warm_vap_seed;
    PTflash_twophase_options()
      : Nstep_max(30),
        Nsteps(0),
        omega(_HUGE),
        rhomolar_liq(_HUGE),
        rhomolar_vap(_HUGE),
        pL(_HUGE),
        pV(_HUGE),
        p(_HUGE),
        T(_HUGE),
        beta(0.5),
        nonconvergence(false),
        rho_warm_liq_seed(-1),
        rho_warm_vap_seed(-1) {}
};

/**
 * @brief Isothermal-Isobaric (PT) two-phase flash solver
 *
 * Implements a hybrid solver using Successive Substitution (SS) with GDEM
 * acceleration for robust initialization, followed by a Second-Order Gibbs
 * energy minimization (Newton-Raphson) for rapid quadratic convergence.
 * K-factors are stored in log space to prevent overflow for wide-boiling mixtures.
 */
class PTflash_twophase
{
   public:
    double error_rms = _HUGE;
    bool logging = false;
    int Nsteps = 0;
    Eigen::MatrixXd J;
    Eigen::VectorXd r, err_rel;
    HelmholtzEOSMixtureBackend& HEOS;
    PTflash_twophase_options& IO;
    std::vector<SuccessiveSubstitutionStep> step_logger;

    PTflash_twophase(HelmholtzEOSMixtureBackend& HEOS, PTflash_twophase_options& IO) : HEOS(HEOS), IO(IO) {};

    /** \brief Call the Newton-Raphson Solver to solve the equilibrium conditions
         *
         * This solver must be passed reasonable guess values for the mole fractions,
         * densities, etc.  You may want to take a few steps of successive substitution
         * before you start with Newton Raphson.
         *
         */
    void solve();
    void solve_legacy();
    void solve_michelsen();

    /** \brief Build the arrays for the Newton-Raphson solve
         *
         * This method builds the Jacobian matrix, the sensitivity matrix, etc.
         *
         */
    void build_arrays();
};
};  // namespace SaturationSolvers

using SaturationSolvers::ScopedImposedPhase;  // also used by the stability and flash routines

namespace StabilityRoutines {

/// False when a nearly pure phase (composition w, molar density rho) sits between the saturated densities of its main
/// component below that component's Tc -- a spurious density root, not a phase.  liquid_only: also false for a vapor.
bool plausible_near_pure_density(const HelmholtzEOSMixtureBackend& HEOS, const std::vector<CoolPropDbl>& w, CoolPropDbl T, CoolPropDbl rho,
                                 bool liquid_only);

/** \brief Evaluate phase stability
     *
     * Implements Michelsen (1982) TPD stability analysis with successive substitution,
     * GDEM acceleration, and second-order quasi-Newton TPD minimization.
     * The legacy Gernert et al. (2014) algorithm is available via MIXTURE_STABILITY_ALGORITHM=0.
     */
class StabilityEvaluationClass
{
   protected:
    HelmholtzEOSMixtureBackend& HEOS;
    std::vector<double> lnK, K, K0, x, y, xL, xH;
    const std::vector<double>& z;
    double rhomolar_liq, rhomolar_vap, beta, tpd_liq, tpd_vap, DELTAG_nRT;
    double m_T,  ///< The temperature to be used (if specified, otherwise that from HEOS)
      m_p;       ///< The pressure to be used (if specified, otherwise that from HEOS)

   private:
    bool _stable;
    bool _uncertain;               ///< stability verdict was non-conclusive (minimize_tpd could not decide)
    bool _near_pure;               ///< the instability (if any) was found by a near-pure trial phase
    bool _guard_replaced;          ///< the instability (if any) relied on a root the #3448 guard replaced (feed or that trial)
    bool _feed_guard_replaced;     ///< the guard replaced the feed's density root in this test
    bool _trial_guard_replaced;    ///< the guard replaced a density root of the trial currently being evaluated
    bool _flash_first;             ///< the instability was found by the flash-first successive substitution
    bool _flash_first_enabled;     ///< run the flash-first successive substitution (on by default)
    bool _iterating_only = false;  ///< run only the iterating near-pure trials (off by default)
    bool _has_iterating = false;   ///< the critical temperatures of the feed call for the iterating near-pure trials
    bool _by_iterating = false;    ///< the instability (if any) was found by an iterating near-pure trial
    /// the instability was found by an opposite-branch trial (COO-193)
    bool _opposite_branch = false;
    bool debug;
    bool use_michelsen;

   public:
    StabilityEvaluationClass(HelmholtzEOSMixtureBackend& HEOS)
      : HEOS(HEOS),
        z(HEOS.get_mole_fractions_doubleref()),
        rhomolar_liq(-1),
        rhomolar_vap(-1),
        beta(-1),
        tpd_liq(10000),
        tpd_vap(100000),
        DELTAG_nRT(10000),
        m_T(-1),
        m_p(-1),
        _stable(false),
        _uncertain(false),
        _near_pure(false),
        _guard_replaced(false),
        _feed_guard_replaced(false),
        _trial_guard_replaced(false),
        _flash_first(false),
        _flash_first_enabled(true),
        debug(false),
        use_michelsen(get_config_int(MIXTURE_STABILITY_ALGORITHM) != 0) {};
    /** \brief Specify T&P, otherwise they are loaded the HEOS instance
         */
    void set_TP(double T, double p) {
        m_T = T;
        m_p = p;
    };
    /** \brief Calculate the liquid and vapor phase densities based on the guess values
         */
    void rho_TP_w_guesses();
    /** \brief Calculate the liquid and vapor phase densities using the global analysis
         */
    void rho_TP_global();
    /** \brief Calculate the liquid and vapor phase densities based on SRK, with Peneloux volume translation afterwards
         */
    void rho_TP_SRK_translated();

    /** \brief Calculate trial compositions
         */
    void trial_compositions();
    /** \brief Successive substitution
         */
    void successive_substitution(int num_steps);

    /** \brief Check stability
         * 1. Check stability by looking at tpd', tpd'' and \f$ \Delta G/(nRT)\f$
         * 2. Do a full TPD analysis
         */
    void check_stability();
    /** \brief Legacy stability check from Gernert et al. (2014) */
    void check_stability_legacy();
    /** \brief Michelsen (1982) stability check */
    void check_stability_michelsen();

    /** \brief Second-order TPD minimization in alpha variables (Michelsen 1982a, Eq. 25-27)
     *
     * Transforms to alpha_i = 2*sqrt(Y_i) for improved Hessian conditioning,
     * then applies Hebden's trust-region quasi-Newton method.
     *
     * @param Y Trial composition (unnormalized mole numbers); updated in place
     * @param ln_f_z Feed fugacity values: ln(z_i) + ln(phi_i(z))
     * @param the_T Temperature [K]
     * @param the_p Pressure [Pa]
     * @param is_unstable Set to true if TPD minimum is negative
     * @return true if minimization succeeded, false on solver failure
     */
    bool minimize_tpd(std::vector<CoolPropDbl>& Y, const std::vector<CoolPropDbl>& ln_f_z, CoolPropDbl the_T, CoolPropDbl the_p, bool& is_unstable,
                      CoolPropDbl rho_start = -1);

    /** \brief Set which stability routine to use */
    void set_use_michelsen(bool value) {
        use_michelsen = value;
    }

    /** \brief Return best estimate for the stability of the point
         */
    bool is_stable() {
        if (!use_michelsen) {
            // Legacy path needs trial compositions and a few SS steps
            // before check_stability_legacy() can evaluate TPD
            trial_compositions();
            successive_substitution(3);
        }
        check_stability();
        return _stable;
    }
    /// True when the stability verdict was non-conclusive (e.g. minimize_tpd could not
    /// find an acceptable step) rather than a clean "stable".  The caller should then
    /// attempt a verified two-phase split instead of trusting the fail-open "stable".
    bool is_uncertain() const {
        return _uncertain;
    }
    /// True when the instability was found by a NEAR-PURE trial phase (wide-boiling feed): the
    /// incipient phase is small and nearly pure, so the split is stiff (beta near 0 or 1) and the
    /// caller should refine and verify it rather than hand it straight to the Newton solver.
    bool unstable_by_near_pure_trial() const {
        return !_stable && _near_pure;
    }
    /// True when the instability was found by the flash-first successive substitution (before the trial
    /// search): get_liq / get_vap then return the split phases, with their densities, and get_beta() the
    /// split's vapor fraction -- a better start for the phase-split solver than a trial phase.
    bool unstable_by_flash_first() const {
        return !_stable && _flash_first;
    }
    double get_beta() const {
        return beta;
    }
    /// Switch the flash-first successive substitution off (or back on) for the next is_stable() call: the
    /// flash retries the trial search when the split solver cannot follow a flash-first split.  The tester
    /// is constructed per flash, so the setting does not outlive that flash.
    void set_flash_first_enabled(bool enabled) {
        _flash_first_enabled = enabled;
    }
    /// Run only the iterating near-pure trials in the next is_stable() call (COO-256): the flash retries with
    /// them when no split could be converged from another trial.
    void set_iterating_trials_only(bool enabled) {
        _iterating_only = enabled;
    }
    /// True when the instability was found by an iterating near-pure trial (COO-256)
    [[nodiscard]] bool unstable_by_iterating_trial() const {
        return !_stable && _by_iterating;
    }
    /// True when such a retry can bring something new: the feed has iterating near-pure trials, and the
    /// instability was found by something else.  Refers to the last is_stable() call.
    [[nodiscard]] bool iterating_trials_untried() const {
        return _has_iterating && !_by_iterating;
    }
    /// True when an instability was found that the stability test would not have reached before the
    /// near-pure trials, the opposite-branch trials and the #3448 density guard existed: found by a near-pure or an
    /// opposite-branch trial, or relying on a
    /// density root the guard replaced -- the feed's, or one of the trial that found the instability
    /// (a replacement in another trial does not count).  The flash treats a split-solver failure on such
    /// an EXTRA verdict softly (recover, else single phase) instead of throwing where it used to answer.
    bool unstable_beyond_baseline() const {
        return !_stable && (_near_pure || _guard_replaced || _opposite_branch);
    }
    /// Accessor for liquid-phase composition and density
    void get_liq(std::vector<double>& x, double& rhomolar) {
        x = this->x;
        rhomolar = rhomolar_liq;
    }
    /// Accessor for vapor-phase composition and density
    void get_vap(std::vector<double>& y, double& rhomolar) {
        y = this->y;
        rhomolar = rhomolar_vap;
    }
};

}; /* namespace StabilityRoutines*/

}; /* namespace CoolProp*/

#endif
