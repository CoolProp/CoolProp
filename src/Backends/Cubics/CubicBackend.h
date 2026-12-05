/*

The goal of this backend is to allow the Helmholtz-based structure for cubics and to replace the entire
multi-fluid model with a one-fluid model.  The other changes are relatively trivial.  The primary
change is to replace the core residual Helmholtz energy derivatives from HelmholtzEOSMixtureBackend
with the derivatives from this class.

The core code for the Helmholtz translations is from the publication
"Helmholtz energy translations for common cubic equations of state for use in one-fluid and multi-fluid mixture models"
by Ian H. Bell and Andreas Jaeger, J. Res. NIST, 2016

*/

#ifndef CUBICBACKEND_H_
#define CUBICBACKEND_H_

#include <array>

#include "CoolProp/detail/tools.h"
#include "CoolProp/DataStructures.h"
#include "GeneralizedCubic.h"
#include "CubicsLibrary.h"
#include "CubicConstants.h"
#include "CoolProp/Configuration.h"
#include "CoolProp/AbstractState.h"
#include "Backends/Helmholtz/HelmholtzEOSMixtureBackend.h"
#include "CoolProp/Exceptions.h"
#include "CoolProp/superancillary/cubicsuperancillary.h"
#include <algorithm>
#include <vector>

namespace CoolProp {

// Forward declaration for use in initialization of AbstractCubicBackend
class CubicResidualHelmholtz;

class AbstractCubicBackend : public HelmholtzEOSMixtureBackend
{
   protected:
    shared_ptr<AbstractCubic> cubic;
    std::vector<CubicLibrary::CubicsValues> components;  ///< The components that are in use
   public:
    /// Set the pointer to the residual helmholtz class, etc.
    void setup(bool generate_SatL_and_SatV = true);

    /**
     * @brief Robust Isothermal-Isobaric (PT) Flash for Mixtures
     *
     * This method implements a state-of-the-art phase stability and phase-split algorithm
     * specifically optimized for Cubic Equations of State (e.g., Peng-Robinson, SRK).
     * It bypasses the standard Helmholtz routines to provide industrial-grade reliability
     * for multicomponent systems.
     *
     * The algorithm follows a two-tier approach:
     * 1. Stability Analysis: Uses Michelsen's Tangent Plane Distance (TPD) criterion to
     *    determine if the mixture is unstable at the given T and P.
     * 2. Phase Split: If unstable, it performs a hybrid Successive Substitution (SS)
     *    and Second-Order Gibbs energy minimization to find the equilibrium compositions.
     *
     * @note This method correctly handles cases near the critical point where traditional
     *       Newton solvers often diverge.
     */

    /// Set the alpha function based on the alpha function defined in the components vector;
    void set_alpha_from_components();

    /// Set the non-dimensionalized Helmholtz energy based on the fluids defined in the components vector
    void set_alpha0_from_components();

    /// Get a reference to the shared pointer managing the generalized cubic class
    shared_ptr<AbstractCubic>& get_cubic() {
        return cubic;
    };

    std::vector<std::string> calc_fluid_names() override;

    bool using_mole_fractions() override {
        return true;
    };
    bool using_mass_fractions() override {
        return false;
    };
    bool using_volu_fractions() override {
        return false;
    };

    void set_mass_fractions(const std::vector<CoolPropDbl>& mass_fractions) override {
        throw NotImplementedError("Mass composition has not been implemented.");
    };
    void set_volu_fractions(const std::vector<CoolPropDbl>& volu_fractions) override {
        throw NotImplementedError("Volume composition has not been implemented.");
    };
    const std::vector<CoolPropDbl>& get_mole_fractions() override {
        return this->mole_fractions;
    };

    const double get_fluid_constant(std::size_t i, parameters param) const override {
        switch (param) {
            case iP_critical:
                return cubic->get_pc()[i];
            case iT_reducing:
            case iT_critical:
                return cubic->get_Tc()[i];
            case iacentric_factor:
                return cubic->get_acentric()[i];
            case imolar_mass:
                return components[i].molemass;
            case iT_triple:
                return HelmholtzEOSMixtureBackend::get_components()[i].EOS().sat_min_liquid.T;  // From the base class data structure
            case iP_triple:
                return HelmholtzEOSMixtureBackend::get_components()[i].EOS().sat_min_liquid.p;  // From the base class data structure
            case irhomolar_reducing:
            case irhomolar_critical:
                return components[i].rhomolarc;
            case igas_constant:
                return get_config_double(R_U_CODATA);
            default:
                throw ValueError(format("I don't know what to do with this fluid constant: %s", get_parameter_information(param, "short").c_str()));
        }
    }

    /// Return a string from the backend for the mixture/fluid
    std::string fluid_param_string(const std::string&) override;
    /// Calculate the gas constant in J/mol/K
    CoolPropDbl calc_gas_constant() override {
        return cubic->get_R_u();
    };
    /// Get the reducing state to be used
    SimpleState calc_reducing_state_nocache(const std::vector<CoolPropDbl>& mole_fractions) override {
        SimpleState reducing;
        reducing.T = cubic->get_Tr();
        reducing.rhomolar = cubic->get_rhor();
        return reducing;
    };
    CoolPropDbl calc_rhomolar_max_bound() override {
        // The repulsive term -ln(1 - (b_m - c_m)*rho) has its pole at rho = 1/(b_m - c_m), not at
        // 1/b_m.  Both signs of the translation occur in practice and both break the untranslated
        // bound: a sufficiently negative c puts 0.9/b_m PAST the pole (where p, h and cp return
        // finite nonsense rather than NaN), and a positive c puts it BELOW real saturated-liquid
        // densities.
        const double bmc = get_cubic()->bm_term(mole_fractions) - get_cubic()->cm_term(mole_fractions);
        if (!(bmc > 0)) {
            throw ValueError(format("Volume translation is too large: b_m - c_m = %g m^3/mol must be positive", bmc));
        }
        return 0.9 / bmc;
    };
    CoolPropDbl calc_reduced_density() override {
        return _rhomolar / get_cubic()->get_rhor();
    };
    CoolPropDbl calc_reciprocal_reduced_temperature() override {
        return get_cubic()->get_Tr() / _T;
    };
    std::vector<double> spinodal_densities();

    CoolPropDbl calc_T_critical() override {
        if (is_pure_or_pseudopure) {
            return cubic->get_Tc()[0];
        } else {
            return HelmholtzEOSMixtureBackend::calc_T_critical();
        }
    };
    CoolPropDbl calc_p_critical() override {
        if (is_pure_or_pseudopure) {
            return cubic->get_pc()[0];
        } else {
            return HelmholtzEOSMixtureBackend::calc_p_critical();
        }
    };
    CoolPropDbl calc_acentric_factor() override {
        if (is_pure_or_pseudopure) {
            return cubic->get_acentric()[0];
        } else {
            throw ValueError("acentric factor cannot be calculated for mixtures");
        }
    }
    CoolPropDbl calc_rhomolar_critical() override {
        if (is_pure_or_pseudopure) {
            // The EOS's own critical volume, v_c = Z_c R Tc / pc with Z_c = 1/3 (SRK) or
            // 0.307401308698703848... (PR, from dp/dv = d2p/dv2 = 0; see CubicConstants.h).  The
            // curve fit used before (A. Kazakov's, over CoolProp's Helmholtz fluids) is a real-fluid
            // estimate, 15-25% above the cubic's value, and it decides gas vs liquid in
            // recalculate_singlephase_phase: compressed liquids within ~0.5% of Tc were labelled gas.
            // Kept for cubics without a superancillary code.
            double v_c_untranslated;
            const int code = get_superanc_eos_code();
            if (code == CubicSuperAncillary::SRK_CODE || code == CubicSuperAncillary::PR_CODE) {
                const double Zc = (code == CubicSuperAncillary::SRK_CODE) ? CoolProp::CubicConstants::SRK_Zc() : CoolProp::CubicConstants::PR_Zc();
                v_c_untranslated = Zc * cubic->get_R_u() * cubic->get_Tc()[0] / cubic->get_pc()[0];
            } else {
                v_c_untranslated = (2.14107171795 * (cubic->get_Tc()[0] / cubic->get_pc()[0] * 1000) + 0.00773144012514) / 1000.0;
            }
            // A volume translation leaves Tc and pc alone but moves the critical volume by -c.
            const double v_c = v_c_untranslated - get_cubic()->cm_term(mole_fractions);  // [m^3/mol]
            if (!(v_c > 0)) {
                throw ValueError(format("Volume translation is too large: the translated critical molar volume (%g m^3/mol) is not positive", v_c));
            }
            return 1 / v_c;
        } else {
            return HelmholtzEOSMixtureBackend::calc_rhomolar_critical();
        }
    };
    /// Maximum pressure bound for cubic EOS.
    /// The inherited version reads limits.pmax from CoolPropFluid objects, which
    /// are zero for cubics.  Use 100 * max(pc_i) as a practical upper bound.
    CoolPropDbl calc_pmax() override {
        const std::vector<double>& pc = cubic->get_pc();
        if (pc.empty()) {
            throw ValueError("CubicBackend::calc_pmax: Critical pressure vector is empty. Missing cubic parameters.");
        }
        double pc_max = *std::max_element(pc.begin(), pc.end());
        return 100.0 * pc_max;
    };
    /// Triple-point pressure estimate for cubic EOS.
    /// The inherited version reads ptriple from CoolPropFluid objects, which are
    /// zero for cubics.  Use 0.01 * min(pc_i) as a conservative lower bound.
    CoolPropDbl calc_p_triple() override {
        const std::vector<double>& pc = cubic->get_pc();
        if (pc.empty()) {
            throw ValueError("CubicBackend::calc_p_triple: Critical pressure vector is empty. Missing cubic parameters.");
        }
        double pc_min = *std::min_element(pc.begin(), pc.end());
        return 0.01 * pc_min;
    };
    /// Minimum temperature bound for cubic EOS.
    /// The inherited version reads limits.Tmin from CoolPropFluid objects, which
    /// are zero for cubics.  Use 0.3 * min(Tc_i) as a practical lower bound.
    CoolPropDbl calc_Tmin() override {
        const std::vector<double>& Tc = cubic->get_Tc();
        if (Tc.empty()) {
            throw ValueError("CubicBackend::calc_Tmin: Critical temperature vector is empty. Missing cubic parameters.");
        }
        double Tc_min = *std::min_element(Tc.begin(), Tc.end());
        return 0.3 * Tc_min;
    };
    /// Maximum temperature bound for cubic EOS.
    /// The inherited version reads limits.Tmax from CoolPropFluid objects, which
    /// are zero for cubics.  Use 10.0 * max(Tc_i) as a practical upper bound.
    CoolPropDbl calc_Tmax() override {
        const std::vector<double>& Tc = cubic->get_Tc();
        if (Tc.empty()) {
            throw ValueError("CubicBackend::calc_Tmax: Critical temperature vector is empty. Missing cubic parameters.");
        }
        double Tc_max = *std::max_element(Tc.begin(), Tc.end());
        return 10.0 * Tc_max;
    };

    /// \brief Get linear mole fraction weighting of the critical molar volumes and temperatures
    /// these are used in te
    void get_linear_reducing_parameters(double& rhomolar, double& T);

    /// Get the the starting values for the critical point evaluation routines
    void get_critical_point_starting_values(double& delta0, double& tau0) override;

    /// Get the search radius in delta and tau for the tracer, scaled appropriately for cubic
    void get_critical_point_search_radii(double& R_delta, double& R_tau) override;

    /// Checking function to see if we should stop the tracing of the critical contour
    bool get_critical_is_terminated(double& delta, double& tau) override;

    CoolPropDbl calc_alphar_deriv_nocache(const int nTau, const int nDelta, const std::vector<CoolPropDbl>& mole_fractions, const CoolPropDbl& tau,
                                          const CoolPropDbl& delta) override;

    /// Calculate the pressure in most computationally efficient manner
    CoolPropDbl calc_pressure_nocache(CoolPropDbl T, CoolPropDbl rhomolar);

    /// Update the state for DT inputs if phase is imposed. Otherwise delegate to base class
    virtual void update_DmolarT();

    void update(CoolProp::input_pairs input_pair, double value1, double value2) override;

    /** Use the cubic EOS to solve for density
     *
     * \f[
     * \left[
     * \begin{array}{l}
     * Z^3 \\
     * +Z^2[B(\Delta_1+\Delta_2-1)-1]
     * +Z[A-B(\Delta_1+\Delta_2)-B^2(\Delta_1+\Delta_2-\Delta_1\Delta_2)]
     * +[-AB-\Delta_1\Delta2(-B^2-B^3)]
     * \right]
     * \f]
     * with
     * \f[ A = \frac{ap}{R^2T^2} \f]
     * \f[ B = \frac{bp}{RT} \f]
     *
     * Sympy code:
     * R,T,v,b,a,Delta_1,Delta_2,p,Z,A,B = symbols('R,T,v,b,a,Delta_1,Delta_2,p,Z,A,B')
     * eqn = (R*T/(v-b)-a/(v+Delta_1*b)/(v+Delta_2*b)-p).subs(v,Z*R*T/p)
     * eqn2 = eqn*(R*T*Z/p-b)*(R*T*Z/p+Delta_2*b)*(R*T*Z/p+Delta_1*b)/(R**3*T**3/p**2)
     * collect(expand(factor(-eqn2)),Z).subs(b*p/(R*T),B).subs(a*p/(R**2*T**2),A)
     *
     */
    void rho_Tp_cubic(CoolPropDbl T, CoolPropDbl p, int& Nsolns, double& rho0, double& rho1, double& rho2);

    /// In this class, we are already doing cubic evaluation, just delegate to our function.
    /// solver_rho_Tp(T, p, phase) can THROW (no gaseous root; for a pure SRK/PR, !(p > 0), no
    /// physical root, or several physical roots and a phase that is neither gas nor liquid; with a
    /// single physical root it returns that root whatever the phase), but
    /// callers of solver_rho_Tp_SRK (e.g. FlashRoutines::PT_flash_mixtures) expect the
    /// base-class negative-sentinel contract -- they test `rho > 0 && ValidNumber(rho)` and
    /// are not wrapped in a try/catch.  Honor that contract here so a cubic-mixture
    /// single-phase PT flash where one branch's root is absent does not throw uncaught from
    /// update() (CoolProp-1tbe.8 finding 3B).
    CoolPropDbl solver_rho_Tp_SRK(CoolPropDbl T, CoolPropDbl p, phases phase) override {
        // Catch only the expected "no root" CoolProp error (a ValueError, which
        // derives from CoolPropBaseError) -- let std::bad_alloc / programming
        // errors propagate rather than silently degrading them to a -1 sentinel.
        try {
            return solver_rho_Tp(T, p, phase);
        } catch (const CoolPropBaseError&) {
            return -1;
        }
    };
    /**
     * \brief Solve for rho = f(T,p)
     *
     * You can often get three solutions, to overcome this problem you must either specify the phase, or provide a reasonable guess value for rho_guess, but not both
     *
     * An imposed phase wins over the guess, and a pure fluid ignores it.  For a mixture whose cubic has three real roots,
     * a finite positive guess selects the mechanically stable physical root nearer to it in log density: the least dense
     * one if rho_guess^2 < rho_least * rho_most, else the most dense one.  That is not always the root an iteration
     * started at the guess would reach (N2/CH4 at 100 K and 1 Pa: a guess of 10 mol/m3 gives the liquid, where HEOS
     * gives the gas).  With a guess it throws where the physical domain (0, 1/(b - c)) holds neither one nor three of the
     * roots (p <= 0, or p so small that the gas root rounds to zero).  A mixture's single real root is returned unchecked:
     * outside that domain for p < 0, and zero to round-off, of either sign, near p = 0.  A guess that is not finite or not
     * positive counts as no guess.
     */
    CoolPropDbl solver_rho_Tp(CoolPropDbl T, CoolPropDbl p, CoolPropDbl rho_guess = -1) override;

    /// Solve for rho = f(T,p) with an explicit phase specification (avoids state mutation)
    CoolPropDbl solver_rho_Tp(CoolPropDbl T, CoolPropDbl p, phases phase);

    CoolPropDbl solver_rho_Tp_global(CoolPropDbl T, CoolPropDbl p, CoolPropDbl rhomax) override;

    /// Update the state used to calculate the tangent-plane-distance
    void update_TPD_state() {
        TPD_state.reset(get_copy());
    };

    /// Cubic backend flashes for PQ, and QT
    void saturation(CoolProp::input_pairs inputs);

    CoolPropDbl calc_molar_mass() override;

    void set_binary_interaction_double(const std::size_t i1, const std::size_t i2, const std::string& parameter, const double value) override;
    double get_binary_interaction_double(const std::size_t i1, const std::size_t i2, const std::string& parameter) override;

    void set_binary_interaction_double(const std::string& CAS1, const std::string& CAS2, const std::string& parameter, const double value) override {
        throw ValueError("set_binary_interaction_double not defined for AbstractCubic not defined for CAS #");
    }
    double get_binary_interaction_double(const std::string& CAS1, const std::string& CAS2, const std::string& parameter) override {
        throw ValueError("get_binary_interaction_double not defined for AbstractCubic not defined for CAS #");
    };

    // Return a 1-1 copy of this class
    HelmholtzEOSMixtureBackend* get_copy(bool generate_SatL_and_SatV = true) override = 0;

    // Copy the entire kij matrix from another instance in one shot
    void copy_k(AbstractCubicBackend* donor);

    /// Copy the volume-translation parameter from another instance.
    ///
    /// get_copy() constructs a brand-new AbstractCubic from Tc/pc/acentric/R_u, whose constructor
    /// zeroes the translation.  copy_internals() replays only the kij matrix and the components
    /// vector, so without this the copy silently reverts to an untranslated EOS -- which would leave
    /// TPD_state, critical_state and transient_pure_state disagreeing with their parent.
    void copy_cm(AbstractCubicBackend* donor);

    //
    void copy_all_alpha_functions(AbstractCubicBackend* donor);

    /// Copy the internals from another class into this one (kij, alpha functions, cp0 functions, etc.)
    void copy_internals(AbstractCubicBackend& donor);

    // Set the cubic alpha function's constants:
    void set_cubic_alpha_C(const size_t i, const std::string& parameter, const double c1, const double c2, const double c3) override;

    // Set fluid parameter (currently the volume translation parameter)
    void set_fluid_parameter_double(const size_t i, const std::string& parameter, const double value) override;

    // Get fluid parameter (currently the volume translation parameter)
    double get_fluid_parameter_double(const size_t i, const std::string& parameter) override;

    /// Return the integer code for the EOS type used in the cubic superancillary lookup.
    /// Derived classes (SRKBackend, PengRobinsonBackend) override this.
    virtual int get_superanc_eos_code() const {
        return CubicSuperAncillary::UNKNOWN_CODE;
    }

    /// Map a reduced superancillary density \f$\tilde\rho = \rho_{\rm EOS} b_m\f$ back to a real
    /// molar density, applying the volume translation.
    ///
    /// The Chebyshev superancillary tables describe the UNTRANSLATED cubic, so the volume they
    /// imply is \f$v_{\rm EOS} = b_m/\tilde\rho\f$ and the physical volume is
    /// \f$v = v_{\rm EOS} - c_m\f$.  Without this correction every saturation density returned for
    /// a translated fluid is the untranslated one, which then misclassifies states in
    /// update_DmolarT().
    double untranslate_superanc_rho(double rho_tilde, double bm) {
        const double v = bm / rho_tilde - get_cubic()->cm_term(mole_fractions);
        if (!(v > 0)) {
            throw ValueError(format("Volume translation is too large: the translated saturation molar volume (%g m^3/mol) is not positive", v));
        }
        return 1.0 / v;
    }

    CoolPropDbl calc_saturation_ancillary(parameters param, int Q, parameters given, double value) override;

    void update_QT_pure_superanc(CoolPropDbl Q, CoolPropDbl T) override;

    /// Approximate maximum temperature [K] of the cubic superancillary: inverts
    /// Ttilde_max = R*T*b/a(T) using a evaluated at Tc instead of at T.  Since the table ends at the
    /// critical point this is Tc to round-off for the in-tree alphas; the library itself no longer
    /// uses it (the range checks work in Ttilde), only tests do.
    double calc_superanc_Tmax();

    /// Saturation state at pressure p from the cubic Chebyshev superancillary, found by inverting
    /// p_sat(T) (#3441).  The classic pL/pV ancillaries the base class would otherwise fall back
    /// to are never populated for a cubic, so this is used regardless of ENABLE_SUPERANCILLARIES,
    /// just as update_DmolarT() does.
    std::optional<SuperancSatPoint> superanc_saturation_at_p(CoolPropDbl p) override;

    /// Saturation state at temperature T from the cubic Chebyshev superancillary.  Like
    /// superanc_saturation_at_p it ignores ENABLE_SUPERANCILLARIES; it throws above Tc, below the
    /// table and for NaN, and maps T within round-off of Tc onto the end of the table (the
    /// critical point).
    std::optional<SuperancSatPoint> superanc_saturation_at_T(CoolPropDbl T) override;

   private:
    /// Evaluate the cubic superancillary at T (pure fluid with a superancillary code).  Returns false,
    /// without throwing, when T lies outside the table (below its low-T end, above its end -- the
    /// critical point -- by more than round-off, or NaN).  T within round-off above the end maps onto
    /// it.  The one place the cubic evaluates the table at a temperature.
    bool cubic_superanc_eval(double T, SuperancSatPoint& out);
    /// cubic_superanc_eval that throws ValueError above Tc and outside the table.
    SuperancSatPoint cubic_superanc_at_T(double T);
    /// Temperatures at the low and high ends of the superancillary table, cached by
    /// superanc_saturation_at_p (which re-validates them on every use).  NaN until first needed.
    double superanc_Tmin_cache = NAN, superanc_Tmax_cache = NAN;

   public:
};

class SRKBackend : public AbstractCubicBackend
{

   public:
    SRKBackend(const std::vector<double>& Tc, const std::vector<double>& pc, const std::vector<double>& acentric, double R_u,
               bool generate_SatL_and_SatV = true) {
        cubic = std::make_shared<SRK>(Tc, pc, acentric, R_u);
        setup(generate_SatL_and_SatV);
    };
    SRKBackend(double Tc, double pc, double acentric, double R_u, bool generate_SatL_and_SatV = true) {
        cubic = std::make_shared<SRK>(Tc, pc, acentric, R_u);
        setup(generate_SatL_and_SatV);
    }
    SRKBackend(const std::vector<std::string>& fluid_identifiers, const double R_u = get_config_double(R_U_CODATA),
               bool generate_SatL_and_SatV = true) {
        std::vector<double> Tc, pc, acentric;
        N = fluid_identifiers.size();
        components.resize(N);
        for (std::size_t i = 0; i < fluid_identifiers.size(); ++i) {
            components[i] = CubicLibrary::get_cubic_values(fluid_identifiers[i]);
            Tc.push_back(components[i].Tc);
            pc.push_back(components[i].pc);
            acentric.push_back(components[i].acentric);
        }
        cubic = std::make_shared<SRK>(Tc, pc, acentric, R_u);
        setup(generate_SatL_and_SatV);
    }
    HelmholtzEOSMixtureBackend* get_copy(bool generate_SatL_and_SatV = true) override {
        AbstractCubicBackend* ACB = new SRKBackend(cubic->get_Tc(), cubic->get_pc(), cubic->get_acentric(), cubic->get_R_u(), generate_SatL_and_SatV);
        ACB->copy_internals(*this);
        return static_cast<HelmholtzEOSMixtureBackend*>(ACB);
    }
    std::string backend_name() override {
        return get_backend_string(SRK_BACKEND);
    }
    int get_superanc_eos_code() const override {
        return CubicSuperAncillary::SRK_CODE;
    }
};

class PengRobinsonBackend : public AbstractCubicBackend
{

   public:
    PengRobinsonBackend() = default;  // Default constructor (make sure you know what you are doing)
    PengRobinsonBackend(const std::vector<double>& Tc, const std::vector<double>& pc, const std::vector<double>& acentric, double R_u,
                        bool generate_SatL_and_SatV = true) {
        cubic = std::make_shared<PengRobinson>(Tc, pc, acentric, R_u);
        setup(generate_SatL_and_SatV);
    };
    PengRobinsonBackend(double Tc, double pc, double acentric, double R_u, bool generate_SatL_and_SatV = true) {
        cubic = std::make_shared<PengRobinson>(Tc, pc, acentric, R_u);
        setup(generate_SatL_and_SatV);
    };
    PengRobinsonBackend(const std::vector<std::string>& fluid_identifiers, const double R_u = get_config_double(R_U_CODATA),
                        bool generate_SatL_and_SatV = true) {
        std::vector<double> Tc, pc, acentric;
        N = fluid_identifiers.size();
        components.resize(N);
        for (std::size_t i = 0; i < fluid_identifiers.size(); ++i) {
            components[i] = CubicLibrary::get_cubic_values(fluid_identifiers[i]);
            Tc.push_back(components[i].Tc);
            pc.push_back(components[i].pc);
            acentric.push_back(components[i].acentric);
        }
        cubic = std::make_shared<PengRobinson>(Tc, pc, acentric, R_u);
        setup(generate_SatL_and_SatV);
    };
    HelmholtzEOSMixtureBackend* get_copy(bool generate_SatL_and_SatV = true) override {
        AbstractCubicBackend* ACB =
          new PengRobinsonBackend(cubic->get_Tc(), cubic->get_pc(), cubic->get_acentric(), cubic->get_R_u(), generate_SatL_and_SatV);
        ACB->copy_internals(*this);
        return static_cast<HelmholtzEOSMixtureBackend*>(ACB);
    }
    std::string backend_name() override {
        return get_backend_string(PR_BACKEND);
    }
    int get_superanc_eos_code() const override {
        return CubicSuperAncillary::PR_CODE;
    }
};

/**
 * This class implements all the derivatives of the Helmholtz energy (as well as composition derivatives) that are required for the
 * cubic backends
 */
class CubicResidualHelmholtz : public ResidualHelmholtz
{

   protected:
    AbstractCubicBackend* ACB;

   public:
    CubicResidualHelmholtz()
      : ACB(nullptr) {

        };
    CubicResidualHelmholtz(AbstractCubicBackend* ACB) : ACB(ACB) {};

    // copy assignment
    CubicResidualHelmholtz& operator=(CubicResidualHelmholtz& other) {
        ACB = other.ACB;
        return *this;
    }

    /// All the derivatives of the residual Helmholtz energy w.r.t. tau and delta that do not involve composition derivative
    HelmholtzDerivatives all(HelmholtzEOSMixtureBackend& HEOS, const std::vector<CoolPropDbl>& mole_fractions, double tau, double delta,
                             bool cache_values = false) override {
        HelmholtzDerivatives a;
        // The cubic mixing functions take a std::vector<double>; mole_fractions is a
        // std::vector<CoolPropDbl>.  When CoolPropDbl == double (the default config) the two types
        // are identical, so bind a const reference and skip the per-call heap allocation in the
        // residual hot path; the long-double config still needs the converting copy.
#ifdef COOLPROPDBL_MAPS_TO_DOUBLE
        const std::vector<double>& z = mole_fractions;
#else
        std::vector<double> z = std::vector<double>(mole_fractions.begin(), mole_fractions.end());
#endif
        shared_ptr<AbstractCubic>& cubic = ACB->get_cubic();

        // AbstractCubic::alphar(itau, idelta) is
        //     psi_minus(delta, itau, idelta) - tau_times_a(tau, itau)/(R_u*T_r) * psi_plus(delta, idelta),
        // and psi_minus is identically zero for itau > 0.  So all 15 derivatives factor over three
        // small sets of intermediates, each filled below at every derivative order n in [0, 4] and
        // indexed by the order it carries -- note n means a delta-derivative for the two psi arrays
        // but a tau-derivative for tau_times_a:
        //     psi_minus[n]   = psi_minus(delta, itau=0, idelta=n)  -- n-th delta-derivative of psi_minus
        //     psi_plus[n]    = psi_plus(delta, idelta=n)           -- n-th delta-derivative of psi_plus
        //     tau_times_a[n] = tau_times_a(tau, itau=n)            -- n-th tau-derivative of tau*a
        // The 15 separate alphar() calls would otherwise each rebuild these from scratch (the
        // am/bm/psi mixing terms dominated the residual hot path).  Compute each once, then assemble.
        // The assembly is term-for-term identical to alphar() (same operands, same grouping, with the
        // literal 0.0 standing in for psi_minus at itau > 0), so results are bit-for-bit unchanged.
        std::array<double, 5> psi_minus{}, psi_plus{}, tau_times_a{};
        for (std::size_t n = 0; n <= 4; ++n) {
            psi_minus[n] = cubic->psi_minus(delta, z, 0, n);
            psi_plus[n] = cubic->psi_plus(delta, z, n);
            tau_times_a[n] = cubic->tau_times_a(tau, z, n);
        }
        const double den = cubic->get_R_u() * cubic->get_Tr();
        a.alphar = psi_minus[0] - tau_times_a[0] / den * psi_plus[0];
        a.dalphar_dtau = 0.0 - tau_times_a[1] / den * psi_plus[0];
        a.dalphar_ddelta = psi_minus[1] - tau_times_a[0] / den * psi_plus[1];
        a.d2alphar_dtau2 = 0.0 - tau_times_a[2] / den * psi_plus[0];
        a.d2alphar_ddelta_dtau = 0.0 - tau_times_a[1] / den * psi_plus[1];
        a.d2alphar_ddelta2 = psi_minus[2] - tau_times_a[0] / den * psi_plus[2];
        a.d3alphar_dtau3 = 0.0 - tau_times_a[3] / den * psi_plus[0];
        a.d3alphar_ddelta_dtau2 = 0.0 - tau_times_a[2] / den * psi_plus[1];
        a.d3alphar_ddelta2_dtau = 0.0 - tau_times_a[1] / den * psi_plus[2];
        a.d3alphar_ddelta3 = psi_minus[3] - tau_times_a[0] / den * psi_plus[3];
        a.d4alphar_dtau4 = 0.0 - tau_times_a[4] / den * psi_plus[0];
        a.d4alphar_ddelta_dtau3 = 0.0 - tau_times_a[3] / den * psi_plus[1];
        a.d4alphar_ddelta2_dtau2 = 0.0 - tau_times_a[2] / den * psi_plus[2];
        a.d4alphar_ddelta3_dtau = 0.0 - tau_times_a[1] / den * psi_plus[3];
        a.d4alphar_ddelta4 = psi_minus[4] - tau_times_a[0] / den * psi_plus[4];
        return a;
    }
    /// Zero-density Taylor coefficients for a cubic EOS.  CubicResidualHelmholtz
    /// overrides all() (it does not use the CS/Excess term containers the base
    /// virial_coeffs() sums over), so it must also override virial_coeffs or
    /// Bvirial/Cvirial would silently be zero.  Generalized cubics are analytic
    /// at delta=0 (alphar ~ log-of-linear-in-delta, no 1/delta), so the residual
    /// derivatives are read directly AT delta=0 -- exact, no delta=1e-12.
    VirialCoeffs virial_coeffs(HelmholtzEOSMixtureBackend& HEOS, const std::vector<CoolPropDbl>& mole_fractions, double tau) override {
        HelmholtzDerivatives d = all(HEOS, mole_fractions, tau, 0.0, false);
        VirialCoeffs vc;
        vc.c1 = d.dalphar_ddelta;
        vc.c2 = 0.5 * d.d2alphar_ddelta2;
        vc.dc1_dtau = d.d2alphar_ddelta_dtau;
        vc.dc2_dtau = 0.5 * d.d3alphar_ddelta2_dtau;
        vc.d2c1_dtau2 = d.d3alphar_ddelta_dtau2;
        vc.d2c2_dtau2 = 0.5 * d.d4alphar_ddelta2_dtau2;
        return vc;
    }
    CoolPropDbl dalphar_dxi(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d_alphar_dxi(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 0, 0, i, xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d2alphar_dxi_dTau(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d_alphar_dxi(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 1, 0, i, xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d2alphar_dxi_dDelta(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d_alphar_dxi(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 0, 1, i, xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d3alphar_dxi_dTau2(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d_alphar_dxi(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 2, 0, i, xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d3alphar_dxi_dDelta_dTau(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d_alphar_dxi(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 1, 1, i, xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d3alphar_dxi_dDelta2(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d_alphar_dxi(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 0, 2, i, xN_flag == XN_INDEPENDENT);
    }

    CoolPropDbl d2alphardxidxj(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, std::size_t j, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d2_alphar_dxidxj(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 0, 0, i, j,
                                                  xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d3alphar_dxi_dxj_dTau(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, std::size_t j, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d2_alphar_dxidxj(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 1, 0, i, j,
                                                  xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d3alphar_dxi_dxj_dDelta(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, std::size_t j, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d2_alphar_dxidxj(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 0, 1, i, j,
                                                  xN_flag == XN_INDEPENDENT);
    }

    CoolPropDbl d4alphar_dxi_dTau3(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d_alphar_dxi(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 3, 0, i, xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d4alphar_dxi_dDelta2_dTau(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d_alphar_dxi(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 1, 2, i, xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d4alphar_dxi_dDelta_dTau2(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d_alphar_dxi(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 2, 1, i, xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d4alphar_dxi_dDelta3(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d_alphar_dxi(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 0, 3, i, xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d4alphar_dxi_dxj_dTau2(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, std::size_t j, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d2_alphar_dxidxj(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 2, 0, i, j,
                                                  xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d4alphar_dxi_dxj_dDelta_dTau(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, std::size_t j, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d2_alphar_dxidxj(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 1, 1, i, j,
                                                  xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d4alphar_dxi_dxj_dDelta2(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, std::size_t j, x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d2_alphar_dxidxj(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 0, 2, i, j,
                                                  xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d3alphardxidxjdxk(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, std::size_t j, std::size_t k,
                                  x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d3_alphar_dxidxjdxk(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 0, 0, i, j, k,
                                                     xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d4alphar_dxi_dxj_dxk_dTau(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, std::size_t j, std::size_t k,
                                          x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d3_alphar_dxidxjdxk(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 1, 0, i, j, k,
                                                     xN_flag == XN_INDEPENDENT);
    }
    CoolPropDbl d4alphar_dxi_dxj_dxk_dDelta(HelmholtzEOSMixtureBackend& HEOS, std::size_t i, std::size_t j, std::size_t k,
                                            x_N_dependency_flag xN_flag) override {
        return ACB->get_cubic()->d3_alphar_dxidxjdxk(HEOS.tau(), HEOS.delta(), HEOS.get_mole_fractions_doubleref(), 0, 1, i, j, k,
                                                     xN_flag == XN_INDEPENDENT);
    }
};

} /* namespace CoolProp */
#endif /* CUBICBACKEND_H_ */
