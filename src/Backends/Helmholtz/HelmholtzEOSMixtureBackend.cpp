/*
 * AbstractBackend.cpp
 *
 *  Created on: 20 Dec 2013
 *      Author: jowr
 */

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <limits>
#include <memory>

#if defined(_MSC_VER)
#    define _CRTDBG_MAP_ALLOC
#    ifndef _CRT_SECURE_NO_WARNINGS
#        define _CRT_SECURE_NO_WARNINGS
#    endif
#    include <crtdbg.h>
#    include <sys/stat.h>
#else
#    include <sys/stat.h>
#endif

#include <string>
//#include "CoolProp/CoolProp.h"

#include "CoolProp/CoolProp.h"
#include "HelmholtzEOSMixtureBackend.h"
#include "HelmholtzEOSBackend.h"
#include "Fluids/FluidLibrary.h"
#include "Backends/Cubics/GeneralizedCubic.h"
#include "CoolProp/numerics/Solvers.h"
#include "CoolProp/numerics/MatrixMath.h"
#include "boost/math/tools/toms748_solve.hpp"
#include "VLERoutines.h"
#include "FlashRoutines.h"
#include "TransportRoutines.h"
#include "MixtureDerivatives.h"
#include "PhaseEnvelopeRoutines.h"
#include "ReducingFunctions.h"
#include "MixtureParameters.h"
#include "CoolProp/fluids/IdealCurves.h"
#include "MixtureParameters.h"
#include "CoolProp/expression/ExpressionCorrelation.h"
#include "ChebDensitySolver.h"
#include <atomic>
#include <cstdlib>
#include <list>
#include <map>
#include <mutex>
#include <random>
#include <sstream>

// Instrumentation only: counts the number of EOS derivative-cache evaluations
// across all HEOS instances. Atomic so concurrent calls do not race (#2844).
static std::atomic<int> deriv_counter{0};

namespace CoolProp {

class HEOSGenerator : public AbstractStateGenerator
{
   public:
    AbstractState* get_AbstractState(const std::vector<std::string>& fluid_names) override {
        if (fluid_names.size() == 1) {
            return new HelmholtzEOSBackend(fluid_names[0]);
        } else {
            return new HelmholtzEOSMixtureBackend(fluid_names);
        }
    };
};
// This static initialization will cause the generator to register.
// See REFPROPMixtureBackend.cpp for the cert-err58-cpp rationale — the
// constructor inserts a single entry into a std::map at program start;
// if allocation fails here the process is unrecoverable anyway.
// NOLINTNEXTLINE(cert-err58-cpp)
static CoolProp::GeneratorInitializer<HEOSGenerator> heos_gen(CoolProp::HEOS_BACKEND_FAMILY);

HelmholtzEOSMixtureBackend::HelmholtzEOSMixtureBackend() : is_pure_or_pseudopure(false), N(0) {
    imposed_phase_index = iphase_not_imposed;

    _phase = iphase_unknown;
    // Reset the residual Helmholtz energy class
    residual_helmholtz = std::make_shared<ResidualHelmholtz>();
}
HelmholtzEOSMixtureBackend::HelmholtzEOSMixtureBackend(const std::vector<std::string>& component_names, bool generate_SatL_and_SatV) {
    std::vector<CoolPropFluid> components(component_names.size());
    for (unsigned int i = 0; i < components.size(); ++i) {
        components[i] = get_library().get(component_names[i]);
    }

    // Reset the residual Helmholtz energy class
    residual_helmholtz = std::make_shared<ResidualHelmholtz>();

    // Set the components and associated flags.  Explicit scope so the
    // virtual-from-ctor call isn't flagged — derived overrides aren't
    // active yet, so we want exactly THIS class's set_components.
    HelmholtzEOSMixtureBackend::set_components(components, generate_SatL_and_SatV);

    // Set the phase to default unknown value
    _phase = iphase_unknown;
}
HelmholtzEOSMixtureBackend::HelmholtzEOSMixtureBackend(const std::vector<CoolPropFluid>& components, bool generate_SatL_and_SatV) {

    // Reset the residual Helmholtz energy class
    residual_helmholtz = std::make_shared<ResidualHelmholtz>();

    // Set the components and associated flags (explicit scope — see
    // the string-name ctor above for the rationale).
    HelmholtzEOSMixtureBackend::set_components(components, generate_SatL_and_SatV);

    // Set the phase to default unknown value
    _phase = iphase_unknown;
}
void HelmholtzEOSMixtureBackend::set_components(const std::vector<CoolPropFluid>& components, bool generate_SatL_and_SatV) {
    cheb_density.reset();  // a new model: resolve the Chebyshev solver again
    cheb_density_resolved = false;

    // Drop the cached ECS transport reference fluids: they are tied to the
    // OLD component's reference-fluid name, so a post-construction component
    // swap must rebuild them.  (No-op at construction, where they are null.)
    viscosity_ecs_reference_state.reset();
    conductivity_ecs_reference_state.reset();

    // Copy the components
    this->components = components;
    this->N = components.size();

    is_pure_or_pseudopure = (components.size() == 1);
    if (is_pure_or_pseudopure) {
        mole_fractions = std::vector<CoolPropDbl>(1, 1);
        std::vector<std::vector<double>> ones(1, std::vector<double>(1, 1));
        Reducing = std::make_shared<GERG2008ReducingFunction>(components, ones, ones, ones, ones);
        // Explicit scope: set_components is called from the ctor (see
        // HelmholtzEOSMixtureBackend ctor above), so derived overrides
        // aren't active yet and these virtuals would dispatch to this
        // class anyway.  Make that explicit.
        _reducing = HelmholtzEOSMixtureBackend::calc_reducing_state_nocache(mole_fractions);
        _gas_constant = HelmholtzEOSMixtureBackend::calc_gas_constant();
    } else {
        // Set the mixture parameters - binary pair reducing functions, departure functions, F_ij, etc.
        set_mixture_parameters();
    }

    imposed_phase_index = iphase_not_imposed;

    // Top-level class can hold copies of the base saturation classes,
    // saturation classes cannot hold copies of the saturation classes.
    // Explicit scope on get_copy: this method is called from the ctor
    // (transitively) and clang-analyzer flags the implicit virtual
    // dispatch — but derived overrides aren't active yet, so we want
    // exactly THIS class's get_copy regardless.
    if (generate_SatL_and_SatV) {
        SatL.reset(HelmholtzEOSMixtureBackend::get_copy(false));
        SatL->specify_phase(iphase_liquid);
        linked_states.push_back(SatL);
        SatL->clear();
        SatV.reset(HelmholtzEOSMixtureBackend::get_copy(false));
        SatV->specify_phase(iphase_gas);
        SatV->clear();
        linked_states.push_back(SatV);
    }
}
void HelmholtzEOSMixtureBackend::set_mole_fractions(const std::vector<CoolPropDbl>& mf) {
    if (mf.size() != N) {
        throw ValueError(format("size of mole fraction vector [%d] does not equal that of component vector [%d]", mf.size(), N));
    }
    // Copy values without reallocating memory
    this->mole_fractions = mf;  // Most effective copy
    this->resize(N);            // No reallocation of this->mole_fractions happens
    clear_comp_change();
};
void HelmholtzEOSMixtureBackend::sync_linked_states(const HelmholtzEOSMixtureBackend* const source) {
    residual_helmholtz.reset(source->residual_helmholtz->copy_ptr());
    if (source->Reducing) {
        Reducing.reset(source->Reducing->copy());
    }
    // Recurse into linked states of the class
    for (auto& state : linked_states) {
        state->sync_linked_states(source);
    }
}
HelmholtzEOSMixtureBackend* HelmholtzEOSMixtureBackend::get_copy(bool generate_SatL_and_SatV) {
    // Set up the class with these components
    auto* ptr = new HelmholtzEOSMixtureBackend(components, generate_SatL_and_SatV);
    // Recursively walk into linked states, setting the departure and reducing terms
    // to be equal to the parent (this instance)
    ptr->sync_linked_states(this);
    return ptr;
};
void HelmholtzEOSMixtureBackend::set_mass_fractions(const std::vector<CoolPropDbl>& mass_fractions) {
    if (mass_fractions.size() != N) {
        throw ValueError(format("size of mass fraction vector [%d] does not equal that of component vector [%d]", mass_fractions.size(), N));
    }
    std::vector<CoolPropDbl> moles;
    CoolPropDbl sum_moles = 0.0;
    CoolPropDbl tmp = 0.0;
    for (unsigned int i = 0; i < components.size(); ++i) {
        tmp = mass_fractions[i] / components[i].molar_mass();
        moles.push_back(tmp);
        sum_moles += tmp;
    }
    std::vector<CoolPropDbl> mole_fractions;
    mole_fractions.reserve(moles.size());
    for (const auto& m : moles) {
        mole_fractions.push_back(m / sum_moles);
    }
    this->set_mole_fractions(mole_fractions);
};
void HelmholtzEOSMixtureBackend::resize(std::size_t N) {
    this->mole_fractions.resize(N);
    this->K.resize(N);
    this->lnK.resize(N);
    for (auto& state : linked_states) {
        state->N = N;
        state->resize(N);
    }
}
void HelmholtzEOSMixtureBackend::recalculate_singlephase_phase() {
    if (!is_pure_or_pseudopure) {
        // For mixtures, use the reducing density as a cheap proxy.
        // The true critical point triggers calc_all_critical_points()
        // (an expensive, uncached solver) for each of p_critical(),
        // T_critical(), and rhomolar_critical().
        if (rhomolar() > rhomolar_reducing()) {
            _phase = iphase_liquid;
        } else {
            _phase = iphase_gas;
        }
        return;
    }
    try {
        if (p() > p_critical()) {
            if (T() > T_critical()) {
                _phase = iphase_supercritical;
            } else {
                _phase = iphase_supercritical_liquid;
            }
        } else {
            if (T() > T_critical()) {
                _phase = iphase_supercritical_gas;
            } else {
                // Liquid or vapor
                if (rhomolar() > rhomolar_critical()) {
                    _phase = iphase_liquid;
                } else {
                    _phase = iphase_gas;
                }
            }
        }
    } catch (...) {
        if (rhomolar() > rhomolar_reducing()) {
            _phase = iphase_liquid;
        } else {
            _phase = iphase_gas;
        }
    }
}
std::string HelmholtzEOSMixtureBackend::fluid_param_string(const std::string& ParamName) {
    CoolProp::CoolPropFluid cpfluid = get_components()[0];
    if (!ParamName.compare("name")) {
        return cpfluid.name;
    } else if (!ParamName.compare("aliases")) {
        return strjoin(cpfluid.aliases, get_config_string(LIST_STRING_DELIMITER));
    } else if (!ParamName.compare("aliases_bar")) {
        return strjoin(cpfluid.aliases, "|");
    } else if (!ParamName.compare("CAS") || !ParamName.compare("CAS_number")) {
        return cpfluid.CAS;
    } else if (!ParamName.compare("formula")) {
        return cpfluid.formula;
    } else if (!ParamName.compare("ASHRAE34")) {
        return cpfluid.environment.ASHRAE34;
    } else if (!ParamName.compare("REFPROPName") || !ParamName.compare("REFPROP_name") || !ParamName.compare("REFPROPname")) {
        return cpfluid.REFPROPname;
    } else if (ParamName.find("BibTeX") == 0)  // Starts with "BibTeX"
    {
        std::vector<std::string> parts = strsplit(ParamName, '-');
        if (parts.size() != 2) {
            throw ValueError(format("Unable to parse BibTeX string %s", ParamName.c_str()));
        }
        const std::string& key = parts[1];
        if (!key.compare("EOS")) {
            return cpfluid.EOS().BibTeX_EOS;
        } else if (!key.compare("CP0")) {
            return cpfluid.EOS().BibTeX_CP0;
        } else if (!key.compare("VISCOSITY")) {
            return cpfluid.transport.BibTeX_viscosity;
        } else if (!key.compare("CONDUCTIVITY")) {
            return cpfluid.transport.BibTeX_conductivity;
        } else if (!key.compare("ECS_LENNARD_JONES")) {
            throw NotImplementedError();
        } else if (!key.compare("ECS_VISCOSITY_FITS")) {
            throw NotImplementedError();
        } else if (!key.compare("ECS_CONDUCTIVITY_FITS")) {
            throw NotImplementedError();
        } else if (!key.compare("SURFACE_TENSION")) {
            return cpfluid.ancillaries.surface_tension.BibTeX;
        } else if (!key.compare("MELTING_LINE")) {
            return cpfluid.ancillaries.melting_line.BibTeX;
        } else {
            throw CoolProp::KeyError(format("Bad key to get_BibTeXKey [%s]", key.c_str()));
        }
    } else if (ParamName.find("pure") == 0) {
        if (is_pure()) {
            return "true";
        } else {
            return "false";
        }
    } else if (ParamName == "INCHI" || ParamName == "InChI" || ParamName == "INCHI_STRING") {
        return cpfluid.InChI;
    } else if (ParamName == "INCHI_Key" || ParamName == "InChIKey" || ParamName == "INCHIKEY") {
        return cpfluid.InChIKey;
    } else if (ParamName == "SMILES" || ParamName == "smiles") {
        return cpfluid.smiles;
    } else if (ParamName == "CHEMSPIDER_ID") {
        return format("%d", cpfluid.ChemSpider_id);
    } else if (ParamName == "JSON") {
        return get_fluid_as_JSONstring(cpfluid.CAS);
    } else {
        throw ValueError(format("fluid parameter [%s] is invalid", ParamName.c_str()));
    }
}

std::shared_ptr<EquationOfState::SuperAncillary_t> HelmholtzEOSMixtureBackend::get_superanc() {
    if (!is_pure()) {
        throw CoolProp::ValueError("Only available for pure (and not pseudo-pure) fluids");
    }
    return components[0].EOS().get_superanc();
}

std::optional<HelmholtzEOSMixtureBackend::SuperancSatPoint> HelmholtzEOSMixtureBackend::superanc_saturation_at_p(CoolPropDbl p) {
    if (!get_config_bool(ENABLE_SUPERANCILLARIES) || !is_pure()) {
        return std::nullopt;
    }
    auto superanc_ptr = get_superanc();
    if (!superanc_ptr) {
        return std::nullopt;
    }
    auto& superanc = *superanc_ptr;
    CoolPropDbl pmax_num = superanc.get_pmax();
    if (p > pmax_num) {
        throw ValueError(format("Pressure to PQ_flash [%0.8Lg Pa] may not be above the numerical critical point of %0.15Lg Pa", p, pmax_num));
    }
    const double Tsat = superanc.get_T_from_p(p);
    return SuperancSatPoint{Tsat, superanc.eval_sat(Tsat, 'D', 0), superanc.eval_sat(Tsat, 'D', 1), p};
}

std::optional<HelmholtzEOSMixtureBackend::SuperancSatPoint> HelmholtzEOSMixtureBackend::superanc_saturation_at_T(CoolPropDbl T) {
    if (!get_config_bool(ENABLE_SUPERANCILLARIES) || !is_pure()) {
        return std::nullopt;
    }
    auto superanc_ptr = get_superanc();
    if (!superanc_ptr) {
        return std::nullopt;
    }
    auto& superanc = *superanc_ptr;
    CoolPropDbl Tcrit_num = superanc.get_Tcrit_num();
    if (T > Tcrit_num) {
        throw ValueError(format("Temperature [%0.8Lg K] may not be above the numerical critical point of %0.15Lg K", T, Tcrit_num));
    }
    return SuperancSatPoint{T, superanc.eval_sat(T, 'D', 0), superanc.eval_sat(T, 'D', 1), superanc.eval_sat(T, 'P', 1)};
}

void HelmholtzEOSMixtureBackend::ensure_caloric_superancillaries() {
    if (!is_pure()) {
        return;
    }
    auto superanc_ptr = get_superanc();
    if (!superanc_ptr) {
        return;
    }
    // Callbacks evaluate h(T, rho) and s(T, rho) using the EOS in its current
    // configuration (including the active reference state). The rho values
    // come from the existing rho_sat superancillary at the Chebyshev nodes —
    // see SuperAncillary::add_variable. Building H, S and U together so we
    // amortize the EOS calls; all derive from the same alpha0/alphar evaluation.
    // The mutex inside ensure_HSU_under_lock serializes concurrent first-call
    // builds across HEOS instances that share this fluid's SuperAncillary
    // (#2773 review C2).
    auto h_callable = [this](double T, double rhomolar) -> double { return this->calc_hmolar_nocache(T, rhomolar); };
    auto s_callable = [this](double T, double rhomolar) -> double { return this->calc_smolar_nocache(T, rhomolar); };
    auto u_callable = [this](double T, double rhomolar) -> double { return this->calc_umolar_nocache(T, rhomolar); };
    // Stamp the cache with the *total* alpha0 offset — sum of Core (parse-
    // time-immutable) and user-mutable offsets, scaled by the alpha0
    // prefactor. This way the shift formula in resolve_T_via_superancillary
    // remains correct even if Core were ever mutated post-parse, and even
    // for fluids with a non-unity prefactor (currently none in the bundled
    // library, but the JSON path is live). See #2773.
    const auto [caller_a1, caller_a2] = FlashRoutines::alpha0_offset_total(*this);
    superanc_ptr->ensure_HSU_under_lock(caller_a1, caller_a2, h_callable, s_callable, u_callable);
}

double HelmholtzEOSMixtureBackend::get_fluid_parameter_double(const size_t i, const std::string& parameter) {
    if (i >= N) {
        throw ValueError(format("Index i [%d] is out of bounds. Must be between 0 and %d.", i, N - 1));
    }
    auto superanc_ptr = get_superanc();
    if (parameter.find("SUPERANC::") == 0) {
        if (superanc_ptr) {
            auto& superanc = *superanc_ptr;
            std::string key = parameter.substr(10);
            if (key == "pmax") {
                return superanc.get_pmax();
            } else if (key == "pmin") {
                return superanc.get_pmin();
            } else if (key == "Tmin") {
                return superanc.get_Tmin();
            } else if (key == "Tcrit_num") {
                return superanc.get_Tcrit_num();
            } else if (key == "caloric_build_count") {
                // Number of times the caloric superancillary has been built.
                // Used by tests to verify that multi-instance / multi-ref-state
                // usage doesn't trigger thrashing rebuilds. See #2773.
                return static_cast<double>(superanc.get_caloric_build_count());
            } else {
                throw ValueError(format("Superancillary parameter [%s] is invalid", key.c_str()));
            }
        } else {
            throw ValueError(format("Superancillary not available for this fluid"));
        }
    } else {
        throw ValueError(format("fluid parameter [%s] is invalid", parameter.c_str()));
    }
}

void HelmholtzEOSMixtureBackend::apply_simple_mixing_rule(std::size_t i, std::size_t j, const std::string& model) {
    cheb_density_resolved = false;  // the mixture model changes: resolve the Chebyshev solver again
    // bound-check indices
    if (i >= N) {
        if (j >= N) {
            throw ValueError(format("Both indices i [%d] and j [%d] are out of bounds. Must be between 0 and %d.", i, j, N - 1));
        } else {
            throw ValueError(format("Index i [%d] is out of bounds. Must be between 0 and %d.", i, N - 1));
        }
    } else if (j >= N) {
        throw ValueError(format("Index j [%d] is out of bounds. Must be between 0 and %d.", j, N - 1));
    }
    if (model == "linear") {
        double Tc1 = get_fluid_constant(i, iT_critical), Tc2 = get_fluid_constant(j, iT_critical);
        double gammaT = 0.5 * (Tc1 + Tc2) / sqrt(Tc1 * Tc2);
        double rhoc1 = get_fluid_constant(i, irhomolar_critical), rhoc2 = get_fluid_constant(j, irhomolar_critical);
        double gammaV = 4.0 * (1 / rhoc1 + 1 / rhoc2) / pow(pow(rhoc1, -1.0 / 3.0) + pow(rhoc2, -1.0 / 3.0), 3);
        set_binary_interaction_double(i, j, "betaT", 1.0);
        set_binary_interaction_double(i, j, "gammaT", gammaT);
        set_binary_interaction_double(i, j, "betaV", 1.0);
        set_binary_interaction_double(i, j, "gammaV", gammaV);
    } else if (model == "Lorentz-Berthelot") {
        set_binary_interaction_double(i, j, "betaT", 1.0);
        set_binary_interaction_double(i, j, "gammaT", 1.0);
        set_binary_interaction_double(i, j, "betaV", 1.0);
        set_binary_interaction_double(i, j, "gammaV", 1.0);
    } else {
        throw ValueError(format("mixing rule [%s] is not understood", model.c_str()));
    }
}
const ReducingFunction::CompositionDerivatives& HelmholtzEOSMixtureBackend::get_reducing_derivs(x_N_dependency_flag xN_flag, bool with_hessian) {
    ReducingDerivsCache& c = reducing_derivs[xN_flag == XN_DEPENDENT ? 1 : 0];
    const std::vector<CoolPropDbl>& x = mole_fractions;
    if (c.version == Reducing->get_version() && c.flag == static_cast<int>(xN_flag) && c.x == x) {
        if (with_hessian && !c.has_hessian) {
            // The first-derivative half is valid; add the Hessians.  Invalid while that runs, as below.
            const std::uint64_t v = c.version;
            c.version = 0;
            Reducing->composition_derivatives(x, xN_flag, true, c.d);
            c.has_hessian = true;
            c.version = v;
        }
        return c.d;
    }
    c.version = 0;  // the slot is invalid until the refill below completes, so a throw part-way cannot leave a valid-looking key
    Reducing->composition_derivatives(x, xN_flag, with_hessian, c.d);
    c.has_hessian = with_hessian;
    c.flag = static_cast<int>(xN_flag);
    c.x = x;
    c.version = Reducing->get_version();  // last: the key is valid only once every field is
    return c.d;
}
/// Set binary mixture floating point parameter for this instance
void HelmholtzEOSMixtureBackend::set_binary_interaction_double(const std::size_t i, const std::size_t j, const std::string& parameter,
                                                               const double value) {
    cheb_density_resolved = false;  // the mixture model changes: resolve the Chebyshev solver again
    // bound-check indices
    if (i >= N) {
        if (j >= N) {
            throw ValueError(format("Both indices i [%d] and j [%d] are out of bounds. Must be between 0 and %d.", i, j, N - 1));
        } else {
            throw ValueError(format("Index i [%d] is out of bounds. Must be between 0 and %d.", i, N - 1));
        }
    } else if (j >= N) {
        throw ValueError(format("Index j [%d] is out of bounds. Must be between 0 and %d.", j, N - 1));
    }
    if (parameter == "Fij") {
        residual_helmholtz->Excess.F[i][j] = value;
        residual_helmholtz->Excess.F[j][i] = value;
    } else {
        Reducing->set_binary_interaction_double(i, j, parameter, value);
    }
    /// Also set the parameters in the managed pointers for other states
    for (auto& state : linked_states) {
        state->set_binary_interaction_double(i, j, parameter, value);
    }
};
/// Get binary mixture floating point parameter for this instance
double HelmholtzEOSMixtureBackend::get_binary_interaction_double(const std::size_t i, const std::size_t j, const std::string& parameter) {
    // bound-check indices
    if (i >= N) {
        if (j >= N) {
            throw ValueError(format("Both indices i [%d] and j [%d] are out of bounds. Must be between 0 and %d.", i, j, N - 1));
        } else {
            throw ValueError(format("Index i [%d] is out of bounds. Must be between 0 and %d.", i, N - 1));
        }
    } else if (j >= N) {
        throw ValueError(format("Index j [%d] is out of bounds. Must be between 0 and %d.", j, N - 1));
    }
    if (parameter == "Fij") {
        return residual_helmholtz->Excess.F[i][j];
    } else {
        return Reducing->get_binary_interaction_double(i, j, parameter);
    }
};
///// Get binary mixture string value
//std::string HelmholtzEOSMixtureBackend::get_binary_interaction_string(const std::string &CAS1, const std::string &CAS2, const std::string &parameter){
//    return CoolProp::get_mixture_binary_pair_data(CAS1, CAS2, parameter);
//}
/// Set binary mixture floating point parameter for this instance
void HelmholtzEOSMixtureBackend::set_binary_interaction_string(const std::size_t i, const std::size_t j, const std::string& parameter,
                                                               const std::string& value) {
    cheb_density_resolved = false;  // the mixture model changes: resolve the Chebyshev solver again
    // bound-check indices
    if (i >= N) {
        if (j >= N) {
            throw ValueError(format("Both indices i [%d] and j [%d] are out of bounds. Must be between 0 and %d.", i, j, N - 1));
        } else {
            throw ValueError(format("Index i [%d] is out of bounds. Must be between 0 and %d.", i, N - 1));
        }
    } else if (j >= N) {
        throw ValueError(format("Index j [%d] is out of bounds. Must be between 0 and %d.", j, N - 1));
    }
    if (parameter == "function") {
        residual_helmholtz->Excess.DepartureFunctionMatrix[i][j].reset(get_departure_function(value));
        residual_helmholtz->Excess.DepartureFunctionMatrix[j][i].reset(get_departure_function(value));
    } else {
        throw ValueError(format("Cannot process this string parameter [%s] in set_binary_interaction_string", parameter.c_str()));
    }
    /// Also set the parameters in the managed pointers for other states
    for (auto& state : linked_states) {
        state->set_binary_interaction_string(i, j, parameter, value);
    }
};

void HelmholtzEOSMixtureBackend::calc_change_EOS(const std::size_t i, const std::string& EOS_name) {
    cheb_density_resolved = false;  // a different EOS: resolve the Chebyshev solver again

    if (i < components.size()) {
        CoolPropFluid& fluid = components[i];
        EquationOfState& EOS = fluid.EOSVector[0];

        if (EOS_name == "SRK" || EOS_name == "Peng-Robinson") {

            // Get the parameters for the cubic EOS
            CoolPropDbl Tc = EOS.reduce.T;
            CoolPropDbl pc = EOS.reduce.p;
            CoolPropDbl rhomolarc = EOS.reduce.rhomolar;
            CoolPropDbl acentric = EOS.acentric;
            CoolPropDbl R = 8.3144598;

            // Remove the residual part
            EOS.alphar.empty_the_EOS();
            // Set the contribution
            shared_ptr<AbstractCubic> ac;
            if (EOS_name == "SRK") {
                ac = std::make_shared<SRK>(Tc, pc, acentric, R);
            } else {
                ac = std::make_shared<PengRobinson>(Tc, pc, acentric, R);
            }
            ac->set_Tr(Tc);
            ac->set_rhor(rhomolarc);
            EOS.alphar.cubic = ResidualHelmholtzGeneralizedCubic(ac);
        } else if (EOS_name == "XiangDeiters") {

            // Get the parameters for the EOS
            CoolPropDbl Tc = EOS.reduce.T;
            CoolPropDbl pc = EOS.reduce.p;
            CoolPropDbl rhomolarc = EOS.reduce.rhomolar;
            CoolPropDbl acentric = EOS.acentric;
            CoolPropDbl R = 8.3144598;

            // Remove the residual part
            EOS.alphar.empty_the_EOS();
            // Set the Xiang & Deiters contribution
            EOS.alphar.XiangDeiters = ResidualHelmholtzXiangDeiters(Tc, pc, rhomolarc, acentric, R);
        } else {
            throw ValueError(format("EOS name [%s] is invalid; valid options are SRK, Peng-Robinson, XiangDeiters", EOS_name.c_str()));
        }
    } else {
        throw ValueError(format("Index [%d] is invalid", i));
    }
    // Now do the same thing to the saturated liquid and vapor instances if possible
    if (this->SatL) SatL->change_EOS(i, EOS_name);
    if (this->SatV) SatV->change_EOS(i, EOS_name);
}
void HelmholtzEOSMixtureBackend::calc_phase_envelope(const std::string& type) {
    // Clear the phase envelope data
    PhaseEnvelope = PhaseEnvelopeData();
    // Build the phase envelope
    PhaseEnvelopeRoutines::build(*this, type);
    // Finalize the phase envelope
    PhaseEnvelopeRoutines::finalize(*this);
};
void HelmholtzEOSMixtureBackend::set_mixture_parameters() {
    // Build the matrix of binary-pair reducing functions
    MixtureParameters::set_mixture_parameters(*this);
}
void HelmholtzEOSMixtureBackend::update_states() {
    CoolPropFluid& component = components[0];
    EquationOfState& EOS = component.EOSVector[0];

    // Clear the state class
    clear();

    // Calculate the new enthalpy and entropy values
    update(DmolarT_INPUTS, EOS.hs_anchor.rhomolar, EOS.hs_anchor.T);
    EOS.hs_anchor.hmolar = hmolar();
    EOS.hs_anchor.smolar = smolar();

    // Calculate the new enthalpy and entropy values at the reducing state
    update(DmolarT_INPUTS, EOS.reduce.rhomolar, EOS.reduce.T);
    EOS.reduce.hmolar = hmolar();
    EOS.reduce.smolar = smolar();

    // Clear again just to be sure
    clear();
}
const CoolProp::SimpleState& HelmholtzEOSMixtureBackend::calc_state(const std::string& state) {
    if (is_pure_or_pseudopure) {
        if (!state.compare("hs_anchor")) {
            return components[0].EOS().hs_anchor;
        } else if (!state.compare("max_sat_T")) {
            return components[0].EOS().max_sat_T;
        } else if (!state.compare("max_sat_p")) {
            return components[0].EOS().max_sat_p;
        } else if (!state.compare("reducing")) {
            return components[0].EOS().reduce;
        } else if (!state.compare("critical")) {
            return components[0].crit;
        } else if (!state.compare("triple_liquid")) {
            return components[0].triple_liquid;
        } else if (!state.compare("triple_vapor")) {
            return components[0].triple_vapor;
        } else {
            throw ValueError(format("This state [%s] is invalid to calc_state", state.c_str()));
        }
    } else {
        if (!state.compare("critical")) {
            return _critical;
        } else {
            throw ValueError(format("calc_state not supported for mixtures"));
        }
    }
};
CoolPropDbl HelmholtzEOSMixtureBackend::calc_acentric_factor() {
    if (is_pure_or_pseudopure) {
        return components[0].EOS().acentric;
    } else {
        throw ValueError("acentric factor cannot be calculated for mixtures");
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_gas_constant() {
    if (is_pure_or_pseudopure) {
        return components[0].gas_constant();
    } else {
        if (get_config_bool(NORMALIZE_GAS_CONSTANTS)) {
            return get_config_double(R_U_CODATA);
        } else {
            // mass fraction weighted average of the components
            double summer = 0;
            for (unsigned int i = 0; i < components.size(); ++i) {
                summer += mole_fractions[i] * components[i].gas_constant();
            }
            return summer;
        }
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_molar_mass() {
    double summer = 0;
    for (unsigned int i = 0; i < components.size(); ++i) {
        summer += mole_fractions[i] * components[i].molar_mass();
    }
    return summer;
}
AbstractState::PhaseMolarMasses HelmholtzEOSMixtureBackend::calc_phase_molar_masses() {
    if (is_pure()) {
        const double mm = molar_mass();
        return {mm, mm};
    }
    const std::vector<CoolPropDbl> x = mole_fractions_liquid();
    const std::vector<CoolPropDbl> y = mole_fractions_vapor();
    if (x.size() != components.size() || y.size() != components.size()) {
        throw ValueError("phase composition vectors do not match component count");
    }
    double MM_l = 0;
    double MM_v = 0;
    for (std::size_t i = 0; i < components.size(); ++i) {
        const double mm_i = components[i].molar_mass();
        MM_l += static_cast<double>(x[i]) * mm_i;
        MM_v += static_cast<double>(y[i]) * mm_i;
    }
    return {MM_l, MM_v};
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_saturation_ancillary(parameters param, int Q, parameters given, double value) {
    if (is_pure_or_pseudopure) {
        if (param == iP && given == iT) {
            // p = f(T), direct evaluation
            switch (Q) {
                case 0:
                    return components[0].ancillaries.pL.evaluate(value);
                case 1:
                    return components[0].ancillaries.pV.evaluate(value);
                default:
                    break;  // falls through to the "Q invalid" throw below
            }
        } else if (param == iT && given == iP) {
            // T = f(p), inverse evaluation
            switch (Q) {
                case 0:
                    return components[0].ancillaries.pL.invert(value);
                case 1:
                    return components[0].ancillaries.pV.invert(value);
                default:
                    break;  // falls through to the "Q invalid" throw below
            }
        } else if (param == iDmolar && given == iT) {
            // rho = f(T), inverse evaluation
            switch (Q) {
                case 0:
                    return components[0].ancillaries.rhoL.evaluate(value);
                case 1:
                    return components[0].ancillaries.rhoV.evaluate(value);
                default:
                    break;  // falls through to the "Q invalid" throw below
            }
        } else if (param == iT && given == iDmolar) {
            // T = f(rho), inverse evaluation
            switch (Q) {
                case 0:
                    return components[0].ancillaries.rhoL.invert(value);
                case 1:
                    return components[0].ancillaries.rhoV.invert(value);
                default:
                    break;  // falls through to the "Q invalid" throw below
            }
        } else if (param == isurface_tension && given == iT) {
            return components[0].ancillaries.surface_tension.evaluate(value);
        } else {
            throw ValueError(format("calc of %s given %s is invalid in calc_saturation_ancillary", get_parameter_information(param, "short").c_str(),
                                    get_parameter_information(given, "short").c_str()));
        }

        throw ValueError(format("Q [%d] is invalid in calc_saturation_ancillary", Q));
    } else {
        throw NotImplementedError(format("calc_saturation_ancillary not implemented for mixtures"));
    }
}

CoolPropDbl HelmholtzEOSMixtureBackend::calc_melting_line(int param, int given, CoolPropDbl value) {
    if (is_pure_or_pseudopure) {
        return components[0].ancillaries.melting_line.evaluate(param, given, value);
    } else {
        throw NotImplementedError(format("calc_melting_line not implemented for mixtures"));
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_surface_tension() {
    if (is_pure_or_pseudopure) {
        if ((_phase == iphase_twophase) || (_phase == iphase_critical_point)) {  // if within the two phase region or at critical point
            return components[0].ancillaries.surface_tension.evaluate(T());      //    calculate surface tension and return
        } else {                                                                 // else state point not in the two phase region
            throw ValueError(format("surface tension is only defined within the two-phase region; Try PQ or QT inputs"));  // throw error
        }
    } else {
        throw NotImplementedError(format("surface tension not implemented for mixtures"));
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_viscosity_dilute() {
    if (is_pure_or_pseudopure) {
        CoolPropDbl eta_dilute = NAN;
        switch (components[0].transport.viscosity_dilute.type) {
            case ViscosityDiluteVariables::VISCOSITY_DILUTE_KINETIC_THEORY:
                eta_dilute = TransportRoutines::viscosity_dilute_kinetic_theory(*this);
                break;
            case ViscosityDiluteVariables::VISCOSITY_DILUTE_COLLISION_INTEGRAL:
                eta_dilute = TransportRoutines::viscosity_dilute_collision_integral(*this);
                break;
            case ViscosityDiluteVariables::VISCOSITY_DILUTE_POWERS_OF_T:
                eta_dilute = TransportRoutines::viscosity_dilute_powers_of_T(*this);
                break;
            case ViscosityDiluteVariables::VISCOSITY_DILUTE_POWERS_OF_TR:
                eta_dilute = TransportRoutines::viscosity_dilute_powers_of_Tr(*this);
                break;
            case ViscosityDiluteVariables::VISCOSITY_DILUTE_COLLISION_INTEGRAL_POWERS_OF_TSTAR:
                eta_dilute = TransportRoutines::viscosity_dilute_collision_integral_powers_of_T(*this);
                break;
            case ViscosityDiluteVariables::VISCOSITY_DILUTE_ETHANE:
                eta_dilute = TransportRoutines::viscosity_dilute_ethane(*this);
                break;
            case ViscosityDiluteVariables::VISCOSITY_DILUTE_CYCLOHEXANE:
                eta_dilute = TransportRoutines::viscosity_dilute_cyclohexane(*this);
                break;
            case ViscosityDiluteVariables::VISCOSITY_DILUTE_CO2_LAESECKE_JPCRD_2017:
                eta_dilute = TransportRoutines::viscosity_dilute_CO2_LaeseckeJPCRD2017(*this);
                break;
            case ViscosityDiluteVariables::VISCOSITY_DILUTE_EXPRESSION:
                if (!components[0].transport.viscosity_dilute.expression_data.correlation)
                    throw ValueError(format("expression correlation not set for fluid %s", name().c_str()));
                eta_dilute = components[0].transport.viscosity_dilute.expression_data.correlation->eval(*this);
                break;
            default:
                throw ValueError(
                  format("dilute viscosity type [%d] is invalid for fluid %s", components[0].transport.viscosity_dilute.type, name().c_str()));
        }
        return eta_dilute;
    } else {
        throw NotImplementedError(format("dilute viscosity not implemented for mixtures"));
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_viscosity_background() {
    CoolPropDbl eta_dilute = calc_viscosity_dilute(), initial_density = 0, residual = 0;
    return calc_viscosity_background(eta_dilute, initial_density, residual);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_viscosity_background(CoolPropDbl eta_dilute, CoolPropDbl& initial_density, CoolPropDbl& residual) {

    switch (components[0].transport.viscosity_initial.type) {
        case ViscosityInitialDensityVariables::VISCOSITY_INITIAL_DENSITY_RAINWATER_FRIEND: {
            CoolPropDbl B_eta_initial = TransportRoutines::viscosity_initial_density_dependence_Rainwater_Friend(*this);
            CoolPropDbl rho = rhomolar();
            initial_density = eta_dilute * B_eta_initial * rho;  //TODO: Check units once AMTG
            break;
        }
        case ViscosityInitialDensityVariables::VISCOSITY_INITIAL_DENSITY_EMPIRICAL: {
            initial_density = TransportRoutines::viscosity_initial_density_dependence_empirical(*this);
            break;
        }
        case ViscosityInitialDensityVariables::VISCOSITY_INITIAL_DENSITY_EXPRESSION: {
            // The formula yields this stage's contribution directly, in Pa-s -- the
            // same convention as the EMPIRICAL form and as the other four stages.
            // It is NOT the Rainwater-Friend B_eta, which the host would have to
            // scale by eta_dilute*rho; the dilute viscosity is a within-correlation
            // intermediate and is deliberately not exposed to the DSL.
            if (!components[0].transport.viscosity_initial.expression_data.correlation)
                throw ValueError(format("expression correlation not set for fluid %s", name().c_str()));
            initial_density = components[0].transport.viscosity_initial.expression_data.correlation->eval(*this);
            break;
        }
        case ViscosityInitialDensityVariables::VISCOSITY_INITIAL_DENSITY_NOT_SET: {
            break;
        }
    }

    // Higher order terms
    switch (components[0].transport.viscosity_higher_order.type) {
        case ViscosityHigherOrderVariables::VISCOSITY_HIGHER_ORDER_BATSCHINKI_HILDEBRAND:
            residual = TransportRoutines::viscosity_higher_order_modified_Batschinski_Hildebrand(*this);
            break;
        case ViscosityHigherOrderVariables::VISCOSITY_HIGHER_ORDER_FRICTION_THEORY:
            residual = TransportRoutines::viscosity_higher_order_friction_theory(*this);
            break;
        case ViscosityHigherOrderVariables::VISCOSITY_HIGHER_ORDER_HYDROGEN:
            residual = TransportRoutines::viscosity_hydrogen_higher_order_hardcoded(*this);
            break;
        case ViscosityHigherOrderVariables::VISCOSITY_HIGHER_ORDER_TOLUENE:
            residual = TransportRoutines::viscosity_toluene_higher_order_hardcoded(*this);
            break;
        case ViscosityHigherOrderVariables::VISCOSITY_HIGHER_ORDER_HEXANE:
            residual = TransportRoutines::viscosity_hexane_higher_order_hardcoded(*this);
            break;
        case ViscosityHigherOrderVariables::VISCOSITY_HIGHER_ORDER_HEPTANE:
            residual = TransportRoutines::viscosity_heptane_higher_order_hardcoded(*this);
            break;
        case ViscosityHigherOrderVariables::VISCOSITY_HIGHER_ORDER_ETHANE:
            residual = TransportRoutines::viscosity_ethane_higher_order_hardcoded(*this);
            break;
        case ViscosityHigherOrderVariables::VISCOSITY_HIGHER_ORDER_BENZENE:
            residual = TransportRoutines::viscosity_benzene_higher_order_hardcoded(*this);
            break;
        case ViscosityHigherOrderVariables::VISCOSITY_HIGHER_ORDER_CO2_LAESECKE_JPCRD_2017:
            residual = TransportRoutines::viscosity_CO2_higher_order_hardcoded_LaeseckeJPCRD2017(*this);
            break;
        case ViscosityHigherOrderVariables::VISCOSITY_HIGHER_ORDER_EXPRESSION:
            if (!components[0].transport.viscosity_higher_order.expression_data.correlation)
                throw ValueError(format("expression correlation not set for fluid %s", name().c_str()));
            residual = components[0].transport.viscosity_higher_order.expression_data.correlation->eval(*this);
            break;
        default:
            throw ValueError(
              format("higher order viscosity type [%d] is invalid for fluid %s", components[0].transport.viscosity_dilute.type, name().c_str()));
    }

    return initial_density + residual;
}

/// Transport properties are only defined for a single phase.  Inside the two-phase
/// region the saturated liquid and vapor have different values and there is no
/// meaningful bulk value, so refuse rather than evaluate a single-phase correlation
/// at the overall density (#3446).  Q = 0 and Q = 1 are the saturated phases.  The
/// tolerance matches the 1e-9 band in which the pure-fluid flashes already label a
/// state two-phase, so a state on the saturation curve to within roundoff passes.
/// Written so that a NaN quality throws.  A metastable value can still be had by
/// imposing the phase with specify_phase().
static void check_transport_property_defined(HelmholtzEOSMixtureBackend& HEOS, const char* property) {
    const double Q_tol = 1e-9, Q = HEOS.Q();
    if (HEOS.phase() == iphase_twophase && !(Q <= Q_tol || Q >= 1 - Q_tol)) {
        throw ValueError(
          format("%s is not defined for two-phase states (Q = %g); evaluate the saturated liquid (Q = 0) or vapor (Q = 1) instead", property, Q));
    }
}

/// The mixture transport models combine the pure-component values at the mixture's
/// (T, rho).  For a mixture liquid that density can lie far outside a component's own
/// range -- R1234yf in R32-rich R454B liquid sits beyond the pole of its 2016
/// higher-order viscosity term -- and the correlation then returns a negative or
/// non-finite value.  Combined, that came out as a silent NaN (and an empty PropsSI
/// error message, #3595).  Refuse it with a message that says which component failed
/// and why.
static void check_mixture_component_transport(double value, const char* property, const std::string& component, double T, double rhomolar) {
    if (!(ValidNumber(value) && value > 0)) {
        throw ValueError(format("%s of the mixture is not available at T = %g K, rhomolar = %g mol/m^3: the mixture model evaluates each pure "
                                "component at the mixture's (T, rho), and component %s gives a non-physical value (%g) there, outside the "
                                "range of its correlation",
                                property, T, rhomolar, component.c_str(), value));
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_viscosity() {
    check_transport_property_defined(*this, "Viscosity");
    if (is_pure_or_pseudopure) {
        CoolPropDbl dilute = 0, initial_density = 0, residual = 0, critical = 0;
        calc_viscosity_contributions(dilute, initial_density, residual, critical);
        return dilute + initial_density + residual + critical;
    } else {
        set_warning_string("Mixture model for viscosity is highly approximate");
        CoolPropDbl summer = 0;
        for (std::size_t i = 0; i < mole_fractions.size(); ++i) {
            if (mole_fractions[i] == 0) {
                continue;  // an absent component contributes nothing, so its range does not matter
            }
            shared_ptr<HelmholtzEOSBackend> HEOS = std::make_shared<HelmholtzEOSBackend>(components[i]);
            HEOS->update(DmolarT_INPUTS, _rhomolar, _T);
            // The mixture's (T, rho) may fall inside the pure component's dome.  Relabel
            // the phase so the two-phase check lets the correlation be evaluated there
            // regardless (#3446).  Relabel after the update rather than imposing it before:
            // a re-flash with an imposed phase would replace psat in p() by the EOS pressure,
            // which the friction-theory viscosity models read.
            HEOS->specify_phase(iphase_gas);
            const double eta_i = HEOS->viscosity();
            check_mixture_component_transport(eta_i, "Viscosity", components[i].name, _T, _rhomolar);
            summer += mole_fractions[i] * log(eta_i);
        }
        return exp(summer);
    }
}
void HelmholtzEOSMixtureBackend::calc_viscosity_contributions(CoolPropDbl& dilute, CoolPropDbl& initial_density, CoolPropDbl& residual,
                                                              CoolPropDbl& critical) {
    check_transport_property_defined(*this, "Viscosity");
    if (is_pure_or_pseudopure) {
        // Reset the variables
        dilute = 0;
        initial_density = 0;
        residual = 0;
        critical = 0;

        // Get a reference for code cleanness
        CoolPropFluid& component = components[0];

        if (!component.transport.viscosity_model_provided) {
            throw ValueError(format("Viscosity model is not available for this fluid"));
        }

        // Check if using ECS
        if (component.transport.viscosity_using_ECS) {
            // Build the reference fluid once and cache it — viscosity_ECS resets
            // its state on every call (conformal_state_solver + update_DmolarT_direct),
            // so reusing the backend is safe and avoids deep-copying the entire
            // reference-fluid EOS on every viscosity evaluation.
            if (!viscosity_ecs_reference_state) {
                std::string fluid_name = component.transport.viscosity_ecs.reference_fluid;
                std::vector<std::string> names(1, fluid_name);
                viscosity_ecs_reference_state = std::make_shared<HelmholtzEOSMixtureBackend>(names);
            }
            // Get the viscosity using ECS and stick in the critical value
            critical = TransportRoutines::viscosity_ECS(*this, *viscosity_ecs_reference_state);
            return;
        }

        // Check if using Chung model
        if (component.transport.viscosity_using_Chung) {
            // Get the viscosity using ECS and stick in the critical value
            critical = TransportRoutines::viscosity_Chung(*this);
            return;
        }

        // Check if using rho*sr model
        if (component.transport.viscosity_using_rhosr) {
            // Get the viscosity using rho*sr model and stick in the critical value
            critical = TransportRoutines::viscosity_rhosr(*this);
            return;
        }

        if (component.transport.hardcoded_viscosity != CoolProp::TransportPropertyData::VISCOSITY_NOT_HARDCODED) {
            // Evaluate hardcoded model and stick in the critical value
            switch (component.transport.hardcoded_viscosity) {
                case CoolProp::TransportPropertyData::VISCOSITY_HARDCODED_WATER:
                    critical = TransportRoutines::viscosity_water_hardcoded(*this);
                    break;
                case CoolProp::TransportPropertyData::VISCOSITY_HARDCODED_HEAVYWATER:
                    critical = TransportRoutines::viscosity_heavywater_hardcoded(*this);
                    break;
                case CoolProp::TransportPropertyData::VISCOSITY_HARDCODED_HEAVYWATER_IAPWS2020:
                    critical = TransportRoutines::viscosity_heavywater_IAPWS2020_hardcoded(*this);
                    break;
                case CoolProp::TransportPropertyData::VISCOSITY_HARDCODED_HELIUM:
                    critical = TransportRoutines::viscosity_helium_hardcoded(*this);
                    break;
                case CoolProp::TransportPropertyData::VISCOSITY_HARDCODED_R23:
                    critical = TransportRoutines::viscosity_R23_hardcoded(*this);
                    break;
                case CoolProp::TransportPropertyData::VISCOSITY_HARDCODED_METHANOL:
                    critical = TransportRoutines::viscosity_methanol_hardcoded(*this);
                    break;
                case CoolProp::TransportPropertyData::VISCOSITY_HARDCODED_M_XYLENE:
                    critical = TransportRoutines::viscosity_m_xylene_hardcoded(*this);
                    break;
                case CoolProp::TransportPropertyData::VISCOSITY_HARDCODED_O_XYLENE:
                    critical = TransportRoutines::viscosity_o_xylene_hardcoded(*this);
                    break;
                case CoolProp::TransportPropertyData::VISCOSITY_HARDCODED_P_XYLENE:
                    critical = TransportRoutines::viscosity_p_xylene_hardcoded(*this);
                    break;
                default:
                    throw ValueError(
                      format("hardcoded viscosity type [%d] is invalid for fluid %s", component.transport.hardcoded_viscosity, name().c_str()));
            }
            return;
        }

        // -------------------------
        //     Normal evaluation
        // -------------------------

        // Dilute part
        dilute = calc_viscosity_dilute();

        // Background viscosity given by the sum of the initial density dependence and higher order terms
        calc_viscosity_background(dilute, initial_density, residual);

        // Critical part (no fluids have critical enhancement for viscosity currently)
        critical = 0;
    } else {
        throw ValueError("calc_viscosity_contributions invalid for mixtures");
    }
}
void HelmholtzEOSMixtureBackend::calc_conductivity_contributions(CoolPropDbl& dilute, CoolPropDbl& initial_density, CoolPropDbl& residual,
                                                                 CoolPropDbl& critical) {
    check_transport_property_defined(*this, "Thermal conductivity");
    if (is_pure_or_pseudopure) {
        // Reset the variables
        dilute = 0;
        initial_density = 0;
        residual = 0;
        critical = 0;

        // Get a reference for code cleanness
        CoolPropFluid& component = components[0];

        if (!component.transport.conductivity_model_provided) {
            throw ValueError(format("Thermal conductivity model is not available for this fluid"));
        }

        // Check if using ECS
        if (component.transport.conductivity_using_ECS) {
            // Build the reference fluid once and cache it — conductivity_ECS resets
            // its state on every call, so reusing the backend is safe and avoids
            // deep-copying the entire reference-fluid EOS on every conductivity
            // evaluation (the dominant cost of SVDSBTL surface builds for ECS fluids).
            if (!conductivity_ecs_reference_state) {
                std::string fluid_name = component.transport.conductivity_ecs.reference_fluid;
                std::vector<std::string> name(1, fluid_name);
                conductivity_ecs_reference_state = std::make_shared<HelmholtzEOSMixtureBackend>(name);
            }
            // Get the conductivity using ECS and store in initial_density (not normally used);
            initial_density = TransportRoutines::conductivity_ECS(*this, *conductivity_ecs_reference_state);  // Warning: not actually initial_density
            return;
        }

        if (component.transport.hardcoded_conductivity != CoolProp::TransportPropertyData::CONDUCTIVITY_NOT_HARDCODED) {
            // Evaluate hardcoded model and deposit in initial_density variable
            // Warning: not actually initial_density
            switch (component.transport.hardcoded_conductivity) {
                case CoolProp::TransportPropertyData::CONDUCTIVITY_HARDCODED_WATER:
                    initial_density = TransportRoutines::conductivity_hardcoded_water(*this);
                    break;
                case CoolProp::TransportPropertyData::CONDUCTIVITY_HARDCODED_HEAVYWATER:
                    initial_density = TransportRoutines::conductivity_hardcoded_heavywater(*this);
                    break;
                case CoolProp::TransportPropertyData::CONDUCTIVITY_HARDCODED_HEAVYWATER_IAPWS2021:
                    initial_density = TransportRoutines::conductivity_hardcoded_heavywater_IAPWS2021(*this);
                    break;
                case CoolProp::TransportPropertyData::CONDUCTIVITY_HARDCODED_R23:
                    initial_density = TransportRoutines::conductivity_hardcoded_R23(*this);
                    break;
                case CoolProp::TransportPropertyData::CONDUCTIVITY_HARDCODED_HELIUM:
                    initial_density = TransportRoutines::conductivity_hardcoded_helium(*this);
                    break;
                case CoolProp::TransportPropertyData::CONDUCTIVITY_HARDCODED_METHANE:
                    initial_density = TransportRoutines::conductivity_hardcoded_methane(*this);
                    break;
                default:
                    throw ValueError(format("hardcoded conductivity type [%d] is invalid for fluid %s",
                                            components[0].transport.hardcoded_conductivity, name().c_str()));
            }
            return;
        }

        // -------------------------
        //     Normal evaluation
        // -------------------------

        // Dilute part
        switch (component.transport.conductivity_dilute.type) {
            case ConductivityDiluteVariables::CONDUCTIVITY_DILUTE_RATIO_POLYNOMIALS:
                dilute = TransportRoutines::conductivity_dilute_ratio_polynomials(*this);
                break;
            case ConductivityDiluteVariables::CONDUCTIVITY_DILUTE_ETA0_AND_POLY:
                dilute = TransportRoutines::conductivity_dilute_eta0_and_poly(*this);
                break;
            case ConductivityDiluteVariables::CONDUCTIVITY_DILUTE_CO2:
                dilute = TransportRoutines::conductivity_dilute_hardcoded_CO2(*this);
                break;
            case ConductivityDiluteVariables::CONDUCTIVITY_DILUTE_CO2_HUBER_JPCRD_2016:
                dilute = TransportRoutines::conductivity_dilute_hardcoded_CO2_HuberJPCRD2016(*this);
                break;
            case ConductivityDiluteVariables::CONDUCTIVITY_DILUTE_ETHANE:
                dilute = TransportRoutines::conductivity_dilute_hardcoded_ethane(*this);
                break;
            case ConductivityDiluteVariables::CONDUCTIVITY_DILUTE_NONE:
                dilute = 0.0;
                break;
            case ConductivityDiluteVariables::CONDUCTIVITY_DILUTE_EXPRESSION:
                if (!components[0].transport.conductivity_dilute.expression_data.correlation)
                    throw ValueError(format("expression correlation not set for fluid %s", name().c_str()));
                dilute = components[0].transport.conductivity_dilute.expression_data.correlation->eval(*this);
                break;
            default:
                throw ValueError(
                  format("dilute conductivity type [%d] is invalid for fluid %s", components[0].transport.conductivity_dilute.type, name().c_str()));
        }

        // Residual part
        residual = calc_conductivity_background();

        // Critical part
        switch (component.transport.conductivity_critical.type) {
            case ConductivityCriticalVariables::CONDUCTIVITY_CRITICAL_SIMPLIFIED_OLCHOWY_SENGERS:
                critical = TransportRoutines::conductivity_critical_simplified_Olchowy_Sengers(*this);
                break;
            case ConductivityCriticalVariables::CONDUCTIVITY_CRITICAL_R123:
                critical = TransportRoutines::conductivity_critical_hardcoded_R123(*this);
                break;
            case ConductivityCriticalVariables::CONDUCTIVITY_CRITICAL_AMMONIA:
                critical = TransportRoutines::conductivity_critical_hardcoded_ammonia(*this);
                break;
            case ConductivityCriticalVariables::CONDUCTIVITY_CRITICAL_NONE:
                critical = 0.0;
                break;
            case ConductivityCriticalVariables::CONDUCTIVITY_CRITICAL_CARBONDIOXIDE_SCALABRIN_JPCRD_2006:
                critical = TransportRoutines::conductivity_critical_hardcoded_CO2_ScalabrinJPCRD2006(*this);
                break;
            default:
                throw ValueError(
                  format("critical conductivity type [%d] is invalid for fluid %s", components[0].transport.viscosity_dilute.type, name().c_str()));
        }
    } else {
        throw ValueError("calc_conductivity_contributions invalid for mixtures");
    }
};

CoolPropDbl HelmholtzEOSMixtureBackend::calc_conductivity_background() {
    // Residual part
    CoolPropDbl lambda_residual = _HUGE;
    switch (components[0].transport.conductivity_residual.type) {
        case ConductivityResidualVariables::CONDUCTIVITY_RESIDUAL_POLYNOMIAL:
            lambda_residual = TransportRoutines::conductivity_residual_polynomial(*this);
            break;
        case ConductivityResidualVariables::CONDUCTIVITY_RESIDUAL_POLYNOMIAL_AND_EXPONENTIAL:
            lambda_residual = TransportRoutines::conductivity_residual_polynomial_and_exponential(*this);
            break;
        case ConductivityResidualVariables::CONDUCTIVITY_RESIDUAL_EXPRESSION:
            if (!components[0].transport.conductivity_residual.expression_data.correlation)
                throw ValueError(format("expression correlation not set for fluid %s", name().c_str()));
            lambda_residual = components[0].transport.conductivity_residual.expression_data.correlation->eval(*this);
            break;
        default:
            throw ValueError(
              format("residual conductivity type [%d] is invalid for fluid %s", components[0].transport.conductivity_residual.type, name().c_str()));
    }
    return lambda_residual;
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_conductivity() {
    check_transport_property_defined(*this, "Thermal conductivity");
    if (is_pure_or_pseudopure) {
        CoolPropDbl dilute = 0, initial_density = 0, residual = 0, critical = 0;
        calc_conductivity_contributions(dilute, initial_density, residual, critical);
        return dilute + initial_density + residual + critical;
    } else {
        set_warning_string("Mixture model for conductivity is highly approximate");
        CoolPropDbl summer = 0;
        for (std::size_t i = 0; i < mole_fractions.size(); ++i) {
            if (mole_fractions[i] == 0) {
                continue;  // an absent component contributes nothing, so its range does not matter
            }
            shared_ptr<HelmholtzEOSBackend> HEOS = std::make_shared<HelmholtzEOSBackend>(components[i]);
            HEOS->update(DmolarT_INPUTS, _rhomolar, _T);
            // The mixture's (T, rho) may fall inside the pure component's dome.  Relabel
            // the phase so the two-phase check lets the correlation be evaluated there
            // regardless (#3446).  Relabel after the update rather than imposing it before:
            // a re-flash with an imposed phase would replace psat in p() by the EOS pressure,
            // which the friction-theory viscosity models read.
            HEOS->specify_phase(iphase_gas);
            const double lambda_i = HEOS->conductivity();
            check_mixture_component_transport(lambda_i, "Thermal conductivity", components[i].name, _T, _rhomolar);
            summer += mole_fractions[i] * lambda_i;
        }
        return summer;
    }
}
void HelmholtzEOSMixtureBackend::calc_conformal_state(const std::string& reference_fluid, CoolPropDbl& T, CoolPropDbl& rhomolar) {
    // Construct as the derived HelmholtzEOSBackend, then implicit upcast
    // to the shared_ptr<HelmholtzEOSMixtureBackend> base. Single allocation;
    // virtual destructor on the base ensures correct cleanup.
    shared_ptr<CoolProp::HelmholtzEOSMixtureBackend> REF = std::make_shared<CoolProp::HelmholtzEOSBackend>(reference_fluid);

    if (T < 0 && rhomolar < 0) {
        // Collect some parameters
        CoolPropDbl Tc = T_critical(), Tc0 = REF->T_critical(), rhocmolar = rhomolar_critical(), rhocmolar0 = REF->rhomolar_critical();

        // Starting guess values for shape factors
        CoolPropDbl theta = 1;
        CoolPropDbl phi = 1;

        // The equivalent substance reducing ratios
        CoolPropDbl f = Tc / Tc0 * theta;
        CoolPropDbl h = rhocmolar0 / rhocmolar * phi;  // Must be the ratio of MOLAR densities!!

        // Starting guesses for conformal state
        T = this->T() / f;
        rhomolar = this->rhomolar() * h;
    }

    TransportRoutines::conformal_state_solver(*this, *REF, T, rhomolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_Ttriple() {
    double summer = 0;
    for (unsigned int i = 0; i < components.size(); ++i) {
        summer += mole_fractions[i] * components[i].EOS().Ttriple;
    }
    return summer;
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_p_triple() {
    double summer = 0;
    for (unsigned int i = 0; i < components.size(); ++i) {
        summer += mole_fractions[i] * components[i].EOS().ptriple;
    }
    return summer;
}
std::string HelmholtzEOSMixtureBackend::calc_name() {
    if (components.size() != 1) {
        throw ValueError(format("calc_name is only valid for pure and pseudo-pure fluids, %d components", components.size()));
    } else {
        return components[0].name;
    }
}

CoolPropDbl HelmholtzEOSMixtureBackend::calc_saturated_liquid_keyed_output(parameters key) {
    if ((key == iDmolar) && _rhoLmolar) return _rhoLmolar;
    if (!SatL) throw ValueError("The saturated liquid state has not been set.");
    return SatL->keyed_output(key);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_saturated_vapor_keyed_output(parameters key) {
    if ((key == iDmolar) && _rhoVmolar) return _rhoVmolar;
    if (!SatV) throw ValueError("The saturated vapor state has not been set.");
    return SatV->keyed_output(key);
}

void HelmholtzEOSMixtureBackend::calc_ideal_curve(const std::string& type, std::vector<double>& T, std::vector<double>& p) {
    if (type == "Joule-Thomson") {
        JouleThomsonCurveTracer JTCT(this, 1e5, 800);
        JTCT.trace(T, p);
    } else if (type == "Joule-Inversion") {
        JouleInversionCurveTracer JICT(this, 1e5, 800);
        JICT.trace(T, p);
    } else if (type == "Ideal") {
        IdealCurveTracer ICT(this, 1e5, 800);
        ICT.trace(T, p);
    } else if (type == "Boyle") {
        BoyleCurveTracer BCT(this, 1e5, 800);
        BCT.trace(T, p);
    } else {
        throw ValueError(format("Invalid ideal curve type: %s", type.c_str()));
    }
};
std::vector<std::string> HelmholtzEOSMixtureBackend::calc_fluid_names() {
    std::vector<std::string> out;
    out.reserve(components.size());
    for (auto& component : components) {
        out.push_back(component.name);
    }
    return out;
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_ODP() {
    if (components.size() != 1) {
        throw ValueError(format("For now, calc_ODP is only valid for pure and pseudo-pure fluids, %d components", components.size()));
    } else {
        CoolPropDbl v = components[0].environment.ODP;
        if (!ValidNumber(v) || v < 0) {
            throw ValueError(format("ODP value is not specified or invalid"));
        }
        return v;
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_GWP20() {
    if (components.size() != 1) {
        throw ValueError(format("For now, calc_GWP20 is only valid for pure and pseudo-pure fluids, %d components", components.size()));
    } else {
        CoolPropDbl v = components[0].environment.GWP20;
        if (!ValidNumber(v) || v < 0) {
            throw ValueError(format("GWP20 value is not specified or invalid"));
        }
        return v;
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_GWP100() {
    if (components.size() != 1) {
        throw ValueError(format("For now, calc_GWP100 is only valid for pure and pseudo-pure fluids, %d components", components.size()));
    } else {
        CoolPropDbl v = components[0].environment.GWP100;
        if (!ValidNumber(v) || v < 0) {
            throw ValueError(format("GWP100 value is not specified or invalid"));
        }
        return v;
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_Hmolar_formation() {
    // Pure and pseudo-pure only.  The ideal-gas mole-fraction sum would be
    // exact, but a mixture is not a compound and the analogous entropy
    // quantity is not linear, so the two would not stay consistent.
    if (components.size() != 1) {
        throw ValueError(format("calc_Hmolar_formation is only valid for pure and pseudo-pure fluids, %zu components", components.size()));
    }
    CoolPropDbl v = components[0].standard_state.hmolar;
    if (!ValidNumber(v)) {
        throw ValueError(format("No standard enthalpy of formation is available for fluid [%s]; the source database "
                                "does not provide a value for this species",
                                components[0].name.c_str()));
    }
    return v;
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_GWP500() {
    if (components.size() != 1) {
        throw ValueError(format("For now, calc_GWP500 is only valid for pure and pseudo-pure fluids, %d components", components.size()));
    } else {
        CoolPropDbl v = components[0].environment.GWP500;
        if (!ValidNumber(v) || v < 0) {
            throw ValueError(format("GWP500 value is not specified or invalid"));
        }
        return v;
    }
}
CriticalState HelmholtzEOSMixtureBackend::calc_unique_stable_critical_point() {
    // The tracer also returns unstable points (e.g. negative-pressure ones at liquid-like
    // densities, see #3528); only the stable ones are candidates for "the" critical point
    std::vector<CriticalState> critpts = calc_all_critical_points();
    std::vector<CriticalState> stable;
    for (const auto& pt : critpts) {
        if (pt.stable) {
            stable.push_back(pt);
        }
    }
    if (stable.size() != 1) {
        throw ValueError(format("critical point finding routine found %d stable critical points (%d in total)", static_cast<int>(stable.size()),
                                static_cast<int>(critpts.size())));
    }
    return stable[0];
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_T_critical() {
    if (components.size() != 1) {
        return calc_unique_stable_critical_point().T;
    } else {
        if (get_config_bool(ENABLE_SUPERANCILLARIES) && is_pure()) {
            auto superanc_ptr = get_superanc();
            if (superanc_ptr) {
                return superanc_ptr->get_Tcrit_num();  // from the numerical critical point satisfying dp/drho|T = d2p/drho2|T = 0
            }
        }
        return components[0].crit.T;
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_p_critical() {
    if (components.size() != 1) {
        return calc_unique_stable_critical_point().p;
    } else {
        if (get_config_bool(ENABLE_SUPERANCILLARIES) && is_pure()) {
            auto superanc_ptr = get_superanc();
            if (superanc_ptr) {
                return superanc_ptr->get_pmax();  // from the numerical critical point satisfying dp/drho|T = d2p/drho2|T = 0
            }
        }
        return components[0].crit.p;
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_rhomolar_critical() {
    if (components.size() != 1) {
        return calc_unique_stable_critical_point().rhomolar;
    } else {
        if (get_config_bool(ENABLE_SUPERANCILLARIES) && is_pure()) {
            auto superanc_ptr = get_superanc();
            if (superanc_ptr) {
                return superanc_ptr->get_rhocrit_num();  // from the numerical critical point satisfying dp/drho|T = d2p/drho2|T = 0
            }
        }
        return components[0].crit.rhomolar;
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_pmax_sat() {
    if (is_pure_or_pseudopure) {
        if (components[0].EOS().pseudo_pure) {
            return components[0].EOS().max_sat_p.p;
        } else {
            return p_critical();
        }
    } else {
        throw ValueError("calc_pmax_sat not yet defined for mixtures");
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_Tmax_sat() {
    if (is_pure_or_pseudopure) {
        if (components[0].EOS().pseudo_pure) {
            double Tmax_sat = components[0].EOS().max_sat_T.T;
            if (!ValidNumber(Tmax_sat)) {
                return T_critical();
            } else {
                return Tmax_sat;
            }
        } else {
            return T_critical();
        }
    } else {
        throw ValueError("calc_Tmax_sat not yet defined for mixtures");
    }
}

void HelmholtzEOSMixtureBackend::calc_Tmin_sat(CoolPropDbl& Tmin_satL, CoolPropDbl& Tmin_satV) {
    if (is_pure_or_pseudopure) {
        Tmin_satL = components[0].EOS().sat_min_liquid.T;
        Tmin_satV = components[0].EOS().sat_min_vapor.T;
        return;
    } else {
        throw ValueError("calc_Tmin_sat not yet defined for mixtures");
    }
}

void HelmholtzEOSMixtureBackend::calc_pmin_sat(CoolPropDbl& pmin_satL, CoolPropDbl& pmin_satV) {
    if (is_pure_or_pseudopure) {
        pmin_satL = components[0].EOS().sat_min_liquid.p;
        pmin_satV = components[0].EOS().sat_min_vapor.p;
        return;
    } else {
        throw ValueError("calc_pmin_sat not yet defined for mixtures");
    }
}

// Minimum allowed saturation temperature the maximum of the saturation temperatures of liquid and vapor
// For pure fluids, both values are the same, for pseudo-pure they are probably the same, for mixtures they are definitely not the same

CoolPropDbl HelmholtzEOSMixtureBackend::calc_Tmax() {
    double summer = 0;
    for (unsigned int i = 0; i < components.size(); ++i) {
        summer += mole_fractions[i] * components[i].EOS().limits.Tmax;
    }
    return summer;
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_Tmin() {
    double summer = 0;
    for (unsigned int i = 0; i < components.size(); ++i) {
        summer += mole_fractions[i] * components[i].EOS().limits.Tmin;
    }
    return summer;
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_pmax() {
    double summer = 0;
    for (unsigned int i = 0; i < components.size(); ++i) {
        summer += mole_fractions[i] * components[i].EOS().limits.pmax;
    }
    return summer;
}

void HelmholtzEOSMixtureBackend::update_QT_pure_superanc(CoolPropDbl Q, CoolPropDbl T) {
    clear();
    _Q = Q;
    _T = T;
    if (!is_pure()) {
        throw ValueError(format("Is not a pure fluid"));
    }
    if (!get_config_bool(ENABLE_SUPERANCILLARIES)) {
        throw ValueError(format("Superancillaries are not enabled"));
    }
    auto superanc_ptr = get_superanc();
    if (!superanc_ptr) {
        throw ValueError(format("Superancillaries not available for this fluid"));
    }

    auto& superanc = *superanc_ptr;
    CoolPropDbl Tcrit_num = superanc.get_Tcrit_num();
    if (T > Tcrit_num) {
        throw ValueError(format("Temperature to QT_flash [%0.8Lg K] may not be above the numerical critical point of %0.15Lg K", T, Tcrit_num));
    }
    auto rhoL = superanc.eval_sat(T, 'D', 0);
    auto rhoV = superanc.eval_sat(T, 'D', 1);
    auto p = superanc.eval_sat(T, 'P', 1);
    SatL->update_TDmolarP_unchecked(T, rhoL, p);
    SatV->update_TDmolarP_unchecked(T, rhoV, p);
    _p = p;
    _rhomolar = 1 / (Q / rhoV + (1 - Q) / rhoL);
    _phase = iphase_twophase;

    post_update(false /*optional_checks*/);
}

void HelmholtzEOSMixtureBackend::update_TDmolarP_unchecked(CoolPropDbl T, CoolPropDbl rhomolar, CoolPropDbl p) {

    clear();

    _rhomolar = rhomolar;
    _T = T;
    _p = p;

    // Cleanup
    bool optional_checks = false;
    post_update(optional_checks);
}

void HelmholtzEOSMixtureBackend::update_DmolarT_direct(CoolPropDbl rhomolar, CoolPropDbl T) {
    // TODO: This is just a quick fix for #878 - should be done more systematically
    const CoolPropDbl rhomolar_min = 0;
    const CoolPropDbl T_min = 0;

    if (rhomolar < rhomolar_min) {
        throw ValueError(format("The molar density of %f mol/m3 is below the minimum of %f mol/m3", rhomolar, rhomolar_min));
    }

    if (T < T_min) {
        throw ValueError(format("The temperature of %f K is below the minimum of %f K", T, T_min));
    }

    CoolProp::input_pairs pair = DmolarT_INPUTS;
    // Set up the state
    pre_update(pair, rhomolar, T);

    _rhomolar = rhomolar;
    _T = T;
    _p = calc_pressure();

    // Cleanup
    bool optional_checks = false;
    post_update(optional_checks);
}

void HelmholtzEOSMixtureBackend::update_HmolarQ_with_guessT(CoolPropDbl hmolar, CoolPropDbl Q, CoolPropDbl Tguess) {
    CoolProp::input_pairs pair = CoolProp::HmolarQ_INPUTS;
    // Set up the state
    pre_update(pair, hmolar, Q);

    _hmolar = hmolar;
    _Q = Q;
    FlashRoutines::HQ_flash(*this, Tguess);

    // Cleanup
    post_update();
}
void HelmholtzEOSMixtureBackend::update_internal(HelmholtzEOSMixtureBackend& HEOS) {
    this->_hmolar = HEOS.hmolar();
    this->_smolar = HEOS.smolar();
    this->_T = HEOS.T();
    this->_umolar = HEOS.umolar();
    this->_p = HEOS.p();
    this->_rhomolar = HEOS.rhomolar();
    this->_Q = HEOS.Q();
    this->_phase = HEOS.phase();

    // Copy the derivatives as well
}
void HelmholtzEOSMixtureBackend::update_TP_guessrho(CoolPropDbl T, CoolPropDbl p, CoolPropDbl rhomolar_guess) {
    CoolProp::input_pairs pair = PT_INPUTS;
    // Set up the state
    pre_update(pair, p, T);

    // Do the flash call to find rho = f(T,p)
    CoolPropDbl rhomolar = solver_rho_Tp(T, p, rhomolar_guess);

    // Update the class with the new calculated density, unless solver_rho_Tp already left the state there through
    // update_DmolarT_direct (its Householder path does), which would only repeat the full alphar evaluation
    if (!(_rhomolar == rhomolar && _T == T)) {  // exact by design: the same doubles, not a tolerance
        update_DmolarT_direct(rhomolar, T);
    }

    // Skip the cleanup, already done in update_DmolarT_direct
}

void HelmholtzEOSMixtureBackend::pre_update(CoolProp::input_pairs& input_pair, CoolPropDbl& value1, CoolPropDbl& value2) {
    // Clear the state
    clear();

    if (is_pure_or_pseudopure == false && mole_fractions.size() == 0) {
        throw ValueError("Mole fractions must be set");
    }

    // If the inputs are in mass units, convert them to molar units
    mass_to_molar_inputs(input_pair, value1, value2);

    // Set the mole-fraction weighted gas constant for the mixture
    // (or the pure/pseudo-pure fluid) if it hasn't been set yet
    gas_constant();

    // Calculate and cache the reducing state
    calc_reducing_state();
}

void HelmholtzEOSMixtureBackend::update(CoolProp::input_pairs input_pair, double value1, double value2) {
    // Refuse a quality outside [0,1] (NaN included) before anything is touched:
    // pre_update() clears the cached state, and a half-written _Q would pair with
    // stale SatL/SatV to give a meaningless extrapolated hmass() etc. (#2195).
    check_input_quality(input_pair, value1, value2);

    // Mass-quality input pair on a true mixture: solve iteratively for Qmolar
    // before delegating to the molar-pair flash. Pure / pseudo-pure go through
    // mass_to_molar_inputs in the existing flow (handled below).
    if (CoolProp::is_Qmass_pair(input_pair) && !is_pure()) {
        update_Qmass_pair(input_pair, value1, value2);
        return;
    }

    if (get_debug_level() > 10) {
        std::cout << format("%s (%d): update called with (%d: (%s), %g, %g)", __FILE__, __LINE__, input_pair,
                            get_input_pair_short_desc(input_pair).c_str(), value1, value2)
                  << '\n';
    }

    CoolPropDbl ld_value1 = value1, ld_value2 = value2;
    pre_update(input_pair, ld_value1, ld_value2);
    value1 = ld_value1;
    value2 = ld_value2;

    switch (input_pair) {
        case PT_INPUTS:
            _p = value1;
            _T = value2;
            FlashRoutines::PT_flash(*this);
            break;
        case DmolarT_INPUTS:
            _rhomolar = value1;
            _T = value2;
            FlashRoutines::DHSU_T_flash(*this, iDmolar);
            break;
        case SmolarT_INPUTS:
            _smolar = value1;
            _T = value2;
            FlashRoutines::DHSU_T_flash(*this, iSmolar);
            break;
        case HmolarT_INPUTS:
            _hmolar = value1;
            _T = value2;
            FlashRoutines::DHSU_T_flash(*this, iHmolar);
            break;
        case TUmolar_INPUTS:
            _T = value1;
            _umolar = value2;
            FlashRoutines::DHSU_T_flash(*this, iUmolar);
            break;
        case DmolarP_INPUTS:
            _rhomolar = value1;
            _p = value2;
            FlashRoutines::DP_flash(*this);
            break;
        case DmolarHmolar_INPUTS:
            _rhomolar = value1;
            _hmolar = value2;
            FlashRoutines::HSU_D_flash(*this, iHmolar);
            break;
        case DmolarSmolar_INPUTS:
            _rhomolar = value1;
            _smolar = value2;
            FlashRoutines::HSU_D_flash(*this, iSmolar);
            break;
        case DmolarUmolar_INPUTS:
            _rhomolar = value1;
            _umolar = value2;
            FlashRoutines::HSU_D_flash(*this, iUmolar);
            break;
        case HmolarP_INPUTS:
            _hmolar = value1;
            _p = value2;
            FlashRoutines::HSU_P_flash(*this, iHmolar);
            break;
        case PSmolar_INPUTS:
            _p = value1;
            _smolar = value2;
            FlashRoutines::HSU_P_flash(*this, iSmolar);
            break;
        case PUmolar_INPUTS:
            _p = value1;
            _umolar = value2;
            FlashRoutines::HSU_P_flash(*this, iUmolar);
            break;
        case HmolarSmolar_INPUTS:
            _hmolar = value1;
            _smolar = value2;
            FlashRoutines::HS_flash(*this);
            break;
        case QT_INPUTS:
            _Q = value1;
            _T = value2;
            FlashRoutines::QT_flash(*this);
            break;
        case PQ_INPUTS:
            _p = value1;
            _Q = value2;
            FlashRoutines::PQ_flash(*this);
            break;
        case QSmolar_INPUTS:
            _Q = value1;
            _smolar = value2;
            FlashRoutines::QS_flash(*this);
            break;
        case HmolarQ_INPUTS:
            _hmolar = value1;
            _Q = value2;
            FlashRoutines::HQ_flash(*this);
            break;
        case DmolarQ_INPUTS:
            _rhomolar = value1;
            _Q = value2;
            FlashRoutines::DQ_flash(*this);
            break;
        default:
            throw ValueError(format("This pair of inputs [%s] is not yet supported", get_input_pair_short_desc(input_pair).c_str()));
    }

    post_update();
}
const std::vector<CoolPropDbl> HelmholtzEOSMixtureBackend::calc_mass_fractions() {
    // mass fraction is mass_i/total_mass;
    CoolPropDbl mm = molar_mass();
    std::vector<CoolPropDbl>& mole_fractions = get_mole_fractions_ref();
    std::vector<CoolPropDbl> mass_fractions(mole_fractions.size());
    for (std::size_t i = 0; i < mole_fractions.size(); ++i) {
        double mmi = get_fluid_constant(i, imolar_mass);
        mass_fractions[i] = mmi * (mole_fractions[i]) / mm;
    }
    return mass_fractions;
}

void HelmholtzEOSMixtureBackend::update_with_guesses(CoolProp::input_pairs input_pair, double value1, double value2,
                                                     const GuessesStructure& guesses) {
    check_input_quality(input_pair, value1, value2);

    if (get_debug_level() > 10) {
        std::cout << format("%s (%d): update called with (%d: (%s), %g, %g)", __FILE__, __LINE__, input_pair,
                            get_input_pair_short_desc(input_pair).c_str(), value1, value2)
                  << '\n';
    }

    CoolPropDbl ld_value1 = value1, ld_value2 = value2;
    pre_update(input_pair, ld_value1, ld_value2);
    value1 = ld_value1;
    value2 = ld_value2;

    switch (input_pair) {
        case PQ_INPUTS:
            _p = value1;
            _Q = value2;
            FlashRoutines::PQ_flash_with_guesses(*this, guesses);
            break;
        case QT_INPUTS:
            _Q = value1;
            _T = value2;
            FlashRoutines::QT_flash_with_guesses(*this, guesses);
            break;
        case PT_INPUTS:
            _p = value1;
            _T = value2;
            FlashRoutines::PT_flash_with_guesses(*this, guesses);
            break;
        case DmolarQ_INPUTS:
            _rhomolar = value1;
            _Q = value2;
            FlashRoutines::DQ_flash_with_guesses(*this, guesses);
            break;
        case HmolarQ_INPUTS:
            _hmolar = value1;
            _Q = value2;
            FlashRoutines::HQ_flash_with_guesses(*this, guesses);
            break;
        case QSmolar_INPUTS:
            _Q = value1;
            _smolar = value2;
            FlashRoutines::QS_flash_with_guesses(*this, guesses);
            break;
        default:
            throw ValueError(format("This pair of inputs [%s] is not yet supported", get_input_pair_short_desc(input_pair).c_str()));
    }
    post_update();
}

void HelmholtzEOSMixtureBackend::post_update(bool optional_checks) {
    // Check the values that must always be set
    //if (_p < 0){ throw ValueError("p is less than zero");}
    if (!ValidNumber(_p)) {
        throw ValueError("p is not a valid number");
    }
    //if (_T < 0){ throw ValueError("T is less than zero");}
    if (!ValidNumber(_T)) {
        throw ValueError("T is not a valid number");
    }
    if (_rhomolar < 0) {
        throw ValueError("rhomolar is less than zero");
    }
    if (!ValidNumber(_rhomolar)) {
        throw ValueError("rhomolar is not a valid number");
    }

    if (optional_checks) {
        if (!ValidNumber(_Q)) {
            throw ValueError("Q is not a valid number");
        }
        if (_phase == iphase_unknown) {
            throw ValueError("_phase is unknown");
        }
    }

    // Set the reduced variables
    _tau = _reducing.T / _T;
    _delta = _rhomolar / _reducing.rhomolar;

    // Update the terms in the excess contribution
    if (!is_pure_or_pseudopure) {
        residual_helmholtz->Excess.update(_tau, _delta);
    }
}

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
}  // namespace

// The work arrays have `chunk` entries and every index is below n <= chunk; checked access would stop
// these loops from vectorizing.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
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
    if (input_pair != DmolarT_INPUTS && input_pair != DmassT_INPUTS) {
        throw ValueError(format("fast_evaluate (HEOS): input_pair %s not supported (use DmolarT_INPUTS or DmassT_INPUTS)",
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

    const SimpleState reducing = calc_reducing_state_nocache(mole_fractions);
    const double Tr = reducing.T, rhor = reducing.rhomolar, R = calc_gas_constant(), M = calc_molar_mass();
    const double Tcrit = is_pure_or_pseudopure ? static_cast<double>(T_critical()) : 0.0;  // mixtures have an imposed phase
    const double to_molar = (input_pair == DmassT_INPUTS) ? 1 / M : 1.0;
    const double NaN = std::numeric_limits<double>::quiet_NaN();

    constexpr std::size_t chunk = 128;
    std::array<double, chunk> delta{}, lndelta{}, Q{};
    std::array<std::array<double, chunk>, 6> a{};  // a00, a10, a20, a01, a11, a02

    // Residual derivatives at the current tau for the first n entries of `delta`
    const auto residual = [&](double tau, std::size_t n) {
        if (density_batch) {
            if (second_order) {
                density_batch->second_order(delta.data(), n, {a[0].data(), a[1].data(), a[2].data(), a[3].data(), a[4].data(), a[5].data()});
                density_batch->log(delta.data(), n, lndelta.data());
            } else {
                density_batch->delta_derivatives(delta.data(), n, 1, {a[0].data(), a[1].data(), nullptr, nullptr, nullptr});
            }
            return;
        }
        for (std::size_t i = 0; i < n; ++i) {
            const HelmholtzDerivatives d = is_pure_or_pseudopure ? components[0].EOS().alphar.all(tau, delta[i])
                                                                 : residual_helmholtz->all(*this, mole_fractions, tau, delta[i], false);
            a[0][i] = d.alphar;
            a[1][i] = d.dalphar_ddelta;
            a[2][i] = d.d2alphar_ddelta2;
            a[3][i] = d.dalphar_dtau;
            a[4][i] = d.d2alphar_ddelta_dtau;
            a[5][i] = d.d2alphar_dtau2;
            lndelta[i] = std::log(delta[i]);
        }
    };

    std::size_t k0 = 0;
    while (k0 < N_inputs) {
        const double T = val2[k0];
        std::size_t k1 = k0 + 1;
        while (k1 < N_inputs && val2[k1] == T)
            ++k1;
        const auto fail = [&](std::size_t k, int status) {
            status_flags[k] = status;
            std::fill_n(out_buffer + k * N_outputs, N_outputs, NaN);
        };
        const auto fail_isotherm = [&](int status) {
            for (std::size_t k = k0; k < k1; ++k)
                fail(k, status);
            k0 = k1;
        };
        if (!std::isfinite(T) || T <= 0) {
            fail_isotherm(fast_evaluate_out_of_range);
            continue;
        }

        // Saturation state for the phase check, by the same rule as T_phase_determination_pure_or_pseudopure
        std::optional<SuperancSatPoint> sat;
        if (!impose_homogeneous && T < Tcrit && std::abs(T - Tcrit) >= 10 * DBL_EPSILON) {
            try {
                sat = superanc_saturation_at_T(T);
            } catch (const std::exception&) {
                // Between the numerical critical point of the superancillary and Tcrit; update() throws here too
                fail_isotherm(fast_evaluate_out_of_range);
                continue;
            }
            if (!sat) {
                fail_isotherm(fast_evaluate_unsupported_input);
                continue;
            }
        }

        const double tau = Tr / T, RT = R * T;
        if (density_batch) density_batch->set_tau(tau, second_order);
        // alpha0 = f(tau) + k*ln(delta), with k = d(alpha0)/d(ln delta) (1 unless the EOS scales alpha0)
        double a0 = 0, a0_lndelta = 0, a0t = 0, a0tt = 0;
        if (second_order) {
            const HelmholtzDerivatives id = calc_all_alpha0_derivs_nocache(mole_fractions, tau, 1.0, Tr, rhor);
            // For mixtures alpha0 is a sum of x_i*(R_i/Rmix)*alpha0_i with the cached Rmix, which is stale if the
            // gas-constant configuration changed since the last update(); put it on the R used here.
            const double scale = is_pure_or_pseudopure ? 1.0 : static_cast<double>(gas_constant()) / R;
            a0 = scale * id.alphar;
            a0_lndelta = scale * id.dalphar_ddelta;
            a0t = scale * id.dalphar_dtau;
            a0tt = scale * id.d2alphar_dtau2;
        }

        // Molar properties of entry i of the work arrays, as the calc_*molar() functions
        const auto h = [&](std::size_t i) { return RT * (1 + tau * (a0t + a[3][i]) + delta[i] * a[1][i]); };
        const auto s = [&](std::size_t i) { return R * (tau * (a0t + a[3][i]) - (a0 + a0_lndelta * lndelta[i]) - a[0][i]); };
        const auto u = [&](std::size_t i) { return RT * tau * (a0t + a[3][i]); };
        const auto helm = [&](std::size_t i) { return RT * (a0 + a0_lndelta * lndelta[i] + a[0][i]); };
        const auto gibbs = [&](std::size_t i) { return RT * (1 + a0 + a0_lndelta * lndelta[i] + a[0][i] + delta[i] * a[1][i]); };
        const auto cv_R = [&](std::size_t i) { return -tau * tau * (a[5][i] + a0tt); };
        const auto dpdrho_RT = [&](std::size_t i) { return 1 + 2 * delta[i] * a[1][i] + delta[i] * delta[i] * a[2][i]; };
        const auto dpdT_rhoR = [&](std::size_t i) { return 1 + delta[i] * a[1][i] - delta[i] * tau * a[4][i]; };

        // Saturated liquid [0] and vapor [1] values of the lever-rule properties, filled if a point is in the dome
        struct
        {
            bool filled = false;
            bool valid = false;  ///< update() would accept both saturation states
            std::array<double, 2> h{}, s{}, u{}, helm{}, gibbs{};
        } ends;

        for (std::size_t c0 = k0; c0 < k1; c0 += chunk) {
            const std::size_t n = std::min(chunk, k1 - c0);
            bool any_dome = false;
            for (std::size_t i = 0; i < n; ++i) {
                const double rho = val1[c0 + i] * to_molar;
                Q[i] = -1;
                // The logarithm in the kernel needs a normal number
                if (!std::isfinite(rho) || !(rho / rhor >= std::numeric_limits<double>::min())) {
                    status_flags[c0 + i] = fast_evaluate_out_of_range;
                    continue;
                }
                status_flags[c0 + i] = fast_evaluate_ok;
                if (sat) {
                    const double q = (1 / rho - 1 / sat->rhomolarL) / (1 / sat->rhomolarV - 1 / sat->rhomolarL);
                    if (q > 0 && q < 1) {
                        Q[i] = q;
                        any_dome = true;
                    } else if (std::isnan(q)) {
                        status_flags[c0 + i] = fast_evaluate_out_of_range;
                    }
                }
            }
            if (any_dome && !ends.filled) {
                // Far below the triple point the extrapolated superancillary can give densities that are
                // negative or where the EOS overflows; update() throws for such a saturation state.
                delta[0] = sat->rhomolarL / rhor;
                delta[1] = sat->rhomolarV / rhor;
                ends.valid = std::isfinite(sat->p);
                for (std::size_t i = 0; i < 2; ++i) {
                    if (!std::isfinite(delta[i]) || !(delta[i] >= std::numeric_limits<double>::min())) {
                        ends.valid = false;
                        delta[i] = 1.5;
                    }
                }
                residual(tau, 2);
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
            }
            if (any_dome && !ends.valid) {
                for (std::size_t i = 0; i < n; ++i) {
                    if (Q[i] >= 0) status_flags[c0 + i] = fast_evaluate_out_of_range;
                }
            }
            for (std::size_t i = 0; i < n; ++i) {
                // A failed point still occupies a lane: give it a harmless density
                delta[i] = (status_flags[c0 + i] == fast_evaluate_ok) ? val1[c0 + i] * to_molar / rhor : 1.5;
            }
            residual(tau, n);

            for (std::size_t o = 0; o < N_outputs; ++o) {
                const auto fill = [&](const auto& value) {
                    for (std::size_t i = 0; i < n; ++i)
                        out_buffer[(c0 + i) * N_outputs + o] = value(i);
                };
                const auto lever = [&](const auto& single, const std::array<double, 2>& end, double scale) {
                    fill([&](std::size_t i) { return scale * (Q[i] >= 0 ? Q[i] * end[1] + (1 - Q[i]) * end[0] : single(i)); });
                };
                const auto homogeneous = [&](const auto& single) { fill([&](std::size_t i) { return Q[i] >= 0 ? NaN : single(i); }); };
                const auto cp_R = [&](std::size_t i) { return cv_R(i) + dpdT_rhoR(i) * dpdT_rhoR(i) / dpdrho_RT(i); };
                switch (outputs[o]) {
                    case iT:
                        fill([&](std::size_t) { return T; });
                        break;
                    case iP:
                        fill(
                          [&](std::size_t i) { return Q[i] >= 0 ? static_cast<double>(sat->p) : delta[i] * rhor * RT * (1 + delta[i] * a[1][i]); });
                        break;
                    case iDmolar:
                        fill([&](std::size_t i) { return val1[c0 + i] * to_molar; });
                        break;
                    case iDmass:
                        fill([&](std::size_t i) { return input_pair == DmassT_INPUTS ? val1[c0 + i] : val1[c0 + i] * M; });
                        break;
                    case iQ:
                        fill([&](std::size_t i) { return Q[i]; });
                        break;
                    case iHmolar:
                        lever(h, ends.h, 1);
                        break;
                    case iHmass:
                        lever(h, ends.h, 1 / M);
                        break;
                    case iSmolar:
                        lever(s, ends.s, 1);
                        break;
                    case iSmass:
                        lever(s, ends.s, 1 / M);
                        break;
                    case iUmolar:
                        lever(u, ends.u, 1);
                        break;
                    case iUmass:
                        lever(u, ends.u, 1 / M);
                        break;
                    case iGmolar:
                        lever(gibbs, ends.gibbs, 1);
                        break;
                    case iGmass:
                        lever(gibbs, ends.gibbs, 1 / M);
                        break;
                    case iHelmholtzmolar:
                        lever(helm, ends.helm, 1);
                        break;
                    case iHelmholtzmass:
                        lever(helm, ends.helm, 1 / M);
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
                        homogeneous([&](std::size_t i) { return std::sqrt(RT / M * (dpdrho_RT(i) + dpdT_rhoR(i) * dpdT_rhoR(i) / cv_R(i))); });
                        break;
                    default:  // excluded by the check before the loop
                        fill([&](std::size_t) { return NaN; });
                        break;
                }
            }
            for (std::size_t i = 0; i < n; ++i) {
                if (status_flags[c0 + i] != fast_evaluate_ok) {
                    fail(c0 + i, status_flags[c0 + i]);
                } else if (Q[i] < 0 && !std::isfinite(a[1][i])) {
                    fail(c0 + i, fast_evaluate_out_of_range);  // the EOS overflowed: no pressure
                }
            }
        }
        k0 = k1;
    }
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

CoolPropDbl HelmholtzEOSMixtureBackend::calc_Bvirial() {
    return 1 / rhomolar_reducing() * calc_alphar_deriv_nocache(0, 1, mole_fractions, _tau, 1e-12);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_dBvirial_dT() {
    SimpleState red = get_reducing_state();
    CoolPropDbl dtau_dT = -red.T / pow(_T, 2);
    return 1 / red.rhomolar * calc_alphar_deriv_nocache(1, 1, mole_fractions, _tau, 1e-12) * dtau_dT;
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_Cvirial() {
    return 1 / pow(rhomolar_reducing(), 2) * calc_alphar_deriv_nocache(0, 2, mole_fractions, _tau, 1e-12);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_dCvirial_dT() {
    SimpleState red = get_reducing_state();
    CoolPropDbl dtau_dT = -red.T / pow(_T, 2);
    return 1 / pow(red.rhomolar, 2) * calc_alphar_deriv_nocache(1, 2, mole_fractions, _tau, 1e-12) * dtau_dT;
}
void HelmholtzEOSMixtureBackend::p_phase_determination_pure_or_pseudopure(int other, CoolPropDbl value, bool& saturation_called) {
    /*
    Determine the phase given p and one other state variable
    */
    saturation_called = false;

    // Reference declaration to save indexing
    CoolPropFluid& component = components[0];

    // Maximum saturation temperature - Equal to critical pressure for pure fluids
    CoolPropDbl psat_max = calc_pmax_sat();

    double T_crit_ = T_critical(), rhomolar_crit_ = rhomolar_critical();
    auto smolar_critical = [this, &T_crit_, &rhomolar_crit_]() { return this->calc_smolar_nocache(T_crit_, rhomolar_crit_); };
    auto hmolar_critical = [this, &T_crit_, &rhomolar_crit_]() { return this->calc_hmolar_nocache(T_crit_, rhomolar_crit_); };
    auto umolar_critical = [this, &T_crit_, &rhomolar_crit_]() { return this->calc_umolar_nocache(T_crit_, rhomolar_crit_); };

    // Check supercritical pressure
    if (_p > psat_max) {
        _Q = 1e9;
        switch (other) {
            case iT: {
                // Check for the presence of the melting line (skipped when the caller has
                // opted out of property-limit checks, mirroring the subcritical path below).
                // Also skip when _p is below the lower bound of the melting-line fit
                // (i.e. below the triple-point pressure); the fit is undefined there and
                // the fluid must be gas or gas+solid, never liquid.
                if (has_melting_line() && !get_config_bool(DONT_CHECK_PROPERTY_LIMITS) && _p > calc_melting_line(iP_min, -1, -1)) {
                    double Tm = melting_line(iT, iP, _p);
                    if (_T < Tm - 0.001) {
                        throw ValueError(format("For now, we don't support T [%g K] below Tmelt(p) [%g K]", _T, Tm));
                    }
                }
                if (_T > T_crit_) {
                    this->_phase = iphase_supercritical;
                    return;
                } else {
                    this->_phase = iphase_supercritical_liquid;
                    return;
                }
            }
            case iDmolar: {
                if (_rhomolar < rhomolar_crit_) {
                    this->_phase = iphase_supercritical_gas;
                    return;
                } else {
                    this->_phase = iphase_supercritical_liquid;
                    return;
                }
            }
            case iSmolar: {
                if (_smolar.pt() > smolar_critical()) {
                    this->_phase = iphase_supercritical_gas;
                    return;
                } else {
                    this->_phase = iphase_supercritical_liquid;
                    return;
                }
            }
            case iHmolar: {
                if (_hmolar.pt() > hmolar_critical()) {
                    this->_phase = iphase_supercritical_gas;
                    return;
                } else {
                    this->_phase = iphase_supercritical_liquid;
                    return;
                }
            }
            case iUmolar: {
                if (_umolar.pt() > umolar_critical()) {
                    this->_phase = iphase_supercritical_gas;
                    return;
                } else {
                    this->_phase = iphase_supercritical_liquid;
                    return;
                }
            }
            default: {
                throw ValueError("supercritical pressure but other invalid for now");
            }
        }
    }
    // Check between triple point pressure and psat_max
    else if (_p >= components[0].EOS().ptriple * 0.9999 && _p <= psat_max) {

        // First try the superancillaries, use them to determine the state if you can
        {
            const auto sat = superanc_saturation_at_p(_p);
            // A superancillary is available, it will be used to determine the phase
            if (sat) {
                auto Tsat = sat->T;
                auto rhoL = sat->rhomolarL;
                auto rhoV = sat->rhomolarV;
                auto psat = _p;

                if (other == iT) {
                    if (value < Tsat - 100 * DBL_EPSILON) {
                        if (has_melting_line() && !get_config_bool(DONT_CHECK_PROPERTY_LIMITS) && _p > calc_melting_line(iP_min, -1, -1)) {
                            double Tm = melting_line(iT, iP, _p);
                            if (_T < Tm - 0.001) {
                                throw ValueError(format("For now, we don't support T [%g K] below Tmelt(p) [%g K]", _T, Tm));
                            }
                        }
                        _phase = iphase_liquid;
                        _Q = -1000;
                        return;
                    } else if (value > Tsat + 100 * DBL_EPSILON) {
                        this->_phase = iphase_gas;
                        _Q = 1000;
                        return;
                    } else {
                        this->_phase = iphase_twophase;
                    }
                }
                SatL->update_TDmolarP_unchecked(Tsat, rhoL, psat);
                SatV->update_TDmolarP_unchecked(Tsat, rhoV, psat);
                double Q = NAN;
                switch (other) {
                    case iDmolar:
                        Q = (1 / value - 1 / SatL->rhomolar()) / (1 / SatV->rhomolar() - 1 / SatL->rhomolar());
                        break;
                    case iSmolar:
                        Q = (value - SatL->smolar()) / (SatV->smolar() - SatL->smolar());
                        break;
                    case iHmolar:
                        Q = (value - SatL->hmolar()) / (SatV->hmolar() - SatL->hmolar());
                        break;
                    case iUmolar:
                        Q = (value - SatL->umolar()) / (SatV->umolar() - SatL->umolar());
                        break;
                    default:
                        throw ValueError(format("bad input for other"));
                }
                // At the critical point itself (p == pc, which a superancillary maps onto the end of its
                // table) the saturated states coincide, and Q is 0/0, +-inf, or a huge number whose sign is
                // rounding noise in y_V - y_L.  It used to fall through as two-phase with rho = NaN (SRK CO2,
                // P,H at exactly pc, on x86-64 where rhoL == rhoV to the bit), or could misclassify a liquid
                // as gas elsewhere.  Decide on the state, not the bits: where the saturated densities coincide
                // to 1e-10 (the tables agree to ~1e-12 at their critical end, and the sign of y_V - y_L is
                // reliable well inside 1e-10; for a cubic the band is ~1e-20 in 1 - T/Tc, i.e. p within a few
                // ulp of pc), classify as the p > psat_max branch above does, against the critical value.  A
                // non-finite tabulated density is an error, not a critical point.
                if (!ValidNumber(rhoL) || !ValidNumber(rhoV)) {
                    throw ValueError(format("superancillary saturated densities are not finite at p = %g Pa", static_cast<double>(_p)));
                }
                if (!std::isfinite(Q) || !(std::abs(rhoV - rhoL) > 1e-10 * std::abs(rhoL))) {
                    bool gas_like = false;
                    switch (other) {
                        case iDmolar:
                            gas_like = value < rhomolar_crit_;
                            break;
                        case iSmolar:
                            gas_like = value > smolar_critical();
                            break;
                        case iHmolar:
                            gas_like = value > hmolar_critical();
                            break;
                        default:  // iUmolar; any other key already threw above
                            gas_like = value > umolar_critical();
                            break;
                    }
                    this->_phase = gas_like ? iphase_supercritical_gas : iphase_supercritical_liquid;
                    SatL->clear();
                    SatV->clear();
                    _Q = 1e9;
                    return;
                }
                // Start off by setting variables based on assumption that the state is two-phase
                if (Q < -1e-9) {
                    this->_phase = iphase_liquid;
                    SatL->clear();
                    SatV->clear();
                    _Q = -1000;
                    _TLanc = Tsat;
                } else if (Q > 1 + 1e-9) {
                    this->_phase = iphase_gas;
                    SatL->clear();
                    SatV->clear();
                    _Q = 1000;
                } else {
                    _T = Tsat;
                    _Q = Q;
                    _rhomolar = 1 / (_Q / SatV->rhomolar() + (1 - _Q) / SatL->rhomolar());
                    this->_phase = iphase_twophase;
                }
                return;
            }
        }

        // Then fall back to normal ancillaries, use them to determine the state if you can

        // Calculate dew and bubble temps from the ancillaries (everything needs them)
        _TLanc = components[0].ancillaries.pL.invert(_p);
        _TVanc = components[0].ancillaries.pV.invert(_p);

        bool definitely_two_phase = false;

        // Try using the ancillaries for P,H,S if they are there
        switch (other) {
            case iT: {

                if (has_melting_line() && _p > calc_melting_line(iP_min, -1, -1)) {
                    double Tm = melting_line(iT, iP, _p);
                    if (get_config_bool(DONT_CHECK_PROPERTY_LIMITS)) {
                        _phase = iphase_liquid;
                    } else {
                        if (_T < Tm - 0.001) {
                            throw ValueError(format("For now, we don't support T [%g K] below Tmelt(p) [%g K]", _T, Tm));
                        }
                    }
                } else {
                    if (get_config_bool(DONT_CHECK_PROPERTY_LIMITS)) {
                        _phase = iphase_liquid;
                    } else {
                        if (_T < Tmin() - 0.001) {
                            throw ValueError(format("For now, we don't support T [%g K] below Tmin(saturation) [%g K]", _T, Tmin()));
                        }
                    }
                }

                CoolPropDbl T_vap = 0.1 + static_cast<double>(_TVanc);
                CoolPropDbl T_liq = -0.1 + static_cast<double>(_TLanc);

                if (value > T_vap) {
                    this->_phase = iphase_gas;
                    _Q = -1000;
                    return;
                } else if (value < T_liq) {
                    this->_phase = iphase_liquid;
                    _Q = 1000;
                    return;
                }
                break;
            }
            case iHmolar: {
                if (!component.ancillaries.hL.enabled()) {
                    break;
                }
                // Ancillaries are h-h_anchor, so add back h_anchor
                CoolPropDbl h_liq = component.ancillaries.hL.evaluate(_TLanc) + component.EOS().hs_anchor.hmolar;
                CoolPropDbl h_liq_error_band = component.ancillaries.hL.get_max_abs_error();
                CoolPropDbl h_vap = h_liq + component.ancillaries.hLV.evaluate(_TLanc);
                CoolPropDbl h_vap_error_band = h_liq_error_band + component.ancillaries.hLV.get_max_abs_error();

                //                HelmholtzEOSMixtureBackend HEOS(components);
                //                HEOS.update(QT_INPUTS, 1, _TLanc);
                //                double h1 = HEOS.hmolar();
                //                HEOS.update(QT_INPUTS, 0, _TLanc);
                //                double h0 = HEOS.hmolar();

                // Check if in range given the accuracy of the fit
                if (value > h_vap + h_vap_error_band) {
                    this->_phase = iphase_gas;
                    _Q = -1000;
                    return;
                } else if (value < h_liq - h_liq_error_band) {
                    this->_phase = iphase_liquid;
                    _Q = 1000;
                    return;
                } else if (value > h_liq + h_liq_error_band && value < h_vap - h_vap_error_band) {
                    definitely_two_phase = true;
                }
                break;
            }
            case iSmolar: {
                if (!component.ancillaries.sL.enabled()) {
                    break;
                }
                // Ancillaries are s-s_anchor, so add back s_anchor
                CoolPropDbl s_anchor = component.EOS().hs_anchor.smolar;
                CoolPropDbl s_liq = component.ancillaries.sL.evaluate(_TLanc) + s_anchor;
                CoolPropDbl s_liq_error_band = component.ancillaries.sL.get_max_abs_error();
                CoolPropDbl s_vap = s_liq + component.ancillaries.sLV.evaluate(_TVanc);
                CoolPropDbl s_vap_error_band = s_liq_error_band + component.ancillaries.sLV.get_max_abs_error();

                // Check if in range given the accuracy of the fit
                if (value > s_vap + s_vap_error_band) {
                    this->_phase = iphase_gas;
                    _Q = -1000;
                    return;
                } else if (value < s_liq - s_liq_error_band) {
                    this->_phase = iphase_liquid;
                    _Q = 1000;
                    return;
                } else if (value > s_liq + s_liq_error_band && value < s_vap - s_vap_error_band) {
                    definitely_two_phase = true;
                }
                break;
            }
            case iUmolar: {
                if (!component.ancillaries.hL.enabled()) {
                    break;
                }
                // u = h-p/rho

                // Ancillaries are h-h_anchor, so add back h_anchor
                CoolPropDbl h_liq = component.ancillaries.hL.evaluate(_TLanc) + component.EOS().hs_anchor.hmolar;
                CoolPropDbl h_liq_error_band = component.ancillaries.hL.get_max_abs_error();
                CoolPropDbl h_vap = h_liq + component.ancillaries.hLV.evaluate(_TLanc);
                CoolPropDbl h_vap_error_band = h_liq_error_band + component.ancillaries.hLV.get_max_abs_error();
                CoolPropDbl rho_vap = component.ancillaries.rhoV.evaluate(_TVanc);
                CoolPropDbl rho_liq = component.ancillaries.rhoL.evaluate(_TLanc);
                CoolPropDbl u_liq = h_liq - _p / rho_liq;
                CoolPropDbl u_vap = h_vap - _p / rho_vap;
                CoolPropDbl u_liq_error_band = 1.5 * h_liq_error_band;  // Most of error is in enthalpy
                CoolPropDbl u_vap_error_band = 1.5 * h_vap_error_band;  // Most of error is in enthalpy

                // Check if in range given the accuracy of the fit
                if (value > u_vap + u_vap_error_band) {
                    this->_phase = iphase_gas;
                    _Q = -1000;
                    return;
                } else if (value < u_liq - u_liq_error_band) {
                    this->_phase = iphase_liquid;
                    _Q = 1000;
                    return;
                } else if (value > u_liq + u_liq_error_band && value < u_vap - u_vap_error_band) {
                    definitely_two_phase = true;
                }
                break;
            }
            default: {
            }
        }

        // Now either density is an input, or an ancillary for h,s,u is missing
        // Always calculate the densities using the ancillaries
        if (!definitely_two_phase) {
            _rhoVanc = component.ancillaries.rhoV.evaluate(_TVanc);
            _rhoLanc = component.ancillaries.rhoL.evaluate(_TLanc);
            CoolPropDbl rho_vap = 0.95 * static_cast<double>(_rhoVanc);
            CoolPropDbl rho_liq = 1.05 * static_cast<double>(_rhoLanc);
            switch (other) {
                case iDmolar: {
                    if (value < rho_vap) {
                        this->_phase = iphase_gas;
                        return;
                    } else if (value > rho_liq) {
                        this->_phase = iphase_liquid;
                        return;
                    }
                    break;
                }
                default:
                    break;  // non-density inputs fall through to the full VLE path below
            }
        }

        if (!is_pure_or_pseudopure) {
            throw ValueError("possibly two-phase inputs not supported for mixtures for now");
        }

        // The slow full VLE calculation is required
        {

            // Actually have to use saturation information sadly
            // For the given pressure, find the saturation state
            // Run the saturation routines to determine the saturation densities and pressures
            HelmholtzEOSMixtureBackend HEOS(components);
            HEOS._p = this->_p;
            HEOS._Q = 0;  // ?? What is the best to do here? Doesn't matter for our purposes since pure fluid
            FlashRoutines::PQ_flash(HEOS);

            // We called the saturation routines, so HEOS.SatL and HEOS.SatV are now updated
            // with the saturated liquid and vapor values, which can therefore be used in
            // the other solvers
            saturation_called = true;

            CoolPropDbl Q = NAN;

            if (other == iT) {
                if (value < HEOS.SatL->T() - 100 * DBL_EPSILON) {
                    this->_phase = iphase_liquid;
                    _Q = -1000;
                    return;
                } else if (value > HEOS.SatV->T() + 100 * DBL_EPSILON) {
                    this->_phase = iphase_gas;
                    _Q = 1000;
                    return;
                } else {
                    this->_phase = iphase_twophase;
                }
            }
            switch (other) {
                case iDmolar:
                    Q = (1 / value - 1 / HEOS.SatL->rhomolar()) / (1 / HEOS.SatV->rhomolar() - 1 / HEOS.SatL->rhomolar());
                    break;
                case iSmolar:
                    Q = (value - HEOS.SatL->smolar()) / (HEOS.SatV->smolar() - HEOS.SatL->smolar());
                    break;
                case iHmolar:
                    Q = (value - HEOS.SatL->hmolar()) / (HEOS.SatV->hmolar() - HEOS.SatL->hmolar());
                    break;
                case iUmolar:
                    Q = (value - HEOS.SatL->umolar()) / (HEOS.SatV->umolar() - HEOS.SatL->umolar());
                    break;
                default:
                    throw ValueError(format("bad input for other"));
            }
            // TODO: Check the speed penalty of these calls
            // Update the states
            if (this->SatL) this->SatL->update(DmolarT_INPUTS, HEOS.SatL->rhomolar(), HEOS.SatL->T());
            if (this->SatV) this->SatV->update(DmolarT_INPUTS, HEOS.SatV->rhomolar(), HEOS.SatV->T());
            // Update the two-Phase variables
            _rhoLmolar = HEOS.SatL->rhomolar();
            _rhoVmolar = HEOS.SatV->rhomolar();

            //
            if (Q < -1e-9) {
                this->_phase = iphase_liquid;
                _Q = -1000;
                return;
            } else if (Q > 1 + 1e-9) {
                this->_phase = iphase_gas;
                _Q = 1000;
                return;
            } else {
                this->_phase = iphase_twophase;
            }

            _Q = Q;
            // Load the outputs
            _T = _Q * HEOS.SatV->T() + (1 - _Q) * HEOS.SatL->T();
            _rhomolar = 1 / (_Q / HEOS.SatV->rhomolar() + (1 - _Q) / HEOS.SatL->rhomolar());
            return;
        }
    } else if (_p < components[0].EOS().ptriple * 0.9999) {
        if (other == iT) {
            if (_T > std::max(Tmin(), Ttriple())) {
                _phase = iphase_gas;
            } else {
                if (get_config_bool(DONT_CHECK_PROPERTY_LIMITS)) {
                    _phase = iphase_gas;
                } else {
                    throw NotImplementedError(format("For now, we don't support p [%g Pa] below ptriple [%g Pa] when T [%g] is less than Tmin [%g]",
                                                     _p, components[0].EOS().ptriple, _T, std::max(Tmin(), Ttriple())));
                }
            }
        } else {
            _phase = iphase_gas;
        }
    } else {
        throw ValueError(format("The pressure [%g Pa] cannot be used in p_phase_determination", _p));
    }
}
void HelmholtzEOSMixtureBackend::calc_ssat_max() {
    class Residual : public FuncWrapper1D
    {
       public:
        HelmholtzEOSMixtureBackend* HEOS;
        Residual(HelmholtzEOSMixtureBackend& HEOS) : HEOS(&HEOS) {};
        double call(double T) override {
            HEOS->update(QT_INPUTS, 1, T);
            // dTdp_along_sat
            double dTdp_along_sat =
              HEOS->T() * (1 / HEOS->SatV->rhomolar() - 1 / HEOS->SatL->rhomolar()) / (HEOS->SatV->hmolar() - HEOS->SatL->hmolar());
            // dsdT_along_sat;
            return HEOS->SatV->first_partial_deriv(iSmolar, iT, iP) + HEOS->SatV->first_partial_deriv(iSmolar, iP, iT) / dTdp_along_sat;
        }
    };
    if (!ssat_max.is_valid() && ssat_max.exists != SsatSimpleState::SSAT_MAX_DOESNT_EXIST) {
        shared_ptr<CoolProp::HelmholtzEOSMixtureBackend> HEOS_copy = std::make_shared<CoolProp::HelmholtzEOSMixtureBackend>(get_components());
        Residual resid(*HEOS_copy);
        const CoolProp::SimpleState& tripleV = HEOS_copy->get_components()[0].triple_vapor;
        double v1 = resid.call(hsat_max.T);
        double v2 = resid.call(tripleV.T);
        // If there is a sign change, there is a maxima, otherwise there is no local maxima/minima
        if (v1 * v2 < 0) {
            Brent(resid, hsat_max.T, tripleV.T, DBL_EPSILON, 1e-8, 30);
            ssat_max.T = resid.HEOS->T();
            ssat_max.p = resid.HEOS->p();
            ssat_max.rhomolar = resid.HEOS->rhomolar();
            ssat_max.hmolar = resid.HEOS->hmolar();
            ssat_max.smolar = resid.HEOS->smolar();
            ssat_max.exists = SsatSimpleState::SSAT_MAX_DOES_EXIST;
        } else {
            ssat_max.exists = SsatSimpleState::SSAT_MAX_DOESNT_EXIST;
        }
    }
}
void HelmholtzEOSMixtureBackend::calc_hsat_max() {
    class Residualhmax : public FuncWrapper1D
    {
       public:
        HelmholtzEOSMixtureBackend* HEOS;
        Residualhmax(HelmholtzEOSMixtureBackend& HEOS) : HEOS(&HEOS) {};
        double call(double T) override {
            HEOS->update(QT_INPUTS, 1, T);
            // dTdp_along_sat
            double dTdp_along_sat =
              HEOS->T() * (1 / HEOS->SatV->rhomolar() - 1 / HEOS->SatL->rhomolar()) / (HEOS->SatV->hmolar() - HEOS->SatL->hmolar());
            // dhdT_along_sat;
            return HEOS->SatV->first_partial_deriv(iHmolar, iT, iP) + HEOS->SatV->first_partial_deriv(iHmolar, iP, iT) / dTdp_along_sat;
        }
    };
    if (!hsat_max.is_valid()) {
        shared_ptr<CoolProp::HelmholtzEOSMixtureBackend> HEOS_copy = std::make_shared<CoolProp::HelmholtzEOSMixtureBackend>(get_components());
        Residualhmax residhmax(*HEOS_copy);
        Brent(residhmax, T_critical() - 0.1, HEOS_copy->Ttriple() + 1, DBL_EPSILON, 1e-8, 30);
        hsat_max.T = residhmax.HEOS->T();
        hsat_max.p = residhmax.HEOS->p();
        hsat_max.rhomolar = residhmax.HEOS->rhomolar();
        hsat_max.hmolar = residhmax.HEOS->hmolar();
        hsat_max.smolar = residhmax.HEOS->smolar();
    }
}
void HelmholtzEOSMixtureBackend::T_phase_determination_pure_or_pseudopure(int other, CoolPropDbl value) {
    if (!ValidNumber(value)) {
        throw ValueError(format("value to T_phase_determination_pure_or_pseudopure is invalid"));
    };

    double T_crit_ = T_critical(), p_crit_ = p_critical(), rhomolar_crit_ = rhomolar_critical();
    auto smolar_critical = [this, &T_crit_, &rhomolar_crit_]() { return this->calc_smolar_nocache(T_crit_, rhomolar_crit_); };
    auto hmolar_critical = [this, &T_crit_, &rhomolar_crit_]() { return this->calc_hmolar_nocache(T_crit_, rhomolar_crit_); };
    auto umolar_critical = [this, &T_crit_, &rhomolar_crit_]() { return this->calc_umolar_nocache(T_crit_, rhomolar_crit_); };

    // Check for the presence of the melting line (skipped when the caller has opted out
    // of property-limit checks, mirroring p_phase_determination_pure_or_pseudopure)
    if (other == iP && has_melting_line() && !get_config_bool(DONT_CHECK_PROPERTY_LIMITS) && value > calc_melting_line(iP_min, -1, -1)) {
        double Tm = melting_line(iT, iP, value);
        if (_T < Tm - 0.001) {
            throw ValueError(format("For now, we don't support T [%g K] below Tmelt(p) [%g K]", _T, Tm));
        }
    }

    // T is known, another input P, T, H, S, U is given (all molar)
    if (_T < T_crit_ && _p > p_crit_) {
        // Only ever true if (other = iP); otherwise _p = -HUGE
        _phase = iphase_supercritical_liquid;
    } else if (std::abs(_T - T_crit_) < 10 * DBL_EPSILON)  // Exactly at Tcrit
    {
        switch (other) {
            case iDmolar:
                if (std::abs(_rhomolar - rhomolar_crit_) < 10 * DBL_EPSILON) {
                    _phase = iphase_critical_point;
                    break;
                } else if (_rhomolar > rhomolar_crit_) {
                    _phase = iphase_supercritical_liquid;
                    break;
                } else {
                    _phase = iphase_supercritical_gas;
                    break;
                }
            case iP: {
                if (std::abs(_p - p_crit_) < 10 * DBL_EPSILON) {
                    _phase = iphase_critical_point;
                    break;
                } else if (_p > p_crit_) {
                    _phase = iphase_supercritical_liquid;
                    break;
                } else {
                    _phase = iphase_supercritical_gas;
                    break;
                }
            }
            default:
                throw ValueError(format("T=Tcrit; invalid input for other to T_phase_determination_pure_or_pseudopure"));
        }
    } else if (_T < T_crit_)  // Gas, 2-Phase, Liquid, or Supercritical Liquid Region
    {
        {
            const auto sat = superanc_saturation_at_T(_T);
            // A superancillary is available, it will be used to determine the phase
            if (sat) {
                auto rhoL = sat->rhomolarL;
                auto rhoV = sat->rhomolarV;
                auto psat = sat->p;
                _rhoLanc = rhoL;
                _rhoVanc = rhoV;
                _rhoLmolar = rhoL;
                _rhoVmolar = rhoV;

                if (other == iP) {
                    if (std::abs(psat / value - 1) < 1e-6) {
                        throw ValueError(
                          format("Saturation pressure [%g Pa] corresponding to T [%g K] is within 1e-4 %% of given p [%Lg Pa]", psat, _T, value));
                    } else if (value < psat) {
                        _phase = iphase_gas;
                        _Q = -1000;
                    } else if (value > psat) {
                        _phase = iphase_liquid;
                        _Q = 1000;
                    }
                    return;
                }
                double Q = -1;
                if (other == iDmolar) {
                    // Special case density as an input
                    Q = (1 / value - 1 / rhoL) / (1 / rhoV - 1 / rhoL);
                    if (Q <= 0) {
                        _phase = iphase_liquid;
                        _Q = -1000;
                    } else if (Q >= 1) {
                        _phase = iphase_gas;
                        _Q = 1000;
                    } else {
                        _phase = iphase_twophase;
                        _p = psat;
                        this->_Q = Q;
                        SatL->update(DmolarT_INPUTS, rhoL, _T);
                        SatV->update(DmolarT_INPUTS, rhoV, _T);
                    }
                    _rhomolar = value;
                    return;
                }

                SatL->update_TDmolarP_unchecked(_T, rhoL, psat);
                SatV->update_TDmolarP_unchecked(_T, rhoV, psat);

                switch (other) {
                    case iDmolar:
                        Q = (1 / value - 1 / SatL->rhomolar()) / (1 / SatV->rhomolar() - 1 / SatL->rhomolar());
                        break;
                    case iSmolar:
                        Q = (value - SatL->smolar()) / (SatV->smolar() - SatL->smolar());
                        break;
                    case iHmolar:
                        Q = (value - SatL->hmolar()) / (SatV->hmolar() - SatL->hmolar());
                        break;
                    case iUmolar:
                        Q = (value - SatL->umolar()) / (SatV->umolar() - SatL->umolar());
                        break;
                    default:
                        throw ValueError(format("bad input for other"));
                }

                if (Q < 0) {
                    this->_phase = iphase_liquid;
                    SatL->clear();
                    SatV->clear();
                    _Q = -1000;

                } else if (Q > 1) {
                    this->_phase = iphase_gas;
                    SatL->clear();
                    SatV->clear();
                    _Q = 1000;
                } else {
                    _phase = iphase_twophase;
                    _p = psat;
                    _Q = Q;
                    _rhomolar = 1 / (_Q / rhoV + (1 - _Q) / rhoL);
                }
                return;
            }
        }

        // Start to think about the saturation stuff
        // First try to use the ancillary equations if you are far enough away
        // You know how accurate the ancillary equations are thanks to using CoolProp code to refit them
        switch (other) {
            case iP: {
                _pLanc = components[0].ancillaries.pL.evaluate(_T);
                _pVanc = components[0].ancillaries.pV.evaluate(_T);
                CoolPropDbl p_vap = 0.98 * static_cast<double>(_pVanc);
                CoolPropDbl p_liq = 1.02 * static_cast<double>(_pLanc);

                if (value < p_vap) {
                    this->_phase = iphase_gas;
                    _Q = -1000;
                    return;
                } else if (value > p_liq) {
                    this->_phase = iphase_liquid;
                    _Q = 1000;
                    return;
                } else if (!is_pure())  // pseudo-pure
                {
                    // For pseudo-pure fluids, the ancillary pressure curves are the official
                    // arbiter of the phase
                    if (value > static_cast<CoolPropDbl>(_pLanc)) {
                        this->_phase = iphase_liquid;
                        _Q = 1000;
                        return;
                    } else if (value < static_cast<CoolPropDbl>(_pVanc)) {
                        this->_phase = iphase_gas;
                        _Q = -1000;
                        return;
                    } else {
                        throw ValueError("Two-phase inputs not supported for pseudo-pure for now");
                    }
                }
                break;
            }
            default: {
                // Always calculate the densities using the ancillaries
                _rhoVanc = components[0].ancillaries.rhoV.evaluate(_T);
                _rhoLanc = components[0].ancillaries.rhoL.evaluate(_T);
                CoolPropDbl rho_vap = 0.95 * static_cast<double>(_rhoVanc);
                CoolPropDbl rho_liq = 1.05 * static_cast<double>(_rhoLanc);
                switch (other) {
                    case iDmolar: {
                        if (value < rho_vap) {
                            this->_phase = iphase_gas;
                            return;
                        } else if (value > rho_liq) {
                            this->_phase = iphase_liquid;
                            return;
                        } else {
                            // Next we check the vapor quality based on the ancillary values
                            double Qanc = (1 / value - 1 / static_cast<double>(_rhoLanc))
                                          / (1 / static_cast<double>(_rhoVanc) - 1 / static_cast<double>(_rhoLanc));
                            // If the vapor quality is significantly inside the two-phase zone, stop, we are definitely two-phase
                            if (value > 0.95 * rho_liq || value < 1.05 * rho_vap) {
                                // Definitely single-phase
                                _phase = iphase_liquid;  // Needed for direct update call
                                _Q = -1000;              // Needed for direct update call
                                update_DmolarT_direct(value, _T);
                                CoolPropDbl pL = components[0].ancillaries.pL.evaluate(_T);
                                if (Qanc < 0.01 && _p > pL * 1.05 && first_partial_deriv(iP, iDmolar, iT) > 0
                                    && second_partial_deriv(iP, iDmolar, iT, iDmolar, iT) > 0) {
                                    _phase = iphase_liquid;
                                    _Q = -1000;
                                    return;
                                } else if (Qanc > 1.01) {
                                    break;
                                } else {
                                    _phase = iphase_unknown;
                                    _p = _HUGE;
                                }
                            }
                        }
                        break;
                    }
                    default: {
                        if (!this->SatL || !this->SatV) {
                            throw ValueError(format("The saturation properties are needed in T_phase_determination_pure_or_pseudopure"));
                        }
                        // If it is not density, update the states
                        SatV->update(DmolarT_INPUTS, rho_vap, _T);
                        SatL->update(DmolarT_INPUTS, rho_liq, _T);

                        // First we check ancillaries
                        switch (other) {
                            case iSmolar: {
                                if (value > SatV->calc_smolar()) {
                                    this->_phase = iphase_gas;
                                    return;
                                }
                                if (value < SatL->calc_smolar()) {
                                    this->_phase = iphase_liquid;
                                    return;
                                }
                                break;
                            }
                            case iHmolar: {
                                if (value > SatV->calc_hmolar()) {
                                    this->_phase = iphase_gas;
                                    return;
                                } else if (value < SatL->calc_hmolar()) {
                                    this->_phase = iphase_liquid;
                                    return;
                                }
                                break;
                            }
                            case iUmolar: {
                                if (value > SatV->calc_umolar()) {
                                    this->_phase = iphase_gas;
                                    return;
                                } else if (value < SatL->calc_umolar()) {
                                    this->_phase = iphase_liquid;
                                    return;
                                }
                                break;
                            }
                            default:
                                throw ValueError(format("invalid input for other to T_phase_determination_pure_or_pseudopure"));
                        }
                    }
                }
            }
        }

        // Actually have to use saturation information sadly
        // For the given temperature, find the saturation state
        // Run the saturation routines to determine the saturation densities and pressures
        HelmholtzEOSMixtureBackend HEOS(components);
        SaturationSolvers::saturation_T_pure_options options;
        SaturationSolvers::saturation_T_pure(HEOS, _T, options);

        CoolPropDbl Q = NAN;

        if (other == iP) {
            if (value > HEOS.SatL->p() * (1e-6 + 1)) {
                this->_phase = iphase_liquid;
                _Q = -1000;
                return;
            } else if (value < HEOS.SatV->p() * (1 - 1e-6)) {
                this->_phase = iphase_gas;
                _Q = 1000;
                return;
            } else {
                throw ValueError(
                  format("Saturation pressure [%g Pa] corresponding to T [%g K] is within 1e-4 %% of given p [%Lg Pa]", HEOS.SatL->p(), _T, value));
            }
        }

        switch (other) {
            case iDmolar:
                Q = (1 / value - 1 / HEOS.SatL->rhomolar()) / (1 / HEOS.SatV->rhomolar() - 1 / HEOS.SatL->rhomolar());
                break;
            case iSmolar:
                Q = (value - HEOS.SatL->smolar()) / (HEOS.SatV->smolar() - HEOS.SatL->smolar());
                break;
            case iHmolar:
                Q = (value - HEOS.SatL->hmolar()) / (HEOS.SatV->hmolar() - HEOS.SatL->hmolar());
                break;
            case iUmolar:
                Q = (value - HEOS.SatL->umolar()) / (HEOS.SatV->umolar() - HEOS.SatL->umolar());
                break;
            default:
                throw ValueError(format("bad input for other"));
        }

        // Update the states
        if (this->SatL) this->SatL->update(DmolarT_INPUTS, HEOS.SatL->rhomolar(), HEOS.SatL->T());
        if (this->SatV) this->SatV->update(DmolarT_INPUTS, HEOS.SatV->rhomolar(), HEOS.SatV->T());
        // Update the two-Phase variables
        _rhoLmolar = HEOS.SatL->rhomolar();
        _rhoVmolar = HEOS.SatV->rhomolar();

        if (Q < 0) {
            this->_phase = iphase_liquid;
            _Q = -1;
            return;
        } else if (Q > 1) {
            this->_phase = iphase_gas;
            _Q = 1;
            return;
        } else {
            this->_phase = iphase_twophase;
        }
        _Q = Q;
        // Load the outputs
        _p = _Q * HEOS.SatV->p() + (1 - _Q) * HEOS.SatL->p();
        _rhomolar = 1 / (_Q / HEOS.SatV->rhomolar() + (1 - _Q) / HEOS.SatL->rhomolar());
        return;
    } else if (_T > T_crit_ && _T > components[0].EOS().Ttriple)  // Supercritical or Supercritical Gas Region
    {
        _Q = 1e9;
        switch (other) {
            case iP: {
                if (_p > p_crit_) {
                    this->_phase = iphase_supercritical;
                    return;
                } else {
                    this->_phase = iphase_supercritical_gas;
                    return;
                }
            }
            case iDmolar: {
                if (_rhomolar > rhomolar_crit_) {
                    this->_phase = iphase_supercritical_liquid;
                    return;
                } else {
                    this->_phase = iphase_supercritical_gas;
                    return;
                }
            }
            case iSmolar: {
                if (_smolar.pt() > smolar_critical()) {
                    this->_phase = iphase_supercritical_gas;
                    return;
                } else {
                    this->_phase = iphase_supercritical_liquid;
                    return;
                }
            }
            case iHmolar: {
                if (_hmolar.pt() > hmolar_critical()) {
                    this->_phase = iphase_supercritical_gas;
                    return;
                } else {
                    this->_phase = iphase_supercritical_liquid;
                    return;
                }
            }
            case iUmolar: {
                if (_umolar.pt() > umolar_critical()) {
                    this->_phase = iphase_supercritical_gas;
                    return;
                } else {
                    this->_phase = iphase_supercritical_liquid;
                    return;
                }
            }
            default: {
                throw ValueError("supercritical temp but other invalid for now");
            }
        }
    } else {
        throw ValueError(format("For now, we don't support T [%g K] below Ttriple [%g K]", _T, components[0].EOS().Ttriple));
    }
}
void get_dT_drho(HelmholtzEOSMixtureBackend* HEOS, parameters index, CoolPropDbl& dT, CoolPropDbl& drho) {
    CoolPropDbl T = HEOS->T(), rho = HEOS->rhomolar(), rhor = HEOS->get_reducing_state().rhomolar, Tr = HEOS->get_reducing_state().T,
                dT_dtau = -pow(T, 2) / Tr, R = HEOS->gas_constant(), delta = rho / rhor, tau = Tr / T;

    switch (index) {
        case iT:
            dT = 1;
            drho = 0;
            break;
        case iDmolar:
            dT = 0;
            drho = 1;
            break;
        case iDmass:
            dT = 0;
            drho = HEOS->molar_mass();
            break;
        case iP: {
            // dp/drho|T
            drho = R * T * (1 + 2 * delta * HEOS->dalphar_dDelta() + pow(delta, 2) * HEOS->d2alphar_dDelta2());
            // dp/dT|rho
            dT = rho * R * (1 + delta * HEOS->dalphar_dDelta() - tau * delta * HEOS->d2alphar_dDelta_dTau());
            break;
        }
        case iHmass:
        case iHmolar: {
            // dh/dT|rho
            dT = R
                 * (-pow(tau, 2) * (HEOS->d2alpha0_dTau2() + HEOS->d2alphar_dTau2())
                    + (1 + delta * HEOS->dalphar_dDelta() - tau * delta * HEOS->d2alphar_dDelta_dTau()));
            // dh/drhomolar|T
            drho =
              T * R / rho * (tau * delta * HEOS->d2alphar_dDelta_dTau() + delta * HEOS->dalphar_dDelta() + pow(delta, 2) * HEOS->d2alphar_dDelta2());
            if (index == iHmass) {
                // dhmolar/drhomolar|T * dhmass/dhmolar where dhmass/dhmolar = 1/mole mass
                drho /= HEOS->molar_mass();
                dT /= HEOS->molar_mass();
            }
            break;
        }
        case iSmass:
        case iSmolar: {
            // ds/dT|rho
            dT = R / T * (-pow(tau, 2) * (HEOS->d2alpha0_dTau2() + HEOS->d2alphar_dTau2()));
            // ds/drho|T
            drho = R / rho * (-(1 + delta * HEOS->dalphar_dDelta() - tau * delta * HEOS->d2alphar_dDelta_dTau()));
            if (index == iSmass) {
                // ds/drho|T / drhomass/drhomolar where drhomass/drhomolar = mole mass
                drho /= HEOS->molar_mass();
                dT /= HEOS->molar_mass();
            }
            break;
        }
        case iUmass:
        case iUmolar: {
            // du/dT|rho
            dT = R * (-pow(tau, 2) * (HEOS->d2alpha0_dTau2() + HEOS->d2alphar_dTau2()));
            // du/drho|T
            drho = HEOS->T() * R / rho * (tau * delta * HEOS->d2alphar_dDelta_dTau());
            if (index == iUmass) {
                // du/drho|T / drhomass/drhomolar where drhomass/drhomolar = mole mass
                drho /= HEOS->molar_mass();
                dT /= HEOS->molar_mass();
            }
            break;
        }
        case iTau:
            dT = 1 / dT_dtau;
            drho = 0;
            break;
        case iDelta:
            dT = 0;
            drho = 1 / rhor;
            break;
        default:
            throw ValueError(format("input to get_dT_drho[%s] is invalid", get_parameter_information(index, "short").c_str()));
    }
}

CoolPropDbl HelmholtzEOSMixtureBackend::calc_pressure_nocache(CoolPropDbl T, CoolPropDbl rhomolar) {
    SimpleState reducing = calc_reducing_state_nocache(mole_fractions);
    CoolPropDbl delta = rhomolar / reducing.rhomolar;
    CoolPropDbl tau = reducing.T / T;

    // Calculate derivative
    int nTau = 0, nDelta = 1;
    CoolPropDbl dalphar_dDelta = calc_alphar_deriv_nocache(nTau, nDelta, mole_fractions, tau, delta);

    // Get pressure
    return rhomolar * gas_constant() * T * (1 + delta * dalphar_dDelta);
}
HelmholtzEOSBackend::StationaryPointReturnFlag HelmholtzEOSMixtureBackend::solver_dpdrho0_Tp(CoolPropDbl T, CoolPropDbl p, CoolPropDbl rhomax,
                                                                                             CoolPropDbl& light, CoolPropDbl& heavy) {

    /// The residual to be used to find the location where dpdrho=0 for given T
    class dpdrho_resid : public FuncWrapper1DWithTwoDerivs
    {
       public:
        HelmholtzEOSMixtureBackend* HEOS;
        CoolPropDbl T, p, delta, rhor, tau, R_u;
        // Residual-alphar delta-derivatives at the current rho, plus the pressure there.  call()
        // computes them once (delta-only: no tau-derivatives, no state write) and deriv()/
        // second_deriv() reuse them -- the Halley solver always invokes those at the same rho right
        // after call().  The previous path wrote the full state and recomputed the FULL derivative
        // set in each accessor; p_last preserves the pressure the heavy slow-path below needs
        // (it read this->p(), which used to be a side effect of the dropped state write).
        HelmholtzDerivatives d;
        CoolPropDbl p_last;

        dpdrho_resid(HelmholtzEOSMixtureBackend* HEOS, CoolPropDbl T, CoolPropDbl p)
          : HEOS(HEOS),
            T(T),
            p(p),
            delta(_HUGE),
            rhor(HEOS->get_reducing_state().rhomolar),
            tau(HEOS->get_reducing_state().T / T),
            R_u(HEOS->gas_constant()),
            p_last(_HUGE) {}
        double call(double rhomolar) override {
            delta = rhomolar / rhor;  // needed for derivative
            d = HEOS->calc_alphar_delta_derivs_nocache(tau, delta);
            p_last = rhomolar * R_u * T * (1 + delta * d.dalphar_ddelta);
            // dp/drho|T
            return R_u * T * (1 + 2 * delta * d.dalphar_ddelta + POW2(delta) * d.d2alphar_ddelta2);
        };
        double deriv(double rhomolar) override {
            // d2p/drho2|T
            return R_u * T / rhor * (2 * d.dalphar_ddelta + 4 * delta * d.d2alphar_ddelta2 + POW2(delta) * d.d3alphar_ddelta3);
        };
        double second_deriv(double rhomolar) override {
            // d3p/drho3|T
            return R_u * T / POW2(rhor) * (6 * d.d2alphar_ddelta2 + 6 * delta * d.d3alphar_ddelta3 + POW2(delta) * d.d4alphar_ddelta4);
        };
    };
    dpdrho_resid resid(this, T, p);
    light = -1;
    heavy = -1;
    try {
        light = Halley(resid, 1e-6, 1e-8, 100);
        double d2pdrho2__constT = resid.deriv(light);
        if (d2pdrho2__constT > 0) {
            // Not possible since curvature should be negative
            throw CoolProp::ValueError("curvature cannot be positive");
        }
    } catch (std::exception& e) {
        if (get_debug_level() > 5) {
            std::cout << e.what() << '\n';
        };
        light = -1;
    }

    if (light < 0) {
        try {
            // Now we are going to do something VERY slow - increase density until curvature is positive
            double rho = 1e-6;
            for (std::size_t counter = 0; counter <= 100; counter++) {
                resid.call(rho);  // Updates the state
                double curvature = resid.deriv(rho);
                if (curvature > 0) {
                    light = rho;
                    break;
                }
                rho *= 2;
            }
        } catch (...) {  // NOLINT(bugprone-empty-catch)
            // Slow-path probe gave up; `light` stays at -1 and the
            // light/heavy < 0 checks below classify this as
            // ZERO_STATIONARY_POINTS.
        }
    }

    // First try a "normal" calculation of the stationary point on the liquid side
    // 4 fixed iters (omega = 0.7, 0.5, 0.3, 0.1) — no FP accumulation concern.
    for (double omega = 0.7; omega > 0; omega -= 0.2) {  // NOLINT(cert-flp30-c)
        try {
            resid.options.add_number("omega", omega);
            heavy = Halley(resid, rhomax, 1e-8, 100);
            double d2pdrho2__constT = resid.deriv(heavy);
            if (d2pdrho2__constT < 0) {
                // Not possible since curvature should be positive
                throw CoolProp::ValueError("curvature cannot be negative");
            }
            break;  // Jump out, we got a good solution
        } catch (std::exception& e) {
            if (get_debug_level() > 5) {
                std::cout << e.what() << '\n';
            };
            heavy = -1;
        }
    }

    if (heavy < 0) {
        try {
            // Now we are going to do something VERY slow - decrease density until curvature is negative or pressure is negative
            double rho = rhomax;
            for (std::size_t counter = 0; counter <= 100; counter++) {
                resid.call(rho);  // computes the residual's delta-only derivs + pressure at rho
                double curvature = resid.deriv(rho);
                if (curvature < 0 || resid.p_last < 0) {
                    heavy = rho;
                    break;
                }
                rho /= 1.1;
            }
        } catch (...) {  // NOLINT(bugprone-empty-catch)
            // Mirror of the light-side slow path above — `heavy` stays
            // at -1 and the classification below treats it as no
            // stationary point.
        }
    }

    if (light > 0 && heavy > 0) {
        // Found two stationary points, done!
        return TWO_STATIONARY_POINTS_FOUND;
    }
    // If no solution is found for dpdrho|T=0 starting at high and low densities,
    // then try to do a bounded solver to see if you can find any solutions.  If you
    // can't, p = f(rho) is probably monotonic (supercritical?), and the bounds are
    else if (light < 0 && heavy < 0) {
        double dpdrho_min = resid.call(1e-10);
        double dpdrho_max = resid.call(rhomax);
        if (dpdrho_max * dpdrho_min > 0) {
            return ZERO_STATIONARY_POINTS;
        } else {
            throw CoolProp::ValueError("zero stationary points -- does this make sense?");
        }
    } else {
        return ONE_STATIONARY_POINT_FOUND;
    }
}
// Define the residual to be driven to zero
class SolverTPResid : public FuncWrapper1DWithThreeDerivs
{
   public:
    HelmholtzEOSMixtureBackend* HEOS;
    CoolPropDbl T, p, delta, rhor, tau, R_u;

    SolverTPResid(HelmholtzEOSMixtureBackend* HEOS, CoolPropDbl T, CoolPropDbl p)
      : HEOS(HEOS),
        T(T),
        p(p),
        delta(_HUGE),
        rhor(HEOS->get_reducing_state().rhomolar),
        tau(HEOS->get_reducing_state().T / T),
        R_u(HEOS->gas_constant()) {}
    double call(double rhomolar) override {
        delta = rhomolar / rhor;  // needed for derivative
        HEOS->update_DmolarT_direct(rhomolar, T);
        CoolPropDbl peos = HEOS->p();
        return (peos - p) / p;
    };
    double deriv(double rhomolar) override {
        // dp/drho|T / pspecified
        return R_u * T * (1 + 2 * delta * HEOS->dalphar_dDelta() + POW2(delta) * HEOS->d2alphar_dDelta2()) / p;
    };
    double second_deriv(double rhomolar) override {
        // d2p/drho2|T / pspecified
        // d3alphar_dDelta3(), not calc_d3alphar_dDelta3(): the calc_ form re-runs the
        // whole derivative evaluation, while the cached accessor reads the value that
        // call()'s update_DmolarT_direct already computed at this (tau, delta).
        return R_u * T / rhor * (2 * HEOS->dalphar_dDelta() + 4 * delta * HEOS->d2alphar_dDelta2() + POW2(delta) * HEOS->d3alphar_dDelta3()) / p;
    };
    double third_deriv(double rhomolar) override {
        // d3p/drho3|T / pspecified
        return R_u * T / POW2(rhor) * (6 * HEOS->d2alphar_dDelta2() + 6 * delta * HEOS->d3alphar_dDelta3() + POW2(delta) * HEOS->d4alphar_dDelta4())
               / p;
    };
};
// The residual of SolverTPResid, evaluated without writing the state (COO-126).  A density solve needs p and its first
// three density derivatives, i.e. the five pure-delta alphar fields; update_DmolarT_direct evaluates all fifteen, and
// for a multi-fluid mixture the tau-derivatives are most of that cost.  call() evaluates once and the derivative
// methods reuse it -- Householder4 calls them at the same rho right after call().  The delta-only evaluation agrees
// with the full one to rounding, not bit for bit (COO-182; see calc_alphar_deriv_nocache), which is far below the
// solver tolerance; the state at the root is then written by update_DmolarT_direct, so it is the full evaluation.
class SolverTPResidDeltaOnly : public FuncWrapper1DWithThreeDerivs
{
   public:
    HelmholtzEOSMixtureBackend* HEOS;
    CoolPropDbl T, p, delta, rhor, tau, R_u;
    HelmholtzDerivatives d;

    SolverTPResidDeltaOnly(HelmholtzEOSMixtureBackend* HEOS, CoolPropDbl T, CoolPropDbl p)
      : HEOS(HEOS),
        T(T),
        p(p),
        delta(_HUGE),
        rhor(HEOS->get_reducing_state().rhomolar),
        tau(HEOS->get_reducing_state().T / T),
        R_u(HEOS->gas_constant()) {}
    // SolverTPResid rejects a negative density through update_DmolarT_direct; without the state write that has to be
    // explicit (Householder4 checks it before every evaluation)
    bool input_not_in_range(double rhomolar) override {
        return rhomolar < 0;
    }
    double call(double rhomolar) override {
        delta = rhomolar / rhor;
        d = HEOS->calc_alphar_delta_derivs_nocache(tau, delta);
        // as calc_pressure()
        CoolPropDbl peos = rhomolar * R_u * T * (1 + delta * d.dalphar_ddelta);
        return (peos - p) / p;
    };
    double deriv(double rhomolar) override {
        return R_u * T * (1 + 2 * delta * d.dalphar_ddelta + POW2(delta) * d.d2alphar_ddelta2) / p;
    };
    double second_deriv(double rhomolar) override {
        return R_u * T / rhor * (2 * d.dalphar_ddelta + 4 * delta * d.d2alphar_ddelta2 + POW2(delta) * d.d3alphar_ddelta3) / p;
    };
    double third_deriv(double rhomolar) override {
        return R_u * T / POW2(rhor) * (6 * d.d2alphar_ddelta2 + 6 * delta * d.d3alphar_ddelta3 + POW2(delta) * d.d4alphar_ddelta4) / p;
    };
};
CoolPropDbl HelmholtzEOSMixtureBackend::calc_rhomolar_max_bound() {
    return 0.9 / SRK_covolume();
}

// SRK_covolume() and solver_rho_Tp_SRK() are approximate seeds for the HEOS mixture solvers, not an
// SRK EOS.  Their Omega_a/Omega_b literals carry #2745's transcription error (~4e-10 relative); the
// exact values are in Backends/Cubics/CubicConstants.h.  They are deliberately left as they are: the
// mixture PT flash's stability test is knife-edge sensitive to them and the exact values flip a
// subcooled-liquid case to a spurious two-phase result (Linear COO-150).  Switch them once that is fixed.
CoolPropDbl HelmholtzEOSMixtureBackend::SRK_covolume() {
    double b = 0;
    for (std::size_t i = 0; i < mole_fractions.size(); ++i) {
        // Get the parameters for the cubic EOS
        CoolPropDbl Tc = get_fluid_constant(i, iT_critical), pc = get_fluid_constant(i, iP_critical);
        CoolPropDbl R = 8.3144598;
        b += mole_fractions[i] * 0.08664034999649577215890158147700 * R * Tc / pc;
    }
    return b;
}
// ---------------------------------------------------------------- Chebyshev all-roots density solver

struct ChebDensityEntry
{
    std::shared_ptr<const ChebDensity::Tables> tab;
    double Tmin = 0;  ///< the tables cover T >= Tmin
};
namespace {
std::mutex cheb_cache_mtx;
// Tables by model key (see cheb_model_key), least recently used evicted beyond cheb_cache_max_entries: every change of
// the mixture parameters (set_binary_interaction_double, e.g. in a parameter fit) is a new key, so an unbounded cache
// would grow by one set of tables per change.  An evicted entry stays alive in the backends that hold it.
constexpr std::size_t cheb_cache_max_entries = 64;
std::list<std::string> cheb_cache_lru;  // most recently used first
struct ChebCacheSlot
{
    std::shared_ptr<const ChebDensityEntry> entry;  // null: the model is declined
    std::list<std::string>::iterator lru;
};
std::map<std::string, ChebCacheSlot> cheb_cache;

// Key of the model the tables are built from: backend, components, gas-constant configuration, and a fingerprint of
// the mixture parameters -- the reducing temperature and density and alphar at fixed points, as exact hex floats, at
// every pure component, the equimolar mixture and three asymmetric compositions (at x_i = x_j the GERG reducing
// function is symmetric under beta -> 1/beta, so the equimolar point alone cannot tell those parameters apart) -- so a
// backend whose interaction parameters were changed does not pick up tables built for other parameters.
std::string cheb_model_key(HelmholtzEOSMixtureBackend& HEOS) {
    std::string key = HEOS.backend_name();
    const auto& comps = HEOS.get_components();
    for (const auto& c : comps)
        key += "|" + c.name;
    std::ostringstream os;
    os << std::hexfloat;
    auto add = [&](double v) { os << '|' << v; };
    add(get_config_bool(NORMALIZE_GAS_CONSTANTS) ? 1.0 : 0.0);
    add(get_config_double(R_U_CODATA));
    const std::size_t N = comps.size();
    std::vector<std::vector<CoolPropDbl>> xs;
    for (std::size_t i = 0; i < N; ++i) {
        std::vector<CoolPropDbl> x(N, 0.0);
        x[i] = 1;
        xs.push_back(x);
    }
    if (N > 1) {
        xs.emplace_back(N, 1.0 / static_cast<double>(N));
        for (int form = 0; form < 3; ++form) {  // weights i+1, N-i, 1/(i+1)^2
            std::vector<CoolPropDbl> x(N);
            double sum = 0;
            for (std::size_t i = 0; i < N; ++i) {
                const double w = form == 0 ? static_cast<double>(i + 1) : form == 1 ? static_cast<double>(N - i) : 1.0 / ((i + 1.0) * (i + 1.0));
                sum += (x[i] = w);
            }
            for (auto& v : x)
                v /= sum;
            xs.push_back(x);
        }
    }
    for (const auto& x : xs) {
        add(HEOS.Reducing->Tr(x));
        add(HEOS.Reducing->rhormolar(x));
        add(HEOS.calc_alphar_deriv_nocache(0, 0, x, 0.8, 0.7));
        add(HEOS.calc_alphar_deriv_nocache(0, 1, x, 1.3, 1.6));
    }
    return key + os.str();
}
}  // namespace

CoolPropDbl HelmholtzEOSMixtureBackend::solver_rho_Tp_cheb(CoolPropDbl T, CoolPropDbl p) {
    if (!get_config_bool(CHEBYSHEV_DENSITY_SOLVER)) return -1;
    try {
        return solver_rho_Tp_cheb_impl(T, p, 0);
    } catch (...) {
        return -1;  // never fail the flash from here: the existing solvers answer instead
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::solver_rho_Tp_cheb_branch(CoolPropDbl T, CoolPropDbl p, bool vapor_branch) {
    if (!get_config_bool(CHEBYSHEV_DENSITY_SOLVER)) return -1;
    try {
        return solver_rho_Tp_cheb_impl(T, p, vapor_branch ? 1 : 2);
    } catch (...) {
        return -1;
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::solver_rho_Tp_cheb_impl(CoolPropDbl T, CoolPropDbl p, int branch) {
    // the gas-constant configuration is part of the model the tables were built for
    const bool R_norm = get_config_bool(NORMALIZE_GAS_CONSTANTS);
    const double R_u = get_config_double(R_U_CODATA);
    if (cheb_density_resolved && (R_norm != cheb_R_normalized || R_u != cheb_R_u)) cheb_density_resolved = false;
    if (!cheb_density_resolved) {
        cheb_density_resolved = true;
        cheb_R_normalized = R_norm;
        cheb_R_u = R_u;
        cheb_density.reset();
        // Multiparameter Helmholtz models only: the cubic backends derive from this class, but their components carry
        // no multiparameter EOS
        const std::string be = backend_name();
        const bool supported = be == get_backend_string(HEOS_BACKEND_MIX) || be == get_backend_string(HEOS_BACKEND_PURE)
                               || be == get_backend_string(GERG2008_BACKEND) || be == get_backend_string(GERG2004_BACKEND);
        if (supported && mole_fractions.size() == components.size()) {
            try {
                const std::string key = cheb_model_key(*this);
                std::scoped_lock lk(cheb_cache_mtx);
                const auto it = cheb_cache.find(key);
                if (it != cheb_cache.end()) {
                    cheb_density = it->second.entry;
                    cheb_cache_lru.splice(cheb_cache_lru.begin(), cheb_cache_lru, it->second.lru);
                } else {
                    auto e = std::make_shared<ChebDensityEntry>();
                    double Tcmax = 0;
                    for (const auto& c : components)
                        Tcmax = std::max(Tcmax, static_cast<double>(c.EOS().reduce.T));
                    e->Tmin = std::max(60.0, 0.3 * Tcmax);
                    // the tau range: Tr(x) over the pure components and random compositions (a composition beyond
                    // the sampled maximum is declined by assemble() and solved by the existing solvers)
                    const std::size_t Nc = components.size();
                    double Trmax = 0;
                    std::vector<CoolPropDbl> xx(Nc);
                    for (std::size_t i = 0; i < Nc; ++i) {
                        std::fill(xx.begin(), xx.end(), 0.0);
                        xx[i] = 1;
                        Trmax = std::max(Trmax, static_cast<double>(Reducing->Tr(xx)));
                    }
                    std::mt19937_64 g(12345);
                    for (int s = 0; s < 500; ++s) {
                        double sum = 0;
                        for (auto& v : xx) {
                            const double u = (static_cast<double>(g() >> 11U) + 0.5) * 0x1.0p-53;
                            sum += (v = -std::log(u));
                        }
                        for (auto& v : xx)
                            v /= sum;
                        Trmax = std::max(Trmax, static_cast<double>(Reducing->Tr(xx)));
                    }
                    ChebDensity::BuildOptions o;
                    o.delta_max = 4.0;
                    o.tau_max = 1.02 * Trmax / e->Tmin;
                    try {
                        e->tab = ChebDensity::Tables::build(*this, o);
                    } catch (...) {
                        e->tab.reset();  // cached as declined below, so later backends do not retry
                    }
                    if (e->tab) cheb_density = e;
                    // null too: the model is declined, do not try again
                    cheb_cache_lru.push_front(key);
                    cheb_cache[key] = ChebCacheSlot{cheb_density, cheb_cache_lru.begin()};
                    while (cheb_cache.size() > cheb_cache_max_entries) {
                        cheb_cache.erase(cheb_cache_lru.back());
                        cheb_cache_lru.pop_back();
                    }
                }
            } catch (...) {
                cheb_density.reset();  // e.g. a component without a multiparameter EOS: the existing solvers
            }
        }
    }
    if (!cheb_density || !(T >= cheb_density->Tmin) || !(p > 0) || !std::isfinite(p)) return -1;
    const std::vector<CoolPropDbl>& mf = get_mole_fractions_ref();
    for (const CoolPropDbl v : mf)
        if (!std::isfinite(v)) return -1;  // e.g. a non-finite trial composition: leave it to the existing solver
    thread_local ChebDensity::Tables::State S;
    thread_local std::vector<double> x;
    x.assign(mf.begin(), mf.end());
    if (!cheb_density->tab->assemble(T, x, S)) return -1;
    if (branch != 0) {
        const double r = cheb_density->tab->branch_root(S, p, branch == 1);
        return (r == ChebDensity::Tables::NO_ROOT_ON_BRANCH) ? CHEB_NO_ROOT_ON_BRANCH : r;
    }
    return cheb_density->tab->stable_root(S, p);
}

CoolPropDbl HelmholtzEOSMixtureBackend::solver_rho_Tp_global(CoolPropDbl T, CoolPropDbl p, CoolPropDbl rhomolar_max) {
    {  // the Chebyshev all-roots solver, when enabled and able to answer
        const CoolPropDbl rc = solver_rho_Tp_cheb(T, p);
        if (rc > 0) return rc;
    }
    // Find the densities along the isotherm where dpdrho|T = 0 (if you can)
    CoolPropDbl light = -1, heavy = -1;
    StationaryPointReturnFlag retval = solver_dpdrho0_Tp(T, p, rhomolar_max, light, heavy);

    // Define the solver class
    SolverTPResid resid(this, T, p);

    if (retval == ZERO_STATIONARY_POINTS) {
        // It's monotonic (no stationary points found), so do the full bounded solver
        // for the density
        double rho = Brent(resid, 1e-10, rhomolar_max, DBL_EPSILON, 1e-8, 100);
        return rho;
    } else if (retval == TWO_STATIONARY_POINTS_FOUND) {

        // Calculate the pressures at the min and max densities where dpdrho|T = 0
        double p_at_rhomin_stationary = calc_pressure_nocache(T, light);
        double p_at_rhomax_stationary = calc_pressure_nocache(T, heavy);

        double rho_liq = -1, rho_vap = -1;
        if (p > p_at_rhomax_stationary) {
            int counter = 0;
            for (/* init above, for debugging */; counter <= 10; counter++) {
                // Bump up rhomax if needed to bound the given pressure
                double p_at_rhomax = calc_pressure_nocache(T, rhomolar_max);
                if (p_at_rhomax < p) {
                    rhomolar_max *= 1.05;
                } else {
                    break;
                }
            }
            // Look for liquid root starting at stationary point density
            rho_liq = Brent(resid, heavy, rhomolar_max, DBL_EPSILON, 1e-8, 100);
        }

        if (p < p_at_rhomin_stationary) {
            // Look for vapor root starting at stationary point density
            rho_vap = Brent(resid, light, 1e-10, DBL_EPSILON, 1e-8, 100);
        }

        if (rho_vap > 0 && rho_liq > 0) {
            // Both densities are the same
            if (std::abs(rho_vap - rho_liq) < 1e-10) {
                // return one of them
                return rho_vap;
            } else {
                // Two solutions found, keep the one with lower Gibbs energy
                double gibbsmolar_vap = calc_gibbsmolar_nocache(T, rho_vap);
                double gibbsmolar_liq = calc_gibbsmolar_nocache(T, rho_liq);
                if (gibbsmolar_liq < gibbsmolar_vap) {
                    return rho_liq;
                } else {
                    return rho_vap;
                }
            }
        } else if (rho_vap < 0 && rho_liq > 0) {
            // Liquid root found, return it
            return rho_liq;
        } else if (rho_vap > 0 && rho_liq < 0) {
            // Vapor root found, return it
            return rho_vap;
        } else {
            throw CoolProp::ValueError(format("No density solutions for T=%g,p=%g,z=%s", T, p,
                                              vec_to_string(static_cast<std::vector<double>>(mole_fractions), "%0.12g").c_str()));
        }
    } else {
        throw CoolProp::ValueError(format("One stationary point (not good) for T=%g,p=%g,z=%s", T, p,
                                          vec_to_string(static_cast<std::vector<double>>(mole_fractions), "%0.12g").c_str()));
    }
};

CoolPropDbl HelmholtzEOSMixtureBackend::solver_rho_Tp(CoolPropDbl T, CoolPropDbl p, CoolPropDbl rhomolar_guess) {
    phases phase;

    SolverTPResid resid(this, T, p);

    // Check if the phase is imposed
    if (imposed_phase_index != iphase_not_imposed)
        // Use the imposed phase index
        phase = imposed_phase_index;
    else
        // Use the phase index in the class
        phase = _phase;

    if (rhomolar_guess < 0)  // Not provided
    {
        // Calculate a guess value using SRK equation of state
        rhomolar_guess = solver_rho_Tp_SRK(T, p, phase);

        // A gas-like phase, ideal gas might not be the perfect model, but probably good enough
        if (phase == iphase_gas || phase == iphase_supercritical_gas || phase == iphase_supercritical) {
            if (rhomolar_guess < 0 || !ValidNumber(rhomolar_guess))  // If the guess is bad, probably high temperature, use ideal gas
            {
                rhomolar_guess = p / (gas_constant() * T);
            }
        } else if (phase == iphase_liquid) {
            double rhomolar = NAN;
            if (is_pure_or_pseudopure) {
                // It's liquid at subcritical pressure, we can use ancillaries as guess value
                auto _rhoLancval = static_cast<CoolPropDbl>(components[0].ancillaries.rhoL.evaluate(T));
                try {
                    // First we try with Halley's method starting at saturated liquid
                    rhomolar = Halley(resid, _rhoLancval, 1e-8, 100);
                    if (!ValidNumber(rhomolar) || first_partial_deriv(iP, iDmolar, iT) < 0
                        || second_partial_deriv(iP, iDmolar, iT, iDmolar, iT) < 0) {
                        throw ValueError("Liquid density is invalid");
                    }
                } catch (std::exception&) {
                    // Next we try with a Brent method bounded solver since the function is 1-1
                    rhomolar = Brent(resid, _rhoLancval * 0.9, _rhoLancval * 1.3, DBL_EPSILON, 1e-8, 100);
                    if (!ValidNumber(rhomolar)) {
                        throw ValueError();
                    }
                }
            } else {
                // Try with 4th order Householder method starting at a very high density
                rhomolar = Householder4(&resid, 3 * rhomolar_reducing(), 1e-8, 100);
            }
            return rhomolar;
        } else if (phase == iphase_supercritical_liquid) {
            auto rhoLancval = static_cast<CoolPropDbl>(components[0].ancillaries.rhoL.evaluate(T));
            auto rhoLtripleancval = static_cast<CoolPropDbl>(components[0].ancillaries.rhoL.evaluate(Ttriple()));

            // The dense-branch bracket, each end defined once.  The fast path below is only
            // allowed to return a root INSIDE this bracket and the Brent call searches exactly
            // it -- that identity is the whole reason the fast path cannot reach a density the
            // bracketed solve could not, so two drifting copies would break it silently.
            //
            // Lambdas rather than values because rhomolar_critical() can throw for a mixture
            // (calc_all_critical_points finding != 1 point), and it must throw INSIDE one of
            // the try blocks: before the fast path existed, that throw happened as an argument
            // to the Brent call, where the catch chain swallowed it and fell through to the
            // narrower solve.  Evaluating it eagerly here would turn a case the old code
            // recovered from into an escape out of solver_rho_Tp.
            auto rho_dense_lo = [&] { return rhoLancval * 0.99; };
            auto rho_dense_hi = [&] { return rhomolar_critical() * 4; };

            // Fast path before the bracketed solve below.  Brent uses no derivatives, so it
            // pays ~10 EOS evaluations here where a derivative method needs ~3 -- measured
            // 11.8 us vs 5.1 us for REFPROP's TPFLSHdll on compressed water.  The subcritical
            // liquid branch above already has exactly this shape (Halley first, bracketed
            // solve on failure), so this is that pattern applied to the branch that was
            // missing it.
            //
            // The result is accepted ONLY if it is a valid, thermodynamically sensible root
            // INSIDE the bracket the Brent call below would have searched.  That is what
            // makes this safe: the fast path cannot return a density the existing code would
            // not have been able to return, and anything else falls through to it unchanged.
            try {
                const CoolPropDbl rho_lo = rho_dense_lo();
                const CoolPropDbl rho_hi = rho_dense_hi();
                // Householder4 rather than Halley or Newton, measured on this branch over
                // 20000 compressed-liquid points (Water / n-Propane / Nitrogen):
                //     Householder4   7.10 / 2.17 / 4.44 us
                //     Halley         8.08 / 2.58 / 5.11
                //     Newton        12.04 / 3.65 / 7.33
                // The ordering is a consequence of the cached-accessor fix in this same
                // commit: alpha^r and all four of its delta-derivatives now come out of ONE
                // evaluation, so a higher-order method gets its faster convergence for free
                // and a lower-order one just pays more iterations at the same per-iteration
                // cost.
                //
                // The subcritical liquid branch above keeps Halley deliberately: measured the
                // same way it is 5.07 / 1.742 / 3.029 us against Householder4's
                // 4.965 / 1.737 / 2.974, i.e. within noise, because its saturated-liquid seed
                // already converges in ~2.3 iterations and convergence ORDER barely matters at
                // that point.  Here the seed can be 38% out, which is what makes the order
                // worth having.  Not worth changing iterates there for ~1%.
                //
                // maxiter is deliberately small.  When the fast path fails it is pure waste on
                // top of the bracketed solve that follows, and a run needing more than ~20
                // steps from a saturated-liquid seed is not the case this is buying.
                const double rho_fast = Householder4(resid, rhoLancval, 1e-8, 20);
                // The residual is re-checked explicitly because the xtol_rel exit returns
                // as soon as its STEP is small, whatever the residual: as dp/drho -> 0 near a
                // spinodal the step vanishes and it hands back an unconverged density.  Brent
                // cannot do that (it needs a sign-bracketed root), so without this check the
                // fast path could return a density the bracketed solve could not have.
                // Evaluating it here also moves the state onto rho_fast, which is what makes
                // the two derivative checks below apply to the root rather than to the
                // pre-step iterate.
                if (ValidNumber(rho_fast) && rho_fast >= rho_lo && rho_fast <= rho_hi && std::abs(resid.call(rho_fast)) < 1e-8
                    && first_partial_deriv(iP, iDmolar, iT) > 0 && second_partial_deriv(iP, iDmolar, iT, iDmolar, iT) > 0) {
                    return rho_fast;
                }
            } catch (const std::exception&) {
                // Fall through to the bracketed solve.
            }

            // Next we try with a Brent method bounded solver since the function should be 1-1 in most cases
            // But some EOS have a maximum in pressure so if rhoc*4 is after the maximum in pressure, this method will fail
            // and fall back to a narrower range of densities
            try {
                double rhomolar = Brent(resid, rho_dense_lo(), rho_dense_hi(), DBL_EPSILON, 1e-8, 100);
                if (!ValidNumber(rhomolar)) {
                    throw ValueError();
                }
                return rhomolar;
            } catch (...) {
                try {
                    double rhomolar = Brent(resid, rho_dense_lo(), rhoLtripleancval * 1.1, DBL_EPSILON, 1e-8, 100);
                    if (!ValidNumber(rhomolar)) {
                        throw ValueError();
                    }
                    return rhomolar;
                } catch (...) {
                    // Robust dense-branch TOMS748 fallback (CoolProp-r1w7, critical-region
                    // "p is not a valid number").  Near the critical isotherm the ancillary-
                    // anchored brackets above start near rho_c -- inside the van der Waals loop,
                    // where p(rho) is non-monotonic and Brent can return a non-finite density
                    // (-> NaN pressure, caught only by post_update).  Build a monotonic bracket
                    // on the STABLE dense branch by walking the upper bound up until it brackets
                    // p_target, then the lower bound down until p < p_target, and TOMS748-solve.
                    // The walk does NOT require a spinodal, so it is also correct for EOS whose
                    // isotherms are monotonic (no van der Waals loop, e.g. some nitrogen models).
                    // limits.rhomax is unreliable (0/unset for some fluids, e.g. R21), so anchor
                    // the upper bound on the reducing density and bump it up until it brackets p.
                    const double pTarget = p;
                    // Whole-fallback guard: every calc_pressure_nocache probe below (the bracket
                    // walk, the fa/fb endpoint evals, and the TOMS748 interior probes) is wrapped
                    // so a non-finite/throwing EOS evaluation degrades to the ValueError at the
                    // end rather than escaping solver_rho_Tp as an unexpected exception type.
                    double rhoMolarFallback = NAN;
                    try {
                        double rhoHi = 5 * rhomolar_reducing();
                        for (int i = 0; i < 60 && calc_pressure_nocache(T, rhoHi) < pTarget; ++i) {
                            rhoHi *= 1.5;
                        }
                        double rhoLo = rhoHi;
                        bool bracketed = false;
                        for (int i = 0; i < 400; ++i) {
                            rhoLo /= 1.05;
                            if (rhoLo <= 1e-10) {
                                break;
                            }
                            if (calc_pressure_nocache(T, rhoLo) < pTarget) {
                                bracketed = true;
                                break;
                            }
                        }
                        if (bracketed) {
                            auto f = [this, T, pTarget](double rho) { return this->calc_pressure_nocache(T, rho) - pTarget; };
                            double fa = f(rhoLo), fb = f(rhoHi);
                            if (ValidNumber(fa) && ValidNumber(fb) && fa * fb < 0) {
                                boost::math::uintmax_t max_iter = 100;
                                auto bracket =
                                  boost::math::tools::toms748_solve(f, rhoLo, rhoHi, fa, fb, boost::math::tools::eps_tolerance<double>(48), max_iter);
                                const double rho = 0.5 * (bracket.first + bracket.second);
                                if (ValidNumber(rho) && rho > 0) {
                                    rhoMolarFallback = rho;
                                }
                            }
                        }
                    } catch (...) {  // NOLINT(bugprone-empty-catch) -- an EOS evaluation in the fallback threw; degrade to the ValueError below
                    }
                    if (ValidNumber(rhoMolarFallback) && rhoMolarFallback > 0) {
                        // Restore the live state at the converged density: the failed Brent attempts
                        // above left _p corrupted (NaN) via update_DmolarT_direct, and the bracketing
                        // above used calc_pressure_nocache (no state write).
                        update_DmolarT_direct(rhoMolarFallback, T);
                        return rhoMolarFallback;
                    }
                    throw ValueError(format("solver_rho_Tp could not find a supercritical_liquid density for T=%Lg, p=%Lg", T, pTarget));
                }
            }
        }
    }

    // The Householder solves below iterate on the delta-only residual and then put the state on the density they return,
    // which the callers rely on: PT_flash_with_guesses reads the density off the state, and the phase checks below read
    // derivatives from it.  (Iterating on SolverTPResid left the state one Householder step short of the root; the
    // Brent fallbacks in the catch still do.)  An invalid result throws into that catch rather than being returned.
    SolverTPResidDeltaOnly dresid(this, T, p);
    auto householder_onto_state = [&](double rho0, int maxiter) {
        double rho = Householder4(dresid, rho0, 1e-8, maxiter);
        if (!ValidNumber(rho) || rho < 0) {
            throw ValueError();
        }
        update_DmolarT_direct(rho, T);
        return rho;
    };
    try {
        double rhomolar = householder_onto_state(rhomolar_guess, 20);
        if (phase == iphase_liquid) {
            double dpdrho = first_partial_deriv(iP, iDmolar, iT);
            double d2pdrho2 = second_partial_deriv(iP, iDmolar, iT, iDmolar, iT);
            if (dpdrho < 0 || d2pdrho2 < 0) {
                // Try again with a larger density in order to end up at the right solution
                rhomolar = householder_onto_state(3 * rhomolar_reducing(), 100);
                return rhomolar;
            }
        } else if (phase == iphase_gas) {
            double dpdrho = first_partial_deriv(iP, iDmolar, iT);
            double d2pdrho2 = second_partial_deriv(iP, iDmolar, iT, iDmolar, iT);
            if (dpdrho < 0 || d2pdrho2 > 0) {
                // Try again with a tiny density in order to end up at the right solution
                rhomolar = householder_onto_state(1e-6, 100);
                return rhomolar;
            }
        }
        return rhomolar;
    } catch (std::exception& e) {
        if (phase == iphase_supercritical || phase == iphase_supercritical_gas) {
            double rhomolar = Brent(resid, 1e-10, 3 * rhomolar_reducing(), DBL_EPSILON, 1e-8, 100);
            return rhomolar;
        } else if (is_pure_or_pseudopure && T > T_critical()) {
            try {
                double rhomolar = Brent(resid, 1e-10, 5 * rhomolar_reducing(), DBL_EPSILON, 1e-8, 100);
                return rhomolar;

            } catch (...) {
                double rhomolar = Householder4(resid, 3 * rhomolar_reducing(), 1e-8, 100);
                return rhomolar;
            }
        }
        throw ValueError(format("solver_rho_Tp was unable to find a solution for T=%10Lg, p=%10Lg, with guess value %10Lg with error: %s", T, p,
                                rhomolar_guess, e.what()));
    }
}
// Seed constants: see the note above SRK_covolume() (Linear COO-150).
CoolPropDbl HelmholtzEOSMixtureBackend::solver_rho_Tp_SRK(CoolPropDbl T, CoolPropDbl p, phases phase) {
    CoolPropDbl rhomolar = NAN, R_u = gas_constant(), a = 0, b = 0, k_ij = 0;

    for (std::size_t i = 0; i < components.size(); ++i) {
        CoolPropDbl Tci = components[i].EOS().reduce.T, pci = components[i].EOS().reduce.p, acentric_i = components[i].EOS().acentric;
        CoolPropDbl m_i = 0.480 + 1.574 * acentric_i - 0.176 * pow(acentric_i, 2);
        CoolPropDbl b_i = 0.08664034999649577215890158147700 * R_u * Tci / pci;
        b += mole_fractions[i] * b_i;

        CoolPropDbl a_i = 0.42748023335403414043900347952220 * pow(R_u * Tci, 2) / pci * pow(1 + m_i * (1 - sqrt(T / Tci)), 2);

        for (std::size_t j = 0; j < components.size(); ++j) {
            CoolPropDbl Tcj = components[j].EOS().reduce.T, pcj = components[j].EOS().reduce.p, acentric_j = components[j].EOS().acentric;
            CoolPropDbl m_j = 0.480 + 1.574 * acentric_j - 0.176 * pow(acentric_j, 2);

            CoolPropDbl a_j = 0.42748023335403414043900347952220 * pow(R_u * Tcj, 2) / pcj * pow(1 + m_j * (1 - sqrt(T / Tcj)), 2);

            k_ij = 0;
            //if (i == j){
            //    k_ij = 0;
            //}
            //else{
            //    k_ij = 0;
            //}

            a += mole_fractions[i] * mole_fractions[j] * sqrt(a_i * a_j) * (1 - k_ij);
        }
    }

    CoolPropDbl A = a * p / pow(R_u * T, 2);
    CoolPropDbl B = b * p / (R_u * T);

    //Solve the cubic for solutions for Z = p/(rho*R*T)
    double Z0 = NAN, Z1 = NAN, Z2 = NAN;
    int Nsolns = 0;
    solve_cubic(1, -1, A - B - B * B, -A * B, Nsolns, Z0, Z1, Z2);

    // Determine the guess value
    if (Nsolns == 1) {
        rhomolar = p / (Z0 * R_u * T);
    } else {
        CoolPropDbl rhomolar0 = p / (Z0 * R_u * T);
        CoolPropDbl rhomolar1 = p / (Z1 * R_u * T);
        CoolPropDbl rhomolar2 = p / (Z2 * R_u * T);

        // Check if only one solution is positive, return the solution if that is the case
        if (rhomolar0 > 0 && rhomolar1 <= 0 && rhomolar2 <= 0) {
            return rhomolar0;
        }
        if (rhomolar0 <= 0 && rhomolar1 > 0 && rhomolar2 <= 0) {
            return rhomolar1;
        }
        if (rhomolar0 <= 0 && rhomolar1 <= 0 && rhomolar2 > 0) {
            return rhomolar2;
        }

        switch (phase) {
            case iphase_liquid:
            case iphase_supercritical_liquid:
                rhomolar = max3(rhomolar0, rhomolar1, rhomolar2);
                break;
            case iphase_gas:
            case iphase_supercritical_gas:
            case iphase_supercritical:
                rhomolar = min3(rhomolar0, rhomolar1, rhomolar2);
                break;
            default:
                throw ValueError("Bad phase to solver_rho_Tp_SRK");
        };
    }
    return rhomolar;
}

CoolPropDbl HelmholtzEOSMixtureBackend::calc_pressure() {
    // Calculate the reducing parameters
    _delta = _rhomolar / _reducing.rhomolar;
    _tau = _reducing.T / _T;

    // Calculate derivative if needed
    CoolPropDbl dar_dDelta = dalphar_dDelta();
    CoolPropDbl R_u = gas_constant();

    // Get pressure
    _p = _rhomolar * R_u * _T * (1 + _delta.pt() * dar_dDelta);

    //std::cout << format("p: %13.12f %13.12f %10.9f %10.9f %10.9f %10.9f %g\n",_T,_rhomolar,_tau,_delta,mole_fractions[0],dar_dDelta,_p);
    //if (_p < 0){
    //    throw ValueError("Pressure is less than zero");
    //}

    return static_cast<CoolPropDbl>(_p);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_hmolar_nocache(CoolPropDbl T, CoolPropDbl rhomolar) {
    // Calculate the reducing parameters
    CoolPropDbl delta = rhomolar / _reducing.rhomolar;
    CoolPropDbl tau = _reducing.T / T;

    // Calculate derivatives if needed, or just use cached values
    // Calculate derivative if needed
    CoolPropDbl dar_dDelta = calc_alphar_deriv_nocache(0, 1, mole_fractions, tau, delta);
    CoolPropDbl dar_dTau = calc_alphar_deriv_nocache(1, 0, mole_fractions, tau, delta);
    CoolPropDbl da0_dTau = calc_alpha0_deriv_nocache(1, 0, mole_fractions, tau, delta, _reducing.T, _reducing.rhomolar);
    CoolPropDbl R_u = gas_constant();

    // Get molar enthalpy
    return R_u * T * (1 + tau * (da0_dTau + dar_dTau) + delta * dar_dDelta);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_hmolar() {
    if (get_debug_level() >= 50)
        std::cout << format("HelmholtzEOSMixtureBackend::calc_hmolar: 2phase: %d T: %g rhomomolar: %g", isTwoPhase(), _T, _rhomolar) << '\n';
    if (isTwoPhase()) {
        if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for the two-phase properties"));
        if (std::abs(_Q) < DBL_EPSILON) {
            _hmolar = SatL->hmolar();
        } else if (std::abs(_Q - 1) < DBL_EPSILON) {
            _hmolar = SatV->hmolar();
        } else {
            _hmolar = _Q * SatV->hmolar() + (1 - _Q) * SatL->hmolar();
        }
        return static_cast<CoolPropDbl>(_hmolar);
    } else if (isHomogeneousPhase()) {
        // Calculate the reducing parameters
        _delta = _rhomolar / _reducing.rhomolar;
        _tau = _reducing.T / _T;

        // Calculate derivatives if needed, or just use cached values
        CoolPropDbl da0_dTau = dalpha0_dTau();
        CoolPropDbl dar_dTau = dalphar_dTau();
        CoolPropDbl dar_dDelta = dalphar_dDelta();
        CoolPropDbl R_u = gas_constant();

        // Get molar enthalpy
        _hmolar = R_u * _T * (1 + _tau.pt() * (da0_dTau + dar_dTau) + _delta.pt() * dar_dDelta);

        return static_cast<CoolPropDbl>(_hmolar);
    } else {
        throw ValueError(format("phase is invalid in calc_hmolar"));
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_smolar_nocache(CoolPropDbl T, CoolPropDbl rhomolar) {
    // Calculate the reducing parameters
    CoolPropDbl delta = rhomolar / _reducing.rhomolar;
    CoolPropDbl tau = _reducing.T / T;

    // Calculate derivatives if needed, or just use cached values
    // Calculate derivative if needed
    CoolPropDbl dar_dTau = calc_alphar_deriv_nocache(1, 0, mole_fractions, tau, delta);
    CoolPropDbl ar = calc_alphar_deriv_nocache(0, 0, mole_fractions, tau, delta);
    CoolPropDbl da0_dTau = calc_alpha0_deriv_nocache(1, 0, mole_fractions, tau, delta, _reducing.T, _reducing.rhomolar);
    CoolPropDbl a0 = calc_alpha0_deriv_nocache(0, 0, mole_fractions, tau, delta, _reducing.T, _reducing.rhomolar);
    CoolPropDbl R_u = gas_constant();

    // Get molar entropy
    return R_u * (tau * (da0_dTau + dar_dTau) - a0 - ar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_smolar() {
    if (isTwoPhase()) {
        if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for the two-phase properties"));
        if (std::abs(_Q) < DBL_EPSILON) {
            _smolar = SatL->smolar();
        } else if (std::abs(_Q - 1) < DBL_EPSILON) {
            _smolar = SatV->smolar();
        } else {
            _smolar = _Q * SatV->smolar() + (1 - _Q) * SatL->smolar();
        }
        return static_cast<CoolPropDbl>(_smolar);
    } else if (isHomogeneousPhase()) {
        // Calculate the reducing parameters
        _delta = _rhomolar / _reducing.rhomolar;
        _tau = _reducing.T / _T;

        // Calculate derivatives if needed, or just use cached values
        auto ders = this->calc_all_alpha0_derivs_nocache(mole_fractions, _tau, _delta, _reducing.T, _reducing.rhomolar);
        CoolPropDbl da0_dTau =
          ders.dalphar_dtau;           // Note: while the naming here refers to alphar for historical reasons, it is actually the ideal-gas part
        CoolPropDbl a0 = ders.alphar;  // Note: while the naming here refers to alphar for historical reasons, it is actually the ideal-gas part

        CoolPropDbl ar = alphar();
        CoolPropDbl dar_dTau = dalphar_dTau();
        CoolPropDbl R_u = gas_constant();

        // Get molar entropy
        _smolar = R_u * (_tau.pt() * (da0_dTau + dar_dTau) - a0 - ar);

        return static_cast<CoolPropDbl>(_smolar);
    } else {
        throw ValueError(format("phase is invalid in calc_smolar"));
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_umolar_nocache(CoolPropDbl T, CoolPropDbl rhomolar) {
    // Calculate the reducing parameters
    CoolPropDbl delta = rhomolar / _reducing.rhomolar;
    CoolPropDbl tau = _reducing.T / T;

    // Calculate derivatives
    CoolPropDbl dar_dTau = calc_alphar_deriv_nocache(1, 0, mole_fractions, tau, delta);
    CoolPropDbl da0_dTau = calc_alpha0_deriv_nocache(1, 0, mole_fractions, tau, delta, _reducing.T, _reducing.rhomolar);
    CoolPropDbl R_u = gas_constant();

    // Get molar internal energy
    return R_u * T * tau * (da0_dTau + dar_dTau);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_umolar() {
    if (isTwoPhase()) {
        if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for the two-phase properties"));
        if (std::abs(_Q) < DBL_EPSILON) {
            _umolar = SatL->umolar();
        } else if (std::abs(_Q - 1) < DBL_EPSILON) {
            _umolar = SatV->umolar();
        } else {
            _umolar = _Q * SatV->umolar() + (1 - _Q) * SatL->umolar();
        }
        return static_cast<CoolPropDbl>(_umolar);
    } else if (isHomogeneousPhase()) {
        // Calculate the reducing parameters
        _delta = _rhomolar / _reducing.rhomolar;
        _tau = _reducing.T / _T;

        // Calculate derivatives if needed, or just use cached values
        CoolPropDbl da0_dTau = dalpha0_dTau();
        CoolPropDbl dar_dTau = dalphar_dTau();
        CoolPropDbl R_u = gas_constant();

        // Get molar internal energy
        _umolar = R_u * _T * _tau.pt() * (da0_dTau + dar_dTau);

        return static_cast<CoolPropDbl>(_umolar);
    } else {
        throw ValueError(format("phase is invalid in calc_umolar"));
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_cvmolar() {
    // Calculate the reducing parameters
    _delta = _rhomolar / _reducing.rhomolar;
    _tau = _reducing.T / _T;

    // Calculate derivatives if needed, or just use cached values
    CoolPropDbl d2ar_dTau2 = d2alphar_dTau2();
    CoolPropDbl d2a0_dTau2 = d2alpha0_dTau2();
    CoolPropDbl R_u = gas_constant();

    // Get cv
    _cvmolar = -R_u * pow(_tau.pt(), 2) * (d2ar_dTau2 + d2a0_dTau2);

    return static_cast<double>(_cvmolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_cpmolar() {
    // Calculate the reducing parameters
    _delta = _rhomolar / _reducing.rhomolar;
    _tau = _reducing.T / _T;

    // Calculate derivatives if needed, or just use cached values
    CoolPropDbl d2a0_dTau2 = d2alpha0_dTau2();
    CoolPropDbl dar_dDelta = dalphar_dDelta();
    CoolPropDbl d2ar_dDelta2 = d2alphar_dDelta2();
    CoolPropDbl d2ar_dDelta_dTau = d2alphar_dDelta_dTau();
    CoolPropDbl d2ar_dTau2 = d2alphar_dTau2();
    CoolPropDbl R_u = gas_constant();

    // Get cp
    _cpmolar = R_u
               * (-pow(_tau.pt(), 2) * (d2ar_dTau2 + d2a0_dTau2)
                  + pow(1 + _delta.pt() * dar_dDelta - _delta.pt() * _tau.pt() * d2ar_dDelta_dTau, 2)
                      / (1 + 2 * _delta.pt() * dar_dDelta + pow(_delta.pt(), 2) * d2ar_dDelta2));

    return static_cast<double>(_cpmolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_cpmolar_idealgas() {
    // Calculate the reducing parameters
    _delta = _rhomolar / _reducing.rhomolar;
    _tau = _reducing.T / _T;

    // Calculate derivatives if needed, or just use cached values
    CoolPropDbl d2a0_dTau2 = d2alpha0_dTau2();
    CoolPropDbl R_u = gas_constant();

    // Get cp of the ideal gas
    return R_u * (1 + (-pow(_tau.pt(), 2)) * d2a0_dTau2);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_speed_sound() {
    if (isTwoPhase()) {
        if (std::abs(_Q) < DBL_EPSILON) {
            return SatL->speed_sound();
        } else if (std::abs(_Q - 1) < DBL_EPSILON) {
            return SatV->speed_sound();
        } else {
            throw ValueError(format("Speed of sound is not defined for two-phase states because it depends on the distribution of phases."));
        }
    } else if (isHomogeneousPhase()) {
        // Calculate the reducing parameters
        _delta = _rhomolar / _reducing.rhomolar;
        _tau = _reducing.T / _T;

        // Calculate derivatives if needed, or just use cached values
        CoolPropDbl d2a0_dTau2 = d2alpha0_dTau2();
        CoolPropDbl dar_dDelta = dalphar_dDelta();
        CoolPropDbl d2ar_dDelta2 = d2alphar_dDelta2();
        CoolPropDbl d2ar_dDelta_dTau = d2alphar_dDelta_dTau();
        CoolPropDbl d2ar_dTau2 = d2alphar_dTau2();
        CoolPropDbl R_u = gas_constant();
        CoolPropDbl mm = molar_mass();

        // Get speed of sound
        _speed_sound = sqrt(
          R_u * _T / mm
          * (1 + 2 * _delta.pt() * dar_dDelta + pow(_delta.pt(), 2) * d2ar_dDelta2
             - pow(1 + _delta.pt() * dar_dDelta - _delta.pt() * _tau.pt() * d2ar_dDelta_dTau, 2) / (pow(_tau.pt(), 2) * (d2ar_dTau2 + d2a0_dTau2))));

        return static_cast<CoolPropDbl>(_speed_sound);
    } else {
        throw ValueError(format("phase is invalid in calc_speed_sound"));
    }
}

CoolPropDbl HelmholtzEOSMixtureBackend::calc_gibbsmolar_nocache(CoolPropDbl T, CoolPropDbl rhomolar) {
    // Calculate the reducing parameters
    CoolPropDbl delta = rhomolar / _reducing.rhomolar;
    CoolPropDbl tau = _reducing.T / T;

    // Calculate derivatives
    CoolPropDbl dar_dDelta = calc_alphar_deriv_nocache(0, 1, mole_fractions, tau, delta);
    CoolPropDbl ar = calc_alphar_deriv_nocache(0, 0, mole_fractions, tau, delta);
    CoolPropDbl a0 = calc_alpha0_deriv_nocache(0, 0, mole_fractions, tau, delta, _reducing.T, _reducing.rhomolar);

    // Get molar gibbs function
    return gas_constant() * T * (1 + a0 + ar + delta * dar_dDelta);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_gibbsmolar() {
    if (isTwoPhase()) {
        if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for the two-phase properties"));
        _gibbsmolar = _Q * SatV->gibbsmolar() + (1 - _Q) * SatL->gibbsmolar();
        return static_cast<CoolPropDbl>(_gibbsmolar);
    } else if (isHomogeneousPhase()) {
        // Calculate the reducing parameters
        _delta = _rhomolar / _reducing.rhomolar;
        _tau = _reducing.T / _T;

        // Calculate derivatives if needed, or just use cached values
        CoolPropDbl ar = alphar();
        CoolPropDbl a0 = alpha0();
        CoolPropDbl dar_dDelta = dalphar_dDelta();
        CoolPropDbl R_u = gas_constant();

        // Get molar gibbs function
        _gibbsmolar = R_u * _T * (1 + a0 + ar + _delta.pt() * dar_dDelta);

        return static_cast<CoolPropDbl>(_gibbsmolar);
    } else {
        throw ValueError(format("phase is invalid in calc_gibbsmolar"));
    }
}
void HelmholtzEOSMixtureBackend::calc_excess_properties() {
    _gibbsmolar_excess = this->gibbsmolar(), _smolar_excess = this->smolar(), _hmolar_excess = this->hmolar();
    _umolar_excess = this->umolar();
    _volumemolar_excess = 1 / this->rhomolar();
    for (std::size_t i = 0; i < components.size(); ++i) {
        transient_pure_state = std::make_shared<HelmholtzEOSBackend>(components[i].name);
        transient_pure_state->update(PT_INPUTS, p(), T());
        double x_i = mole_fractions[i];
        double R = gas_constant();
        _gibbsmolar_excess = static_cast<double>(_gibbsmolar_excess) - x_i * (transient_pure_state->gibbsmolar() + R * T() * log(x_i));
        _hmolar_excess = static_cast<double>(_hmolar_excess) - x_i * transient_pure_state->hmolar();
        _umolar_excess = static_cast<double>(_umolar_excess) - x_i * transient_pure_state->umolar();
        _smolar_excess = static_cast<double>(_smolar_excess) - x_i * (transient_pure_state->smolar() - R * log(x_i));
        _volumemolar_excess = static_cast<double>(_volumemolar_excess) - x_i / transient_pure_state->rhomolar();
    }
    _helmholtzmolar_excess = static_cast<double>(_umolar_excess) - _T * static_cast<double>(_smolar_excess);
}

CoolPropDbl HelmholtzEOSMixtureBackend::calc_helmholtzmolar() {
    if (isTwoPhase()) {
        if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for the two-phase properties"));
        _helmholtzmolar = _Q * SatV->helmholtzmolar() + (1 - _Q) * SatL->helmholtzmolar();
        return static_cast<CoolPropDbl>(_helmholtzmolar);
    } else if (isHomogeneousPhase()) {
        // Calculate the reducing parameters
        _delta = _rhomolar / _reducing.rhomolar;
        _tau = _reducing.T / _T;

        // Calculate derivatives if needed, or just use cached values
        CoolPropDbl ar = alphar();
        CoolPropDbl a0 = alpha0();
        CoolPropDbl R_u = gas_constant();

        // Get molar Helmholtz energy
        _helmholtzmolar = R_u * _T * (a0 + ar);

        return static_cast<CoolPropDbl>(_helmholtzmolar);
    } else {
        throw ValueError(format("phase is invalid in calc_helmholtzmolar"));
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_fugacity_coefficient(std::size_t i) {
    x_N_dependency_flag xN_flag = XN_DEPENDENT;
    if (isTwoPhase()) {
        // phi_i = f_i / (x_i * p).  For a genuine two-phase state (0 < Q < 1) f_i^L == f_i^V
        // at VLE but x_i^L != x_i^V, so phi_i^L != phi_i^V and no convex combination is
        // physically meaningful for the overall state -- throw and force callers to SatL/SatV.
        // At the dome boundaries Q == 0 (sat liquid) / Q == 1 (sat vapor) the overall
        // composition equals one saturated phase, so phi_i IS well-defined; dispatch to the
        // matching sat state, mirroring calc_fugacity (restores pre-#3022 / v7.2 behavior, GH #3258).
        if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for the two-phase properties"));
        if (std::abs(_Q) < DBL_EPSILON) {
            return SatL->fugacity_coefficient(i);
        } else if (std::abs(_Q - 1) < DBL_EPSILON) {
            return SatV->fugacity_coefficient(i);
        } else {
            throw ValueError(format("fugacity_coefficient is not well-defined in the two-phase region; evaluate on SatL or SatV instead"));
        }
    } else if (isHomogeneousPhase()) {
        return exp(MixtureDerivatives::ln_fugacity_coefficient(*this, i, xN_flag));
    } else {
        throw ValueError(format("phase is invalid in calc_fugacity_coefficient"));
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_fugacity(std::size_t i) {
    x_N_dependency_flag xN_flag = XN_DEPENDENT;
    CoolPropDbl localFug;
    if (isTwoPhase()) {
        if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for the two-phase properties"));
        if (std::abs(_Q) < DBL_EPSILON) {
            localFug = SatL->fugacity(i);
        } else if (std::abs(_Q - 1) < DBL_EPSILON) {
            localFug = SatV->fugacity(i);
        } else {
            localFug = _Q * SatV->fugacity(i) + (1 - _Q) * SatL->fugacity(i);
        }
        return static_cast<CoolPropDbl>(localFug);
    } else if (isHomogeneousPhase()) {
        return MixtureDerivatives::fugacity_i(*this, i, xN_flag);
    } else {
        throw ValueError(format("phase is invalid in calc_fugacity"));
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_chemical_potential(std::size_t i) {
    x_N_dependency_flag xN_flag = XN_DEPENDENT;
    if (isTwoPhase()) {
        // mu_i^L == mu_i^V at VLE (equality of chemical potentials is the equilibrium
        // condition), so the Q-weighted form collapses to either sat-state value up to
        // flash tolerance.  Mirrors the calc_fugacity pattern from PR #2345.
        if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for the two-phase properties"));
        if (std::abs(_Q) < DBL_EPSILON) {
            return SatL->chemical_potential(i);
        } else if (std::abs(_Q - 1) < DBL_EPSILON) {
            return SatV->chemical_potential(i);
        } else {
            return _Q * SatV->chemical_potential(i) + (1 - _Q) * SatL->chemical_potential(i);
        }
    } else if (isHomogeneousPhase()) {
        double Tci = get_fluid_constant(i, iT_critical);
        double rhoci = get_fluid_constant(i, irhomolar_critical);
        double dnar_dni__const_T_V_nj = MixtureDerivatives::dnalphar_dni__constT_V_nj(*this, i, xN_flag);
        double dna0_dni__const_T_V_nj =
          components[i].EOS().alpha0.base(tau() * (Tci / T_reducing()), delta() / (rhoci / rhomolar_reducing())) + 1 + log(mole_fractions[i]);
        return gas_constant() * T() * (dna0_dni__const_T_V_nj + dnar_dni__const_T_V_nj);
    } else {
        throw ValueError(format("phase is invalid in calc_chemical_potential"));
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_phase_identification_parameter() {
    return 2
           - rhomolar()
               * (second_partial_deriv(iP, iDmolar, iT, iT, iDmolar) / first_partial_deriv(iP, iT, iDmolar)
                  - second_partial_deriv(iP, iDmolar, iT, iDmolar, iT) / first_partial_deriv(iP, iDmolar, iT));
}

SimpleState HelmholtzEOSMixtureBackend::calc_reducing_state_nocache(const std::vector<CoolPropDbl>& mole_fractions) {
    SimpleState reducing;
    if (is_pure_or_pseudopure) {
        reducing = components[0].EOS().reduce;
    } else {
        reducing.T = Reducing->Tr(mole_fractions);
        reducing.rhomolar = Reducing->rhormolar(mole_fractions);
    }
    return reducing;
}
void HelmholtzEOSMixtureBackend::calc_reducing_state() {
    if (get_mole_fractions_ref().empty()) {
        throw ValueError("Mole fractions must be set before calling calc_reducing_state");
    }
    /// \todo set critical independently
    _reducing = calc_reducing_state_nocache(mole_fractions);
    _crit = _reducing;
}
void HelmholtzEOSMixtureBackend::calc_all_alphar_deriv_cache(const std::vector<CoolPropDbl>& mole_fractions, const CoolPropDbl& tau,
                                                             const CoolPropDbl& delta) {
    deriv_counter.fetch_add(1, std::memory_order_relaxed);
    bool cache_values = true;
    HelmholtzDerivatives derivs = residual_helmholtz->all(*this, get_mole_fractions_ref(), tau, delta, cache_values);
    _alphar = derivs.alphar;
    _dalphar_dDelta = derivs.dalphar_ddelta;
    _dalphar_dTau = derivs.dalphar_dtau;
    _d2alphar_dDelta2 = derivs.d2alphar_ddelta2;
    _d2alphar_dDelta_dTau = derivs.d2alphar_ddelta_dtau;
    _d2alphar_dTau2 = derivs.d2alphar_dtau2;
    _d3alphar_dDelta3 = derivs.d3alphar_ddelta3;
    _d3alphar_dDelta2_dTau = derivs.d3alphar_ddelta2_dtau;
    _d3alphar_dDelta_dTau2 = derivs.d3alphar_ddelta_dtau2;
    _d3alphar_dTau3 = derivs.d3alphar_dtau3;
    _d4alphar_dDelta4 = derivs.d4alphar_ddelta4;
    _d4alphar_dDelta3_dTau = derivs.d4alphar_ddelta3_dtau;
    _d4alphar_dDelta2_dTau2 = derivs.d4alphar_ddelta2_dtau2;
    _d4alphar_dDelta_dTau3 = derivs.d4alphar_ddelta_dtau3;
    _d4alphar_dTau4 = derivs.d4alphar_dtau4;
}

CoolPropDbl HelmholtzEOSMixtureBackend::calc_alphar_deriv_nocache(const int nTau, const int nDelta, const std::vector<CoolPropDbl>& mole_fractions,
                                                                  const CoolPropDbl& tau, const CoolPropDbl& delta) {
    // A pure-delta derivative (nTau == 0, orders 0-4) needs no tau-derivatives, so use the cheaper
    // delta-only alphar evaluation.  all_deltaonly() agrees with all() on those fields to rounding,
    // not bit-for-bit: the two functions are compiled separately and can round differently (see
    // ResidualHelmholtzNonAnalytic::all_deltaonly in src/Helmholtz.cpp, and COO-182 for order 2
    // differing on ubuntu-26.04 / GCC 15.2).  Every caller of this function asks for nDelta 0, 1 or
    // 2 -- the pressure / dp-drho / spinodal density residuals and the transport-property pressure
    // evals -- and all of them sit inside iterative solves whose tolerances are far above that
    // rounding, so they get the same answer, just faster.  Any request that needs a
    // tau-derivative (nTau > 0) or an out-of-range order falls through to the full path.
    if (nTau == 0 && nDelta >= 0 && nDelta <= 4) {
        HelmholtzDerivatives derivs = residual_helmholtz->all_deltaonly(*this, mole_fractions, tau, delta);
        return derivs.get(0, nDelta);
    }
    bool cache_values = false;
    HelmholtzDerivatives derivs = residual_helmholtz->all(*this, mole_fractions, tau, delta, cache_values);
    return derivs.get(nTau, nDelta);
}
HelmholtzDerivatives HelmholtzEOSMixtureBackend::calc_alphar_delta_derivs_nocache(const CoolPropDbl& tau, const CoolPropDbl& delta) {
    return residual_helmholtz->all_deltaonly(*this, get_mole_fractions_ref(), tau, delta);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_alpha0_deriv_nocache(const int nTau, const int nDelta, const std::vector<CoolPropDbl>& mole_fractions,
                                                                  const CoolPropDbl& tau, const CoolPropDbl& delta, const CoolPropDbl& Tr,
                                                                  const CoolPropDbl& rhor) {
    CoolPropDbl val = NAN;
    if (components.size() == 0) {
        throw ValueError("No alpha0 derivatives are available");
    }
    if (is_pure_or_pseudopure) {
        EquationOfState& E = components[0].EOS();
        // In the case of cubics, we need to use the shifted tau^*=Tc/T and delta^*=rho/rhoc
        // rather than tau=Tr/T and delta=rho/rhor
        // For multiparameter EOS, this changes nothing because Tc/Tr = 1 and rhoc/rhor = 1
        double Tc = get_fluid_constant(0, iT_reducing), rhomolarc = get_fluid_constant(0, irhomolar_reducing);

        // Cache the reducing temperature in some terms that need it (GERG-2004 models)
        E.alpha0.set_Tred(Tc);
        double taustar = Tc / Tr * tau, deltastar = rhor / rhomolarc * delta;
        if (nTau == 0 && nDelta == 0) {
            val = E.base0(taustar, deltastar);
        } else if (nTau == 0 && nDelta == 1) {
            val = E.dalpha0_dDelta(taustar, deltastar);
        } else if (nTau == 1 && nDelta == 0) {
            val = E.dalpha0_dTau(taustar, deltastar);
        } else if (nTau == 0 && nDelta == 2) {
            val = E.d2alpha0_dDelta2(taustar, deltastar);
        } else if (nTau == 1 && nDelta == 1) {
            val = E.d2alpha0_dDelta_dTau(taustar, deltastar);
        } else if (nTau == 2 && nDelta == 0) {
            val = E.d2alpha0_dTau2(taustar, deltastar);
        } else if (nTau == 0 && nDelta == 3) {
            val = E.d3alpha0_dDelta3(taustar, deltastar);
        } else if (nTau == 1 && nDelta == 2) {
            val = E.d3alpha0_dDelta2_dTau(taustar, deltastar);
        } else if (nTau == 2 && nDelta == 1) {
            val = E.d3alpha0_dDelta_dTau2(taustar, deltastar);
        } else if (nTau == 3 && nDelta == 0) {
            val = E.d3alpha0_dTau3(taustar, deltastar);
        } else {
            throw ValueError(format("calc_alpha0_deriv_nocache: derivative order nTau: %d, nDelta: %d not implemented", nTau, nDelta));
        }
        val *= pow(rhor / rhomolarc, nDelta);
        val /= pow(Tr / Tc, nTau);
        if (!ValidNumber(val)) {
            //calc_alpha0_deriv_nocache(nTau,nDelta,mole_fractions,tau,delta,Tr,rhor);
            throw ValueError(format("calc_alpha0_deriv_nocache returned invalid number with inputs nTau: %d, nDelta: %d, tau: %Lg, delta: %Lg", nTau,
                                    nDelta, tau, delta));
        } else {
            return val;
        }
    } else {
        // See Table B5, GERG 2008 from Kunz Wagner, JCED, 2012
        std::size_t N = mole_fractions.size();
        CoolPropDbl summer = 0;
        CoolPropDbl tau_i = NAN, delta_i = NAN, rho_ci = NAN, T_ci = NAN;
        CoolPropDbl Rmix = gas_constant();
        for (unsigned int i = 0; i < N; ++i) {

            rho_ci = get_fluid_constant(i, irhomolar_critical);
            T_ci = get_fluid_constant(i, iT_critical);
            CoolPropDbl Rcomponent = get_fluid_constant(i, igas_constant);
            tau_i = T_ci * tau / Tr;
            delta_i = delta * rhor / rho_ci;
            CoolPropDbl Rratio = Rcomponent / Rmix;

            // Cache the reducing temperature in some terms that need it (GERG-2004 models)
            components[i].EOS().alpha0.set_Tred(Tr);

            if (nTau == 0 && nDelta == 0) {
                double logxi = (std::abs(mole_fractions[i]) > DBL_EPSILON) ? log(mole_fractions[i]) : 0;
                summer += mole_fractions[i] * Rratio * (components[i].EOS().base0(tau_i, delta_i) + logxi);
            } else if (nTau == 0 && nDelta == 1) {
                summer += mole_fractions[i] * Rratio * rhor / rho_ci * components[i].EOS().dalpha0_dDelta(tau_i, delta_i);
            } else if (nTau == 1 && nDelta == 0) {
                summer += mole_fractions[i] * Rratio * T_ci / Tr * components[i].EOS().dalpha0_dTau(tau_i, delta_i);
            } else if (nTau == 0 && nDelta == 2) {
                summer += mole_fractions[i] * Rratio * pow(rhor / rho_ci, 2) * components[i].EOS().d2alpha0_dDelta2(tau_i, delta_i);
            } else if (nTau == 1 && nDelta == 1) {
                summer += mole_fractions[i] * Rratio * rhor / rho_ci * T_ci / Tr * components[i].EOS().d2alpha0_dDelta_dTau(tau_i, delta_i);
            } else if (nTau == 2 && nDelta == 0) {
                summer += mole_fractions[i] * Rratio * pow(T_ci / Tr, 2) * components[i].EOS().d2alpha0_dTau2(tau_i, delta_i);
            } else if (nTau == 0 && nDelta == 3) {
                summer += mole_fractions[i] * Rratio * pow(rhor / rho_ci, 3) * components[i].EOS().d3alpha0_dDelta3(tau_i, delta_i);
            } else if (nTau == 1 && nDelta == 2) {
                summer += mole_fractions[i] * Rratio * pow(rhor / rho_ci, 2) * T_ci / Tr * components[i].EOS().d3alpha0_dDelta2_dTau(tau_i, delta_i);
            } else if (nTau == 2 && nDelta == 1) {
                summer += mole_fractions[i] * Rratio * rhor / rho_ci * pow(T_ci / Tr, 2) * components[i].EOS().d3alpha0_dDelta_dTau2(tau_i, delta_i);
            } else if (nTau == 3 && nDelta == 0) {
                summer += mole_fractions[i] * Rratio * pow(T_ci / Tr, 3) * components[i].EOS().d3alpha0_dTau3(tau_i, delta_i);
            } else {
                throw ValueError(format("calc_alpha0_deriv_nocache (mixture): derivative order nTau: %d, nDelta: %d not implemented", nTau, nDelta));
            }
        }
        return summer;
    }
}

HelmholtzDerivatives HelmholtzEOSMixtureBackend::calc_all_alpha0_derivs_nocache(const std::vector<CoolPropDbl>& mole_fractions,
                                                                                const CoolPropDbl& tau, const CoolPropDbl& delta,
                                                                                const CoolPropDbl& Tr, const CoolPropDbl& rhor) {
    if (components.size() == 0) {
        throw ValueError("No alpha0 derivatives are available");
    }
    if (is_pure_or_pseudopure) {
        EquationOfState& E = components[0].EOS();
        // In the case of cubics, we need to use the shifted tau^*=Tc/T and delta^*=rho/rhoc
        // rather than tau=Tr/T and delta=rho/rhor
        // For multiparameter EOS, this changes nothing because Tc/Tr = 1 and rhoc/rhor = 1
        double Tc = get_fluid_constant(0, iT_reducing), rhomolarc = get_fluid_constant(0, irhomolar_reducing);

        // Cache the reducing temperature in some terms that need it (GERG-2004 models)
        E.alpha0.set_Tred(Tc);
        double taustar = Tc / Tr * tau, deltastar = rhor / rhomolarc * delta;
        HelmholtzDerivatives a = E.alpha0.all(taustar, deltastar, false);
        // all() returns derivatives w.r.t. taustar=Tc/T and deltastar=rho/rhoc, but the caller
        // needs them w.r.t. tau=Tr/T and delta=rho/rhor.  Apply the same chain-rule scaling as
        // calc_alpha0_deriv_nocache (val *= pow(rhor/rhomolarc, nDelta); val /= pow(Tr/Tc, nTau))
        // and the mixture branch below.  For multiparameter EOS Tc/Tr == 1 and rhoc/rhor == 1, so
        // these are no-ops; only cubics (where Tr != Tc) were affected -- see GH #3287, where the
        // missing tau factor made cubic Smolar/Smass values too steep in T.  The value (alphar)
        // carries zero derivative order, so it is intentionally left unscaled.
        const double fT = Tc / Tr, fD = rhor / rhomolarc;
        a.dalphar_dtau *= fT;
        a.dalphar_ddelta *= fD;
        a.d2alphar_dtau2 *= fT * fT;
        a.d2alphar_ddelta_dtau *= fT * fD;
        a.d2alphar_ddelta2 *= fD * fD;
        a.d3alphar_dtau3 *= fT * fT * fT;
        a.d3alphar_ddelta_dtau2 *= fT * fT * fD;
        a.d3alphar_ddelta2_dtau *= fT * fD * fD;
        a.d3alphar_ddelta3 *= fD * fD * fD;
        a.d4alphar_dtau4 *= fT * fT * fT * fT;
        a.d4alphar_ddelta_dtau3 *= fT * fT * fT * fD;
        a.d4alphar_ddelta2_dtau2 *= fT * fT * fD * fD;
        a.d4alphar_ddelta3_dtau *= fT * fD * fD * fD;
        a.d4alphar_ddelta4 *= fD * fD * fD * fD;
        return a;
    } else {
        HelmholtzDerivatives ders;

        // See Table B5, GERG 2008 from Kunz Wagner, JCED, 2012
        // Truncated at second order: the third-order fields of the returned struct stay at their
        // zero-initialized values.  Callers needing third-order alpha0 derivatives for mixtures
        // must use calc_alpha0_deriv_nocache, which implements them.
        std::size_t N = mole_fractions.size();
        CoolPropDbl summer_00 = 0, summer_01 = 0, summer_10 = 0, summer_02 = 0, summer_11 = 0, summer_20 = 0;
        CoolPropDbl tau_i = NAN, delta_i = NAN, rho_ci = NAN, T_ci = NAN;
        CoolPropDbl Rmix = gas_constant();
        for (unsigned int i = 0; i < N; ++i) {

            rho_ci = get_fluid_constant(i, irhomolar_critical);
            T_ci = get_fluid_constant(i, iT_critical);
            CoolPropDbl Rcomponent = get_fluid_constant(i, igas_constant);
            tau_i = T_ci * tau / Tr;
            delta_i = delta * rhor / rho_ci;
            CoolPropDbl Rratio = Rcomponent / Rmix;

            // Cache the reducing temperature in some terms that need it (GERG-2004 models)
            components[i].EOS().alpha0.set_Tred(Tr);
            {
                // All the ideal-gas derivatives for the pure component
                auto pure = components[i].EOS().alpha0.all(tau_i, delta_i);

                double logxi = (std::abs(mole_fractions[i]) > DBL_EPSILON) ? log(mole_fractions[i]) : 0;
                // Note: you see alphar here, that is a book-keeping artifact, it is really alpha for ideal gas
                summer_00 += mole_fractions[i] * Rratio * (pure.alphar + logxi);
                summer_01 += mole_fractions[i] * Rratio * rhor / rho_ci * pure.dalphar_ddelta;
                summer_10 += mole_fractions[i] * Rratio * T_ci / Tr * pure.dalphar_dtau;
                summer_02 += mole_fractions[i] * Rratio * pow(rhor / rho_ci, 2) * pure.d2alphar_ddelta2;
                summer_11 += mole_fractions[i] * Rratio * rhor / rho_ci * T_ci / Tr * pure.d2alphar_ddelta_dtau;
                summer_20 += mole_fractions[i] * Rratio * pow(T_ci / Tr, 2) * pure.d2alphar_dtau2;
            }
        }
        // Note: you see alphar here, that is a book-keeping artifact, it is really alpha for ideal gas
        ders.alphar = summer_00;
        ders.dalphar_ddelta = summer_01;
        ders.dalphar_dtau = summer_10;
        ders.d2alphar_ddelta2 = summer_02;
        ders.d2alphar_ddelta_dtau = summer_11;
        ders.d2alphar_dtau2 = summer_20;

        return ders;
    }
}

CoolPropDbl HelmholtzEOSMixtureBackend::calc_alphar() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_alphar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_dalphar_dDelta() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_dalphar_dDelta);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_dalphar_dTau() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_dalphar_dTau);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d2alphar_dTau2() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_d2alphar_dTau2);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d2alphar_dDelta_dTau() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_d2alphar_dDelta_dTau);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d2alphar_dDelta2() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_d2alphar_dDelta2);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d3alphar_dDelta3() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_d3alphar_dDelta3);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d3alphar_dDelta2_dTau() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_d3alphar_dDelta2_dTau);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d3alphar_dDelta_dTau2() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_d3alphar_dDelta_dTau2);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d3alphar_dTau3() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_d3alphar_dTau3);
}

CoolPropDbl HelmholtzEOSMixtureBackend::calc_d4alphar_dDelta4() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_d4alphar_dDelta4);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d4alphar_dDelta3_dTau() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_d4alphar_dDelta3_dTau);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d4alphar_dDelta2_dTau2() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_d4alphar_dDelta2_dTau2);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d4alphar_dDelta_dTau3() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_d4alphar_dDelta_dTau3);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d4alphar_dTau4() {
    calc_all_alphar_deriv_cache(mole_fractions, _tau, _delta);
    return static_cast<CoolPropDbl>(_d4alphar_dTau4);
}

CoolPropDbl HelmholtzEOSMixtureBackend::calc_alpha0() {
    const int nTau = 0, nDelta = 0;
    return calc_alpha0_deriv_nocache(nTau, nDelta, mole_fractions, _tau, _delta, _reducing.T, _reducing.rhomolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_dalpha0_dDelta() {
    const int nTau = 0, nDelta = 1;
    return calc_alpha0_deriv_nocache(nTau, nDelta, mole_fractions, _tau, _delta, _reducing.T, _reducing.rhomolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_dalpha0_dTau() {
    const int nTau = 1, nDelta = 0;
    return calc_alpha0_deriv_nocache(nTau, nDelta, mole_fractions, _tau, _delta, _reducing.T, _reducing.rhomolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d2alpha0_dDelta2() {
    const int nTau = 0, nDelta = 2;
    return calc_alpha0_deriv_nocache(nTau, nDelta, mole_fractions, _tau, _delta, _reducing.T, _reducing.rhomolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d2alpha0_dDelta_dTau() {
    const int nTau = 1, nDelta = 1;
    return calc_alpha0_deriv_nocache(nTau, nDelta, mole_fractions, _tau, _delta, _reducing.T, _reducing.rhomolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d2alpha0_dTau2() {
    const int nTau = 2, nDelta = 0;
    return calc_alpha0_deriv_nocache(nTau, nDelta, mole_fractions, _tau, _delta, _reducing.T, _reducing.rhomolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d3alpha0_dDelta3() {
    const int nTau = 0, nDelta = 3;
    return calc_alpha0_deriv_nocache(nTau, nDelta, mole_fractions, _tau, _delta, _reducing.T, _reducing.rhomolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d3alpha0_dDelta2_dTau() {
    const int nTau = 1, nDelta = 2;
    return calc_alpha0_deriv_nocache(nTau, nDelta, mole_fractions, _tau, _delta, _reducing.T, _reducing.rhomolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d3alpha0_dDelta_dTau2() {
    const int nTau = 2, nDelta = 1;
    return calc_alpha0_deriv_nocache(nTau, nDelta, mole_fractions, _tau, _delta, _reducing.T, _reducing.rhomolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_d3alpha0_dTau3() {
    const int nTau = 3, nDelta = 0;
    return calc_alpha0_deriv_nocache(nTau, nDelta, mole_fractions, _tau, _delta, _reducing.T, _reducing.rhomolar);
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_first_saturation_deriv(parameters Of1, parameters Wrt1, HelmholtzEOSMixtureBackend& SatL,
                                                                    HelmholtzEOSMixtureBackend& SatV) {
    // Derivative of temperature w.r.t. pressure ALONG the saturation curve
    CoolPropDbl dTdP_sat;
    if (is_pure_or_pseudopure) {
        dTdP_sat = T() * (1 / SatV.rhomolar() - 1 / SatL.rhomolar()) / (SatV.hmolar() - SatL.hmolar());
    } else {
        // Mixture: dT/dP along the bubble (Q=0) or dew (Q=1) curve
        // (Gernert thesis 3.96 and 3.97). The compositions used as
        // weights are those of the OTHER phase.
        std::vector<CoolPropDbl> x = SatL.get_mole_fractions();
        std::vector<CoolPropDbl> y = SatV.get_mole_fractions();
        CoolPropDbl dQ_dPsat = 0, dQ_dTsat = 0;
        x_N_dependency_flag xN_flag = XN_DEPENDENT;
        if (_Q == 0) {
            for (std::size_t i = 0; i < N; ++i) {
                dQ_dPsat += y[i]
                            * (MixtureDerivatives::dln_fugacity_coefficient_dp__constT_n(SatL, i, xN_flag)
                               - MixtureDerivatives::dln_fugacity_coefficient_dp__constT_n(SatV, i, xN_flag));
                dQ_dTsat += y[i]
                            * (MixtureDerivatives::dln_fugacity_coefficient_dT__constp_n(SatL, i, xN_flag)
                               - MixtureDerivatives::dln_fugacity_coefficient_dT__constp_n(SatV, i, xN_flag));
            }
        } else if (_Q == 1) {
            for (std::size_t i = 0; i < N; ++i) {
                dQ_dPsat += x[i]
                            * (MixtureDerivatives::dln_fugacity_coefficient_dp__constT_n(SatL, i, xN_flag)
                               - MixtureDerivatives::dln_fugacity_coefficient_dp__constT_n(SatV, i, xN_flag));
                dQ_dTsat += x[i]
                            * (MixtureDerivatives::dln_fugacity_coefficient_dT__constp_n(SatL, i, xN_flag)
                               - MixtureDerivatives::dln_fugacity_coefficient_dT__constp_n(SatV, i, xN_flag));
            }
        } else {
            throw ValueError(format("calc_first_saturation_deriv requires Q==0 (bubble) or Q==1 (dew) for mixtures; got Q=%g", _Q));
        }
        dTdP_sat = -dQ_dPsat / dQ_dTsat;
    }

    // "Trivial" inputs
    if (Of1 == iT && Wrt1 == iP) {
        return dTdP_sat;
    } else if (Of1 == iP && Wrt1 == iT) {
        return 1 / dTdP_sat;
    }
    // Derivative taken with respect to T
    else if (Wrt1 == iT) {
        return first_partial_deriv(Of1, iT, iP) + first_partial_deriv(Of1, iP, iT) / dTdP_sat;
    }
    // Derivative taken with respect to p
    else if (Wrt1 == iP) {
        return first_partial_deriv(Of1, iP, iT) + first_partial_deriv(Of1, iT, iP) * dTdP_sat;
    } else {
        throw ValueError(
          format("Not possible to take first saturation derivative with respect to %s", get_parameter_information(Wrt1, "short").c_str()));
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_first_saturation_deriv(parameters Of1, parameters Wrt1) {
    if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for calc_first_saturation_deriv"));
    return calc_first_saturation_deriv(Of1, Wrt1, this->get_SatL(), this->get_SatV());
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_second_saturation_deriv(parameters Of1, parameters Wrt1, parameters Wrt2) {
    if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for calc_second_saturation_deriv"));
    if (Wrt1 == iP && Wrt2 == iP) {
        CoolPropDbl dydT_constp = this->first_partial_deriv(Of1, iT, iP);
        CoolPropDbl d2ydTdp = this->second_partial_deriv(Of1, iT, iP, iP, iT);
        CoolPropDbl d2ydp2_constT = this->second_partial_deriv(Of1, iP, iT, iP, iT);
        CoolPropDbl d2ydT2_constp = this->second_partial_deriv(Of1, iT, iP, iT, iP);

        CoolPropDbl dTdp_along_sat = calc_first_saturation_deriv(iT, iP);
        CoolPropDbl dvdrhoL = -1 / POW2(SatL->rhomolar());
        CoolPropDbl dvdrhoV = -1 / POW2(SatV->rhomolar());
        CoolPropDbl DELTAv = 1 / SatV->rhomolar() - 1 / SatL->rhomolar();
        CoolPropDbl dDELTAv_dT_constp = dvdrhoV * SatV->first_partial_deriv(iDmolar, iT, iP) - dvdrhoL * SatL->first_partial_deriv(iDmolar, iT, iP);
        CoolPropDbl dDELTAv_dp_constT = dvdrhoV * SatV->first_partial_deriv(iDmolar, iP, iT) - dvdrhoL * SatL->first_partial_deriv(iDmolar, iP, iT);
        CoolPropDbl DELTAh = SatV->hmolar() - SatL->hmolar();
        CoolPropDbl dDELTAh_dT_constp = SatV->first_partial_deriv(iHmolar, iT, iP) - SatL->first_partial_deriv(iHmolar, iT, iP);
        CoolPropDbl dDELTAh_dp_constT = SatV->first_partial_deriv(iHmolar, iP, iT) - SatL->first_partial_deriv(iHmolar, iP, iT);
        CoolPropDbl ddT_dTdp_along_sat_constp = (DELTAh * (_T * dDELTAv_dT_constp + DELTAv) - _T * DELTAv * dDELTAh_dT_constp) / POW2(DELTAh);
        CoolPropDbl ddp_dTdp_along_sat_constT = (DELTAh * (_T * dDELTAv_dp_constT) - _T * DELTAv * dDELTAh_dp_constT) / POW2(DELTAh);

        double ddp_dydpsigma = d2ydp2_constT + dydT_constp * ddp_dTdp_along_sat_constT + d2ydTdp * dTdp_along_sat;
        double ddT_dydpsigma = d2ydTdp + dydT_constp * ddT_dTdp_along_sat_constp + d2ydT2_constp * dTdp_along_sat;
        return ddp_dydpsigma + ddT_dydpsigma * dTdp_along_sat;
    } else {
        throw ValueError(format("Currently, only possible to take second saturation derivative w.r.t. P (both times)"));
    }
}

CoolPropDbl HelmholtzEOSMixtureBackend::calc_second_two_phase_deriv(parameters Of, parameters Wrt1, parameters Constant1, parameters Wrt2,
                                                                    parameters Constant2) {
    if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for calc_second_two_phase_deriv"));

    if (Of == iDmolar
        && ((Wrt1 == iHmolar && Constant1 == iP && Wrt2 == iP && Constant2 == iHmolar)
            || (Wrt2 == iHmolar && Constant2 == iP && Wrt1 == iP && Constant1 == iHmolar))) {
        parameters h_key = iHmolar, rho_key = iDmolar, p_key = iP;
        // taking the derivative of (drho/dv)*(dv/dh|p) with respect to p with h constant
        CoolPropDbl dv_dh_constp = calc_first_two_phase_deriv(rho_key, h_key, p_key) / (-POW2(rhomolar()));
        CoolPropDbl drhomolar_dp__consth = first_two_phase_deriv(rho_key, p_key, h_key);

        // Calculate the derivative of dvdh|p with respect to p at constant h
        CoolPropDbl dhL_dp_sat = SatL->calc_first_saturation_deriv(h_key, p_key, *SatL, *SatV);
        CoolPropDbl dhV_dp_sat = SatV->calc_first_saturation_deriv(h_key, p_key, *SatL, *SatV);
        CoolPropDbl drhoL_dp_sat = SatL->calc_first_saturation_deriv(rho_key, p_key, *SatL, *SatV);
        CoolPropDbl drhoV_dp_sat = SatV->calc_first_saturation_deriv(rho_key, p_key, *SatL, *SatV);
        CoolPropDbl numerator = 1 / SatV->keyed_output(rho_key) - 1 / SatL->keyed_output(rho_key);
        CoolPropDbl denominator = SatV->keyed_output(h_key) - SatL->keyed_output(h_key);
        CoolPropDbl dnumerator = -1 / POW2(SatV->keyed_output(rho_key)) * drhoV_dp_sat + 1 / POW2(SatL->keyed_output(rho_key)) * drhoL_dp_sat;
        CoolPropDbl ddenominator = dhV_dp_sat - dhL_dp_sat;
        CoolPropDbl d_dvdh_dp__consth = (denominator * dnumerator - numerator * ddenominator) / POW2(denominator);
        return -POW2(rhomolar()) * d_dvdh_dp__consth + dv_dh_constp * (-2 * rhomolar()) * drhomolar_dp__consth;
    } else if (Of == iDmass
               && ((Wrt1 == iHmass && Constant1 == iP && Wrt2 == iP && Constant2 == iHmass)
                   || (Wrt2 == iHmass && Constant2 == iP && Wrt1 == iP && Constant1 == iHmass))) {
        parameters h_key = iHmass, rho_key = iDmass, p_key = iP;
        CoolPropDbl rho = keyed_output(rho_key);
        // taking the derivative of (drho/dv)*(dv/dh|p) with respect to p with h constant
        CoolPropDbl dv_dh_constp = calc_first_two_phase_deriv(rho_key, h_key, p_key) / (-POW2(rho));
        CoolPropDbl drho_dp__consth = first_two_phase_deriv(rho_key, p_key, h_key);

        // Calculate the derivative of dvdh|p with respect to p at constant h
        CoolPropDbl dhL_dp_sat = SatL->calc_first_saturation_deriv(h_key, p_key, *SatL, *SatV);
        CoolPropDbl dhV_dp_sat = SatV->calc_first_saturation_deriv(h_key, p_key, *SatL, *SatV);
        CoolPropDbl drhoL_dp_sat = SatL->calc_first_saturation_deriv(rho_key, p_key, *SatL, *SatV);
        CoolPropDbl drhoV_dp_sat = SatV->calc_first_saturation_deriv(rho_key, p_key, *SatL, *SatV);
        CoolPropDbl numerator = 1 / SatV->keyed_output(rho_key) - 1 / SatL->keyed_output(rho_key);
        CoolPropDbl denominator = SatV->keyed_output(h_key) - SatL->keyed_output(h_key);
        CoolPropDbl dnumerator = -1 / POW2(SatV->keyed_output(rho_key)) * drhoV_dp_sat + 1 / POW2(SatL->keyed_output(rho_key)) * drhoL_dp_sat;
        CoolPropDbl ddenominator = dhV_dp_sat - dhL_dp_sat;
        CoolPropDbl d_dvdh_dp__consth = (denominator * dnumerator - numerator * ddenominator) / POW2(denominator);
        return -POW2(rho) * d_dvdh_dp__consth + dv_dh_constp * (-2 * rho) * drho_dp__consth;
    } else {
        throw ValueError();
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_first_two_phase_deriv(parameters Of, parameters Wrt, parameters Constant) {
    if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for calc_first_two_phase_deriv"));
    if (Of == iDmolar && Wrt == iHmolar && Constant == iP) {
        return -POW2(rhomolar()) * (1 / SatV->rhomolar() - 1 / SatL->rhomolar()) / (SatV->hmolar() - SatL->hmolar());
    } else if (Of == iDmass && Wrt == iHmass && Constant == iP) {
        return -POW2(rhomass()) * (1 / SatV->rhomass() - 1 / SatL->rhomass()) / (SatV->hmass() - SatL->hmass());
    } else if (Of == iDmolar && Wrt == iP && Constant == iHmolar) {
        // v = 1/rho; drhodv = -rho^2; dvdrho = -1/rho^2
        CoolPropDbl dvdrhoL = -1 / POW2(SatL->rhomolar());
        CoolPropDbl dvdrhoV = -1 / POW2(SatV->rhomolar());
        CoolPropDbl dvL_dp = dvdrhoL * SatL->calc_first_saturation_deriv(iDmolar, iP, *SatL, *SatV);
        CoolPropDbl dvV_dp = dvdrhoV * SatV->calc_first_saturation_deriv(iDmolar, iP, *SatL, *SatV);
        CoolPropDbl dhL_dp = SatL->calc_first_saturation_deriv(iHmolar, iP, *SatL, *SatV);
        CoolPropDbl dhV_dp = SatV->calc_first_saturation_deriv(iHmolar, iP, *SatL, *SatV);
        CoolPropDbl dxdp_h = (Q() * dhV_dp + (1 - Q()) * dhL_dp) / (SatL->hmolar() - SatV->hmolar());
        CoolPropDbl dvdp_h = dvL_dp + dxdp_h * (1 / SatV->rhomolar() - 1 / SatL->rhomolar()) + Q() * (dvV_dp - dvL_dp);
        return -POW2(rhomolar()) * dvdp_h;
    } else if (Of == iDmass && Wrt == iP && Constant == iHmass) {
        // v = 1/rho; drhodv = -rho^2; dvdrho = -1/rho^2
        CoolPropDbl dvdrhoL = -1 / POW2(SatL->rhomass());
        CoolPropDbl dvdrhoV = -1 / POW2(SatV->rhomass());
        CoolPropDbl dvL_dp = dvdrhoL * SatL->calc_first_saturation_deriv(iDmass, iP, *SatL, *SatV);
        CoolPropDbl dvV_dp = dvdrhoV * SatV->calc_first_saturation_deriv(iDmass, iP, *SatL, *SatV);
        CoolPropDbl dhL_dp = SatL->calc_first_saturation_deriv(iHmass, iP, *SatL, *SatV);
        CoolPropDbl dhV_dp = SatV->calc_first_saturation_deriv(iHmass, iP, *SatL, *SatV);
        CoolPropDbl dxdp_h = (Q() * dhV_dp + (1 - Q()) * dhL_dp) / (SatL->hmass() - SatV->hmass());
        CoolPropDbl dvdp_h = dvL_dp + dxdp_h * (1 / SatV->rhomass() - 1 / SatL->rhomass()) + Q() * (dvV_dp - dvL_dp);
        return -POW2(rhomass()) * dvdp_h;
    }
    // Vapor-quality derivatives in the two-phase region (Thorade & Saadat, 2013).
    // With the lever rule Q = (h - h')/(h'' - h'):
    //   dQ/dh|p = 1/(h'' - h')
    //   dQ/dp|h = -[(1 - Q)*dh'/dp|sat + Q*dh''/dp|sat] / (h'' - h')
    // Molar quality (iQ) pairs with molar enthalpy; mass quality (iQmass) with mass
    // enthalpy; for a pure fluid Q == Qmass numerically.
    //
    // These require h'(p) and h''(p) to be functions of pressure alone, which restricts
    // them to *pure* fluids:
    //   - mixtures have quality-dependent phase compositions (temperature glide), so the
    //     lever rule does not hold;
    //   - pseudo-pure fluids carry the bubble and dew curves at different pressures for
    //     the same temperature, so "at constant p" is not well defined across the dome.
    // (The REFPROP backend rejects *all* two-phase derivatives for mixtures; here only the
    // quality ones are gated, since the pre-existing density branches predate this rule.)
    else if (Of == iQ || Of == iQmass) {
        // Match the (Of, Wrt, Constant) triplet BEFORE testing composition, so that an
        // unsupported triplet keeps reporting ValueError for every fluid; the purity
        // restriction applies only to the four triplets that are actually implemented.
        const bool use_mass = (Of == iQmass);
        const parameters h_key = use_mass ? iHmass : iHmolar;
        const bool wrt_h = (Wrt == h_key && Constant == iP);
        const bool wrt_p = (Wrt == iP && Constant == h_key);
        if (!wrt_h && !wrt_p) {
            throw ValueError("These inputs are not supported to calc_first_two_phase_deriv");
        }
        if (!is_pure()) {
            throw NotImplementedError("Vapor-quality two-phase derivatives are only implemented for pure fluids");
        }
        // h'' - h' is the latent heat: strictly positive inside the dome, collapsing to
        // zero at the critical point where these derivatives diverge.
        CoolPropDbl DELTAh = SatV->keyed_output(h_key) - SatL->keyed_output(h_key);
        if (!ValidNumber(DELTAh) || DELTAh <= 0) {
            throw ValueError("Vapor-quality two-phase derivatives are not defined where h'' <= h' (at the critical point)");
        }
        CoolPropDbl out;
        if (wrt_h) {
            out = 1 / DELTAh;
        } else {
            CoolPropDbl dhL_dp = SatL->calc_first_saturation_deriv(h_key, iP, *SatL, *SatV);
            CoolPropDbl dhV_dp = SatV->calc_first_saturation_deriv(h_key, iP, *SatL, *SatV);
            CoolPropDbl q = use_mass ? Qmass() : Q();
            out = -((1 - q) * dhL_dp + q * dhV_dp) / DELTAh;
        }
        // Guarding the denominator alone is not enough to keep the promise of a diagnosable
        // error instead of a silent inf/NaN: a subnormal DELTAh still overflows the
        // division, and the saturation derivatives carry their own singular denominators
        // near the critical point.  Validate what actually goes back to the caller.
        if (!ValidNumber(out)) {
            throw ValueError("Vapor-quality two-phase derivative is not a finite number (too close to the critical point?)");
        }
        return out;
    } else {
        throw ValueError("These inputs are not supported to calc_first_two_phase_deriv");
    }
}
CoolPropDbl HelmholtzEOSMixtureBackend::calc_first_two_phase_deriv_splined(parameters Of, parameters Wrt, parameters Constant, CoolPropDbl x_end) {
    // Note: If you need all three values (drho_dh__p, drho_dp__h and rho_spline),
    // you should calculate drho_dp__h first to avoid duplicate calculations.

    bool drho_dh__p = false;
    bool drho_dp__h = false;
    bool rho_spline = false;

    if (Of == iDmolar && Wrt == iHmolar && Constant == iP) {
        drho_dh__p = true;
        if (_drho_spline_dh__constp) return _drho_spline_dh__constp;
    } else if (Of == iDmass && Wrt == iHmass && Constant == iP) {
        return first_two_phase_deriv_splined(iDmolar, iHmolar, iP, x_end) * POW2(molar_mass());
    } else if (Of == iDmolar && Wrt == iP && Constant == iHmolar) {
        drho_dp__h = true;
        if (_drho_spline_dp__consth) return _drho_spline_dp__consth;
    } else if (Of == iDmass && Wrt == iP && Constant == iHmass) {
        return first_two_phase_deriv_splined(iDmolar, iP, iHmolar, x_end) * molar_mass();
    }
    // Add the special case for the splined density
    else if (Of == iDmolar && Wrt == iDmolar && Constant == iDmolar) {
        rho_spline = true;
        if (_rho_spline) return _rho_spline;
    } else if (Of == iDmass && Wrt == iDmass && Constant == iDmass) {
        return first_two_phase_deriv_splined(iDmolar, iDmolar, iDmolar, x_end) * molar_mass();
    } else {
        throw ValueError("These inputs are not supported to calc_first_two_phase_deriv");
    }

    if (!this->SatL || !this->SatV) throw ValueError(format("The saturation properties are needed for calc_first_two_phase_deriv_splined"));
    if (_Q > x_end) {
        throw ValueError(format("Q [%g] is greater than x_end [%Lg]", _Q, x_end).c_str());
    }
    if (_phase != iphase_twophase) {
        throw ValueError(format("state is not two-phase"));
    }

    shared_ptr<HelmholtzEOSMixtureBackend> Liq = std::make_shared<HelmholtzEOSMixtureBackend>(this->get_components());
    shared_ptr<HelmholtzEOSMixtureBackend> End = std::make_shared<HelmholtzEOSMixtureBackend>(this->get_components());

    Liq->specify_phase(iphase_liquid);
    Liq->_Q = -1;
    Liq->update_DmolarT_direct(SatL->rhomolar(), SatL->T());
    End->update(QT_INPUTS, x_end, SatL->T());

    CoolPropDbl Delta = Q() * (SatV->keyed_output(iHmolar) - SatL->keyed_output(iHmolar));
    CoolPropDbl Delta_end = End->keyed_output(iHmolar) - SatL->keyed_output(iHmolar);

    // At the end of the zone to which spline is applied
    CoolPropDbl drho_dh_end = End->calc_first_two_phase_deriv(iDmolar, iHmolar, iP);
    CoolPropDbl rho_end = End->keyed_output(iDmolar);

    // Faking single-phase
    CoolPropDbl rho_liq = Liq->keyed_output(iDmolar);
    CoolPropDbl drho_dh_liq__constp = Liq->first_partial_deriv(iDmolar, iHmolar, iP);

    // Spline coordinates a, b, c, d
    CoolPropDbl Abracket = (2 * rho_liq - 2 * rho_end + Delta_end * (drho_dh_liq__constp + drho_dh_end));
    CoolPropDbl a = 1 / POW3(Delta_end) * Abracket;
    CoolPropDbl b = 3 / POW2(Delta_end) * (-rho_liq + rho_end) - 1 / Delta_end * (drho_dh_end + 2 * drho_dh_liq__constp);
    CoolPropDbl c = drho_dh_liq__constp;
    CoolPropDbl d = rho_liq;

    // Either the spline value or drho/dh|p can be directly evaluated now
    _rho_spline = a * POW3(Delta) + b * POW2(Delta) + c * Delta + d;
    _drho_spline_dh__constp = 3 * a * POW2(Delta) + 2 * b * Delta + c;
    if (rho_spline) return _rho_spline;
    if (drho_dh__p) return _drho_spline_dh__constp;

    // It's drho/dp|h
    // ... calculate some more things

    // Derivatives *along* the saturation curve using the special internal method
    CoolPropDbl dhL_dp_sat = SatL->calc_first_saturation_deriv(iHmolar, iP, *SatL, *SatV);
    CoolPropDbl dhV_dp_sat = SatV->calc_first_saturation_deriv(iHmolar, iP, *SatL, *SatV);
    CoolPropDbl drhoL_dp_sat = SatL->calc_first_saturation_deriv(iDmolar, iP, *SatL, *SatV);
    CoolPropDbl drhoV_dp_sat = SatV->calc_first_saturation_deriv(iDmolar, iP, *SatL, *SatV);
    CoolPropDbl rhoV = SatV->keyed_output(iDmolar);
    CoolPropDbl rhoL = SatL->keyed_output(iDmolar);
    CoolPropDbl drho_dp_end = POW2(End->keyed_output(iDmolar)) * (x_end / POW2(rhoV) * drhoV_dp_sat + (1 - x_end) / POW2(rhoL) * drhoL_dp_sat);

    // Faking single-phase
    //CoolPropDbl drho_dp__consth_liq = Liq->first_partial_deriv(iDmolar, iP, iHmolar);
    CoolPropDbl d2rhodhdp_liq = Liq->second_partial_deriv(iDmolar, iHmolar, iP, iP, iHmolar);  // ?

    // Derivatives at the end point
    // CoolPropDbl drho_dp__consth_end = End->calc_first_two_phase_deriv(iDmolar, iP, iHmolar);
    CoolPropDbl d2rhodhdp_end = End->calc_second_two_phase_deriv(iDmolar, iHmolar, iP, iP, iHmolar);

    // Reminder:
    // Delta = Q()*(hV-hL) = h-hL
    // Delta_end = x_end*(hV-hL);
    CoolPropDbl d_Delta_dp__consth = -dhL_dp_sat;
    CoolPropDbl d_Delta_end_dp__consth = x_end * (dhV_dp_sat - dhL_dp_sat);

    // First pressure derivative at constant h of the coefficients a,b,c,d
    // CoolPropDbl Abracket = (2*rho_liq - 2*rho_end + Delta_end * (drho_dh_liq__constp + drho_dh_end));
    CoolPropDbl d_Abracket_dp_consth = (2 * drhoL_dp_sat - 2 * drho_dp_end + Delta_end * (d2rhodhdp_liq + d2rhodhdp_end)
                                        + d_Delta_end_dp__consth * (drho_dh_liq__constp + drho_dh_end));
    CoolPropDbl da_dp = 1 / POW3(Delta_end) * d_Abracket_dp_consth + Abracket * (-3 / POW4(Delta_end) * d_Delta_end_dp__consth);
    CoolPropDbl db_dp = -6 / POW3(Delta_end) * d_Delta_end_dp__consth * (rho_end - rho_liq) + 3 / POW2(Delta_end) * (drho_dp_end - drhoL_dp_sat)
                        + (1 / POW2(Delta_end) * d_Delta_end_dp__consth) * (drho_dh_end + 2 * drho_dh_liq__constp)
                        - (1 / Delta_end) * (d2rhodhdp_end + 2 * d2rhodhdp_liq);
    CoolPropDbl dc_dp = d2rhodhdp_liq;
    CoolPropDbl dd_dp = drhoL_dp_sat;

    _drho_spline_dp__consth =
      (3 * a * POW2(Delta) + 2 * b * Delta + c) * d_Delta_dp__consth + POW3(Delta) * da_dp + POW2(Delta) * db_dp + Delta * dc_dp + dd_dp;
    if (drho_dp__h) return _drho_spline_dp__consth;

    throw ValueError("Something went wrong in HelmholtzEOSMixtureBackend::calc_first_two_phase_deriv_splined");
    return _HUGE;
}

CoolProp::CriticalState HelmholtzEOSMixtureBackend::calc_critical_point(double rho0, double T0) {
    class Resid : public FuncWrapperND
    {
       public:
        HelmholtzEOSMixtureBackend& HEOS;
        double L1, M1;
        Eigen::MatrixXd Lstar, Mstar;
        Resid(HelmholtzEOSMixtureBackend& HEOS) : HEOS(HEOS), L1(_HUGE), M1(_HUGE) {};
        std::vector<double> call(const std::vector<double>& tau_delta) override {
            double rhomolar = tau_delta[1] * HEOS.rhomolar_reducing();
            double T = HEOS.T_reducing() / tau_delta[0];
            HEOS.update(DmolarT_INPUTS, rhomolar, T);
            Lstar = MixtureDerivatives::Lstar(HEOS, XN_INDEPENDENT);
            Mstar = MixtureDerivatives::Mstar(HEOS, XN_INDEPENDENT, Lstar);
            std::vector<double> o(2);
            o[0] = Lstar.determinant();
            o[1] = Mstar.determinant();
            return o;
        };
        std::vector<std::vector<double>> Jacobian(const std::vector<double>& x) override {
            std::size_t N = x.size();
            std::vector<std::vector<double>> J(N, std::vector<double>(N, 0));
            Eigen::MatrixXd adjL = adjugate(Lstar), adjM = adjugate(Mstar), dLdTau = MixtureDerivatives::dLstar_dX(HEOS, XN_INDEPENDENT, iTau),
                            dLdDelta = MixtureDerivatives::dLstar_dX(HEOS, XN_INDEPENDENT, iDelta),
                            dMdTau = MixtureDerivatives::dMstar_dX(HEOS, XN_INDEPENDENT, iTau, Lstar, dLdTau),
                            dMdDelta = MixtureDerivatives::dMstar_dX(HEOS, XN_INDEPENDENT, iDelta, Lstar, dLdDelta);

            J[0][0] = (adjL * dLdTau).trace();
            J[0][1] = (adjL * dLdDelta).trace();
            J[1][0] = (adjM * dMdTau).trace();
            J[1][1] = (adjM * dMdDelta).trace();
            return J;
        }
        /// Not used, for testing purposes
        std::vector<std::vector<double>> numerical_Jacobian(const std::vector<double>& x) {
            std::size_t N = x.size();
            std::vector<double> rplus, rminus, xp;
            std::vector<std::vector<double>> J(N, std::vector<double>(N, 0));

            double epsilon = 0.0001;

            // Build the Jacobian by column
            for (std::size_t i = 0; i < N; ++i) {
                xp = x;
                xp[i] += epsilon;
                rplus = call(xp);
                xp[i] -= 2 * epsilon;
                rminus = call(xp);

                for (std::size_t j = 0; j < N; ++j) {
                    J[j][i] = (rplus[j] - rminus[j]) / (2 * epsilon);
                }
            }
            std::cout << J[0][0] << " " << J[0][1] << '\n';
            std::cout << J[1][0] << " " << J[1][1] << '\n';
            return J;
        };
    };
    Resid resid(*this);
    std::vector<double> x, tau_delta(2);
    tau_delta[0] = T_reducing() / T0;
    tau_delta[1] = rho0 / rhomolar_reducing();
    x = NDNewtonRaphson_Jacobian(&resid, tau_delta, 1e-10, 100);
    _critical.T = T_reducing() / x[0];
    _critical.rhomolar = x[1] * rhomolar_reducing();
    _critical.p = calc_pressure_nocache(_critical.T, _critical.rhomolar);

    CriticalState critical;
    critical.T = _critical.T;
    critical.p = _critical.p;
    critical.rhomolar = _critical.rhomolar;
    if (_critical.p < 0) {
        critical.stable = false;
    } else {
        if (get_config_bool(ASSUME_CRITICAL_POINT_STABLE)) {
            critical.stable = true;
        } else {
            // Otherwise we try to check stability with TPD-based analysis
            StabilityRoutines::StabilityEvaluationClass stability_tester(*this);
            critical.stable = stability_tester.is_stable();
        }
    }
    return critical;
}

/**
 * \brief This class is the objective function for the one-dimensional solver used to find the first intersection with the L1*=0 contour
 */
class OneDimObjective : public FuncWrapper1DWithTwoDerivs
{
   public:
    CoolProp::HelmholtzEOSMixtureBackend& HEOS;
    const double delta;
    double _call, _deriv, _second_deriv;
    OneDimObjective(HelmholtzEOSMixtureBackend& HEOS, double delta0)
      : HEOS(HEOS), delta(delta0), _call(_HUGE), _deriv(_HUGE), _second_deriv(_HUGE) {};
    double call(double tau) override {
        double rhomolar = HEOS.rhomolar_reducing() * delta, T = HEOS.T_reducing() / tau;
        HEOS.update_DmolarT_direct(rhomolar, T);
        _call = MixtureDerivatives::Lstar(HEOS, XN_INDEPENDENT).determinant();
        return _call;
    }
    double deriv(double tau) override {
        Eigen::MatrixXd adjL = adjugate(MixtureDerivatives::Lstar(HEOS, XN_INDEPENDENT)),
                        dLdTau = MixtureDerivatives::dLstar_dX(HEOS, XN_INDEPENDENT, iTau);
        _deriv = (adjL * dLdTau).trace();
        return _deriv;
    };
    double second_deriv(double tau) override {
        Eigen::MatrixXd Lstar = MixtureDerivatives::Lstar(HEOS, XN_INDEPENDENT),
                        dLstardTau = MixtureDerivatives::dLstar_dX(HEOS, XN_INDEPENDENT, iTau),
                        d2LstardTau2 = MixtureDerivatives::d2Lstar_dX2(HEOS, XN_INDEPENDENT, iTau, iTau), adjL = adjugate(Lstar),
                        dadjLstardTau = adjugate_derivative(Lstar, dLstardTau);
        _second_deriv = (dLstardTau * dadjLstardTau + adjL * d2LstardTau2).trace();
        return _second_deriv;
    };
};

/** This class is used to trace the spinodal of the mixture, and is also used to calculate critical points
 */
class L0CurveTracer : public FuncWrapper1DWithDeriv
{
   public:
    CoolProp::HelmholtzEOSMixtureBackend& HEOS;
    double delta, tau,
      M1_last,         ///< The last value that the Mstar determinant had
      theta_last,      ///< The last value that the angle had
      R_tau,           ///< The radius for tau currently being used
      R_delta,         ///< The radius for delta currently being used
      R_tau_tracer,    ///< The radius for tau that should be used in the L1*=0 tracer (user-modifiable after instantiation)
      R_delta_tracer;  ///< The radius for delta that should be used in the L1*=0 tracer (user-modifiable after instantiation)
    std::vector<CoolProp::CriticalState> critical_points;
    int N_critical_points;
    Eigen::MatrixXd Lstar, adjLstar, dLstardTau, d2LstardTau2, dLstardDelta;
    SpinodalData spinodal_values;
    bool
      find_critical_points;  ///< If true, actually calculate the critical points, otherwise, skip evaluation of critical points but still trace the spinodal
    L0CurveTracer(HelmholtzEOSMixtureBackend& HEOS, double tau0, double delta0)
      : HEOS(HEOS),
        delta(delta0),
        tau(tau0),
        M1_last(_HUGE),
        theta_last(_HUGE),
        R_delta_tracer(0.1),
        R_tau_tracer(0.1),
        N_critical_points(0),
        find_critical_points(true) {

        R_delta = R_delta_tracer;

        R_tau = R_tau_tracer;
    };
    /***
     \brief Update values for tau, delta
     @param theta The angle
     @param tau The old value of tau
     @param delta The old value of delta
     @param tau_new The new value of tau
     @param delta_new The new value of delta
     */
    void get_tau_delta(const double theta, const double tau, const double delta, double& tau_new, double& delta_new) {
        tau_new = tau + R_tau * cos(theta);
        delta_new = delta + R_delta * sin(theta);
    };
    /***
     \brief Calculate the value of L1
     @param theta The angle
     */
    double call(double theta) override {
        double tau_new = NAN, delta_new = NAN;
        this->get_tau_delta(theta, tau, delta, tau_new, delta_new);
        double rhomolar = HEOS.rhomolar_reducing() * delta_new, T = HEOS.T_reducing() / tau_new;
        HEOS.update_DmolarT_direct(rhomolar, T);
        Lstar = MixtureDerivatives::Lstar(HEOS, XN_INDEPENDENT);
        adjLstar = adjugate(Lstar);
        dLstardTau = MixtureDerivatives::dLstar_dX(HEOS, XN_INDEPENDENT, iTau);
        dLstardDelta = MixtureDerivatives::dLstar_dX(HEOS, XN_INDEPENDENT, iDelta);
        double L1 = Lstar.determinant();
        return L1;
    };
    /***
     \brief Calculate the first partial derivative of L1 with respect to the angle
     @param theta The angle
     */
    double deriv(double theta) override {
        double dL1_dtau = (adjLstar * dLstardTau).trace(), dL1_ddelta = (adjLstar * dLstardDelta).trace();
        return -R_tau * sin(theta) * dL1_dtau + R_delta * cos(theta) * dL1_ddelta;
    };

    void trace() {
        bool debug = (get_debug_level() > 0) | false;
        double theta = NAN;
        for (int i = 0; i < 300; ++i) {
            if (i == 0) {
                // In the first iteration, search all angles in the positive delta direction using a
                // bounded solver with a very small radius in order to not hit other L1*=0 contours
                // that are in the vicinity
                R_tau = 0.001;
                R_delta = 0.001;
                theta = Brent(this, 0, M_PI, DBL_EPSILON, 1e-10, 100);
            } else {
                // In subsequent iterations, you already have an excellent guess for the direction to
                // be searching in, use Newton's method to refine the solution since we also
                // have an analytic solution for the derivative
                R_tau = R_tau_tracer;
                R_delta = R_delta_tracer;
                try {
                    theta = Newton(this, theta_last, 1e-10, 100);
                } catch (...) {
                    if (N_critical_points > 0 && delta > 1.5 * critical_points[0].rhomolar / HEOS.rhomolar_reducing()) {
                        // Stopping the search - probably we have a kink in the L1*=0 contour
                        // caused by poor low-temperature behavior
                        continue;
                    }
                }

                // If the solver takes a U-turn, going in the opposite direction of travel
                // this is not a good thing, and force a Brent's method solver call to make sure we keep
                // tracing in the same direction
                if (std::abs(angle_difference(theta, theta_last)) > M_PI / 2.0) {
                    // We have found at least one critical point and we are now well above the density
                    // associated with the first critical point
                    if (N_critical_points > 0 && delta > 1.2 * critical_points[0].rhomolar / HEOS.rhomolar_reducing()) {
                        // Stopping the search - probably we have a kink in the L1*=0 contour
                        // caused by poor low-temperature behavior
                        continue;
                    } else {
                        try {
                            theta = Brent(this, theta_last - M_PI / 3.5, theta_last + M_PI / 3.5, DBL_EPSILON, 1e-10, 100);
                        } catch (const std::exception& e) {
                            // No sign change of L1* in the window.  Once a critical point is found,
                            // stop tracing and keep it rather than throw it away (COO-156: R452C).
                            if (N_critical_points == 0) {
                                throw;
                            }
                            if (debug) {
                                std::cout << "L1* tracer: U-turn re-bracket failed after " << N_critical_points
                                          << " critical point(s); stopping: " << e.what() << '\n';
                            }
                            break;
                        }
                    }
                }
            }

            // Calculate the second criticality condition
            double M1 = MixtureDerivatives::Mstar(HEOS, XN_INDEPENDENT, Lstar).determinant();
            double p_MPa = HEOS.p() / 1e6;

            // Calculate the new tau and delta at the new point
            double tau_new = NAN, delta_new = NAN;
            this->get_tau_delta(theta, tau, delta, tau_new, delta_new);

            // Stop if bounds are exceeded
            if (p_MPa > 500 || HEOS.get_critical_is_terminated(delta_new, tau_new)) {
                break;
            }

            // If the sign of M1 and the previous value of M1 have different signs, it means that
            // you have bracketed a critical point, run the full critical point solver to
            // find the critical point and store it
            // Only enabled if find_critical_points is true (the default)
            if (i > 0 && M1 * M1_last < 0 && find_critical_points) {
                double rhomolar = HEOS.rhomolar_reducing() * (delta + delta_new) / 2.0, T = HEOS.T_reducing() / ((tau + tau_new) / 2.0);
                CoolProp::CriticalState crit;
                try {
                    crit = HEOS.calc_critical_point(rhomolar, T);
                } catch (const std::exception& e) {
                    // Same rule as the U-turn above (R503 fails here far along the contour).  The
                    // trace then ends silently: a stable point beyond this crossing is not found.
                    if (N_critical_points == 0) {
                        throw;
                    }
                    if (debug) {
                        std::cout << "L1* tracer: critical point solve failed at a later crossing; stopping: " << e.what() << '\n';
                    }
                    break;
                }
                // A failed Newton step leaves theta unchanged, so the trace can cross M1* = 0 twice
                // next to one critical point (R452C); record it once.
                const bool already_found = std::any_of(critical_points.begin(), critical_points.end(), [&crit](const CoolProp::CriticalState& c) {
                    return std::abs(c.T - crit.T) <= 1e-8 * crit.T && std::abs(c.rhomolar - crit.rhomolar) <= 1e-8 * crit.rhomolar;
                });
                if (!already_found) {
                    critical_points.push_back(crit);
                    N_critical_points++;
                }
                if (debug) {
                    std::cout << HEOS.get_mole_fractions().at(0) << " " << crit.rhomolar << " " << crit.T << " " << p_MPa
                              << (already_found ? " (again)" : "") << '\n';
                }
            }

            // Update the storage values
            this->tau = tau_new;
            this->delta = delta_new;
            this->M1_last = M1;
            this->theta_last = theta;

            this->spinodal_values.tau.push_back(tau_new);
            this->spinodal_values.delta.push_back(delta_new);
            this->spinodal_values.M1.push_back(M1);
        }
    };
};

void HelmholtzEOSMixtureBackend::calc_criticality_contour_values(double& L1star, double& M1star) {
    Eigen::MatrixXd Lstar = MixtureDerivatives::Lstar(*this, XN_INDEPENDENT);
    Eigen::MatrixXd Mstar = MixtureDerivatives::Mstar(*this, XN_INDEPENDENT, Lstar);
    L1star = Lstar.determinant();
    M1star = Mstar.determinant();
};

void HelmholtzEOSMixtureBackend::get_critical_point_search_radii(double& R_delta, double& R_tau) {
    R_delta = 0.025;
    R_tau = 0.1;
}
std::vector<CoolProp::CriticalState> HelmholtzEOSMixtureBackend::_calc_all_critical_points(bool find_critical_points) {
    // Populate the temporary class used to calculate the critical point(s)
    add_critical_state();
    critical_state->set_mole_fractions(this->get_mole_fractions_ref());

    // Specify state to be something homogeneous to shortcut phase evaluation
    critical_state->specify_phase(iphase_gas);

    double delta0 = _HUGE, tau0 = _HUGE;
    critical_state->get_critical_point_starting_values(delta0, tau0);

    OneDimObjective resid_L0(*critical_state, delta0);

    // If the derivative of L1star with respect to tau is positive,
    // tau needs to be increased such that we sit on the other
    // side of the d(L1star)/dtau = 0 contour
    resid_L0.call(tau0);
    int bump_count = 0;
    while (resid_L0.deriv(tau0) > 0 && bump_count < 3) {
        tau0 *= 1.1;
        bump_count++;
    }
    double tau_L0 = Halley(resid_L0, tau0, 1e-10, 100);
    //double T0 = T_reducing()/tau_L0;
    //double rho0 = delta0*rhomolar_reducing();

    L0CurveTracer tracer(*critical_state, tau_L0, delta0);
    tracer.find_critical_points = find_critical_points;

    double R_delta = 0, R_tau = 0;
    critical_state->get_critical_point_search_radii(R_delta, R_tau);
    tracer.R_delta_tracer = R_delta;
    tracer.R_tau_tracer = R_tau;
    tracer.trace();

    this->spinodal_values = tracer.spinodal_values;

    return tracer.critical_points;
}

double HelmholtzEOSMixtureBackend::calc_tangent_plane_distance(const double T, const double p, const std::vector<double>& w,
                                                               const double rhomolar_guess) {

    const std::vector<CoolPropDbl>& z = this->get_mole_fractions_ref();
    if (w.size() != z.size()) {
        throw ValueError(format("Trial composition vector size [%d] is not the same as bulk composition [%d]", w.size(), z.size()));
    }
    add_TPD_state();
    TPD_state->set_mole_fractions(w);

    CoolPropDbl rho = TPD_state->solver_rho_Tp_global(T, p, 0.9 / TPD_state->SRK_covolume());
    TPD_state->update_DmolarT_direct(rho, T);

    double summer = 0;
    for (std::size_t i = 0; i < w.size(); ++i) {
        summer +=
          w[i] * (log(MixtureDerivatives::fugacity_i(*TPD_state, i, XN_DEPENDENT)) - log(MixtureDerivatives::fugacity_i(*this, i, XN_DEPENDENT)));
    }
    return summer;
}

void HelmholtzEOSMixtureBackend::calc_build_spinodal() {
    // Ok, we are faking a little bit here, hijacking the code for critical points, but skipping evaluation of critical points
    bool find_critical_points = false;
    _calc_all_critical_points(find_critical_points);
}

void HelmholtzEOSMixtureBackend::set_reference_stateS(const std::string& reference_state) {
    for (auto& component : components) {
        CoolProp::HelmholtzEOSMixtureBackend HEOS(std::vector<CoolPropFluid>(1, component));
        if (!reference_state.compare("IIR")) {
            if (HEOS.Ttriple() > 273.15) {
                throw ValueError(format("Cannot use IIR reference state; Ttriple [%Lg] is greater than 273.15 K", HEOS.Ttriple()));
            }
            HEOS.update(QT_INPUTS, 0, 273.15);

            // Get current values for the enthalpy and entropy
            double deltah = HEOS.hmass() - 200000;  // offset from 200000 J/kg enthalpy
            double deltas = HEOS.smass() - 1000;    // offset from 1000 J/kg/K entropy
            double delta_a1 = deltas / (HEOS.gas_constant() / HEOS.molar_mass());
            double delta_a2 = -deltah / (HEOS.gas_constant() / HEOS.molar_mass() * HEOS.get_reducing_state().T);
            // Change the value in the library for the given fluid
            set_fluid_enthalpy_entropy_offset(component, delta_a1, delta_a2, "IIR");
            if (get_debug_level() > 0) {
                std::cout << format("set offsets to %0.15g and %0.15g\n", delta_a1, delta_a2);
            }
        } else if (!reference_state.compare("ASHRAE")) {
            if (HEOS.Ttriple() > 233.15) {
                throw ValueError(format("Cannot use ASHRAE reference state; Ttriple [%Lg] is greater than than 233.15 K", HEOS.Ttriple()));
            }
            HEOS.update(QT_INPUTS, 0, 233.15);

            // Get current values for the enthalpy and entropy
            double deltah = HEOS.hmass() - 0;  // offset from 0 J/kg enthalpy
            double deltas = HEOS.smass() - 0;  // offset from 0 J/kg/K entropy
            double delta_a1 = deltas / (HEOS.gas_constant() / HEOS.molar_mass());
            double delta_a2 = -deltah / (HEOS.gas_constant() / HEOS.molar_mass() * HEOS.get_reducing_state().T);
            // Change the value in the library for the given fluid
            set_fluid_enthalpy_entropy_offset(component, delta_a1, delta_a2, "ASHRAE");
            if (get_debug_level() > 0) {
                std::cout << format("set offsets to %0.15g and %0.15g\n", delta_a1, delta_a2);
            }
        } else if (!reference_state.compare("NBP")) {
            if (HEOS.p_triple() > 101325) {
                throw ValueError(format("Cannot use NBP reference state; p_triple [%Lg Pa] is greater than than 101325 Pa", HEOS.p_triple()));
            }
            // Saturated liquid boiling point at 1 atmosphere
            HEOS.update(PQ_INPUTS, 101325, 0);

            double deltah = HEOS.hmass() - 0;  // offset from 0 kJ/kg enthalpy
            double deltas = HEOS.smass() - 0;  // offset from 0 kJ/kg/K entropy
            double delta_a1 = deltas / (HEOS.gas_constant() / HEOS.molar_mass());
            double delta_a2 = -deltah / (HEOS.gas_constant() / HEOS.molar_mass() * HEOS.get_reducing_state().T);
            // Change the value in the library for the given fluid
            set_fluid_enthalpy_entropy_offset(component, delta_a1, delta_a2, "NBP");
            if (get_debug_level() > 0) {
                std::cout << format("set offsets to %0.15g and %0.15g\n", delta_a1, delta_a2);
            }
        } else if (!reference_state.compare("DEF")) {
            set_fluid_enthalpy_entropy_offset(component, 0, 0, "DEF");
        } else if (!reference_state.compare("RESET")) {
            set_fluid_enthalpy_entropy_offset(component, 0, 0, "RESET");
        } else {
            throw ValueError(format("reference state string is invalid: [%s]", reference_state.c_str()));
        }
    }
}

/// Set the reference state based on a thermodynamic state point specified by temperature and molar density
/// @param T Temperature at reference state [K]
/// @param rhomolar Molar density at reference state [mol/m^3]
/// @param hmolar0 Molar enthalpy at reference state [J/mol]
/// @param smolar0 Molar entropy at reference state [J/mol/K]
void HelmholtzEOSMixtureBackend::set_reference_stateD(double T, double rhomolar, double hmolar0, double smolar0) {
    for (auto& component : components) {
        CoolProp::HelmholtzEOSMixtureBackend HEOS(std::vector<CoolPropFluid>(1, component));

        // Skip the cache and phase calculation because we are given a temperature and density directly;
        // just evaluate the EOS
        double hmolar = calc_hmolar_nocache(T, rhomolar);
        double smolar = calc_smolar_nocache(T, rhomolar);

        // Get current values for the enthalpy and entropy
        double deltah = hmolar - hmolar0;  // offset from specified enthalpy in J/mol
        double deltas = smolar - smolar0;  // offset from specified entropy in J/mol/K
        double delta_a1 = deltas / (HEOS.gas_constant());
        double delta_a2 = -deltah / (HEOS.gas_constant() * HEOS.get_reducing_state().T);
        set_fluid_enthalpy_entropy_offset(component, delta_a1, delta_a2, "custom");
    }
}

void HelmholtzEOSMixtureBackend::set_fluid_enthalpy_entropy_offset(CoolPropFluid& component, double delta_a1, double delta_a2,
                                                                   const std::string& ref) {
    component.EOS().alpha0.EnthalpyEntropyOffset.set(delta_a1, delta_a2, ref);

    // Note: cached caloric superancillaries are not invalidated here. They
    // are reference-state-agnostic via the shift trick — the offset's effect
    // on h(T) and s(T) along the saturation curve is exactly a constant
    // (Δh = R·T_red·Δa2, Δs = −R·Δa1), and the (a1, a2) stamp recorded at
    // first build lets resolve_T_via_superancillary translate the user's
    // target into the cache's frame at query time. See #2773.

    shared_ptr<CoolProp::HelmholtzEOSBackend> HEOS = std::make_shared<CoolProp::HelmholtzEOSBackend>(component);
    HEOS->specify_phase(iphase_gas);  // Something homogeneous;
                                      // Calculate the new enthalpy and entropy values
    HEOS->update(DmolarT_INPUTS, component.EOS().hs_anchor.rhomolar, component.EOS().hs_anchor.T);
    component.EOS().hs_anchor.hmolar = HEOS->hmolar();
    component.EOS().hs_anchor.smolar = HEOS->smolar();

    double f = (HEOS->name() == "Water" || HEOS->name() == "CarbonDioxide") ? 1.00001 : 1.0;

    // Calculate the new enthalpy and entropy values at the reducing state
    HEOS->update(DmolarT_INPUTS, component.EOS().reduce.rhomolar * f, component.EOS().reduce.T * f);
    component.EOS().reduce.hmolar = HEOS->hmolar();
    component.EOS().reduce.smolar = HEOS->smolar();

    // Calculate the new enthalpy and entropy values at the critical state
    HEOS->update(DmolarT_INPUTS, component.crit.rhomolar * f, component.crit.T * f);
    component.crit.hmolar = HEOS->hmolar();
    component.crit.smolar = HEOS->smolar();

    // Calculate the new enthalpy and entropy values
    HEOS->update(DmolarT_INPUTS, component.triple_liquid.rhomolar, component.triple_liquid.T);
    component.triple_liquid.hmolar = HEOS->hmolar();
    component.triple_liquid.smolar = HEOS->smolar();

    // Calculate the new enthalpy and entropy values
    HEOS->update(DmolarT_INPUTS, component.triple_vapor.rhomolar, component.triple_vapor.T);
    component.triple_vapor.hmolar = HEOS->hmolar();
    component.triple_vapor.smolar = HEOS->smolar();

    if (!HEOS->is_pure()) {
        // Calculate the new enthalpy and entropy values
        HEOS->update(DmolarT_INPUTS, component.EOS().max_sat_T.rhomolar, component.EOS().max_sat_T.T);
        component.EOS().max_sat_T.hmolar = HEOS->hmolar();
        component.EOS().max_sat_T.smolar = HEOS->smolar();
        // Calculate the new enthalpy and entropy values
        HEOS->update(DmolarT_INPUTS, component.EOS().max_sat_p.rhomolar, component.EOS().max_sat_p.T);
        component.EOS().max_sat_p.hmolar = HEOS->hmolar();
        component.EOS().max_sat_p.smolar = HEOS->smolar();
    }
}

} /* namespace CoolProp */
