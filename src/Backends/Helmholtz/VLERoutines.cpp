
#include "HelmholtzEOSMixtureBackend.h"
#include "VLERoutines.h"
#include <algorithm>
#include <array>
#include <numeric>

#include <cmath>
#include "CoolProp/numerics/MatrixMath.h"
#include "MixtureDerivatives.h"
#include "CoolProp/Configuration.h"
#include "FlashRoutines.h"
#include <Eigen/Dense>

namespace CoolProp {

/// Refuse a wrong root from the pure-fluid saturation solvers below for a replaced residual
/// model (COO-249); each of them ends with this check.  They start from the original fluid's ancillaries, and near the critical point
/// can stop short of equilibrium, or converge onto almost equal densities, where the
/// conditions hold trivially.  An analytic EOS has (rhoL - rhoV)/rhoc = B*sqrt(1 - T/Tc) near
/// Tc with B of 4 or more (exactly 4 for van der Waals), and a gap of about 3 at low T, so
/// anything below 3*sqrt(1 - T/Tc) is not coexistence, and neither is a state above Tc.
static void check_replaced_model_coexistence(HelmholtzEOSMixtureBackend& HEOS) {
    const EquationOfState& EOS = HEOS.get_components().at(0).EOS();
    if (!EOS.residual_replaced()) {
        return;
    }
    HelmholtzEOSMixtureBackend &SatL = *HEOS.SatL, &SatV = *HEOS.SatV;
    const CoolPropDbl T = SatL.T(), rhoL = SatL.rhomolar(), rhoV = SatV.rhomolar(), RT = SatL.gas_constant() * T;
    const CoolPropDbl pL = SatL.calc_pressure_nocache(T, rhoL), pV = SatV.calc_pressure_nocache(T, rhoV);
    const CoolPropDbl gL = SatL.calc_gibbsmolar_nocache(T, rhoL), gV = SatV.calc_gibbsmolar_nocache(T, rhoV);
    // The liquid pressure is a small difference of terms of order rhoL*R*T; allow for its round-off
    const bool equilibrium = std::abs(pL - pV) <= 1e-6 * pV + 1e-10 * rhoL * RT && std::abs(gL - gV) <= 1e-6 * RT;
    // Both conditions are written so that NaN, including from T > Tc, is refused
    if (!equilibrium || !((rhoL - rhoV) / HEOS.get_components().at(0).crit.rhomolar > 3 * sqrt(1 - T / EOS.reduce.T))) {
        throw SolutionError(format("The saturation solver found no liquid-vapor coexistence for the replaced EOS: T = %0.10Lg K, rhoL = %0.10Lg "
                                   "mol/m3, rhoV = %0.10Lg mol/m3, pL = %0.10Lg Pa, pV = %0.10Lg Pa",
                                   T, rhoL, rhoV, pL, pV));
    }
}

void SaturationSolvers::saturation_critical(HelmholtzEOSMixtureBackend& HEOS, parameters ykey, CoolPropDbl y) {

    class inner_resid : public FuncWrapper1D
    {
       public:
        HelmholtzEOSMixtureBackend* HEOS;
        CoolPropDbl T, desired_p;

        inner_resid(HelmholtzEOSMixtureBackend* HEOS, CoolPropDbl T, CoolPropDbl desired_p) : HEOS(HEOS), T(T), desired_p(desired_p) {};
        double call(double rhomolar_liq) override {
            HEOS->SatL->update(DmolarT_INPUTS, rhomolar_liq, T);
            CoolPropDbl calc_p = HEOS->SatL->p();
            std::cout << format("inner p: %0.16Lg; res: %0.16Lg", calc_p, calc_p - desired_p) << '\n';
            return calc_p - desired_p;
        }
    };

    // Define the outer residual to be driven to zero - this is the equality of
    // Gibbs function for both co-existing phases
    class outer_resid : public FuncWrapper1D
    {
       public:
        HelmholtzEOSMixtureBackend* HEOS;
        parameters ykey;
        CoolPropDbl y;
        CoolPropDbl rhomolar_crit;

        outer_resid(HelmholtzEOSMixtureBackend& HEOS, CoolProp::parameters ykey, CoolPropDbl y)
          : HEOS(&HEOS), ykey(ykey), y(y), rhomolar_crit(HEOS.rhomolar_critical()) {};
        double call(double rhomolar_vap) override {
            // Calculate the other variable (T->p or p->T) for given vapor density
            CoolPropDbl T = NAN, p = NAN, rhomolar_liq = NAN;
            switch (ykey) {
                case iT: {
                    T = y;
                    HEOS->SatV->update(DmolarT_INPUTS, rhomolar_vap, y);
                    p = HEOS->SatV->p();
                    std::cout << format("outer p: %0.16Lg", p) << '\n';
                    inner_resid inner(HEOS, T, p);
                    rhomolar_liq = Brent(inner, rhomolar_crit * 1.5, rhomolar_crit * (1 + 1e-8), LDBL_EPSILON, 1e-10, 100);
                    break;
                }
                default:
                    throw ValueError("Wrong input for outer_resid");
            }
            HEOS->SatL->update(DmolarT_INPUTS, rhomolar_liq, T);
            HEOS->SatV->update(DmolarT_INPUTS, rhomolar_vap, T);

            // Calculate the Gibbs functions for liquid and vapor
            //CoolPropDbl gL = HEOS->SatL->gibbsmolar();
            //CoolPropDbl gV = HEOS->SatV->gibbsmolar();

            // Residual is difference in Gibbs function
            //            r = gL - gV;

            return p;
        };
    };
    outer_resid resid(HEOS, iT, y);

    double rhomolar_crit = HEOS.rhomolar_critical();

    Brent(&resid, rhomolar_crit * (1 - 1e-8), rhomolar_crit * 0.5, DBL_EPSILON, 1e-9, 20);
}

void SaturationSolvers::saturation_T_pure_1D_P(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl T, saturation_T_pure_options& options) {

    // Define the residual to be driven to zero
    class solver_resid : public FuncWrapper1D
    {
       public:
        HelmholtzEOSMixtureBackend* HEOS;
        CoolPropDbl T, rhomolar_liq, rhomolar_vap;

        solver_resid(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl T, CoolPropDbl rhomolar_liq_guess, CoolPropDbl rhomolar_vap_guess)
          : HEOS(&HEOS), T(T), rhomolar_liq(rhomolar_liq_guess), rhomolar_vap(rhomolar_vap_guess) {};
        double call(double p) override {
            // Recalculate the densities using the current guess values
            HEOS->SatL->update_TP_guessrho(T, p, rhomolar_liq);
            HEOS->SatV->update_TP_guessrho(T, p, rhomolar_vap);

            // Calculate the Gibbs functions for liquid and vapor
            CoolPropDbl gL = HEOS->SatL->gibbsmolar();
            CoolPropDbl gV = HEOS->SatV->gibbsmolar();

            // Residual is difference in Gibbs function
            return gL - gV;
        };
    };
    solver_resid resid(HEOS, T, options.rhoL, options.rhoV);

    if (!ValidNumber(options.p)) {
        throw ValueError(format("options.p is not valid in saturation_T_pure_1D_P for T = %Lg", T));
    };
    if (!ValidNumber(options.rhoL)) {
        throw ValueError(format("options.rhoL is not valid in saturation_T_pure_1D_P for T = %Lg", T));
    };
    if (!ValidNumber(options.rhoV)) {
        throw ValueError(format("options.rhoV is not valid in saturation_T_pure_1D_P for T = %Lg", T));
    };

    try {
        Secant(resid, options.p, options.p * 1.1, 1e-10, 100);
    } catch (...) {
        CoolPropDbl pmax = std::min(options.p * 1.03, static_cast<CoolPropDbl>(HEOS.p_critical() + 1e-6));
        CoolPropDbl pmin = std::max(options.p * 0.97, static_cast<CoolPropDbl>(HEOS.p_triple() - 1e-6));
        Brent(resid, pmin, pmax, LDBL_EPSILON, 1e-8, 100);
    }
}

void SaturationSolvers::saturation_P_pure_1D_T(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl p, saturation_PHSU_pure_options& options) {

    // Define the residual to be driven to zero
    class solver_resid : public FuncWrapper1D
    {
       public:
        HelmholtzEOSMixtureBackend* HEOS;
        CoolPropDbl p, rhomolar_liq, rhomolar_vap;

        solver_resid(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl p, CoolPropDbl rhomolar_liq_guess, CoolPropDbl rhomolar_vap_guess)
          : HEOS(&HEOS), p(p), rhomolar_liq(rhomolar_liq_guess), rhomolar_vap(rhomolar_vap_guess) {};
        double call(double T) override {
            // Recalculate the densities using the current guess values
            HEOS->SatL->update_TP_guessrho(T, p, rhomolar_liq);
            HEOS->SatV->update_TP_guessrho(T, p, rhomolar_vap);

            // Calculate the Gibbs functions for liquid and vapor
            CoolPropDbl gL = HEOS->SatL->gibbsmolar();
            CoolPropDbl gV = HEOS->SatV->gibbsmolar();

            // Residual is difference in Gibbs function
            return gL - gV;
        };
    };
    solver_resid resid(HEOS, p, options.rhoL, options.rhoV);

    if (!ValidNumber(options.T)) {
        throw ValueError("options.T is not valid in saturation_P_pure_1D_T");
    };
    if (!ValidNumber(options.rhoL)) {
        throw ValueError("options.rhoL is not valid in saturation_P_pure_1D_T");
    };
    if (!ValidNumber(options.rhoV)) {
        throw ValueError("options.rhoV is not valid in saturation_P_pure_1D_T");
    };

    CoolPropDbl Tmax = std::min(options.T + 2, static_cast<CoolPropDbl>(HEOS.T_critical() - 1e-6));
    CoolPropDbl Tmin = std::max(options.T - 2, static_cast<CoolPropDbl>(HEOS.Ttriple() + 1e-6));
    Brent(resid, Tmin, Tmax, LDBL_EPSILON, 1e-11, 100);
    check_replaced_model_coexistence(HEOS);
}

void SaturationSolvers::saturation_PHSU_pure(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl specified_value, saturation_PHSU_pure_options& options) {
    /*
    This function is inspired by the method of Akasaka:

    R. Akasaka,"A Reliable and Useful Method to Determine the Saturation State from
    Helmholtz Energy Equations of State",
    Journal of Thermal Science and Technology v3 n3,2008

    Ancillary equations are used to get a sensible starting point
    */
    std::vector<CoolPropDbl> negativer(3, _HUGE), v;
    std::vector<std::vector<CoolPropDbl>> J(3, std::vector<CoolPropDbl>(3, _HUGE));

    HEOS.calc_reducing_state();
    const SimpleState& reduce = HEOS.get_reducing_state();
    CoolProp::SimpleState crit = HEOS.get_state("reducing");
    shared_ptr<HelmholtzEOSMixtureBackend> SatL = HEOS.SatL, SatV = HEOS.SatV;

    CoolPropDbl T = NAN, rhoL = NAN, rhoV = NAN, pL = NAN, pV = NAN, hL = NAN, sL = NAN, hV = NAN, sV = NAN;
    CoolPropDbl deltaL = 0, deltaV = 0, tau = 0, error = NAN;
    int iter = 0, specified_parameter = 0;

    // Use the density ancillary function as the starting point for the solver
    try {
        if (options.specified_variable == saturation_PHSU_pure_options::IMPOSED_PL
            || options.specified_variable == saturation_PHSU_pure_options::IMPOSED_PV) {
            // Invert liquid density ancillary to get temperature
            // TODO: fit inverse ancillaries too
            try {
                T = HEOS.get_components()[0].ancillaries.pL.invert(specified_value);
            } catch (...) {
                throw ValueError("Unable to invert ancillary equation");
            }
        } else if (options.specified_variable == saturation_PHSU_pure_options::IMPOSED_HL) {
            CoolProp::SimpleState hs_anchor = HEOS.get_state("hs_anchor");
            // Ancillary is deltah = h - hs_anchor.h
            try {
                T = HEOS.get_components()[0].ancillaries.hL.invert(specified_value - hs_anchor.hmolar);
            } catch (...) {
                throw ValueError("Unable to invert ancillary equation for hL");
            }
        } else if (options.specified_variable == saturation_PHSU_pure_options::IMPOSED_HV) {
            class Residual : public FuncWrapper1D
            {
               public:
                CoolPropFluid* component;
                double h;
                Residual(CoolPropFluid& component, double h) : component(&component), h(h) {}
                double call(double T) override {
                    CoolPropDbl h_liq = component->ancillaries.hL.evaluate(T) + component->EOS().hs_anchor.hmolar;
                    return h_liq + component->ancillaries.hLV.evaluate(T) - h;
                };
            };
            Residual resid(HEOS.get_components()[0], HEOS.hmolar());

            // Ancillary is deltah = h - hs_anchor.h
            CoolPropDbl Tmin_satL = NAN, Tmin_satV = NAN;
            HEOS.calc_Tmin_sat(Tmin_satL, Tmin_satV);
            double Tmin = Tmin_satL;
            double Tmax = HEOS.calc_Tmax_sat();
            try {
                T = Brent(resid, Tmin - 3, Tmax + 1, DBL_EPSILON, 1e-10, 50);
            } catch (...) {
                shared_ptr<HelmholtzEOSMixtureBackend> HEOS_copy = std::make_shared<HelmholtzEOSMixtureBackend>(HEOS.get_components());
                HEOS_copy->update(QT_INPUTS, 1, Tmin);
                double hTmin = HEOS_copy->hmolar();
                HEOS_copy->update(QT_INPUTS, 1, Tmax);
                double hTmax = HEOS_copy->hmolar();
                T = (Tmax - Tmin) / (hTmax - hTmin) * (HEOS.hmolar() - hTmin) + Tmin;
            }
        } else if (options.specified_variable == saturation_PHSU_pure_options::IMPOSED_SL) {
            CoolPropFluid& component = HEOS.get_components()[0];
            CoolProp::SaturationAncillaryFunction& anc = component.ancillaries.sL;
            // GERG fluids carry no sL ancillary; its error band below would be meaningless
            if (!anc.enabled()) {
                throw ValueError("No sL ancillary is available for this fluid, so an imposed saturated-liquid entropy cannot be solved");
            }
            CoolProp::SimpleState hs_anchor = HEOS.get_state("hs_anchor");
            // If near the critical point, use a near critical guess value for T
            if (std::abs(HEOS.smolar() - crit.smolar) < std::abs(anc.get_max_abs_error())) {
                T = std::max(0.99 * crit.T, crit.T - 0.1);
            } else {
                CoolPropDbl Tmin = NAN, Tmax = NAN, Tmin_satV = NAN;
                HEOS.calc_Tmin_sat(Tmin, Tmin_satV);
                Tmax = HEOS.calc_Tmax_sat();
                // Ancillary is deltas = s - hs_anchor.s
                // First try a conventional call
                try {
                    T = anc.invert(specified_value - hs_anchor.smolar, Tmin, Tmax);
                } catch (...) {
                    try {
                        T = anc.invert(specified_value - hs_anchor.smolar, Tmin - 3, Tmax + 3);
                    } catch (...) {
                        double vmin = anc.evaluate(Tmin);
                        double vmax = anc.evaluate(Tmax);
                        if (std::abs(specified_value - hs_anchor.smolar) < std::abs(vmax)) {
                            T = Tmax - 0.1;
                        } else {
                            throw ValueError(format("Unable to invert ancillary equation for sL for value %Lg with Tminval %g and Tmaxval %g ",
                                                    specified_value - hs_anchor.smolar, vmin, vmax));
                        }
                    }
                }
            }
        } else if (options.specified_variable == saturation_PHSU_pure_options::IMPOSED_SV) {
            CoolPropFluid& component = HEOS.get_components()[0];
            CoolProp::SimpleState hs_anchor = HEOS.get_state("hs_anchor");
            class Residual : public FuncWrapper1D
            {
               public:
                CoolPropFluid* component;
                double s;
                Residual(CoolPropFluid& component, double s) : component(&component), s(s) {}
                double call(double T) override {
                    CoolPropDbl s_liq = component->ancillaries.sL.evaluate(T) + component->EOS().hs_anchor.smolar;
                    CoolPropDbl resid = s_liq + component->ancillaries.sLV.evaluate(T) - s;

                    return resid;
                };
            };
            Residual resid(component, HEOS.smolar());

            // Ancillary is deltas = s - hs_anchor.s
            CoolPropDbl Tmin_satL = NAN, Tmin_satV = NAN;
            HEOS.calc_Tmin_sat(Tmin_satL, Tmin_satV);
            double Tmin = Tmin_satL;
            double Tmax = HEOS.calc_Tmax_sat();
            try {
                T = Brent(resid, Tmin - 3, Tmax, DBL_EPSILON, 1e-10, 50);
            } catch (...) {
                CoolPropDbl vmax = resid.call(Tmax);
                // If near the critical point, use a near critical guess value for T
                if (std::abs(specified_value - hs_anchor.smolar) < std::abs(vmax)) {
                    T = std::max(0.99 * crit.T, crit.T - 0.1);
                } else {
                    shared_ptr<HelmholtzEOSMixtureBackend> HEOS_copy = std::make_shared<HelmholtzEOSMixtureBackend>(HEOS.get_components());
                    HEOS_copy->update(QT_INPUTS, 1, Tmin);
                    double sTmin = HEOS_copy->smolar();
                    HEOS_copy->update(QT_INPUTS, 1, Tmax);
                    double sTmax = HEOS_copy->smolar();
                    T = (Tmax - Tmin) / (sTmax - sTmin) * (HEOS.smolar() - sTmin) + Tmin;
                }
            }
        } else {
            throw ValueError(format("options.specified_variable to saturation_PHSU_pure [%d] is invalid", options.specified_variable));
        }
        // If T from the ancillaries is above the critical temp, this will cause failure
        // in ancillaries for rhoV and rhoL, decrease if needed
        T = std::min(T, static_cast<CoolPropDbl>(HEOS.T_critical() - 0.1));

        // Evaluate densities from the ancillary equations
        rhoV = HEOS.get_components()[0].ancillaries.rhoV.evaluate(T);
        rhoL = HEOS.get_components()[0].ancillaries.rhoL.evaluate(T);

        // Apply a single step of Newton's method to improve guess value for liquid
        // based on the error between the gas pressure (which is usually very close already)
        // and the liquid pressure, which can sometimes (especially at low pressure),
        // be way off, and often times negative
        SatL->update(DmolarT_INPUTS, rhoL, T);
        SatV->update(DmolarT_INPUTS, rhoV, T);
        double rhoL_updated = rhoL - (SatL->p() - SatV->p()) / SatL->first_partial_deriv(iP, iDmolar, iT);

        // Accept the update if the liquid density is greater than the vapor density
        if (rhoL_updated > rhoV) {
            rhoL = rhoL_updated;
        }

        // Update the state again with the better guess for the liquid density
        SatL->update(DmolarT_INPUTS, rhoL, T);
        SatV->update(DmolarT_INPUTS, rhoV, T);

        deltaL = rhoL / reduce.rhomolar;
        deltaV = rhoV / reduce.rhomolar;
        tau = reduce.T / T;
    } catch (NotImplementedError&) {
        throw;  // ??? What is this try...catch for?
    }

    do {
        /*if (get_debug_level()>8){
            std::cout << format("%s:%d: right before the derivs with deltaL = %g deltaV = %g tau = %g\n",__FILE__,__LINE__,deltaL, deltaV, tau).c_str();
        }*/

        pL = SatL->p();
        hL = SatL->hmolar();
        sL = SatL->smolar();
        pV = SatV->p();
        hV = SatV->hmolar();
        sV = SatV->smolar();

        // These derivatives are needed for both cases
        CoolPropDbl alpharL = SatL->alphar();
        CoolPropDbl alpharV = SatV->alphar();
        CoolPropDbl dalphar_dtauL = SatL->dalphar_dTau();
        CoolPropDbl dalphar_dtauV = SatV->dalphar_dTau();
        CoolPropDbl d2alphar_ddelta_dtauL = SatL->d2alphar_dDelta_dTau();
        CoolPropDbl d2alphar_ddelta_dtauV = SatV->d2alphar_dDelta_dTau();
        CoolPropDbl dalphar_ddeltaL = SatL->dalphar_dDelta();
        CoolPropDbl dalphar_ddeltaV = SatV->dalphar_dDelta();
        CoolPropDbl d2alphar_ddelta2L = SatL->d2alphar_dDelta2();
        CoolPropDbl d2alphar_ddelta2V = SatV->d2alphar_dDelta2();

        // -r_1 (equate the pressures)
        negativer[0] = -(deltaV * (1 + deltaV * dalphar_ddeltaV) - deltaL * (1 + deltaL * dalphar_ddeltaL));
        // -r_2 (equate the gibbs energy)
        negativer[1] = -(deltaV * dalphar_ddeltaV + alpharV + log(deltaV) - deltaL * dalphar_ddeltaL - alpharL - log(deltaL));
        switch (options.specified_variable) {
            case saturation_PHSU_pure_options::IMPOSED_PL:
                // -r_3 (equate calculated pressure and specified liquid pressure)
                negativer[2] = -(pL / specified_value - 1);
                break;
            case saturation_PHSU_pure_options::IMPOSED_PV:
                // -r_3 (equate calculated pressure and specified vapor pressure)
                negativer[2] = -(pV / specified_value - 1);
                break;
            case saturation_PHSU_pure_options::IMPOSED_HL:
                // -r_3 (equate calculated liquid enthalpy and specified liquid enthalpy)
                negativer[2] = -(hL - specified_value);
                break;
            case saturation_PHSU_pure_options::IMPOSED_HV:
                // -r_3 (equate calculated vapor enthalpy and specified vapor enthalpy)
                negativer[2] = -(hV - specified_value);
                break;
            case saturation_PHSU_pure_options::IMPOSED_SL:
                // -r_3 (equate calculated liquid entropy and specified liquid entropy)
                negativer[2] = -(sL - specified_value);
                break;
            case saturation_PHSU_pure_options::IMPOSED_SV:
                // -r_3 (equate calculated vapor entropy and specified vapor entropy)
                negativer[2] = -(sV - specified_value);
                break;
            default:
                throw ValueError(format("options.specified_variable to saturation_PHSU_pure [%d] is invalid", options.specified_variable));
        }

        // dr1_dtau
        J[0][0] = pow(deltaV, 2) * d2alphar_ddelta_dtauV - pow(deltaL, 2) * d2alphar_ddelta_dtauL;
        // dr2_dtau
        J[1][0] = deltaV * d2alphar_ddelta_dtauV + dalphar_dtauV - deltaL * d2alphar_ddelta_dtauL - dalphar_dtauL;

        if (options.use_logdelta) {
            // dr_1/d_log(delta'')
            J[0][1] = -deltaL - 2 * pow(deltaL, 2) * dalphar_ddeltaL - pow(deltaL, 3) * d2alphar_ddelta2L;
            // dr_2/d_log(delta'')
            J[1][1] = -pow(deltaL, 2) * d2alphar_ddelta2L - 2 * deltaL * dalphar_ddeltaL - 1;
        } else {
            // dr_1/ddelta''
            J[0][1] = -1 - 2 * deltaL * dalphar_ddeltaL - pow(deltaL, 2) * d2alphar_ddelta2L;
            // dr_2/ddelta''
            J[1][1] = -1 / deltaL - 2 * dalphar_ddeltaL - deltaL * d2alphar_ddelta2L;
        }

        if (options.use_logdelta) {
            // dr_1/d_log(delta'')
            J[0][2] = deltaV + 2 * pow(deltaV, 2) * dalphar_ddeltaV + pow(deltaV, 3) * d2alphar_ddelta2V;
            // dr_2/d_log(delta'')
            J[1][2] = 1 + 2 * deltaV * dalphar_ddeltaV + 1 + pow(deltaV, 2) * d2alphar_ddelta2V;
        } else {
            // dr_1/ddelta''
            J[0][2] = 1 + 2 * deltaV * dalphar_ddeltaV + pow(deltaV, 2) * d2alphar_ddelta2V;
            // dr_2/ddelta''
            J[1][2] = deltaV * d2alphar_ddelta2V + 2 * dalphar_ddeltaV + 1 / deltaV;
        }

        // Derivatives of the specification equation
        switch (options.specified_variable) {
            case saturation_PHSU_pure_options::IMPOSED_PL:
                // dr_3/dtau
                J[2][0] = SatL->first_partial_deriv(iP, iTau, iDelta) / specified_value;
                if (options.use_logdelta) {
                    // dr_3/d(log(delta'))
                    J[2][1] = deltaL * SatL->first_partial_deriv(iP, iDelta, iTau) / specified_value;
                } else {
                    // dr_3/ddelta'
                    J[2][1] = SatL->first_partial_deriv(iP, iDelta, iTau) / specified_value;
                }
                // dr_3/ddelta'' (liquid pressure not a function of vapor density)
                J[2][2] = 0;
                specified_parameter = CoolProp::iP;
                break;
            case saturation_PHSU_pure_options::IMPOSED_PV:
                // dr_3/dtau
                J[2][0] = SatV->first_partial_deriv(iP, iTau, iDelta) / specified_value;
                // dr_3/ddelta' (vapor pressure not a function of liquid density)
                J[2][1] = 0;
                if (options.use_logdelta) {
                    // dr_3/d(log(delta'')
                    J[2][2] = deltaV * SatV->first_partial_deriv(iP, iDelta, iTau) / specified_value;
                } else {
                    // dr_3/ddelta''
                    J[2][2] = SatV->first_partial_deriv(iP, iDelta, iTau) / specified_value;
                }
                specified_parameter = CoolProp::iP;
                break;
            case saturation_PHSU_pure_options::IMPOSED_HL:
                // dr_3/dtau
                J[2][0] = SatL->first_partial_deriv(iHmolar, iTau, iDelta);
                // dr_3/ddelta'
                J[2][1] = SatL->first_partial_deriv(iHmolar, iDelta, iTau);
                if (options.use_logdelta) {
                    J[2][1] *= deltaL;
                }
                // dr_3/ddelta''
                J[2][2] = 0;  //(liquid enthalpy not a function of vapor density)
                specified_parameter = CoolProp::iHmolar;
                break;
            case saturation_PHSU_pure_options::IMPOSED_HV:
                // dr_3/dtau
                J[2][0] = SatV->first_partial_deriv(iHmolar, iTau, iDelta);
                // dr_3/ddelta'
                J[2][1] = 0;  //(vapor enthalpy not a function of liquid density)
                // dr_3/ddelta''
                J[2][2] = SatV->first_partial_deriv(iHmolar, iDelta, iTau);
                if (options.use_logdelta) {
                    J[2][2] *= deltaV;
                }
                specified_parameter = CoolProp::iHmolar;
                break;
            case saturation_PHSU_pure_options::IMPOSED_SL:
                // dr_3/dtau
                J[2][0] = SatL->first_partial_deriv(iSmolar, iTau, iDelta);
                // dr_3/ddelta'
                J[2][1] = SatL->first_partial_deriv(iSmolar, iDelta, iTau);
                if (options.use_logdelta) {
                    J[2][1] *= deltaL;
                }
                // dr_3/ddelta''
                J[2][2] = 0;  //(liquid entropy not a function of vapor density)
                specified_parameter = CoolProp::iSmolar;
                break;
            case saturation_PHSU_pure_options::IMPOSED_SV:
                // dr_3/dtau
                J[2][0] = SatV->first_partial_deriv(iSmolar, iTau, iDelta);
                // dr_3/ddelta'
                J[2][1] = 0;  //(vapor enthalpy not a function of liquid density)
                // dr_3/ddelta''
                J[2][2] = SatV->first_partial_deriv(iSmolar, iDelta, iTau);
                if (options.use_logdelta) {
                    J[2][2] *= deltaV;
                }
                specified_parameter = CoolProp::iSmolar;
                break;
            default:
                throw ValueError(format("options.specified_variable to saturation_PHSU_pure [%d] is invalid", options.specified_variable));
        }

        v = linsolve(J, negativer);

        // Conditions for an acceptable step are:
        // a) tau > 1
        // b) rhoL > rhoV or deltaL > deltaV
        double tau0 = tau, deltaL0 = deltaL, deltaV0 = deltaV;
        // Geometric damping search (~25 iters) — no FP accumulation.
        for (double omega_local = 1.0; omega_local > 0.1; omega_local /= 1.1) {  // NOLINT(cert-flp30-c)
            tau = tau0 + omega_local * options.omega * v[0];
            if (options.use_logdelta) {
                deltaL = exp(log(deltaL0) + omega_local * options.omega * v[1]);
                deltaV = exp(log(deltaV0) + omega_local * options.omega * v[2]);
            } else {
                deltaL = deltaL0 + omega_local * options.omega * v[1];
                deltaV = deltaV0 + omega_local * options.omega * v[2];
            }
            if (tau > 1 && deltaL > deltaV) {
                break;
            }
        }

        rhoL = deltaL * reduce.rhomolar;
        rhoV = deltaV * reduce.rhomolar;
        T = reduce.T / tau;

        SatL->update(DmolarT_INPUTS, rhoL, T);
        SatV->update(DmolarT_INPUTS, rhoV, T);

        error = sqrt(pow(negativer[0], 2) + pow(negativer[1], 2) + pow(negativer[2], 2));
        iter++;
        if (T < 0) {
            throw SolutionError(format("saturation_PHSU_pure solver T < 0"));
        }
        // If the change is very small, stop
        if (max_abs_value(v) < 1e-10) {
            break;
        }
        if (iter > 50) {
            // Set values back into the options structure for use in next solver
            options.rhoL = rhoL;
            options.rhoV = rhoV;
            options.T = T;
            // Error out
            std::string info = get_parameter_information(specified_parameter, "short");
            throw SolutionError(format("saturation_PHSU_pure solver did not converge after 50 iterations for %s=%Lg current error is %Lg",
                                       info.c_str(), specified_value, error));
        }
    } while (error > 1e-9);
    // Recalculate error
    // The result has changed since the last error calculation.
    // In rare scenarios, the final step can become unstable due to solving a singular
    // J matrix. This final error check verifies that the solution is still good.
    // Furthermore, the forced phase of SatL and SatV may have caused errors. We will recalculate them without this assumption.
    SatL->unspecify_phase();
    SatV->unspecify_phase();
    SatL->update(DmolarT_INPUTS, rhoL, T);
    SatV->update(DmolarT_INPUTS, rhoV, T);
    negativer[0] = -(deltaV * (1 + deltaV * SatV->dalphar_dDelta()) - deltaL * (1 + deltaL * SatL->dalphar_dDelta()));
    negativer[1] = -(deltaV * SatV->dalphar_dDelta() + SatV->alphar() + log(deltaV) - deltaL * SatL->dalphar_dDelta() - SatL->alphar() - log(deltaL));
    switch (options.specified_variable) {
        case saturation_PHSU_pure_options::IMPOSED_PL:
            // -r_3 (equate calculated pressure and specified liquid pressure)
            negativer[2] = -(SatL->p() / specified_value - 1);
            break;
        case saturation_PHSU_pure_options::IMPOSED_PV:
            // -r_3 (equate calculated pressure and specified vapor pressure)
            negativer[2] = -(SatV->p() / specified_value - 1);
            break;
        case saturation_PHSU_pure_options::IMPOSED_HL:
            // -r_3 (equate calculated liquid enthalpy and specified liquid enthalpy)
            negativer[2] = -(SatL->hmolar() - specified_value);
            break;
        case saturation_PHSU_pure_options::IMPOSED_HV:
            // -r_3 (equate calculated vapor enthalpy and specified vapor enthalpy)
            negativer[2] = -(SatV->hmolar() - specified_value);
            break;
        case saturation_PHSU_pure_options::IMPOSED_SL:
            // -r_3 (equate calculated liquid entropy and specified liquid entropy)
            negativer[2] = -(SatL->smolar() - specified_value);
            break;
        case saturation_PHSU_pure_options::IMPOSED_SV:
            // -r_3 (equate calculated vapor entropy and specified vapor entropy)
            negativer[2] = -(SatV->smolar() - specified_value);
            break;
        default:
            throw ValueError(format("options.specified_variable to saturation_PHSU_pure [%d] is invalid", options.specified_variable));
    }
    error = sqrt(pow(negativer[0], 2) + pow(negativer[1], 2) + pow(negativer[2], 2));
    // reset the phase for the next update.
    SatL->specify_phase(iphase_liquid);
    SatV->specify_phase(iphase_gas);
    if (error > 1e-8 && max_abs_value(v) > 1e-9) {
        throw SolutionError(format("saturation_PHSU_pure solver was good, but went bad. Current error is %Lg", error));
    }
    check_replaced_model_coexistence(HEOS);
}
void SaturationSolvers::saturation_D_pure(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl rhomolar, saturation_D_pure_options& options) {
    /*
    This function is inspired by the method of Akasaka:

    R. Akasaka,"A Reliable and Useful Method to Determine the Saturation State from
    Helmholtz Energy Equations of State",
    Journal of Thermal Science and Technology v3 n3,2008

    Ancillary equations are used to get a sensible starting point
    */
    std::vector<CoolPropDbl> r(2, _HUGE), v;
    std::vector<std::vector<CoolPropDbl>> J(2, std::vector<CoolPropDbl>(2, _HUGE));

    HEOS.calc_reducing_state();
    const SimpleState& reduce = HEOS.get_reducing_state();
    shared_ptr<HelmholtzEOSMixtureBackend> SatL = HEOS.SatL, SatV = HEOS.SatV;

    CoolPropDbl T = NAN, rhoL = NAN, rhoV = NAN;
    CoolPropDbl deltaL = 0, deltaV = 0, tau = 0, error = NAN, p_error = NAN;
    int iter = 0;

    // Use the density ancillary function as the starting point for the solver
    try {
        if (options.imposed_rho == saturation_D_pure_options::IMPOSED_RHOL) {
            // Invert liquid density ancillary to get temperature
            // TODO: fit inverse ancillaries too
            T = HEOS.get_components()[0].ancillaries.rhoL.invert(rhomolar);
            rhoV = HEOS.get_components()[0].ancillaries.rhoV.evaluate(T);
            rhoL = rhomolar;
        } else if (options.imposed_rho == saturation_D_pure_options::IMPOSED_RHOV) {
            // Invert vapor density ancillary to get temperature
            // TODO: fit inverse ancillaries too
            T = HEOS.get_components()[0].ancillaries.rhoV.invert(rhomolar);
            rhoL = HEOS.get_components()[0].ancillaries.rhoL.evaluate(T);
            rhoV = rhomolar;
        } else {
            throw ValueError(format("imposed rho to saturation_D_pure [%d%] is invalid", options.imposed_rho));
        }

        deltaL = rhoL / reduce.rhomolar;
        deltaV = rhoV / reduce.rhomolar;
        tau = reduce.T / T;
    } catch (NotImplementedError&) {
        throw;  // ??? What is this try...catch for?
    }

    do {
        /*if (get_debug_level()>8){
            std::cout << format("%s:%d: right before the derivs with deltaL = %g deltaV = %g tau = %g\n",__FILE__,__LINE__,deltaL, deltaV, tau).c_str();
        }*/

        // Calculate once to save on calls to EOS
        SatL->update(DmolarT_INPUTS, rhoL, T);
        SatV->update(DmolarT_INPUTS, rhoV, T);

        CoolPropDbl pL = SatL->p();
        CoolPropDbl pV = SatV->p();

        // These derivatives are needed for both cases
        CoolPropDbl dalphar_dtauL = SatL->dalphar_dTau();
        CoolPropDbl dalphar_dtauV = SatV->dalphar_dTau();
        CoolPropDbl d2alphar_ddelta_dtauL = SatL->d2alphar_dDelta_dTau();
        CoolPropDbl d2alphar_ddelta_dtauV = SatV->d2alphar_dDelta_dTau();
        CoolPropDbl alpharL = SatL->alphar();
        CoolPropDbl alpharV = SatV->alphar();
        CoolPropDbl dalphar_ddeltaL = SatL->dalphar_dDelta();
        CoolPropDbl dalphar_ddeltaV = SatV->dalphar_dDelta();

        // -r_1
        r[0] = -(deltaV * (1 + deltaV * dalphar_ddeltaV) - deltaL * (1 + deltaL * dalphar_ddeltaL));
        // -r_2
        r[1] = -(deltaV * dalphar_ddeltaV + alpharV + log(deltaV) - deltaL * dalphar_ddeltaL - alpharL - log(deltaL));

        // dr1_dtau
        J[0][0] = pow(deltaV, 2) * d2alphar_ddelta_dtauV - pow(deltaL, 2) * d2alphar_ddelta_dtauL;
        // dr2_dtau
        J[1][0] = deltaV * d2alphar_ddelta_dtauV + dalphar_dtauV - deltaL * d2alphar_ddelta_dtauL - dalphar_dtauL;

        if (options.imposed_rho == saturation_D_pure_options::IMPOSED_RHOL) {
            CoolPropDbl d2alphar_ddelta2V = SatV->d2alphar_dDelta2();
            if (options.use_logdelta) {
                J[0][1] = deltaV + 2 * pow(deltaV, 2) * dalphar_ddeltaV + pow(deltaV, 3) * d2alphar_ddelta2V;
                J[1][1] = pow(deltaV, 2) * d2alphar_ddelta2V + 2 * deltaV * dalphar_ddeltaV + 1;
            } else {
                J[0][1] = 1 + 2 * deltaV * dalphar_ddeltaV + pow(deltaV, 2) * d2alphar_ddelta2V;
                J[1][1] = deltaV * d2alphar_ddelta2V + 2 * dalphar_ddeltaV + 1 / deltaV;
            }
        } else if (options.imposed_rho == saturation_D_pure_options::IMPOSED_RHOV) {
            CoolPropDbl d2alphar_ddelta2L = SatL->d2alphar_dDelta2();
            if (options.use_logdelta) {
                J[0][1] = -deltaL - 2 * pow(deltaL, 2) * dalphar_ddeltaL - pow(deltaL, 3) * d2alphar_ddelta2L;
                J[1][1] = -pow(deltaL, 2) * d2alphar_ddelta2L - 2 * deltaL * dalphar_ddeltaL - 1;
            } else {
                J[0][1] = -1 - 2 * deltaL * dalphar_ddeltaL - pow(deltaL, 2) * d2alphar_ddelta2L;
                J[1][1] = -deltaL * d2alphar_ddelta2L - 2 * dalphar_ddeltaL - 1 / deltaL;
            }
        }

        //double DET = J[0][0]*J[1][1]-J[0][1]*J[1][0];

        v = linsolve(J, r);

        double omega = options.omega;

        if (options.imposed_rho == saturation_D_pure_options::IMPOSED_RHOL) {
            if (options.use_logdelta)
                deltaV = exp(log(deltaV) + omega * v[1]);
            else {
                if (deltaV + omega * v[1] <= 0) {
                    omega = 0.5 * deltaV / v[1];
                }  // gone off track, take a smaller step
                if (tau + omega * v[0] <= 0) {
                    omega = 0.5 * tau / v[0];
                }
                deltaV += omega * v[1];
            }
        } else {
            if (options.use_logdelta)
                deltaL = exp(log(deltaL) + omega * v[1]);
            else {
                if (deltaL + omega * v[1] <= 0) {
                    omega = 0.5 * deltaL / v[1];
                }  // gone off track, take a smaller step
                if (tau + omega * v[0] <= 0) {
                    omega = 0.5 * tau / v[0];
                }
                deltaL += omega * v[1];
            }
        }

        tau += omega * v[0];

        rhoL = deltaL * reduce.rhomolar;
        rhoV = deltaV * reduce.rhomolar;
        T = reduce.T / tau;

        p_error = (pL - pV) / pL;

        error = sqrt(pow(r[0], 2) + pow(r[1], 2));
        iter++;
        if (T < 0) {
            throw SolutionError(format("saturation_D_pure solver T < 0"));
        }
        if (iter > options.max_iterations) {
            throw SolutionError(
              format("saturation_D_pure solver did not converge after %d iterations with rho: %g mol/m^3", options.max_iterations, rhomolar));
        }
    } while (error > 1e-9);
    CoolPropDbl p_error_limit = 1e-3;
    if (std::abs(p_error) > p_error_limit) {
        throw SolutionError(format("saturation_D_pure solver abs error on p [%Lg] > limit [%Lg]", p_error, p_error_limit));
    }
    check_replaced_model_coexistence(HEOS);
}
void SaturationSolvers::saturation_T_pure(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl T, saturation_T_pure_options& options) {
    // Set some input options
    SaturationSolvers::saturation_T_pure_Akasaka_options _options(false);
    _options.omega = 1.0;
    try {
        // Actually call the solver
        SaturationSolvers::saturation_T_pure_Maxwell(HEOS, T, _options);
    } catch (...) {
        try {
            // Actually call the solver
            SaturationSolvers::saturation_T_pure_Akasaka(HEOS, T, _options);
        } catch (...) {
            // If there was an error, store values for use in later solvers
            options.pL = _options.pL;
            options.pV = _options.pV;
            options.rhoL = _options.rhoL;
            options.rhoV = _options.rhoV;
            options.p = _options.pL;
            SaturationSolvers::saturation_T_pure_1D_P(HEOS, T, options);
        }
    }
    check_replaced_model_coexistence(HEOS);
}
void SaturationSolvers::saturation_T_pure_Akasaka(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl T, saturation_T_pure_Akasaka_options& options) {
    // Start with the method of Akasaka

    /*
    This function implements the method of Akasaka

    R. Akasaka,"A Reliable and Useful Method to Determine the Saturation State from
    Helmholtz Energy Equations of State",
    Journal of Thermal Science and Technology v3 n3,2008

    Ancillary equations are used to get a sensible starting point
    */

    HEOS.calc_reducing_state();
    const SimpleState& reduce = HEOS.get_reducing_state();
    CoolPropDbl R_u = HEOS.gas_constant();
    shared_ptr<HelmholtzEOSMixtureBackend> SatL = HEOS.SatL, SatV = HEOS.SatV;

    CoolPropDbl rhoL = _HUGE, rhoV = _HUGE, JL = NAN, JV = NAN, KL = NAN, KV = NAN, dJL = NAN, dJV = NAN, dKL = NAN, dKV = NAN;
    CoolPropDbl DELTA = NAN, deltaL = 0, deltaV = 0, error = NAN, PL = NAN, PV = NAN, stepL = NAN, stepV = NAN;
    int iter = 0;

    try {
        if (options.use_guesses) {
            // Use the guesses provided in the options structure
            rhoL = options.rhoL;
            rhoV = options.rhoV;
        } else {
            // Use the density ancillary function as the starting point for the solver

            // If very close to the critical temp, evaluate the ancillaries for a slightly lower temperature
            if (T > 0.99 * HEOS.get_reducing_state().T) {
                rhoL = HEOS.get_components()[0].ancillaries.rhoL.evaluate(T - 0.1);
                rhoV = HEOS.get_components()[0].ancillaries.rhoV.evaluate(T - 0.1);
            } else {
                rhoL = HEOS.get_components()[0].ancillaries.rhoL.evaluate(T);
                rhoV = HEOS.get_components()[0].ancillaries.rhoV.evaluate(T);

                // Apply a single step of Newton's method to improve guess value for liquid
                // based on the error between the gas pressure (which is usually very close already)
                // and the liquid pressure, which can sometimes (especially at low pressure),
                // be way off, and often times negative
                SatL->update(DmolarT_INPUTS, rhoL, T);
                SatV->update(DmolarT_INPUTS, rhoV, T);

                // Update the guess for liquid density using density solver with vapor pressure
                // and liquid density guess from ancillaries
                HEOS.specify_phase(iphase_liquid);
                rhoL = HEOS.solver_rho_Tp(T, SatV->p(), rhoL);
                HEOS.unspecify_phase();
            }
        }

        deltaL = rhoL / reduce.rhomolar;
        deltaV = rhoV / reduce.rhomolar;
    } catch (NotImplementedError&) {  // NOLINT(bugprone-empty-catch)
        // Backend doesn't implement the saturation-density ancillaries
        // (e.g. PCSAFT, incompressible) — keep the deltaL/deltaV initial
        // guess from the caller and let the Newton iteration below
        // converge from there.  The commented-out Soave fallback was an
        // earlier attempt at a guess-from-Tc/pc/omega path; left in
        // place as a hint if anyone revisits this.
        /*double Tc = crit.T;
        double pc = crit.p.Pa;
        double w = 6.67228479e-09*Tc*Tc*Tc-7.20464352e-06*Tc*Tc+3.16947758e-03*Tc-2.88760012e-01;
        double q = -6.08930221451*w -5.42477887222;
        double pt = exp(q*(Tc/T-1))*pc;*/

        //double rhoL = density_Tp_Soave(T, pt, 0), rhoV = density_Tp_Soave(T, pt, 1);

        //deltaL = rhoL/reduce.rhomolar;
        //deltaV = rhoV/reduce.rhomolar;
        //tau = reduce.T/T;
    }
    //if (get_debug_level()>5){
    //        std::cout << format("%s:%d: Akasaka guess values deltaL = %g deltaV = %g tau = %g\n",__FILE__,__LINE__,deltaL, deltaV, tau).c_str();
    //    }

    do {
        /*if (get_debug_level()>8){
            std::cout << format("%s:%d: right before the derivs with deltaL = %g deltaV = %g tau = %g\n",__FILE__,__LINE__,deltaL, deltaV, tau).c_str();
        }*/

        // Calculate once to save on calls to EOS
        SatL->update(DmolarT_INPUTS, rhoL, T);
        SatV->update(DmolarT_INPUTS, rhoV, T);
        CoolPropDbl alpharL = SatL->alphar();
        CoolPropDbl alpharV = SatV->alphar();
        CoolPropDbl dalphar_ddeltaL = SatL->dalphar_dDelta();
        CoolPropDbl dalphar_ddeltaV = SatV->dalphar_dDelta();
        CoolPropDbl d2alphar_ddelta2L = SatL->d2alphar_dDelta2();
        CoolPropDbl d2alphar_ddelta2V = SatV->d2alphar_dDelta2();

        JL = deltaL * (1 + deltaL * dalphar_ddeltaL);
        JV = deltaV * (1 + deltaV * dalphar_ddeltaV);
        KL = deltaL * dalphar_ddeltaL + alpharL + log(deltaL);
        KV = deltaV * dalphar_ddeltaV + alpharV + log(deltaV);

        PL = R_u * reduce.rhomolar * T * JL;
        PV = R_u * reduce.rhomolar * T * JV;

        // At low pressure, the magnitude of d2alphar_ddelta2L and d2alphar_ddelta2V are enormous, truncation problems arise for all the partials
        dJL = 1 + 2 * deltaL * dalphar_ddeltaL + deltaL * deltaL * d2alphar_ddelta2L;
        dJV = 1 + 2 * deltaV * dalphar_ddeltaV + deltaV * deltaV * d2alphar_ddelta2V;
        dKL = 2 * dalphar_ddeltaL + deltaL * d2alphar_ddelta2L + 1 / deltaL;
        dKV = 2 * dalphar_ddeltaV + deltaV * d2alphar_ddelta2V + 1 / deltaV;

        DELTA = dJV * dKL - dJL * dKV;

        error = sqrt((KL - KV) * (KL - KV) + (JL - JV) * (JL - JV));

        //  Get the predicted step
        stepL = options.omega / DELTA * ((KV - KL) * dJV - (JV - JL) * dKV);
        stepV = options.omega / DELTA * ((KV - KL) * dJL - (JV - JL) * dKL);

        CoolPropDbl deltaL0 = deltaL, deltaV0 = deltaV;
        // Conditions for an acceptable step are:
        // a) rhoL > rhoV or deltaL > deltaV
        // Geometric damping search (~25 iters) — no FP accumulation.
        for (double omega_local = 1.0; omega_local > 0.1; omega_local /= 1.1) {  // NOLINT(cert-flp30-c)
            deltaL = deltaL0 + omega_local * stepL;
            deltaV = deltaV0 + omega_local * stepV;

            if (deltaL > 1 && deltaV < 1 && deltaV > 0) {
                break;
            }
        }

        rhoL = deltaL * reduce.rhomolar;
        rhoV = deltaV * reduce.rhomolar;
        iter++;
        if (iter > 100) {
            throw SolutionError(format("Akasaka solver did not converge after 100 iterations"));
        }
    } while (error > 1e-10 && std::abs(stepL) > 10 * DBL_EPSILON * std::abs(stepL) && std::abs(stepV) > 10 * DBL_EPSILON * std::abs(stepV));

    CoolPropDbl p_error_limit = 1e-3;
    CoolPropDbl p_error = (PL - PV) / PL;
    if (std::abs(p_error) > p_error_limit) {
        options.pL = PL;
        options.pV = PV;
        options.rhoL = rhoL;
        options.rhoV = rhoV;
        throw SolutionError(format("saturation_T_pure_Akasaka solver abs error on p [%g] > limit [%g]", std::abs(p_error), p_error_limit));
    }
    check_replaced_model_coexistence(HEOS);
}

CoolPropDbl sign(CoolPropDbl x) {
    if (x > 0) {
        return 1;
    } else {
        return -1;
    }
}

void SaturationSolvers::saturation_T_pure_Maxwell(HelmholtzEOSMixtureBackend& HEOS, CoolPropDbl T, saturation_T_pure_Akasaka_options& options) {

    /*
    This function implements the method of

    Ancillary equations are used to get a sensible starting point
    */

    HEOS.calc_reducing_state();
    shared_ptr<HelmholtzEOSMixtureBackend> SatL = HEOS.SatL, SatV = HEOS.SatV;
    CoolProp::SimpleState& crit = HEOS.get_components()[0].crit;
    CoolPropDbl rhoL = _HUGE, rhoV = _HUGE, error = 999, DeltavL = NAN, DeltavV = NAN, pL = NAN, pV = NAN, p = NAN, last_error = NAN;
    int iter = 0, small_step_count = 0,
        backwards_step_count = 0;  // Counter for the number of times you have taken a step that increases error

    try {
        if (options.use_guesses) {
            // Use the guesses provided in the options structure
            rhoL = options.rhoL;
            rhoV = options.rhoV;
        } else {
            // Use the density ancillary function as the starting point for the solver

            // If very close to the critical temp, evaluate the ancillaries for a slightly lower temperature
            if (T > 0.9999 * HEOS.get_reducing_state().T) {
                rhoL = HEOS.get_components()[0].ancillaries.rhoL.evaluate(T - 0.1);
                rhoV = HEOS.get_components()[0].ancillaries.rhoV.evaluate(T - 0.1);
            } else {
                rhoL = HEOS.get_components()[0].ancillaries.rhoL.evaluate(T);
                rhoV = HEOS.get_components()[0].ancillaries.rhoV.evaluate(T);
                p = HEOS.get_components()[0].ancillaries.pV.evaluate(T);

                CoolProp::SimpleState& tripleL = HEOS.get_components()[0].triple_liquid;
                CoolProp::SimpleState& tripleV = HEOS.get_components()[0].triple_vapor;

                // If the guesses are terrible, apply a simple correction
                // but only if the limits are being checked
                if ((rhoL < crit.rhomolar * 0.8 || rhoL > tripleL.rhomolar * 1.2 || rhoV > crit.rhomolar * 1.2 || rhoV < tripleV.rhomolar * 0.8)
                    && !get_config_bool(DONT_CHECK_PROPERTY_LIMITS)) {

                    if (get_debug_level() > 5) {
                        std::cout << format(
                          "[Maxwell] ancillaries correction T: %0.16Lg rhoL: %0.16Lg rhoV: %0.16Lg rhoc: %g rhoLtrip: %g rhoVtrip: %g\n", T, rhoL,
                          rhoV, crit.rhomolar, tripleL.rhomolar, tripleV.rhomolar);
                    }

                    // Lets assume that liquid density is more or less linear with T
                    rhoL = (crit.rhomolar - tripleL.rhomolar) / (crit.T - tripleL.T) * (T - tripleL.T) + tripleL.rhomolar;
                    // Then we calculate pressure from this density
                    SatL->update_DmolarT_direct(rhoL, T);
                    // Then we assume vapor to be ideal gas
                    if (SatL->p() > 0) {
                        rhoV = SatL->p() / (SatL->gas_constant() * T);
                    } else {
                        rhoV = p / (SatL->gas_constant() * T);
                    }
                    // Update the vapor state
                    SatV->update_DmolarT_direct(rhoV, T);
                } else {
                    SatL->update_DmolarT_direct(rhoL, T);
                    SatV->update_DmolarT_direct(rhoV, T);
                }
                if (get_debug_level() > 5) {
                    std::cout << format("[Maxwell] ancillaries T: %0.16Lg rhoL: %0.16Lg rhoV: %0.16Lg pL: %g pV: %g\n", T, rhoL, rhoV, SatL->p(),
                                        SatV->p());
                }

                // Update the guess for liquid density using density solver with vapor pressure
                // and liquid density guess from ancillaries, but only if the pressures are not
                // close to each other
                if (std::abs((SatL->p() - p) / p) > 0.1) {
                    for (int iii = 0; iii < 6; ++iii) {
                        // Use Halley's method to update the liquid density (http://en.wikipedia.org/wiki/Halley%27s_method)
                        CoolPropDbl f = SatL->p() - SatV->p();
                        CoolPropDbl dpdrho = SatL->first_partial_deriv(iP, iDmolar, iT);
                        CoolPropDbl d2pdrho2 = SatL->second_partial_deriv(iP, iDmolar, iT, iDmolar, iT);
                        CoolPropDbl deltarhoLHalley = -(2 * f * dpdrho) / (2 * POW2(dpdrho) - f * d2pdrho2);
                        rhoL += deltarhoLHalley;
                        if (std::abs(deltarhoLHalley / rhoL) < DBL_EPSILON) {
                            break;
                        }
                        SatL->update_DmolarT_direct(rhoL, T);
                    }
                }

                SatL->update_DmolarT_direct(rhoL, T);
                SatV->update_DmolarT_direct(rhoV, T);

                // Update the guess for vapor density using density solver with vapor pressure
                // and density guess from ancillaries, but only if the pressures are not
                // close to each other
                if (std::abs((SatV->p() - p) / p) > 0.1) {
                    HEOS.specify_phase(iphase_gas);
                    rhoV = SatV->solver_rho_Tp(T, p, rhoV);
                    HEOS.unspecify_phase();
                }
            }
        }
    } catch (NotImplementedError&) {  // NOLINT(bugprone-empty-catch)
        // SatL/SatV ancillaries not implemented for this backend — keep
        // the input rhoL/rhoV initial guesses and let the caller's
        // crit.rhomolar clamps below handle the dome edge.
    }

    if (rhoL < crit.rhomolar) {
        rhoL = 1.01 * crit.rhomolar;
    }
    if (rhoV > crit.rhomolar) {
        rhoV = 0.99 * crit.rhomolar;
    }
    last_error = _HUGE;
    SatL->update_DmolarT_direct(rhoL, T);
    SatV->update_DmolarT_direct(rhoV, T);
    if (get_debug_level() > 5) {
        std::cout << format("[Maxwell] starting T: %0.16Lg rhoL: %Lg rhoV: %Lg pL: %Lg pV: %g\n", T, rhoL, rhoV, SatL->p(), SatV->p());
    }
    do {
        pL = SatL->p();
        pV = SatV->p();
        CoolPropDbl vL = 1 / SatL->rhomolar(), vV = 1 / SatV->rhomolar();
        // Get alpha, the pressure derivative with volume at constant T
        // Given by (dp/drho|T)*drhodv
        CoolPropDbl alphaL = SatL->first_partial_deriv(iP, iDmolar, iT) * (-POW2(SatL->rhomolar()));
        CoolPropDbl alphaV = SatV->first_partial_deriv(iP, iDmolar, iT) * (-POW2(SatV->rhomolar()));

        // Total helmholtz energy for liquid and vapor
        CoolPropDbl RT = SatL->gas_constant() * T;
        CoolPropDbl helmholtzL = (SatL->calc_alpha0() + SatL->calc_alphar()) * RT;
        CoolPropDbl helmholtzV = (SatV->calc_alpha0() + SatV->calc_alphar()) * RT;

        // Calculate the mean pressure
        CoolPropDbl pM = (helmholtzL - helmholtzV) / (vV - vL);

        // Coefficients for the quadratic in the step
        CoolPropDbl A = 0.5 * alphaL * (alphaL - alphaV);
        CoolPropDbl B = alphaL * (pL - pV - alphaV * (vL - vV));
        CoolPropDbl C = alphaV * (vL - vV) * (pM - pL) + 0.5 * POW2(pL - pV);

        // Argument to square root
        CoolPropDbl sqrt_arg = std::abs(B * B / (4 * A * A) - C / A);

        // If the argument to sqrt is very small, we multiply it by a large factor to make it
        // larger, and then also divide the sqrt by the sqrt of the factor
        if (std::abs(sqrt_arg) > 1e-10) {
            DeltavL = -0.5 * B / A + sign((alphaL - alphaV) / alphaV) * sqrt(sqrt_arg);
        } else {
            // Scale the argument to sqrt() function to make it about 1.0, and divide by sqrt(factor) to yield a factor of 1
            CoolPropDbl powerfactor = -log10(sqrt_arg);
            DeltavL = -0.5 * B / A + sign((alphaL - alphaV) / alphaV) * sqrt(sqrt_arg * powerfactor) / sqrt(powerfactor);
        }
        DeltavV = (pL - pV + alphaL * DeltavL) / alphaV;

        // Update the densities of liquid and vapor
        rhoL = 1 / (vL + DeltavL);
        rhoV = 1 / (vV + DeltavV);
        if (B * B / (4 * A * A) - C / A < -10 * DBL_EPSILON) {
            rhoL *= 1.01;
            rhoV /= 1.01;
        }

        // Update the states again
        SatL->update_DmolarT_direct(rhoL, T);
        SatV->update_DmolarT_direct(rhoV, T);

        // Calculate the error (here the relative error in pressure)
        error = std::abs((SatL->p() - SatV->p()) / SatL->p());

        if (get_debug_level() > 5) {
            std::cout << format("[Maxwell] rhoL: %0.16Lg rhoV: %0.16Lg error: %Lg dvL/vL: %Lg dvV/vV: %Lg pL: %Lg pV: %Lg\n", rhoL, rhoV, error,
                                DeltavL / vL, DeltavV / vV, pL, pV);
        }

        // If the step size is small, start a counter to allow the other density
        // to be corrected a few times
        if (std::abs(DeltavL * rhoL) < 1e-13 || std::abs(DeltavV * rhoV) < 1e-13) {
            small_step_count++;
        }
        // If you are not continuing to march towards the solution, after a couple of times, stop
        // This is especially a problem for water
        if (std::abs(error) > std::abs(last_error)) {
            backwards_step_count++;
        }

        iter++;
        last_error = error;
        if (iter > 30) {
            throw SolutionError(format("Maxwell solver did not converge after 30 iterations;  rhoL: %0.16Lg rhoV: %0.16Lg error: %Lg dvL/vL: %Lg "
                                       "dvV/vV: %Lg pL: %Lg pV: %Lg\n",
                                       rhoL, rhoV, error, DeltavL / vL, DeltavV / vV, pL, pV));
        }
    } while ((SatL->p() < 0) || (error > 1e-10 && small_step_count < 4 && backwards_step_count < 6));
    if (get_debug_level() > 5) {
        std::cout << format("[Maxwell] pL: %g pV: %g\n", SatL->p(), SatV->p());
    }
    check_replaced_model_coexistence(HEOS);
}

void SaturationSolvers::x_and_y_from_K(CoolPropDbl beta, const std::vector<CoolPropDbl>& K, const std::vector<CoolPropDbl>& z,
                                       std::vector<CoolPropDbl>& x, std::vector<CoolPropDbl>& y) {
    for (unsigned int i = 0; i < K.size(); i++) {
        double denominator = (1 - beta + beta * K[i]);  // Common denominator
        x[i] = z[i] / denominator;
        y[i] = K[i] * z[i] / denominator;
    }
}

void SaturationSolvers::successive_substitution(HelmholtzEOSMixtureBackend& HEOS, const CoolPropDbl beta, CoolPropDbl T, CoolPropDbl p,
                                                const std::vector<CoolPropDbl>& z, std::vector<CoolPropDbl>& K, mixture_VLE_IO& options) {
    int iter = 1;
    CoolPropDbl change = NAN, f = NAN, df = NAN, deriv_liq = NAN, deriv_vap = NAN;
    std::size_t N = z.size();
    std::vector<CoolPropDbl> ln_phi_liq, ln_phi_vap;
    ln_phi_liq.resize(N);
    ln_phi_vap.resize(N);

    std::vector<CoolPropDbl>&x = HEOS.SatL->get_mole_fractions_ref(), &y = HEOS.SatV->get_mole_fractions_ref();
    x_and_y_from_K(beta, K, z, x, y);

    HEOS.SatL->specify_phase(iphase_liquid);
    HEOS.SatV->specify_phase(iphase_gas);

    normalize_vector(x);
    normalize_vector(y);

    HEOS.SatL->set_mole_fractions(x);
    HEOS.SatV->set_mole_fractions(y);
    HEOS.SatL->calc_reducing_state();
    HEOS.SatV->calc_reducing_state();
    CoolPropDbl rhomolar_liq = HEOS.SatL->solver_rho_Tp_SRK(T, p, iphase_liquid);  // [mol/m^3]
    CoolPropDbl rhomolar_vap = HEOS.SatV->solver_rho_Tp_SRK(T, p, iphase_gas);     // [mol/m^3]

    // Use Peneloux volume translation to shift liquid volume
    // As in Horstmann :: doi:10.1016/j.fluid.2004.11.002
    double summer_c = 0, v_SRK = 1 / rhomolar_liq;
    const std::vector<CoolPropFluid>& components = HEOS.get_components();
    for (std::size_t i = 0; i < components.size(); ++i) {
        // Get the parameters for the cubic EOS
        CoolPropDbl Tc = HEOS.get_fluid_constant(i, iT_critical);
        CoolPropDbl pc = HEOS.get_fluid_constant(i, iP_critical);
        CoolPropDbl rhomolarc = HEOS.get_fluid_constant(i, irhomolar_critical);
        CoolPropDbl R = 8.3144598;

        summer_c += z[i] * (0.40768 * R * Tc / pc * (0.29441 - pc / (rhomolarc * R * Tc)));
    }
    rhomolar_liq = 1 / (v_SRK - summer_c);
    HEOS.SatL->update_TP_guessrho(T, p, rhomolar_liq);
    HEOS.SatV->update_TP_guessrho(T, p, rhomolar_vap);

    do {
        HEOS.SatL->update_TP_guessrho(T, p, HEOS.SatL->rhomolar());
        HEOS.SatV->update_TP_guessrho(T, p, HEOS.SatV->rhomolar());

        f = 0;
        df = 0;

        x_N_dependency_flag xN_flag = XN_INDEPENDENT;
        for (std::size_t i = 0; i < N; ++i) {
            ln_phi_liq[i] = MixtureDerivatives::ln_fugacity_coefficient(*(HEOS.SatL.get()), i, xN_flag);
            ln_phi_vap[i] = MixtureDerivatives::ln_fugacity_coefficient(*(HEOS.SatV.get()), i, xN_flag);

            if (options.sstype == imposed_p) {
                deriv_liq = MixtureDerivatives::dln_fugacity_coefficient_dT__constp_n(*(HEOS.SatL.get()), i, xN_flag);
                deriv_vap = MixtureDerivatives::dln_fugacity_coefficient_dT__constp_n(*(HEOS.SatV.get()), i, xN_flag);
            } else if (options.sstype == imposed_T) {
                deriv_liq = MixtureDerivatives::dln_fugacity_coefficient_dp__constT_n(*(HEOS.SatL.get()), i, xN_flag);
                deriv_vap = MixtureDerivatives::dln_fugacity_coefficient_dp__constT_n(*(HEOS.SatV.get()), i, xN_flag);
            } else {
                throw ValueError();
            }

            K[i] = exp(ln_phi_liq[i] - ln_phi_vap[i]);

            f += z[i] * (K[i] - 1) / (1 - beta + beta * K[i]);

            double dfdK = K[i] * z[i] / pow(1 - beta + beta * K[i], (int)2);
            df += dfdK * (deriv_liq - deriv_vap);
        }

        if (std::abs(df) <= 1e-14) {   // To avoid dividing by 0
            if (std::abs(f) <= 1e-12)  // 1e-12 is the loop convergence criterion
            {
                change = -f;  // Should be converged. f <= e-12, so change will have nearly no impact.
            } else {
                throw ValueError(format("df very small (df = %g) in successive_substitution but f is not converged (f = %g > 1e-12).", df, f));
            }
        } else {
            change = -f / df;
        }

        double omega = 1.0;
        if (options.sstype == imposed_p) {
            T += change;
        } else if (options.sstype == imposed_T) {
            if (std::abs(change) > 0.05 * p) {
                omega = 0.1;
            }
            p += omega * change;
        }

        x_and_y_from_K(beta, K, z, x, y);
        normalize_vector(x);
        normalize_vector(y);
        HEOS.SatL->set_mole_fractions(x);
        HEOS.SatV->set_mole_fractions(y);

        iter += 1;
        if (iter > 50) {
            throw ValueError(format("saturation_p was unable to reach a solution within 50 iterations"));
        }
    } while (std::abs(f) > 1e-12 && iter < options.Nstep_max);

    HEOS.SatL->update_TP_guessrho(T, p, HEOS.SatL->rhomolar());
    HEOS.SatV->update_TP_guessrho(T, p, HEOS.SatV->rhomolar());

    options.p = HEOS.SatL->p();
    options.T = HEOS.SatL->T();
    options.rhomolar_liq = HEOS.SatL->rhomolar();
    options.rhomolar_vap = HEOS.SatV->rhomolar();
    options.x = x;
    options.y = y;
}
void SaturationSolvers::newton_raphson_saturation::resize(std::size_t N) {
    this->N = N;
    x.resize(N);
    y.resize(N);

    if (imposed_variable == newton_raphson_saturation_options::RHOV_IMPOSED) {
        r.resize(N + 1);
        err_rel.resize(N + 1);
        J.resize(N + 1, N + 1);
    } else if (imposed_variable == newton_raphson_saturation_options::P_IMPOSED || imposed_variable == newton_raphson_saturation_options::T_IMPOSED) {
        r.resize(N);
        err_rel.resize(N);
        J.resize(N, N);
    } else {
        throw ValueError();
    }
}
void SaturationSolvers::newton_raphson_saturation::check_Jacobian() {
    // References to the classes for concision
    HelmholtzEOSMixtureBackend &rSatL = *(HEOS->SatL.get()), &rSatV = *(HEOS->SatV.get());

    // Build the Jacobian and residual vectors
    build_arrays();

    // Make copies of the base
    CoolPropDbl T0 = T;
    std::vector<CoolPropDbl> x0 = x;
    Eigen::VectorXd r0 = r;
    Eigen::MatrixXd J0 = J;
    CoolPropDbl rhomolar_liq0 = rSatL.rhomolar();
    CoolPropDbl rhomolar_vap0 = rSatV.rhomolar();

    {
        // Derivatives with respect to T
        double dT = 1e-3, T1 = T + dT, T2 = T - dT;
        this->T = T1;
        this->rhomolar_liq = rhomolar_liq0;
        this->rhomolar_vap = rhomolar_vap0;
        build_arrays();
        Eigen::VectorXd r1 = r;
        this->T = T2;
        this->rhomolar_liq = rhomolar_liq0;
        this->rhomolar_vap = rhomolar_vap0;
        build_arrays();
        Eigen::VectorXd r2 = r;

        Eigen::VectorXd diffn = (r1 - r2) / (2 * dT);
        std::cout << format("For T\n");
        //std::cout << "numerical: " << vec_to_string(diffn, "%0.11Lg") << std::endl;
        //std::cout << "analytic: " << vec_to_string(J0.col(N-1), "%0.11Lg") << std::endl;
    }
    {
        // Derivatives with respect to rho'
        double drho = 1;
        this->T = T0;
        this->rhomolar_liq = rhomolar_liq0 + drho;
        this->rhomolar_vap = rhomolar_vap0;
        build_arrays();
        Eigen::VectorXd rr1 = r;
        this->T = T0;
        this->rhomolar_liq = rhomolar_liq0 - drho;
        this->rhomolar_vap = rhomolar_vap0;
        build_arrays();
        Eigen::VectorXd rr2 = r;

        Eigen::VectorXd diffn = (rr1 - rr2) / (2 * drho);
        std::cout << format("For rho\n");
        //std::cout << "numerical: " << vec_to_string(diffn, "%0.11Lg") << std::endl;
        //std::cout << "analytic: " << vec_to_string(J0.col(N-1), "%0.11Lg") << std::endl;
    }
    for (std::size_t i = 0; i < x.size() - 1; ++i) {
        // Derivatives with respect to x[i]
        double dx = 1e-5;
        this->x = x0;
        this->x[i] += dx;
        this->x[x.size() - 1] -= dx;
        this->T = T0;
        this->rhomolar_liq = rhomolar_liq0;
        this->rhomolar_vap = rhomolar_vap0;
        build_arrays();
        Eigen::VectorXd r1 = this->r;

        this->x = x0;
        this->x[i] -= dx;
        this->x[x.size() - 1] += dx;
        this->T = T0;
        this->rhomolar_liq = rhomolar_liq0;
        this->rhomolar_vap = rhomolar_vap0;
        build_arrays();
        Eigen::VectorXd r2 = this->r;

        Eigen::VectorXd diffn = (r1 - r2) / (2 * dx);
        std::cout << format("For x%d N %d\n", i, N);
        //std::cout << "numerical: " << vec_to_string(diffn, "%0.11Lg") << std::endl;
        //std::cout << "analytic: " << vec_to_string(J0.col(i), "%0.11Lg") << std::endl;
    }
}
void SaturationSolvers::newton_raphson_saturation::call(HelmholtzEOSMixtureBackend& HEOS, const std::vector<CoolPropDbl>& z,
                                                        std::vector<CoolPropDbl>& z_incipient, newton_raphson_saturation_options& IO) {
    int iter = 0;
    bool debug = get_debug_level() > 9 || false;

    if (debug) {
        std::cout << " NRsat::call:  p " << IO.p << " T " << IO.T << " dl " << IO.rhomolar_liq << " dv " << IO.rhomolar_vap << '\n';
    }

    // Reset all the variables and resize
    pre_call();

    this->bubble_point = IO.bubble_point;
    rhomolar_liq = IO.rhomolar_liq;
    rhomolar_vap = IO.rhomolar_vap;
    T = IO.T;
    p = IO.p;
    imposed_variable = IO.imposed_variable;

    resize(z.size());

    if (bubble_point) {
        // Bubblepoint, vapor (y) is the incipient phase
        x = z;
        y = z_incipient;
    } else {
        // Dewpoint, liquid (x) is the incipient phase
        y = z;
        x = z_incipient;
    }

    // Hold a pointer to the backend
    this->HEOS = &HEOS;

    //check_Jacobian();

    do {
        // Build the Jacobian and residual vectors
        build_arrays();

        // Solve for the step; v is the step with the contents
        // [delta(x_0), delta(x_1), ..., delta(x_{N-2}), delta(spec)]
        Eigen::VectorXd v = J.colPivHouseholderQr().solve(-r);

        if (bubble_point) {
            for (unsigned int i = 0; i < N - 1; ++i) {
                err_rel[i] = v[i] / y[i];
                y[i] += v[i];
            }
            y[N - 1] = 1 - std::accumulate(y.begin(), y.end() - 1, 0.0);
        } else {
            for (unsigned int i = 0; i < N - 1; ++i) {
                err_rel[i] = v[i] / x[i];
                x[i] += v[i];
            }
            x[N - 1] = 1 - std::accumulate(x.begin(), x.end() - 1, 0.0);
        }
        if (imposed_variable == newton_raphson_saturation_options::P_IMPOSED) {
            T += v[N - 1];
            err_rel[N - 1] = v[N - 1] / T;
        } else if (imposed_variable == newton_raphson_saturation_options::T_IMPOSED) {
            p += v[N - 1];
            err_rel[N - 1] = v[N - 1] / p;
        } else if (imposed_variable == newton_raphson_saturation_options::RHOV_IMPOSED) {
            T += v[N - 1];
            err_rel[N - 1] = v[N - 1] / T;
            rhomolar_liq += v[N];
            err_rel[N] = v[N] / rhomolar_liq;
        } else {
            throw ValueError("invalid imposed_variable");
        }
        if (debug) {
            //std::cout << format("\t%Lg ", this->error_rms) << T << " " << rhomolar_liq << " " << rhomolar_vap << " v " << vec_to_string(v, "%0.10Lg")  << " x " << vec_to_string(x, "%0.10Lg") << " r " << vec_to_string(r, "%0.10Lg") << std::endl;
        }

        min_rel_change = err_rel.cwiseAbs().minCoeff();
        iter++;

        if (iter == IO.Nstep_max) {
            throw ValueError(format("newton_raphson_saturation::call reached max number of iterations [%d]", IO.Nstep_max));
        }
    } while (this->error_rms > 1e-7 && min_rel_change > 1000 * DBL_EPSILON && iter < IO.Nstep_max);

    IO.Nsteps = iter;
    IO.p = p;
    IO.x = x;  // Mole fractions in liquid
    IO.y = y;  // Mole fractions in vapor
    IO.T = T;
    IO.rhomolar_liq = rhomolar_liq;
    IO.rhomolar_vap = rhomolar_vap;
    const std::vector<CoolPropFluid>& fluidsL = HEOS.SatL->get_components();
    const std::vector<CoolPropFluid>& fluidsV = HEOS.SatV->get_components();
    if (!fluidsL.empty() && !fluidsV.empty()) {
        IO.hmolar_liq = HEOS.SatL->hmolar();
        IO.hmolar_vap = HEOS.SatV->hmolar();
        IO.smolar_liq = HEOS.SatL->smolar();
        IO.smolar_vap = HEOS.SatV->smolar();
    }
}

void SaturationSolvers::newton_raphson_saturation::build_arrays() {
    // References to the classes for concision
    HelmholtzEOSMixtureBackend &rSatL = *(HEOS->SatL.get()), &rSatV = *(HEOS->SatV.get());

    // Step 0:
    // -------
    // Set mole fractions for the incipient phase
    if (bubble_point) {
        // Vapor is incipient phase, set its composition
        rSatV.set_mole_fractions(y);
        rSatL.set_mole_fractions(x);
    } else {
        // Liquid is incipient phase, set its composition
        rSatL.set_mole_fractions(x);
        rSatV.set_mole_fractions(y);
    }

    if (imposed_variable == newton_raphson_saturation_options::RHOV_IMPOSED) {
        rSatL.update(DmolarT_INPUTS, rhomolar_liq, T);
        rSatV.update(DmolarT_INPUTS, rhomolar_vap, T);
    } else if (imposed_variable == newton_raphson_saturation_options::P_IMPOSED || imposed_variable == newton_raphson_saturation_options::T_IMPOSED) {
        rSatL.update_TP_guessrho(T, p, rhomolar_liq);
        rhomolar_liq = rSatL.rhomolar();
        rSatV.update_TP_guessrho(T, p, rhomolar_vap);
        rhomolar_vap = rSatV.rhomolar();
    } else {
        throw ValueError("imposed variable not set for NR VLE");
    }

    // For diagnostic purposes calculate the pressures (no derivatives are evaluated)
    CoolPropDbl p_liq = rSatL.p();
    CoolPropDbl p_vap = rSatV.p();
    p = 0.5 * (p_liq + p_vap);

    // Step 2:
    // -------
    // Build the residual vector and the Jacobian matrix

    x_N_dependency_flag xN_flag = XN_DEPENDENT;

    if (imposed_variable == newton_raphson_saturation_options::RHOV_IMPOSED) {
        // For the residuals F_i (equality of fugacities)
        for (std::size_t i = 0; i < N; ++i) {
            // Equate the liquid and vapor fugacities
            CoolPropDbl ln_f_liq = log(MixtureDerivatives::fugacity_i(rSatL, i, xN_flag));
            CoolPropDbl ln_f_vap = log(MixtureDerivatives::fugacity_i(rSatV, i, xN_flag));
            r(i) = ln_f_liq - ln_f_vap;

            for (std::size_t j = 0; j < N - 1; ++j) {  // j from 0 to N-2
                if (bubble_point) {
                    J(i, j) = -MixtureDerivatives::dln_fugacity_dxj__constT_rho_xi(rSatV, i, j, xN_flag);
                } else {
                    J(i, j) = MixtureDerivatives::dln_fugacity_dxj__constT_rho_xi(rSatL, i, j, xN_flag);
                }
            }
            J(i, N - 1) = MixtureDerivatives::dln_fugacity_i_dT__constrho_n(rSatL, i, xN_flag)
                          - MixtureDerivatives::dln_fugacity_i_dT__constrho_n(rSatV, i, xN_flag);
            J(i, N) = MixtureDerivatives::dln_fugacity_i_drho__constT_n(rSatL, i, xN_flag);
        }
        // ---------------------------------------------------------------
        // Derivatives of pL(T,rho',x)-p(T,rho'',y) with respect to inputs
        // ---------------------------------------------------------------
        r(N) = p_liq - p_vap;
        for (std::size_t j = 0; j < N - 1; ++j) {                                 // j from 0 to N-2
            J(N, j) = MixtureDerivatives::dpdxj__constT_V_xi(rSatL, j, xN_flag);  // p'' not a function of x0
        }
        // Fixed composition derivatives
        J(N, N - 1) = rSatL.first_partial_deriv(iP, iT, iDmolar) - rSatV.first_partial_deriv(iP, iT, iDmolar);
        J(N, N) = rSatL.first_partial_deriv(iP, iDmolar, iT);
    } else if (imposed_variable == newton_raphson_saturation_options::P_IMPOSED) {
        // Independent variables are N-1 mole fractions of incipient phase and T

        // For the residuals F_i (equality of fugacities)
        for (std::size_t i = 0; i < N; ++i) {
            // Equate the liquid and vapor fugacities
            CoolPropDbl ln_f_liq = log(MixtureDerivatives::fugacity_i(rSatL, i, xN_flag));
            CoolPropDbl ln_f_vap = log(MixtureDerivatives::fugacity_i(rSatV, i, xN_flag));
            r(i) = ln_f_liq - ln_f_vap;

            for (std::size_t j = 0; j < N - 1; ++j) {  // j from 0 to N-2
                if (bubble_point) {
                    J(i, j) = -MixtureDerivatives::dln_fugacity_dxj__constT_p_xi(rSatV, i, j, xN_flag);
                } else {
                    J(i, j) = MixtureDerivatives::dln_fugacity_dxj__constT_p_xi(rSatL, i, j, xN_flag);
                }
            }
            J(i, N - 1) =
              MixtureDerivatives::dln_fugacity_i_dT__constp_n(rSatL, i, xN_flag) - MixtureDerivatives::dln_fugacity_i_dT__constp_n(rSatV, i, xN_flag);
        }
    } else if (imposed_variable == newton_raphson_saturation_options::T_IMPOSED) {
        // Independent variables are N-1 mole fractions of incipient phase and p

        // For the residuals F_i (equality of fugacities)
        for (std::size_t i = 0; i < N; ++i) {
            // Equate the liquid and vapor fugacities
            CoolPropDbl ln_f_liq = log(MixtureDerivatives::fugacity_i(rSatL, i, xN_flag));
            CoolPropDbl ln_f_vap = log(MixtureDerivatives::fugacity_i(rSatV, i, xN_flag));
            r(i) = ln_f_liq - ln_f_vap;

            for (std::size_t j = 0; j < N - 1; ++j) {  // j from 0 to N-2
                if (bubble_point) {
                    J(i, j) = -MixtureDerivatives::dln_fugacity_dxj__constT_p_xi(rSatV, i, j, xN_flag);
                } else {
                    J(i, j) = MixtureDerivatives::dln_fugacity_dxj__constT_p_xi(rSatL, i, j, xN_flag);
                }
            }
            J(i, N - 1) =
              MixtureDerivatives::dln_fugacity_i_dp__constT_n(rSatL, i, xN_flag) - MixtureDerivatives::dln_fugacity_i_dp__constT_n(rSatV, i, xN_flag);
        }
    } else {
        throw ValueError();
    }

    error_rms = r.norm();

    // Calculate derivatives along phase boundary;
    // Gernert thesis 3.96 and 3.97
    CoolPropDbl dQ_dPsat = 0, dQ_dTsat = 0;
    for (std::size_t i = 0; i < N; ++i) {
        dQ_dPsat += x[i]
                    * (MixtureDerivatives::dln_fugacity_coefficient_dp__constT_n(rSatL, i, xN_flag)
                       - MixtureDerivatives::dln_fugacity_coefficient_dp__constT_n(rSatV, i, xN_flag));
        dQ_dTsat += x[i]
                    * (MixtureDerivatives::dln_fugacity_coefficient_dT__constp_n(rSatL, i, xN_flag)
                       - MixtureDerivatives::dln_fugacity_coefficient_dT__constp_n(rSatV, i, xN_flag));
    }
    dTsat_dPsat = -dQ_dPsat / dQ_dTsat;
    dPsat_dTsat = -dQ_dTsat / dQ_dPsat;
}

void SaturationSolvers::newton_raphson_twophase::call(HelmholtzEOSMixtureBackend& HEOS, newton_raphson_twophase_options& IO) {
    int iter = 0;

    if (get_debug_level() > 9) {
        std::cout << " NRsat::call:  p" << IO.p << " T" << IO.T << " dl" << IO.rhomolar_liq << " dv" << IO.rhomolar_vap << '\n';
    }

    // Reset all the variables and resize
    pre_call();

    rhomolar_liq = IO.rhomolar_liq;
    rhomolar_vap = IO.rhomolar_vap;
    T = IO.T;
    p = IO.p;
    imposed_variable = IO.imposed_variable;
    x = IO.x;
    y = IO.y;
    z = IO.z;
    beta = IO.beta;

    // The unknowns are ln K_i (N of them) and the imposed-variable partner (T or p): N+1.
    //
    // The compositions are RECONSTRUCTED from K rather than solved for:
    //     D_i = (1-beta) + beta K_i,   x_i = z_i / D_i,   y_i = K_i x_i
    // so (1-beta) x_i + beta y_i = z_i identically at every iterate -- the overall mass balance
    // is a property of the parameterization, not a residual driven to zero.  That matters
    // because a mass-balance row cannot determine a trace composition: solving it for y_i
    // amplifies the relative error in x_i by ((1-beta)/beta)/K_i, which reaches 1.3e13 for a
    // heavy trace component (Pentane at 91 K, K ~ 7e-13).  Carrying x and y as unknowns
    // instead -- with or without eliminating one of them -- leaves that amplification in the
    // system and floors the residual above the convergence gate (GH #3372).
    //
    // D_i is a sum of non-negative terms for beta in [0,1] and K_i > 0, so no cancellation is
    // possible in it: a tiny x_i arrives by division, a tiny y_i by multiplication, and both
    // keep full relative precision.  Measured against the (x, y) form on
    // Nitrogen&Methane&Ethane&Butane&Pentane at 3 bar, this drops cond(J) from ~4.5e15 to
    // ~1e3 and converges in 2-5 iterations at every Q in [0.1, 0.9].
    this->N = z.size();
    x.resize(N);
    y.resize(N);
    r.resize(N + 1);
    J.resize(N + 1, N + 1);
    err_rel.resize(N + 1);

    // Seed ln K from the incoming composition guess.  K is held (not ln K) so the Newton step
    // applies multiplicatively, K_i *= exp(tau * dw_i), which keeps K_i strictly positive for
    // any step size -- no damping is needed to preserve feasibility of the compositions.
    K.resize(N);
    for (std::size_t i = 0; i < N; ++i) {
        if (!(x[i] > 0) || !(y[i] > 0)) {
            throw ValueError(format("newton_raphson_twophase::call needs a strictly positive composition seed (x[%d] = %g, y[%d] = %g)",
                                    static_cast<int>(i), static_cast<double>(x[i]), static_cast<int>(i), static_cast<double>(y[i])));
        }
        K[i] = y[i] / x[i];
    }

    // Hold a pointer to the backend
    this->HEOS = &HEOS;

    do {
        // Build the Jacobian and residual vectors
        build_arrays();

        // A previous step may have left the composition/density infeasible, making the
        // fugacity (hence the residual) non-finite.  Fail loudly so the caller falls back
        // to the blind solver, rather than letting "NaN > tol == false" silently exit the
        // loop and return a stale, unconverged state (GH #3192 follow-up).
        if (!ValidNumber(error_rms)) {
            throw ValueError("newton_raphson_twophase::call produced a non-finite residual");
        }

        // Solve for the step; v holds [delta(ln K_0) .. delta(ln K_{N-1}), delta(spec)]
        Eigen::VectorXd v = J.colPivHouseholderQr().solve(-r);

        // The compositions cannot leave the simplex regardless of step size -- they are
        // reconstructed from K, and K_i stays positive under a multiplicative update -- so the
        // damping here is only about step SIZE, not feasibility.  Cap the ln K step so a wild
        // early iterate cannot jump many decades in K (which would land the density solve on a
        // different root), and cap the imposed-variable step in relative terms.
        double tau = 1.0;
        const double max_dlnK = 2.0;      // at most ~e^2 change in K per iteration
        const double max_rel_spec = 0.2;  // at most 20% change in T (or p) per iteration
        for (std::size_t i = 0; i < N; ++i) {
            const double d = std::abs(v[i]);
            if (d > max_dlnK) {
                tau = std::min(tau, max_dlnK / d);
            }
        }
        {
            const double spec = (imposed_variable == newton_raphson_twophase_options::P_IMPOSED) ? T : p;
            const double d = std::abs(v[N]);
            if (d > max_rel_spec * spec) {
                tau = std::min(tau, max_rel_spec * spec / d);
            }
        }

        for (std::size_t i = 0; i < N; ++i) {
            const double dw = tau * v[i];
            err_rel[i] = dw;  // already a relative change: d(ln K_i) = dK_i / K_i
            K[i] *= exp(dw);
        }

        if (imposed_variable == newton_raphson_twophase_options::P_IMPOSED) {
            T += tau * v[N];
            err_rel[N] = tau * v[N] / T;
        } else if (imposed_variable == newton_raphson_twophase_options::T_IMPOSED) {
            p += tau * v[N];
            err_rel[N] = tau * v[N] / p;
        } else {
            throw ValueError("invalid imposed_variable");
        }

        // Stop only when the LARGEST relative change is small (maxCoeff, not minCoeff: a
        // single near-stationary variable must not terminate the iteration prematurely).
        min_rel_change = err_rel.cwiseAbs().maxCoeff();
        iter++;

        if (iter == IO.Nstep_max) {
            throw ValueError(format("newton_raphson_twophase::call reached max number of iterations [%d]", IO.Nstep_max));
        }
    } while (this->error_rms > 1e-9 && min_rel_change > 1000 * DBL_EPSILON && iter < IO.Nstep_max);

    // Refresh the residual at the final iterate (this also leaves SatL/SatV holding the
    // converged state) and require genuine convergence; otherwise signal failure so the
    // caller can fall back to the blind solver instead of returning the last guess.
    build_arrays();
    if (!ValidNumber(error_rms) || error_rms > 1e-7) {
        throw ValueError(format("newton_raphson_twophase::call did not converge (error_rms = %g)", static_cast<double>(error_rms)));
    }

    // Reject the trivial solution.  At K_i == 1 the reconstruction gives x == y == z, so both
    // phases are the SAME state: every iso-fugacity residual is 0 because ln phi^L == ln phi^V,
    // and Rachford-Rice is 0 because every (K_i - 1) is.  error_rms is therefore 0 and the gate
    // above passes while SatL and SatV describe one phase.  Nothing else here rules it out --
    // the last Jacobian column is identically zero at that point and colPivHouseholderQr
    // silently zeroes the null-space components rather than raising.  A genuine split has at
    // least one component partitioning measurably.  The threshold is deliberately loose: near a
    // mixture critical point every K_i legitimately approaches 1, so a tight bound would reject
    // real splits.  (A rhomolar_liq > rhomolar_vap test is NOT used for the same reason -- the
    // two roots legitimately converge there.)
    double max_abs_lnK = 0;
    for (std::size_t i = 0; i < N; ++i) {
        max_abs_lnK = std::max(max_abs_lnK, std::abs(log(static_cast<double>(K[i]))));
    }
    if (!(max_abs_lnK > 1e-6)) {
        throw ValueError(
          format("newton_raphson_twophase::call converged to the trivial solution (max|ln K| = %g, both phases identical)", max_abs_lnK));
    }

    // sum(x) = 1 and sum(y) = 1 are solved for -- that is what the Rachford-Rice row does --
    // rather than imposed by construction, so they hold only to the convergence tolerance.
    // Normalize and then RE-EVALUATE both phases: the compositions this flash publishes are
    // read from SatL/SatV by calc_mole_fractions_liquid/vapor, not from IO, and the enthalpies
    // and densities below come from those same backends.  Normalizing IO alone would leave the
    // published state on the un-normalized composition and the correction invisible.
    //
    // This perturbs the (otherwise identical) mass balance by O(|sum(x) - 1|), which the
    // convergence gate bounds and which measures ~1e-14 in practice.
    const CoolPropDbl sum_x_final = std::accumulate(x.begin(), x.end(), static_cast<CoolPropDbl>(0.0));
    const CoolPropDbl sum_y_final = std::accumulate(y.begin(), y.end(), static_cast<CoolPropDbl>(0.0));
    if (!(sum_x_final > 0) || !(sum_y_final > 0)) {
        throw ValueError(format("newton_raphson_twophase::call produced a non-positive composition sum (sum_x = %g, sum_y = %g)",
                                static_cast<double>(sum_x_final), static_cast<double>(sum_y_final)));
    }
    for (std::size_t i = 0; i < N; ++i) {
        x[i] /= sum_x_final;
        y[i] /= sum_y_final;
    }
    HEOS.SatL->set_mole_fractions(x);
    HEOS.SatL->update_TP_guessrho(T, p, rhomolar_liq);
    rhomolar_liq = HEOS.SatL->rhomolar();
    HEOS.SatV->set_mole_fractions(y);
    HEOS.SatV->update_TP_guessrho(T, p, rhomolar_vap);
    rhomolar_vap = HEOS.SatV->rhomolar();

    IO.Nsteps = iter;
    IO.p = p;
    IO.x = x;  // Mole fractions in liquid
    IO.y = y;  // Mole fractions in vapor
    IO.T = T;
    IO.rhomolar_liq = rhomolar_liq;
    IO.rhomolar_vap = rhomolar_vap;
    IO.hmolar_liq = HEOS.SatL.get()->hmolar();
    IO.hmolar_vap = HEOS.SatV.get()->hmolar();
    IO.smolar_liq = HEOS.SatL.get()->smolar();
    IO.smolar_vap = HEOS.SatV.get()->smolar();
}

void SaturationSolvers::newton_raphson_twophase::build_arrays() {
    // References to the classes for concision
    HelmholtzEOSMixtureBackend &rSatL = *(HEOS->SatL.get()), &rSatV = *(HEOS->SatV.get());

    // Defensive: every one of the (N+1)^2 entries is written explicitly below, so this is
    // currently redundant.  It is kept because Eigen::resize() does not zero storage, and a
    // future row or column that is only written conditionally would otherwise read
    // uninitialized memory straight into the Newton solve -- which is exactly what happened
    // when the beta-constraint rows left their off-diagonal entries untouched (GH #3192
    // follow-up).
    J.setZero();

    // Step 0:
    // -------
    // Reconstruct both compositions from the current K.  D_i is a sum of non-negative terms
    // (beta in [0,1], K_i > 0), so this is cancellation-free at both extremes: a tiny x_i comes
    // out of the division, a tiny y_i out of the product, and (1-beta)x_i + beta*y_i = z_i
    // holds identically.
    for (std::size_t i = 0; i < N; ++i) {
        const CoolPropDbl D = (1 - beta) + beta * K[i];
        x[i] = z[i] / D;
        y[i] = K[i] * x[i];
    }

    rSatL.set_mole_fractions(x);
    rSatV.set_mole_fractions(y);

    //std::vector<CoolPropDbl> &x = rSatL.get_mole_fractions();
    //std::vector<CoolPropDbl> &y = rSatV.get_mole_fractions();

    rSatL.update_TP_guessrho(T, p, rhomolar_liq);
    rhomolar_liq = rSatL.rhomolar();
    rSatV.update_TP_guessrho(T, p, rhomolar_vap);
    rhomolar_vap = rSatV.rhomolar();

    // For diagnostic purposes calculate the pressures (no derivatives are evaluated)
    CoolPropDbl p_liq = rSatL.p();
    CoolPropDbl p_vap = rSatV.p();
    p = 0.5 * (p_liq + p_vap);

    // Step 2:
    // -------
    // Build the residual vector and the Jacobian matrix

    // x and y are reconstructed from K rather than being free variables, but the fugacity
    // derivatives below are still taken with respect to the individual mole fractions, so they
    // are the XN_INDEPENDENT ones.  (dln_fugacity_coefficient_dxj__constT_p_xi threads the flag
    // through; the ideal term that used to ignore it lives in dln_fugacity_dxj, not here.)
    x_N_dependency_flag xN_flag = XN_INDEPENDENT;

    // Residuals:
    //   [0 .. N-1]  iso-fugacity in ln K form   ln K_i - (ln phi_i^L - ln phi_i^V)
    //   [N]         Rachford-Rice               sum_i z_i (K_i - 1) / D_i   ( = sum y - sum x)
    // The overall mass balance is absent by construction (see call()).  Rachford-Rice is the
    // closure condition: combined with (1-beta) sum(x) + beta sum(y) = sum(z) = 1 it forces
    // sum(x) = sum(y) = 1.  Both blocks are dimensionless and O(1), so error_rms weights them
    // comparably -- unlike the mass-balance form, where the trace-component rows were O(z_i).
    std::vector<CoolPropDbl> lnphi_liq(N), lnphi_vap(N);
    CoolPropDbl rachford_rice = 0;
    for (std::size_t i = 0; i < N; ++i) {
        lnphi_liq[i] = MixtureDerivatives::ln_fugacity_coefficient(rSatL, i, xN_flag);
        lnphi_vap[i] = MixtureDerivatives::ln_fugacity_coefficient(rSatV, i, xN_flag);
        r[i] = log(K[i]) - (lnphi_liq[i] - lnphi_vap[i]);
        const CoolPropDbl D = (1 - beta) + beta * K[i];
        rachford_rice += z[i] * (K[i] - 1) / D;
    }
    r[N] = rachford_rice;

    // Composition sensitivities to ln K.  D_i depends on K_i alone, so these are diagonal:
    //   dx_i/dlnK_j = -delta_ij x_i beta K_i / D_i
    //   dy_i/dlnK_j =  delta_ij y_i (1 - beta K_i / D_i)
    std::vector<CoolPropDbl> dx_dlnK(N), dy_dlnK(N);
    for (std::size_t j = 0; j < N; ++j) {
        const CoolPropDbl D = (1 - beta) + beta * K[j];
        dx_dlnK[j] = -x[j] * beta * K[j] / D;
        dy_dlnK[j] = y[j] * (1 - beta * K[j] / D);
    }

    // Iso-fugacity rows.  d(ln K_i)/d(ln K_j) = delta_ij; the fugacity-coefficient terms pick
    // up the composition sensitivities above through the chain rule, which stays diagonal in j.
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = 0; j < N; ++j) {
            const CoolPropDbl dlnphiL = MixtureDerivatives::dln_fugacity_coefficient_dxj__constT_p_xi(rSatL, i, j, xN_flag);
            const CoolPropDbl dlnphiV = MixtureDerivatives::dln_fugacity_coefficient_dxj__constT_p_xi(rSatV, i, j, xN_flag);
            J(i, j) = (i == j ? 1.0 : 0.0) - (dlnphiL * dx_dlnK[j] - dlnphiV * dy_dlnK[j]);
        }

        // At fixed composition ln f_i = ln x_i + ln phi_i + ln p, so d(ln f_i)/dT|_{p,n} is
        // d(ln phi_i)/dT and the existing helper is the right quantity here.
        if (imposed_variable == newton_raphson_twophase_options::P_IMPOSED) {
            J(i, N) = -(MixtureDerivatives::dln_fugacity_i_dT__constp_n(rSatL, i, xN_flag)
                        - MixtureDerivatives::dln_fugacity_i_dT__constp_n(rSatV, i, xN_flag));
        } else if (imposed_variable == newton_raphson_twophase_options::T_IMPOSED) {
            J(i, N) = -(MixtureDerivatives::dln_fugacity_i_dp__constT_n(rSatL, i, xN_flag)
                        - MixtureDerivatives::dln_fugacity_i_dp__constT_n(rSatV, i, xN_flag));
        } else {
            throw ValueError();
        }
    }

    // Rachford-Rice row.  d/dlnK_j [ z_j (K_j - 1)/D_j ] = z_j K_j [D_j - beta(K_j - 1)]/D_j^2,
    // and D_j - beta(K_j - 1) = (1-beta) + beta K_j - beta K_j + beta = 1.  No T/p dependence:
    // the residual is a function of K, beta and z only.
    for (std::size_t j = 0; j < N; ++j) {
        const CoolPropDbl D = (1 - beta) + beta * K[j];
        J(N, j) = z[j] * K[j] / (D * D);
    }
    J(N, N) = 0.0;

    error_rms = r.norm();  // Square-root (The R in RMS)
}

class RachfordRiceResidual : public FuncWrapper1DWithDeriv
{
   private:
    const std::vector<double>&z, &lnK;

   public:
    RachfordRiceResidual(const std::vector<double>& z, const std::vector<double>& lnK) : z(z), lnK(lnK) {};
    double call(double beta) override {
        return FlashRoutines::g_RachfordRice(z, lnK, beta);
    }
    double deriv(double beta) override {
        return FlashRoutines::dgdbeta_RachfordRice(z, lnK, beta);
    }
};

// Solve the Rachford-Rice residual  sum_i z_i (K_i - 1) / (1 - beta + beta K_i) = 0
// for beta on [0, 1] by bisection.  The caller ensures the residual does not change
// sign in the wrong direction (residual >= 0 at beta = 0 and <= 0 at beta = 1); the
// residual is strictly decreasing with no interior pole (1 + beta (K_i - 1) > 0 for
// K_i > 0 and beta in [0, 1]), so bisection converges to the (possibly boundary) root.
// Used in place of the double-typed RachfordRiceResidual + Brent so the
// CoolPropDbl (incl. long-double) build is type-consistent and no solver throws here.
static CoolPropDbl rachford_rice_beta_bisect(const std::vector<CoolPropDbl>& z, const std::vector<CoolPropDbl>& K) {
    CoolPropDbl a = 0.0, b = 1.0;
    for (int it = 0; it < 100; ++it) {
        CoolPropDbl beta = 0.5 * (a + b);
        CoolPropDbl g = 0;
        for (std::size_t i = 0; i < z.size(); ++i)
            g += z[i] * (K[i] - 1.0) / (1.0 - beta + beta * K[i]);
        if (g > 0)
            a = beta;  // residual is decreasing: g > 0 means beta is too small
        else
            b = beta;
    }
    return 0.5 * (a + b);
}

void SaturationSolvers::successive_substitution_guessrho(HelmholtzEOSMixtureBackend& HEOS, std::vector<CoolPropDbl>& x, std::vector<CoolPropDbl>& y,
                                                         CoolPropDbl& rhomolar_liq, CoolPropDbl& rhomolar_vap, const std::vector<CoolPropDbl>& z,
                                                         int num_steps, double tol) {
    // Successive-substitution refinement of a two-phase guess at fixed (T, p).
    // Adapted from jakobreichert's PR #2720: re-solve each phase density near its
    // current guess, recompute K from the fugacity-coefficient ratio, and re-split
    // via Rachford-Rice.
    const std::size_t N = z.size();
    std::vector<CoolPropDbl> lnK(N, 0.0), K(N);
    for (int ss = 0; ss < num_steps; ++ss) {
        // Preserve the current (last-good) densities so a bad density root this step can be
        // rolled back: update_TP_guessrho overwrites rhomolar_liq/vap before the finite check
        // below, and on !finite the caller's Newton solver must still receive a valid seed.
        const CoolPropDbl rho_liq_prev = rhomolar_liq, rho_vap_prev = rhomolar_vap;
        HEOS.SatL->set_mole_fractions(x);
        HEOS.SatL->update_TP_guessrho(HEOS.T(), HEOS.p(), rhomolar_liq);
        HEOS.SatV->set_mole_fractions(y);
        HEOS.SatV->update_TP_guessrho(HEOS.T(), HEOS.p(), rhomolar_vap);
        rhomolar_liq = HEOS.SatL->rhomolar();
        rhomolar_vap = HEOS.SatV->rhomolar();

        CoolPropDbl g0 = 0, g1 = 0, max_lnK_change = 0;
        bool finite = true;
        for (std::size_t i = 0; i < N; ++i) {
            CoolPropDbl lnK_new = log(HEOS.SatL->fugacity_coefficient(i) / HEOS.SatV->fugacity_coefficient(i));
            if (!ValidNumber(lnK_new)) {
                finite = false;
                break;
            }
            max_lnK_change = std::max(max_lnK_change, std::abs(lnK_new - lnK[i]));
            lnK[i] = lnK_new;
            K[i] = exp(lnK[i]);
            if (!ValidNumber(K[i])) {  // exp overflow at an extreme lnK -> step is unusable
                finite = false;
                break;
            }
            g0 += z[i] * (K[i] - 1.0);
            g1 += z[i] * (1.0 - 1.0 / K[i]);
        }
        // A non-finite fugacity coefficient (e.g. a bad density root) makes this SS step
        // meaningless; restore the last-good densities (x/y are not yet updated this step) and
        // stop, so the Newton solver receives the last valid x/y/rho.
        if (!finite) {
            rhomolar_liq = rho_liq_prev;
            rhomolar_vap = rho_vap_prev;
            break;
        }

        CoolPropDbl beta;
        if (g0 < 0)
            beta = 0;
        else if (g1 > 0)
            beta = 1;
        else
            beta = rachford_rice_beta_bisect(z, K);
        x_and_y_from_K(beta, K, z, x, y);
        normalize_vector(x);
        normalize_vector(y);

        if (ss > 0 && max_lnK_change < tol) break;
    }
}

bool SaturationSolvers::guess_split_from_wilson(HelmholtzEOSMixtureBackend& HEOS, std::vector<CoolPropDbl>& x, std::vector<CoolPropDbl>& y,
                                                CoolPropDbl& rhomolar_liq, CoolPropDbl& rhomolar_vap, const std::vector<CoolPropDbl>& z,
                                                CoolPropDbl T, CoolPropDbl p, int num_steps, bool require_bracket) {
    // Seed a two-phase guess from the ideal (Wilson) K-factor estimate and refine it by successive
    // substitution.  Returns false when the Wilson estimate does not bracket a two-phase Rachford-Rice
    // root (the feed is outside its ideal bubble/dew points; skipped when require_bracket is false),
    // when a phase density cannot be obtained, or when the refinement collapses to the trivial
    // (x == y) root.  May still throw from Wilson_lnK_factor; the blind-flash caller treats any throw
    // as "not two-phase" and falls back to the single-phase path.  Used to cross-check a "stable"
    // stability verdict near a phase boundary, e.g. cubic mixtures at high vapor fraction near the
    // dew point (CoolProp-zgpy).  Wide-boiling mixtures whose incipient phase is small and nearly pure
    // are handled by the stability test's near-pure trial phases instead (check_stability_michelsen),
    // not here: a speculative near-pure split attempt on every "stable" state doubled the PT-flash
    // time of natural gas (Kmax/Kmin > 1e3 at low T) for no benefit at genuinely single-phase states.
    const std::size_t N = z.size();
    std::vector<CoolPropDbl> K(N), lnK(N);
    CoolPropDbl g0 = 0, g1 = 0;
    for (std::size_t i = 0; i < N; ++i) {
        lnK[i] = Wilson_lnK_factor(HEOS, T, p, i);
        if (!ValidNumber(lnK[i])) return false;
        K[i] = exp(lnK[i]);
        if (!ValidNumber(K[i])) return false;  // exp overflow at an extreme lnK -> no usable estimate
        g0 += z[i] * (K[i] - 1.0);             // Rachford-Rice residual at beta = 0
        g1 += z[i] * (1.0 - 1.0 / K[i]);       // Rachford-Rice residual at beta = 1
    }
    // Two-phase iff the residual changes sign on (0, 1): g0 > 0 (z above its bubble
    // point) AND g1 < 0 (z below its dew point).  When require_bracket is false the
    // caller (a non-conclusive stability verdict) forces an attempt even though the
    // IDEAL Wilson estimate places the feed outside (0, 1); the EOS-based SS refinement
    // below then decides, and the flash's verify/fallback rejects it if it does not
    // converge to a genuine equilibrium split.
    const bool bracketed = (g0 > 0 && g1 < 0);
    if (require_bracket && !bracketed) return false;

    CoolPropDbl beta = bracketed ? rachford_rice_beta_bisect(z, K) : 0.5;
    x.resize(N);
    y.resize(N);
    x_and_y_from_K(beta, K, z, x, y);
    normalize_vector(x);
    normalize_vector(y);

    // Density guesses at the (heavy-rich) liquid and (light-rich) vapor compositions -- NOT the
    // feed, whose single (vapor) root at high vapor fraction would collapse the split to the
    // trivial solution.  A density-solver failure means no usable seed: report "no split".
    try {
        HEOS.SatL->set_mole_fractions(x);
        rhomolar_liq = HEOS.SatL->solver_rho_Tp_global(T, p, HEOS.SatL->calc_rhomolar_max_bound());
        HEOS.SatV->set_mole_fractions(y);
        rhomolar_vap = HEOS.SatV->solver_rho_Tp_global(T, p, HEOS.SatV->calc_rhomolar_max_bound());
    } catch (const CoolProp::CoolPropBaseError&) {
        return false;
    }
    if (!ValidNumber(rhomolar_liq) || rhomolar_liq <= 0 || !ValidNumber(rhomolar_vap) || rhomolar_vap <= 0) return false;

    try {
        successive_substitution_guessrho(HEOS, x, y, rhomolar_liq, rhomolar_vap, z, num_steps);
    } catch (const CoolProp::CoolPropBaseError&) {
        return false;
    }
    // A refinement that collapsed to the trivial x == y == z root is no split; reject it here
    // rather than leave it to the flash's (more expensive) verify.
    CoolPropDbl spread = 0;
    for (std::size_t i = 0; i < N; ++i)
        spread = std::max(spread, std::abs(x[i] - y[i]));
    return ValidNumber(spread) && spread >= 1e-6;
}

void StabilityRoutines::StabilityEvaluationClass::trial_compositions() {

    x.resize(z.size());
    y.resize(z.size());
    lnK.resize(z.size());
    K.resize(z.size());
    double g0 = 0, g1 = 0, beta = -1;

    for (int i = 0; i < static_cast<int>(z.size()); ++i) {
        // Calculate the K-factor
        if (m_T < 0 && m_p < 0) {
            // Using T&P from the class
            lnK[i] = SaturationSolvers::Wilson_lnK_factor(HEOS, HEOS.T(), HEOS.p(), i);
        } else {
            // Using specified T&P
            lnK[i] = SaturationSolvers::Wilson_lnK_factor(HEOS, m_T, m_p, i);
        }
        K[i] = exp(lnK[i]);
        g0 += z[i] * (K[i] - 1);      // The summation for beta = 0
        g1 += z[i] * (1 - 1 / K[i]);  // The summation for beta = 1
    }
    // Copy K-factors for later use
    K0 = K;
    // Now see what to do about the g(0) and g(1) values
    // -----
    //
    if (g0 < 0) {
        beta = 0;  // Assumed to be at bubble-point temperature
    } else if (g1 > 0) {
        beta = 1;  // Assumed to be at the dew-point temperature
    } else {
        // Need to iterate to find beta that makes g of Rachford-Rice zero
        RachfordRiceResidual resid(z, lnK);
        beta = Brent(resid, 0, 1, DBL_EPSILON, 1e-10, 100);
    }
    // Get the compositions from given value for beta, K, z
    SaturationSolvers::x_and_y_from_K(beta, K, z, x, y);
    normalize_vector(x);
    normalize_vector(y);
    if (debug) {
        std::cout << format("1) T: %g p: %g beta: %g\n", HEOS.T(), HEOS.p(), beta);
    }
}
void StabilityRoutines::StabilityEvaluationClass::successive_substitution(int num_steps) {
    // ----
    // Do a few steps of successive substitution
    // ----

    HEOS.SatL->set_mole_fractions(x);
    HEOS.SatL->calc_reducing_state();
    HEOS.SatV->set_mole_fractions(y);
    HEOS.SatV->calc_reducing_state();

    if (debug) {
        std::cout << format("2) SS1: i beta K x y rho' rho''\n");
    }
    for (int step_count = 0; step_count < num_steps; ++step_count) {
        // Set the composition
        HEOS.SatL->set_mole_fractions(x);
        HEOS.SatV->set_mole_fractions(y);
        HEOS.SatL->calc_reducing_state();
        HEOS.SatV->calc_reducing_state();

        this->rho_TP_global();

        // Calculate the new K-factors from the fugacity coefficients
        double g0 = 0, g1 = 0;
        for (std::size_t i = 0; i < z.size(); ++i) {
            lnK[i] = log(HEOS.SatL->fugacity_coefficient(i) / HEOS.SatV->fugacity_coefficient(i));
            K[i] = exp(lnK[i]);
            g0 += z[i] * (K[i] - 1);      // The summation for beta = 0
            g1 += z[i] * (1 - 1 / K[i]);  // The summation for beta = 1
        }
        RachfordRiceResidual resid(z, lnK);
        if (g0 < 0) {
            beta = 0;
        } else if (g1 > 0) {
            beta = 1;
        } else {
            // Need to iterate to find beta that makes g of Rachford-Rice zero
            beta = Brent(resid, 0, 1, DBL_EPSILON, 1e-10, 100);
        }

        // Get the compositions from given values for beta, K, z
        SaturationSolvers::x_and_y_from_K(beta, K, z, x, y);
        normalize_vector(x);
        normalize_vector(y);
        if (debug) {
            std::cout << format("2) %d %g %s %s %s %g %g\n", step_count, beta, vec_to_string(K, "%0.6f").c_str(), vec_to_string(x, "%0.6f").c_str(),
                                vec_to_string(y, "%0.6f").c_str(), rhomolar_liq, rhomolar_vap);
        }
    }
}
/**
 * @brief Performs a rigorous Tangent Plane Distance (TPD) stability analysis
 *
 * This implementation follows Michelsen (1982a) and uses the Sum(Y) > 1 criterion
 * to identify instability. It is designed to be EoS-agnostic and robust for
 * multicomponent HEOS mixtures.
 *
 * @see Michelsen, M. L. (1982). "The isothermal flash problem. Part I. Stability." 
 *      Fluid Phase Equilibria, 9(1), 1-19.
 */
void StabilityRoutines::StabilityEvaluationClass::check_stability() {
    if (use_michelsen) {
        check_stability_michelsen();
    } else {
        check_stability_legacy();
    }
}

// Solve a trial phase's density at fixed (T, p) for its current composition, WARM-STARTED
// from the previous root (rho_warm).  The stability TPD trajectory moves the composition
// gradually, so the stable density root tracks continuously; a local Newton from the prior
// root (update_TP_guessrho) reaches it in a few EOS evaluations, vs the full spinodal scan
// + double Brent solve of solver_rho_Tp_global.  Falls back to the global solver on the
// first call (rho_warm <= 0), or if the warm solve fails or returns a non-physical root,
// so the stable-root contract is preserved and the throw-on-total-failure contract (which
// callers rely on) is unchanged.  Updates the backend state and rho_warm to the new root.
// True when the state currently loaded in `phase` sits on a mechanically stable branch (dp/drho > 0).
static bool mechanically_stable(HelmholtzEOSMixtureBackend& phase) {
    const CoolPropDbl dpdrho = phase.first_partial_deriv(iP, iDmolar, iT);
    return ValidNumber(dpdrho) && dpdrho > 0;
}

// True when every fugacity coefficient of the state loaded in phase is finite and positive.  A local Newton can
// converge onto a non-physical state that still reproduces p with dp/drho > 0 -- seen for a near-pure n-pentane
// stability trial at 110 K (GERG-2008, far below its triple point): dp/drho ~ 7.5e13, phi_i = 0 and inf -- and its
// non-finite ln(phi) then poisons the trial composition with NaN (COO-111 residual).
static bool finite_fugacity_coefficients(HelmholtzEOSMixtureBackend& phase) {
    for (std::size_t i = 0; i < phase.get_mole_fractions().size(); ++i) {
        const CoolPropDbl phi = phase.fugacity_coefficient(i);
        if (!ValidNumber(phi) || !(phi > 0) || !ValidNumber(std::log(phi))) return false;
    }
    return true;
}

// The lowest-Gibbs, mechanically stable root among the two phase-specified solves (liquid and gas imposed,
// each scoped so `phase` keeps its own imposed phase) that also reproduces the target pressure; -1 when
// neither solve yields one.  Leaves `phase` at an unspecified state.
static CoolPropDbl lowest_gibbs_phase_specified_root(HelmholtzEOSMixtureBackend& phase, CoolPropDbl T, CoolPropDbl p) {
    CoolPropDbl best = -1, g_best = HUGE_VAL;
    for (const phases ph : {iphase_liquid, iphase_gas}) {
        try {
            CoolPropDbl r;
            {
                const ScopedImposedPhase imposed(phase, ph);
                r = phase.solver_rho_Tp(T, p);
            }
            if (!ValidNumber(r) || r <= 0) continue;
            phase.update_DmolarT_direct(r, T);
            if (!mechanically_stable(phase) || std::abs(phase.p() / p - 1.0) > 1e-6) continue;
            const CoolPropDbl g = phase.gibbsmolar();
            if (ValidNumber(g) && g < g_best) {
                g_best = g;
                best = r;
            }
        } catch (const CoolProp::CoolPropBaseError&) {  // NOLINT(bugprone-empty-catch)
            // this phase-specified root is unavailable; the other is still tried
        }
    }
    return best;
}

// solver_rho_Tp_global, guarded for the stability test (GitHub #3448 -- remove once the global solver
// itself only returns lowest-Gibbs, mechanically stable roots): it can return the mechanically UNSTABLE middle
// root (dp/drho < 0) when calc_rhomolar_max_bound sits below the true liquid density -- e.g. near-pure
// water at 298 K, 1.6 bar, where the bound is ~42.6 kmol/m3 but liquid water is ~55.3 kmol/m3 and the
// "global" root is ~47.8 kmol/m3 on the unstable branch.  Fugacities evaluated there are meaningless
// (the near-pure water trial then reports tm = +0.11, "stable", for a feed that is two-phase).  In that
// case solve both phase-specified roots and keep the mechanically stable one with the lower Gibbs
// energy (the lowest-Gibbs-root contract the global solver is meant to honour).  Throws only where the
// global solver itself throws; with no better alternative it returns the global root unchanged.  Leaves
// `phase` at the returned root.
CoolPropDbl SaturationSolvers::solve_rho_Tp_global_stable(HelmholtzEOSMixtureBackend& phase, CoolPropDbl T, CoolPropDbl p, bool* replaced) {
    const CoolPropDbl rg = phase.solver_rho_Tp_global(T, p, phase.calc_rhomolar_max_bound());
    phase.update_DmolarT_direct(rg, T);
    if (mechanically_stable(phase)) return rg;
    const CoolPropDbl best = lowest_gibbs_phase_specified_root(phase, T, p);
    // No mechanically stable alternative found (e.g. both phase-specified solves fail for a liquid-like
    // trial at 80 K): keep the global root, exactly as before this guard existed.  Throwing here instead
    // would turn the trial non-conclusive and flip a clean "stable" verdict to "uncertain" -- which forces
    // a speculative split attempt in the flash (seen: HEOS N2/C1/C2/C3 subcooled liquid at 80 K, 1 bar,
    // published as two-phase).  The guard replaces a root only with a mechanically stable one of lower
    // Gibbs energy among the roots it could solve.  For a TRIAL phase that can only lower tm towards its
    // true value; for the FEED it is not guaranteed to be the global minimum (if the lowest root's solve
    // throws, a metastable one may be kept), though it is never the unstable-branch root used before.
    const CoolPropDbl r = (best > 0) ? best : rg;
    phase.update_DmolarT_direct(r, T);
    if (replaced && best > 0) *replaced = true;  // only once the replacement root is actually loaded
    return r;
}

// guard_unstable_branch: also reject a mechanically unstable root, warm or global (see
// solve_rho_Tp_global_stable); used by the stability test and the phase-split solver's phase densities.
// max_jump: the largest relative density change still accepted as the SAME branch for the warm root.
static CoolPropDbl solve_trial_rho_warm(HelmholtzEOSMixtureBackend& phase, CoolPropDbl T, CoolPropDbl p, CoolPropDbl& rho_warm,
                                        bool guard_unstable_branch = false, bool* guard_replaced = nullptr, double max_jump = 2.0) {
    if (rho_warm > 0) {
        CoolPropDbl r = -1;
        bool warm_ok = false;
        try {
            phase.update_TP_guessrho(T, p, rho_warm);
            r = phase.rhomolar();
            // Accept the warm (local) root only if it is finite, positive, and has NOT
            // jumped branches.  The composition moves gradually along these trajectories,
            // so the stable root's density changes only slightly per step; a large jump
            // (the liquid and vapor branches differ by ~10x or more) signals the local
            // Newton landing on the OTHER, now-metastable branch after a spinodal crossing.
            // (Near the critical point the two branches merge, so a change below max_jump there is
            // genuinely the same root.)
            // The local root must also be mechanically stable: a warm start on (or Newton drifting
            // onto) the unstable middle branch would otherwise be carried along the trajectory.
            // And its fugacity coefficients must be finite and positive: a non-physical state can pass both
            // checks above (see finite_fugacity_coefficients); the global solve below then finds the real root.
            const bool same_branch = ValidNumber(r) && r > 0 && r < max_jump * rho_warm && r > rho_warm / max_jump;
            const bool mech_ok = !guard_unstable_branch || mechanically_stable(phase);
            warm_ok = same_branch && mech_ok && finite_fugacity_coefficients(phase);
            // A warm root the guard rejects for being mechanically unstable is a guard intervention just like
            // a replaced global root: the solve below lands on a different branch than the unguarded code.  A root
            // rejected only for non-finite fugacity coefficients is not: the unguarded code had no usable root
            // there either, so it does not mark the verdict as guard-dependent.
            if (guard_unstable_branch && same_branch && !mech_ok && guard_replaced) *guard_replaced = true;
        } catch (...) {
            warm_ok = false;  // warm solve threw -> fall back to the global solver below
        }
        if (warm_ok) {
            rho_warm = r;
            return r;
        }
    }
    // Cold start, branch jump, or warm-solve failure: re-confirm with the global,
    // lowest-Gibbs solver so a metastable root is never silently accepted.
    CoolPropDbl rg;
    if (guard_unstable_branch) {
        rg = SaturationSolvers::solve_rho_Tp_global_stable(phase, T, p, guard_replaced);
    } else {
        rg = phase.solver_rho_Tp_global(T, p, phase.calc_rhomolar_max_bound());
        phase.update_DmolarT_direct(rg, T);
    }
    rho_warm = rg;
    return rg;
}

// Guards the near-pure trials against spurious density roots.  The equations of state of CO2, water, methane, propane have
// mechanically stable roots near rho_c well below Tc (CO2: 1.03 to 1.07 rho_c around 0.93 Tc), inside the two-phase loop,
// with an absurdly low fugacity: a near-pure trial that lands there "finds" a split in an ordinary gas (He/CO2 at 283 K,
// 1 bar) with 1e-300 helium in the "liquid", and its Gibbs energy is even lower than that of the gas.  A pure component
// below its Tc has no phase between its saturated densities, estimated with Guggenheim's corresponding-states equation,
// rho/rho_c = 1 + 0.75 (1-Tr) +- 1.75 (1-Tr)^(1/3); for the liquid it exceeds the real one by at most 5 % for Ne, Ar, N2,
// CH4, CO2, water, propane and decane between 0.5 Tc and 0.999 Tc.  Halfway from rho_c to them leaves room for metastable
// states.  True for a mixture that is not nearly pure (below 99 %), above Tc, and for a cubic,
// which has no such roots and whose saturated and critical densities are not those of the real fluid.
bool StabilityRoutines::plausible_near_pure_density(const HelmholtzEOSMixtureBackend& HEOS, const std::vector<CoolPropDbl>& w, CoolPropDbl T,
                                                    CoolPropDbl rho, bool liquid_only) {
    if (!HEOS.can_have_spurious_density_roots()) return true;
    const auto it = std::max_element(w.begin(), w.end());
    if (it == w.end() || !(*it > 0.99)) return true;
    const auto i = static_cast<std::size_t>(it - w.begin());
    // -SRK, -PengRobinson, change_EOS: a cubic in this backend.  Not residual_replaced(), which XiangDeiters sets as well.
    if (HEOS.get_components()[i].EOS().alphar.cubic.enabled) return true;
    const double Tc = HEOS.get_fluid_constant(i, iT_critical), rhoc = HEOS.get_fluid_constant(i, irhomolar_critical);
    if (!(T < Tc) || !ValidNumber(rhoc) || !(rhoc > 0)) return true;
    const double theta = 1 - T / Tc, mean = 0.75 * theta, half_width = 1.75 * std::cbrt(theta);
    const bool liquid = rho > rhoc * (1 + 0.5 * (mean + half_width));
    const bool vapor = rho < rhoc * (1 + 0.5 * (mean - half_width));
    return liquid || (vapor && !liquid_only);
}

// True if every trial mole number Y_i is finite.  The TPD updates take exp(d_i - ln phi_i(y));
// at a spurious density root ln phi_i can be O(1e4) (e.g. the deep alpha^r well near delta ~ 1
// of GERG-2008 methane/ethane at 162.6 K, 12.2 MPa), and a GDEM extrapolation (factor up to 19)
// can push ln Y past the exp() range, so Y_i overflows and the normalized trial composition
// becomes NaN.  Such a trial cannot be continued; the callers treat it as non-conclusive.
static bool trial_moles_finite(const std::vector<CoolPropDbl>& Y) {
    CoolPropDbl sumY = 0;
    for (CoolPropDbl Yi : Y) {
        if (!ValidNumber(Yi)) return false;
        sumY += Yi;
    }
    return ValidNumber(sumY) && sumY > 0;
}

// True if density root r lies on the same branch as root rho_ref: within the factor the flash-first successive
// substitution and the phase-split solver use as their same-branch window (near the critical point the branches
// merge and every root counts as the same branch).  A non-positive r (no root recorded) counts as the same branch.
static bool on_same_branch(CoolPropDbl r, CoolPropDbl rho_ref) {
    constexpr double same_branch_ratio = 1.5;
    return !(r > 0) || (r < same_branch_ratio * rho_ref && r > rho_ref / same_branch_ratio);
}

// A Wilson trial phase evaluated on the density branch OPPOSITE to the feed's (COO-193).  The trials of
// check_stability_michelsen take the lowest-Gibbs root of the trial composition, which is the true tpd; but a
// trial that starts close to the feed then sits on the feed's own branch, where successive substitution
// collapses to the trivial solution, while the incipient phase is on the other branch.  Seen for CO2/ethane and
// R440A liquids, whose Wilson vapor trial (all K < 1, or nearly) starts on the liquid branch: at CO2/ethane
// 20/80, 207.3 K, 0.395 MPa the vapor-branch tpd of the equilibrium vapor is -0.036 while the trial reports
// "stable"; and for R507A vapor the mirror image.  Here the trial phase takes the root on the requested branch
// at every step.  A root other than the lowest-Gibbs one can only RAISE tm, so a negative tm on that branch
// still proves instability.
//
// The roots come from the Chebyshev all-roots solver only, never from a phase-imposed Newton solve: that can
// return a mechanically stable root in an alpha^r well that passes the pressure and stability checks below (R454B
// compressed liquid, 246 K, 20.4 MPa: tm = -1e12, then a published split into pure R32 and pure R1234yf).  When
// the solver cannot answer (disabled, outside its tables) the trial gives no evidence.  Successive substitution
// with one GDEM step, at most three tm evaluations: with no cap (and phase-imposed Newton roots as fallback), 231 of the
// 250 detections over 203 mixtures came within three.
// Returns true when tm < -tol; y_out is then the updated trial composition and rho_out the root of the last
// evaluated composition (a seed, as in the trial search).  `trial` is left with the last evaluated state.
static bool opposite_branch_trial(HelmholtzEOSMixtureBackend& trial, CoolPropDbl T, CoolPropDbl p, bool vapor_branch, CoolPropDbl rho_feed,
                                  const std::vector<CoolPropDbl>& ln_f_z, std::vector<CoolPropDbl> Y, std::vector<CoolPropDbl>& y_out,
                                  CoolPropDbl& rho_out) {
    constexpr int max_evaluations = 3;
    constexpr double tol = 1e-7;  // as the trial search's cntol
    const std::size_t N = Y.size();
    // the roots below come from the Chebyshev solver; the imposed phase only labels the state for the fugacity
    // evaluation (which needs a phase set) and is restored on every exit
    const ScopedImposedPhase imposed(trial, vapor_branch ? iphase_gas : iphase_liquid);
    std::vector<CoolPropDbl> y_norm(N), err(N);
    std::array<double, 2> esq_pair = {0, 0};
    int n_eval = 0;
    while (n_eval < max_evaluations) {
        for (int kk = 0; kk < 2 && n_eval < max_evaluations; ++kk) {
            if (!trial_moles_finite(Y)) return false;
            CoolPropDbl sumY = 0;
            for (std::size_t i = 0; i < N; ++i)
                sumY += Y[i];
            for (std::size_t i = 0; i < N; ++i)
                y_norm[i] = Y[i] / sumY;
            trial.set_mole_fractions(y_norm);
            const CoolPropDbl r = trial.solver_rho_Tp_cheb_branch(T, p, vapor_branch);
            // no certified root on that branch, or one not distinct from the feed's branch: no evidence
            if (!(r > 0) || !ValidNumber(r) || on_same_branch(r, rho_feed)) return false;
            try {
                trial.update_DmolarT_direct(r, T);
                if (!mechanically_stable(trial) || std::abs(trial.p() / p - 1.0) > 1e-6 || !finite_fugacity_coefficients(trial)) return false;
            } catch (const CoolProp::CoolPropBaseError&) {
                return false;
            }
            ++n_eval;
            CoolPropDbl tm = 1.0;  // modified TPD, as in the trial search
            double esq = 0;
            for (std::size_t i = 0; i < N; ++i) {
                const double ln_phi_y = std::log(trial.fugacity_coefficient(i));
                const double ln_Y_new = ln_f_z[i] - ln_phi_y;
                const double ln_Y_old = std::log(std::max(Y[i], 1e-300));
                const double diff = ln_Y_new - ln_Y_old;
                if (!ValidNumber(diff)) return false;
                err[i] = diff;
                esq += Y[i] * diff * diff;
                tm += Y[i] * (ln_Y_old + ln_phi_y - ln_f_z[i] - 1.0);
                Y[i] = std::exp(ln_Y_new);
            }
            if (!ValidNumber(tm)) return false;
            // These trials run only where the Wilson trials saw no instability, so the instabilities they find are
            // shallow: tm >= -0.22 for all 277 detections of this code over 203 mixtures (Chebyshev solver on).  A tm far below that comes from a root in
            // an alpha^r artifact region, not from an incipient phase: with phase-imposed Newton roots (before they
            // were dropped for certified ones) the detections below -1 -- tm -1.9 to -11 -- were all compressed
            // liquids or gases far from the dome.  Kept as a guard should a certified branch root ever land in such a
            // region (a high-density extremum pair inside the tables): no evidence.
            constexpr double tm_artifact = -1.0;
            if (tm < tm_artifact) return false;
            if (tm < -tol) {
                if (!trial_moles_finite(Y)) return false;
                CoolPropDbl sY = 0;
                for (std::size_t i = 0; i < N; ++i)
                    sY += Y[i];
                y_out.resize(N);
                for (std::size_t i = 0; i < N; ++i)
                    y_out[i] = Y[i] / sY;
                rho_out = r;
                return true;
            }
            esq_pair[kk] = esq;
        }
        // GDEM extrapolation, as in the trial search
        if (n_eval < max_evaluations && esq_pair[0] > 0) {
            double ratio = std::sqrt(esq_pair[1] / esq_pair[0]);
            if (!ValidNumber(ratio) || ratio < 0 || ratio >= 0.95) ratio = 0.95;
            const double factor = ratio / (1.0 - ratio);
            for (std::size_t i = 0; i < N; ++i)
                Y[i] = std::exp(std::log(std::max(Y[i], 1e-300)) + factor * err[i]);
        }
    }
    return false;
}

void StabilityRoutines::StabilityEvaluationClass::check_stability_michelsen() {
    const std::size_t N = z.size();
    CoolPropDbl the_T = (m_T > 0 && m_p > 0) ? m_T : HEOS.T();
    CoolPropDbl the_p = (m_T > 0 && m_p > 0) ? m_p : HEOS.p();
    _stable = true;
    _uncertain = false;
    _near_pure = false;
    _guard_replaced = false;
    _feed_guard_replaced = false;
    _flash_first = false;
    _opposite_branch = false;
    _has_iterating = false;
    _by_iterating = false;
    // The recorded split densities and vapor fraction belong to the verdict of THIS call only: the flash
    // re-runs the test on the same tester (the trial-search retry after a flash-first split failed), and
    // exits that do not record them (the minimizer exit) must not hand back the previous call's values.
    rhomolar_liq = -1;
    rhomolar_vap = -1;
    beta = -1;
    bool any_uncertain = false;  // a trial's minimize_tpd was non-conclusive (step/density fail, max-iter)

    // Evaluate feed fugacities: d_i = ln(z_i) + ln(phi_i(z))
    HEOS.SatL->set_mole_fractions(z);
    const CoolPropDbl rhomolar_reducing_feed = HEOS.SatL->rhomolar_reducing();  // SatL is reused for other compositions below
    CoolPropDbl rho_b;
    try {
        rho_b = SaturationSolvers::solve_rho_Tp_global_stable(*HEOS.SatL, the_T, the_p, &_feed_guard_replaced);
    } catch (...) {
        // solver_rho_Tp_global can fail for multiparameter mixtures when the pressure
        // lies between the spinodal pressures.  Fall back to SRK-seeded solver.  Scoped, so SatL gets its
        // construction-time LIQUID phase back even when this solve throws: a bare specify/unspecify pair
        // left SatL with a GAS (on a throw) or no imposed phase, changing every later flash on this
        // backend (N2/C1/C2/nC4/nC5: two-phase states published single-phase after one such throw).
        const ScopedImposedPhase gas_feed(*HEOS.SatL, iphase_gas);
        rho_b = HEOS.SatL->solver_rho_Tp(the_T, the_p);
    }
    HEOS.SatL->update_DmolarT_direct(rho_b, the_T);

    std::vector<CoolPropDbl> ln_f_z(N);
    for (std::size_t i = 0; i < N; ++i) {
        if (z[i] > 0)
            ln_f_z[i] = std::log(z[i]) + std::log(HEOS.SatL->fugacity_coefficient(i));
        else
            ln_f_z[i] = -1e30;  // Effectively -inf for absent components
    }

    // Build two trial compositions from Wilson K-factors ([Michelsen1982a] Eq. 28):
    //   K_i = (Pc_i/P) * exp(5.373*(1+omega_i)*(1-Tc_i/T))
    std::vector<CoolPropDbl> yV(N), xL(N), K_wilson(N);
    std::size_t imin = 0, imax = 0;  // least / most volatile present components (Wilson K)
    CoolPropDbl Kmin = HUGE_VAL, Kmax = 0, g0 = 0, g1 = 0;
    for (std::size_t i = 0; i < N; ++i) {
        double Ki = std::exp(SaturationSolvers::Wilson_lnK_factor(HEOS, the_T, the_p, i));
        K_wilson[i] = Ki;
        yV[i] = z[i] * Ki;
        xL[i] = z[i] / Ki;
        if (z[i] > 0 && ValidNumber(Ki) && Ki > 0) {
            if (Ki < Kmin) {
                Kmin = Ki;
                imin = i;
            }
            if (Ki > Kmax) {
                Kmax = Ki;
                imax = i;
            }
            g0 += z[i] * (Ki - 1.0);        // Rachford-Rice residual at beta = 0
            g1 += z[i] * (1.0 - 1.0 / Ki);  // Rachford-Rice residual at beta = 1
        }
    }

    // --- Flash first: a few successive-substitution steps of the two-phase flash before the trial search ---
    // [Michelsen1982b]; Gernert, Jaeger & Span, FPE 375 (2014) Sec. 3.1, steps 1-3; ThermoPack's
    // twoPhaseTPflash.  When the ideal (Wilson) estimate brackets a two-phase root, iterate the split
    // itself: solve Rachford-Rice, evaluate the liquid on SatL (liquid imposed) and the vapor on SatV
    // (gas imposed) with the guarded density solves, and update K from the fugacity-coefficient ratio.
    // If, after these steps, the split lowers the Gibbs energy -- dG/nRT = (1-beta) tpd(x) + beta tpd(y)
    // < 0 -- or either phase alone has a negative tangent plane distance, the feed is proven unstable
    // (a negative tpd at ANY composition is sufficient), and the split itself is a much better start
    // for the phase-split solver than a trial phase against the feed.  Otherwise the trial search
    // below runs exactly as before.
    if (_flash_first_enabled && !_iterating_only && g0 > 0 && g1 < 0 && Kmin < HUGE_VAL) {
        constexpr int n_flash_first_steps = 3;
        constexpr double ff_tol = 1e-7;
        constexpr double ff_max_jump = 1.5;  // same branch window as the phase-split solver
        std::vector<CoolPropDbl> K = K_wilson, xs(N), ys(N), lnphiL(N), lnphiV(N);
        CoolPropDbl rhoL = -1, rhoV = -1, beta_ss = -1;
        bool ff_guard = false, ok = true;
        for (int step = 0; step < n_flash_first_steps && ok; ++step) {
            CoolPropDbl rg0 = 0, rg1 = 0;
            for (std::size_t i = 0; i < N; ++i) {
                if (!(z[i] > 0)) continue;
                if (!ValidNumber(K[i]) || !(K[i] > 0)) {
                    ok = false;
                    break;
                }
                rg0 += z[i] * (K[i] - 1.0);
                rg1 += z[i] * (1.0 - 1.0 / K[i]);
            }
            if (!ok || !(rg0 > 0 && rg1 < 0)) {
                ok = false;  // the split's K-factors no longer bracket a two-phase root: leave it to the trials
                break;
            }
            beta_ss = rachford_rice_beta_bisect(z, K);
            SaturationSolvers::x_and_y_from_K(beta_ss, K, z, xs, ys);
            normalize_vector(xs);
            normalize_vector(ys);
            try {
                HEOS.SatL->set_mole_fractions(xs);
                solve_trial_rho_warm(*HEOS.SatL, the_T, the_p, rhoL, true, &ff_guard, ff_max_jump);
                HEOS.SatV->set_mole_fractions(ys);
                solve_trial_rho_warm(*HEOS.SatV, the_T, the_p, rhoV, true, &ff_guard, ff_max_jump);
                for (std::size_t i = 0; i < N; ++i) {
                    lnphiL[i] = std::log(HEOS.SatL->fugacity_coefficient(i));
                    lnphiV[i] = std::log(HEOS.SatV->fugacity_coefficient(i));
                    K[i] = std::exp(lnphiL[i] - lnphiV[i]);
                }
            } catch (const CoolProp::CoolPropBaseError&) {
                ok = false;  // a phase density could not be solved: no verdict from the flash
            }
        }
        if (ok && beta_ss > 0 && beta_ss < 1) {
            // Tangent plane distances of the current split phases (at the compositions the fugacity
            // coefficients above were evaluated at) against the feed, and the Gibbs energy change.
            CoolPropDbl tpdL = 0, tpdV = 0;
            for (std::size_t i = 0; i < N; ++i) {
                if (!(z[i] > 0)) continue;
                if (xs[i] > 0) tpdL += xs[i] * (std::log(xs[i]) + lnphiL[i] - ln_f_z[i]);
                if (ys[i] > 0) tpdV += ys[i] * (std::log(ys[i]) + lnphiV[i] - ln_f_z[i]);
            }
            const CoolPropDbl dG = (1.0 - beta_ss) * tpdL + beta_ss * tpdV;
            if (ValidNumber(dG) && ValidNumber(tpdL) && ValidNumber(tpdV) && (dG < -ff_tol || tpdL < -ff_tol || tpdV < -ff_tol)) {
                _stable = false;
                _flash_first = true;
                _guard_replaced = _feed_guard_replaced || ff_guard;
                this->x.assign(xs.begin(), xs.end());
                this->y.assign(ys.begin(), ys.end());
                rhomolar_liq = rhoL;
                rhomolar_vap = rhoV;
                beta = beta_ss;
                return;
            }
        }
    }

    // Trial phases: the two Wilson trials (vapor-like z*K, liquid-like z/K), plus -- for a WIDE-BOILING
    // feed (Kmax/Kmin > 1e3) -- one near-pure trial of an extreme component: the least volatile as an
    // incipient liquid or the most volatile as an incipient vapor (see below).  Michelsen's standard advice
    // ([Michelsen1982a]; [M&M2007] Ch. 9) is to include pure-component trials; they matter when the
    // incipient phase is small and nearly pure (water condensing out of CO2, H2 evaporating from
    // n-decane), where the Wilson trial collapses to the trivial solution before reaching it.  When the
    // critical temperatures are very far apart, two ITERATING near-pure trials follow (COO-256, below).
    struct Trial
    {
        std::vector<CoolPropDbl> Y;
        bool vapor_like;  // the trial is the incipient vapor (y), the feed the liquid (x) -- else reversed
        bool near_pure;
        bool iterate;  // a near-pure trial that runs the full successive substitution, not one step
    };
    std::vector<Trial> trials = {{yV, true, false, false}, {xL, false, false, false}};
    auto near_pure = [&](std::size_t iext) {
        std::vector<CoolPropDbl> Y(N, 0.0);
        for (std::size_t i = 0; i < N; ++i)
            Y[i] = (i == iext) ? 1.0 : (z[i] > 0 ? 1e-6 : 0.0);
        return Y;
    };
    if (imin != imax && Kmin < HUGE_VAL && Kmax / Kmin > 1e3) {
        // Only the incipient phase the ideal Rachford-Rice side points to is probed: g0 <= 0 puts the feed
        // at or below its ideal bubble point (liquid-like) -> a near-pure light VAPOR is incipient;
        // otherwise a near-pure heavy LIQUID.  Every detection in the wide-boiling regression set is on
        // that side, and probing both doubled the cost on stable natural-gas states for nothing.
        if (g0 <= 0) {
            trials.push_back({near_pure(imax), true, true, false});
        } else {
            trials.push_back({near_pure(imin), false, true, false});
        }
    }
    // The Wilson K-factors themselves are useless when one component is far above its critical temperature
    // (COO-256): the "vapor pressure" in K_i levels off at pc*exp(5.373*(1+omega)), only 6 MPa for helium, so
    // K_He = 1.7 in argon at 129.9 K and 3.27 MPa, where the EOS gives about 42.  Both Wilson trials then start
    // next to the feed and collapse onto it, and neither Kmax/Kmin nor the ideal Rachford-Rice side can be used
    // to choose a near-pure trial.  Judge by the critical temperatures instead, and probe both sides.
    // They run after the other trials, so that a split found without them stays the one that is published: several
    // local equilibria can exist (He/CH4 at 119.3 K, 88.5 MPa), and the one reached depends on the trial.
    std::size_t ilight = 0, iheavy = 0;
    CoolPropDbl Tc_min = HUGE_VAL, Tc_max = 0;
    for (std::size_t i = 0; i < N; ++i) {
        if (!(z[i] > 0)) continue;
        const CoolPropDbl Tci = HEOS.get_fluid_constant(i, iT_critical);
        if (Tci < Tc_min) {
            Tc_min = Tci;
            ilight = i;
        }
        if (Tci > Tc_max) {
            Tc_max = Tci;
            iheavy = i;
        }
    }
    constexpr double Tc_ratio_wilson_unreliable = 8;  // He/Ne is 8.5
    if (Tc_max > Tc_ratio_wilson_unreliable * Tc_min) {
        _has_iterating = true;
        trials.push_back({near_pure(ilight), true, true, true});
        trials.push_back({near_pure(iheavy), false, true, true});
    }

    // Each Wilson trial's starting composition and the density root its successive substitution ended on, for the
    // opposite-branch trials after the search (COO-193)
    const bool opposite_branch_enabled = !_iterating_only && get_config_bool(CHEBYSHEV_DENSITY_SOLVER);  // the trials need its certified roots
    std::array<std::vector<CoolPropDbl>, 2> wilson_start;
    if (opposite_branch_enabled) wilson_start = {trials[0].Y, trials[1].Y};
    std::array<CoolPropDbl, 2> wilson_ss_rho = {-1, -1};
    for (std::size_t t = 0; t < trials.size(); ++t) {
        if (_iterating_only && !trials[t].iterate) continue;
        auto& Y = trials[t].Y;
        _trial_guard_replaced = false;  // per trial: only the trial that finds an instability counts
        // Warm-start density root for this trial's composition trajectory.  Reset per trial:
        // the vapor-like and liquid-like trials live on different density branches.  A near-pure
        // LIGHT trial starts from the ideal-gas density (set once its composition is loaded below):
        // far above its critical temperature (H2 at 300 K, ~9 Tc) the isotherm has no loop and the
        // global density search throws, while the warm local solve from ideal gas converges.
        // A near-pure HEAVY trial starts on the liquid branch instead (a phase-specified solve): the
        // global search can hand it a metastable vapor-like root (SRK near-pure water at 298 K, 5 bar:
        // ~225 mol/m3), whose fugacities pull the trial straight back to the feed.  Evaluating a
        // trial at a root other than its lowest-Gibbs one can only RAISE tm, so this start can at
        // worst miss an instability (the vapor-like trials cover that side), never invent one -- provided
        // the root is a physical one, see plausible_near_pure_density.
        CoolPropDbl rho_warm = -1;
        const bool ideal_gas_start = trials[t].near_pure && trials[t].vapor_like;
        const bool liquid_start = trials[t].near_pure && !trials[t].vapor_like;
        // ...and keeps the liquid phase imposed on SatV for its whole trajectory (SatV normally carries
        // an imposed GAS phase, under which the warm solves would drift back to the vapor root and the
        // trial would collapse to the feed).  Restored when the trial ends, including on early return.
        const ScopedImposedPhase liquid_trial(*HEOS.SatV, iphase_liquid, liquid_start);

        // --- Phase 1: Successive substitution with GDEM acceleration ---
        // Fixed-point map: ln(Y_i^new) = d_i - ln(phi_i(y_norm))
        // See [Michelsen1982a] Eq. 19 and [M&M2007] Ch. 12, Sec. 12.6
        // Each loop does 2 SS steps + 1 GDEM step.  A single-step near-pure trial gets ONE loop of ONE step: its
        // detections come on the first SS step (all 12 in the wide-boiling regression set), while further
        // steps on a stable wide-boiling feed -- e.g. every low-temperature natural-gas state -- only add
        // density solves.
        const bool single_step = trials[t].near_pure && !trials[t].iterate;
        const int max_ss_loops = single_step ? 1 : 4;
        const double cntol = 1e-7;
        bool ss_decided = false;
        bool ss_stable = false;      // SS concluded this trial is stable (stationary point with tm >= 0, or trivial solution)
        bool trial_aborted = false;  // Y went non-finite: this trial is non-conclusive

        for (int loop = 0; loop < max_ss_loops && !ss_decided; ++loop) {
            std::array<double, 2> esq_pair = {0, 0};
            std::vector<CoolPropDbl> err(N);

            // A near-pure trial that does not iterate takes a single SS step: its detections all come on the first step.
            const int ss_steps = single_step ? 1 : 2;
            for (int kk = 0; kk < ss_steps && !ss_decided; ++kk) {
                // Y comes from the Wilson guess, the previous SS step, or a GDEM step
                if (!trial_moles_finite(Y)) {
                    trial_aborted = ss_decided = true;
                    break;
                }
                // Normalize Y to get trial composition
                CoolPropDbl sumY = 0;
                for (std::size_t i = 0; i < N; ++i)
                    sumY += Y[i];
                std::vector<CoolPropDbl> y_norm(N);
                for (std::size_t i = 0; i < N; ++i)
                    y_norm[i] = Y[i] / sumY;

                // Evaluate fugacity coefficients at trial composition
                HEOS.SatV->set_mole_fractions(y_norm);
                if (ideal_gas_start && rho_warm < 0) {
                    // At hundreds of MPa the ideal-gas density is far beyond close packing (709 000 mol/m^3 for helium at
                    // 85 K, 501 MPa) and the solve from it throws: an iterating trial adds the covolume, v = RT/p + b.
                    const CoolPropDbl b_cov = trials[t].iterate ? HEOS.SatV->SRK_covolume() : 0;
                    rho_warm = the_p / (HEOS.SatV->gas_constant() * the_T + ((ValidNumber(b_cov) && b_cov > 0) ? b_cov * the_p : 0));
                }
                if (liquid_start && rho_warm < 0) {
                    try {
                        const CoolPropDbl rl = HEOS.SatV->solver_rho_Tp(the_T, the_p);  // liquid imposed above
                        if (ValidNumber(rl) && rl > 0 && StabilityRoutines::plausible_near_pure_density(HEOS, y_norm, the_T, rl, true)) rho_warm = rl;
                    } catch (const CoolProp::CoolPropBaseError&) {  // NOLINT(bugprone-empty-catch)
                        // no liquid root: fall back to the guarded global solve below
                    }
                }
                try {
                    solve_trial_rho_warm(*HEOS.SatV, the_T, the_p, rho_warm, true, &_trial_guard_replaced);
                } catch (...) {
                    ss_decided = true;
                    break;
                }

                // Also later on, and in the light trial, an iterating trial can drift to a spurious root of a nearly pure
                // component.  Abandon it there: no evidence of instability.
                if (trials[t].iterate && !StabilityRoutines::plausible_near_pure_density(HEOS, y_norm, the_T, rho_warm, false)) {
                    ss_decided = ss_stable = true;
                    break;
                }

                // Compute new Y, objective function, and convergence metrics
                CoolPropDbl tm = 1.0;  // Modified TPD: tm = 1 + sum Y_i*(ln Y_i + ln phi_i - d_i - 1)
                CoolPropDbl gmax = 0;
                double esq = 0;
                bool diffs_finite = true;  // std::max below silently drops a NaN diff
                for (std::size_t i = 0; i < N; ++i) {
                    double ln_phi_y = std::log(HEOS.SatV->fugacity_coefficient(i));
                    double ln_Y_new = ln_f_z[i] - ln_phi_y;
                    double ln_Y_old = std::log(std::max(Y[i], 1e-300));
                    double diff = ln_Y_new - ln_Y_old;
                    err[i] = diff;
                    diffs_finite = diffs_finite && ValidNumber(diff);
                    esq += Y[i] * diff * diff;
                    gmax = std::max(gmax, std::abs(diff));

                    double s_i = ln_Y_old + ln_phi_y - ln_f_z[i];
                    tm += Y[i] * (s_i - 1.0);

                    Y[i] = std::exp(ln_Y_new);
                }

                // Early exit: tm < 0 means unstable
                if (tm < -cntol) {
                    _stable = false;
                    _near_pure = trials[t].near_pure;
                    _by_iterating = trials[t].iterate;
                    _guard_replaced = _feed_guard_replaced || _trial_guard_replaced;
                    CoolPropDbl sY = 0;
                    for (std::size_t i = 0; i < N; ++i)
                        sY += Y[i];
                    for (std::size_t i = 0; i < N; ++i)
                        y_norm[i] = Y[i] / sY;
                    if (trials[t].vapor_like) {
                        this->y = y_norm;
                        this->x = z;
                    } else {
                        this->x = y_norm;
                        this->y = z;
                    }
                    // Record the trial's last (guarded) density root -- at its composition BEFORE this SS update,
                    // so only a seed for the updated composition stored above -- and the feed's root for the caller: the flash
                    // passes them to the split solver as warm starts, and its recovery path uses them in place of an
                    // unguarded cold solve.
                    rhomolar_vap = trials[t].vapor_like ? rho_warm : rho_b;
                    rhomolar_liq = trials[t].vapor_like ? rho_b : rho_warm;
                    return;
                }

                // Converged to a stationary point.  tm < -cntol returned above, so tm >= -cntol here --
                // unless tm or a diff is NaN (a non-finite fugacity coefficient), which fails every
                // comparison and would pass gmax < cntol vacuously.  Only a finite stationary point
                // is a stable verdict; otherwise the minimizer below runs, as it always did, and
                // typically reports the trial non-conclusive.
                if (gmax < cntol) {
                    ss_decided = true;
                    ss_stable = diffs_finite && ValidNumber(tm);
                    break;
                }

                // Proximity test: if trial is close to feed and curvature is positive, stable
                CoolPropDbl distance_sq = 0, curvature = 0;
                for (std::size_t i = 0; i < N; ++i) {
                    double zysq = std::sqrt(Y[i] * z[i]);
                    distance_sq += Y[i] + z[i] - 2.0 * zysq;
                    curvature -= (Y[i] - zysq) * err[i];
                }
                if (distance_sq < 0) distance_sq = -distance_sq;
                // The test measures closeness to z in composition only, so it identifies the trivial solution
                // only for a trial on the FEED's density branch.  A trial on the other branch with a
                // composition near z is a candidate incipient phase, not the feed -- for a near-azeotrope
                // (R410A, R507A, R404A, R454B) the real incipient phase is exactly that, and trusting the test
                // there skipped genuine splits (COO-193).  Such a trial continues (SS, then the minimizer).
                if (on_same_branch(rho_warm, rho_b) && std::sqrt(distance_sq) < 0.1 && curvature > 0 && tm / curvature > 0.8) {
                    ss_decided = true;
                    ss_stable = diffs_finite && ValidNumber(tm);
                    break;
                }

                esq_pair[kk] = esq;
            }

            if (ss_decided) break;

            // GDEM extrapolation step ([M&M2007] Ch. 12, Sec. 12.6)
            // Not after the first two steps of an iterating near-pure trial: the first one only replaces the arbitrary
            // 1e-6 trace amounts, so the ratio of the two says nothing about convergence, and extrapolating with it
            // threw the trial across the composition range onto the feed (He/Ar at 147.8 K, 65.9 MPa: y_He 0.93 -> 2e-4).
            if (esq_pair[0] > 0 && !(trials[t].iterate && loop == 0)) {
                double ratio = std::sqrt(esq_pair[1] / esq_pair[0]);
                // A NaN ratio (non-finite esq) passes both < 0 and >= 0.95, so guard it
                // explicitly -- otherwise it poisons the GDEM lnK/Y update (CoolProp-1tbe.8 finding 4c).
                if (!ValidNumber(ratio) || ratio < 0 || ratio >= 0.95) ratio = 0.95;
                double factor = ratio / (1.0 - ratio);
                for (std::size_t i = 0; i < N; ++i) {
                    double ln_Y = std::log(std::max(Y[i], 1e-300));
                    ln_Y += factor * err[i];
                    Y[i] = std::exp(ln_Y);
                }
            }
        }  // end SS+GDEM loops
        if (t < 2) wilson_ss_rho[t] = rho_warm;

        // --- Phase 2: Second-order TPD minimization ---
        // If SS did not conclusively decide stability, use quasi-Newton
        // minimization in alpha variables. See [Michelsen1982a] Eq. 25-27.
        //
        // A trial whose moles went non-finite cannot be continued: non-conclusive (see trial_moles_finite).
        if (trial_aborted) {
            if (!trials[t].iterate) any_uncertain = true;
            continue;
        }
        // When SS did decide, the trial is stable and the minimizer is skipped.  Either SS reached
        // a stationary point with tm >= 0, which the minimizer would only re-confirm, or the
        // proximity test found the trial, on the feed's density branch, converging to the trivial
        // solution ([M&M2007] Ch. 12); that test is a heuristic, but a descent method started there
        // typically converges to the same trivial minimum (see above for the branch condition, COO-193).
        // Previously the minimizer ran regardless: ~3 Newton
        // iterations (each an N x N Hessian of composition derivatives) and ~5 trial-density
        // solves per trial, most of the cost of a PT flash.
        if (ss_stable) continue;
        // Single-step near-pure trials are an EXTRA probe for wide-boiling feeds and run successive substitution
        // only: one that SS did not decide (or whose density solve failed) is dropped -- no second-order
        // minimizer, and no "uncertain" flag, since an undecided extra probe is no evidence either way.
        // Their detections are SS early exits (tm < 0 within a few steps); on a 10-component natural gas
        // the minimizer runs they would otherwise trigger cost about as much as both Wilson trials while
        // finding almost nothing (Amarillo, 2000 states: 284 minimizer runs, 6 instabilities in 2310 trials).
        // The iterating trials (COO-256) do go on to the minimizer: for them the Wilson trials are no use, and near a
        // phase boundary successive substitution is still descending toward tm < 0 when its steps run out.  An
        // inconclusive one still raises no "uncertain" flag.
        if (trials[t].near_pure && !trials[t].iterate) continue;
        bool trial_unstable = false;
        bool trial_ok = minimize_tpd(Y, ln_f_z, the_T, the_p, trial_unstable, trials[t].iterate ? rho_warm : -1);
        if (!trial_ok && !trials[t].near_pure) any_uncertain = true;  // could not conclude this trial -> not a clean "stable"
        if (trial_ok && trial_unstable && trials[t].iterate) {
            // SatV is at the state the minimizer ended on
            trial_unstable =
              StabilityRoutines::plausible_near_pure_density(HEOS, HEOS.SatV->get_mole_fractions(), the_T, HEOS.SatV->rhomolar(), false);
        }
        if (trial_ok) {
            if (trial_unstable) {
                _stable = false;
                _near_pure = trials[t].near_pure;
                _by_iterating = trials[t].iterate;
                _guard_replaced = _feed_guard_replaced || _trial_guard_replaced;
                CoolPropDbl sY = 0;
                for (std::size_t i = 0; i < N; ++i)
                    sY += Y[i];
                std::vector<CoolPropDbl> y_norm(N);
                for (std::size_t i = 0; i < N; ++i)
                    y_norm[i] = Y[i] / sY;
                if (trials[t].vapor_like) {
                    this->y = y_norm;
                    this->x = z;
                } else {
                    this->x = y_norm;
                    this->y = z;
                }
                return;
            }
        }
        // If minimize_tpd fails or finds tm >= 0, try the other trial direction
    }
    // Opposite-branch trials (COO-193; see opposite_branch_trial).  A Wilson trial whose successive substitution
    // ran on the feed's own density branch probed only that branch.  If it is the trial that stands for the OTHER
    // phase -- the vapor trial for a liquid-like feed, the liquid trial for a vapor-like one -- and the feed's own
    // isotherm has a root on that other branch, re-run it there.  The feed check is one Chebyshev root search;
    // without it the trial would run on every stable supercritical gas (C1/C2: 31 -> 53 us per flash), where the
    // other branch does not exist.  It is a cost gate, not a proof: the incipient phase's composition can have a root
    // on that branch when the feed's does not, and such a split is then missed.  Over 203 mixtures it never skipped a
    // detection.  Off (no opposite-branch trials) without the Chebyshev solver.
    if (opposite_branch_enabled) {
        const bool feed_liquid_like = rho_b > rhomolar_reducing_feed;
        const std::size_t t = feed_liquid_like ? 0 : 1;  // trials[0] is the vapor-like Wilson trial, trials[1] the liquid-like
        if (on_same_branch(wilson_ss_rho[t], rho_b)) {
            const bool vapor_branch = feed_liquid_like;
            HEOS.SatV->set_mole_fractions(z);
            const CoolPropDbl r_feed_other = HEOS.SatV->solver_rho_Tp_cheb_branch(the_T, the_p, vapor_branch);
            if (r_feed_other != HelmholtzEOSMixtureBackend::CHEB_NO_ROOT_ON_BRANCH && !(r_feed_other > 0 && on_same_branch(r_feed_other, rho_b))) {
                std::vector<CoolPropDbl> y_trial;
                CoolPropDbl rho_trial = -1;
                if (opposite_branch_trial(*HEOS.SatV, the_T, the_p, vapor_branch, rho_b, ln_f_z, wilson_start[t], y_trial, rho_trial)) {
                    _stable = false;
                    _opposite_branch = true;
                    _guard_replaced = _feed_guard_replaced;
                    if (vapor_branch) {
                        this->y = y_trial;
                        this->x = z;
                        rhomolar_vap = rho_trial;
                        rhomolar_liq = rho_b;
                    } else {
                        this->x = y_trial;
                        this->y = z;
                        rhomolar_liq = rho_trial;
                        rhomolar_vap = rho_b;
                    }
                    return;
                }
            }
        }
    }
    // Both trials indicate stability -- but flag a non-conclusive verdict so the caller
    // attempts a verified split instead of trusting a fail-open (CoolProp-zgpy).
    _uncertain = any_uncertain;
    _stable = true;
}

/**
 * @brief Second-order TPD minimization using alpha-variable transformation
 *
 * Transforms to alpha_i = 2*sqrt(Y_i) so the Hessian is the identity at
 * the ideal-gas limit, improving conditioning.  Uses Hebden's restricted-step
 * (trust-region) quasi-Newton method.
 *
 * See [Michelsen1982a] Eq. 25-27 and [M&M2007] Ch. 12, Sec. 12.4.
 */
bool StabilityRoutines::StabilityEvaluationClass::minimize_tpd(std::vector<CoolPropDbl>& Y, const std::vector<CoolPropDbl>& ln_f_z, CoolPropDbl the_T,
                                                               CoolPropDbl the_p, bool& is_unstable, CoolPropDbl rho_start) {

    const std::size_t N = Y.size();
    const double cntol = 1e-7;
    const int max_iter = 20;
    is_unstable = false;

    // Alpha variables: alpha_i = 2*sqrt(Y_i)
    std::vector<CoolPropDbl> alpha(N), alpha_old(N);
    for (std::size_t i = 0; i < N; ++i)
        alpha[i] = 2.0 * std::sqrt(std::max(Y[i], 1e-300));

    double trust_radius = 0.25;  // Initial trust-region size
    double diagonal_shift = 0.0;
    CoolPropDbl rho_warm = rho_start;  // warm-start density root (-1: cold), tracked across iterations/inner steps

    for (int iter = 0; iter < max_iter; ++iter) {
        // Update Y from alpha
        for (std::size_t i = 0; i < N; ++i) {
            Y[i] = (0.5 * alpha[i]) * (0.5 * alpha[i]);
            alpha_old[i] = alpha[i];
        }

        // Evaluate fugacity coefficients at normalized trial composition
        CoolPropDbl sumY = 0;
        for (std::size_t i = 0; i < N; ++i)
            sumY += Y[i];
        if (!trial_moles_finite(Y)) return false;  // non-conclusive, see trial_moles_finite
        std::vector<CoolPropDbl> y_norm(N);
        for (std::size_t i = 0; i < N; ++i)
            y_norm[i] = Y[i] / sumY;

        HEOS.SatV->set_mole_fractions(y_norm);
        try {
            solve_trial_rho_warm(*HEOS.SatV, the_T, the_p, rho_warm, true, &_trial_guard_replaced);
        } catch (...) {
            return false;  // Density solve failed
        }

        // Compute gradient and Hessian in alpha variables
        // s_i = ln(Y_i) + ln(phi_i(y)) - d_i  (scaled gradient component)
        // grad_i = -alpha_i/2 * s_i
        // H_ij = delta_ij * (1 + s_i/2) + (alpha_i*alpha_j)/(4*N_tot) * d(ln phi_i)/dn_j
        std::vector<CoolPropDbl> scaled_grad(N), grad(N), half_alpha(N);
        double max_gradient = 0, obj_old = 1.0;

        for (std::size_t i = 0; i < N; ++i) {
            half_alpha[i] = alpha[i] * 0.5;
            if (z[i] > 0) {
                double ln_Y = std::log(std::max(Y[i], 1e-300));
                double ln_phi = std::log(HEOS.SatV->fugacity_coefficient(i));
                scaled_grad[i] = ln_Y + ln_phi - ln_f_z[i];
            } else {
                scaled_grad[i] = 0;
            }
            grad[i] = -scaled_grad[i] * half_alpha[i];
            max_gradient = std::max(max_gradient, std::abs(grad[i]));
            obj_old += Y[i] * (scaled_grad[i] - 1.0);
        }

        // Converged?
        if (max_gradient < cntol) {
            is_unstable = (obj_old < -cntol);
            return true;
        }

        // Build Hessian.
        //
        // The curvature term multiplying (half_alpha_i * half_alpha_j / N_tot) is the
        // mole-number log-fugacity-COEFFICIENT derivative  n * d(ln phi_i)/dn_j , NOT the
        // full log-fugacity derivative  d(ln f_i)/dx_j .  They differ by the ideal-gas term
        // delta_ij/y_i, which the alpha-transform already carries via the delta_ij(1 + s_i/2)
        // diagonal and the sqrt(W) Jacobian; adding it again here (as dln_fugacity_dxj did)
        // double-counts it and, worse, drops the Gibbs-Duhem projection  sum_k y_k D(i,k)
        // that makes the curvature matrix symmetric (Maxwell reciprocity
        // d(ln phi_i)/dn_j = d(ln phi_j)/dn_i).  Feeding d(ln f_i)/dx_j flipped the MSVC
        // stability verdict for methanol/benzene near x_meoh = 0.54, publishing a spurious
        // LLE split as VLE (GH #3357, jakobreichert; latent until the XN_INDEPENDENT ideal
        // term was corrected in dln_fugacity_dxj__constT_p_xi).  This mirrors the coefficient
        // derivative + mole-number projection already used by the Phase-2 Gibbs Hessian below.
        Eigen::MatrixXd D(N, N);
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t j = 0; j < N; ++j)
                D(i, j) = MixtureDerivatives::dln_fugacity_coefficient_dxj__constT_p_xi(*(HEOS.SatV.get()), i, j, XN_INDEPENDENT);
        Eigen::MatrixXd H(N, N);
        for (std::size_t i = 0; i < N; ++i) {
            double ahi = half_alpha[i] / sumY;
            double sum_yD = 0;  // sum_k y_k D(i,k): the mole-number projection
            for (std::size_t k = 0; k < N; ++k)
                sum_yD += y_norm[k] * D(i, k);
            for (std::size_t j = 0; j <= i; ++j) {
                double dln_phi_dnj = D(i, j) - sum_yD;  // n * d(ln phi_i)/dn_j
                double term = ahi * half_alpha[j] * dln_phi_dnj;
                H(i, j) = term;
                H(j, i) = term;
            }
            H(i, i) += 1.0 + 0.5 * scaled_grad[i];
        }

        // Solve (H + lambda*I) * delta_alpha = -grad using trust-region method
        // Simplified Hebden: try full Newton step, shrink trust region if objective increases
        Eigen::VectorXd g_vec(N), delta_alpha(N);
        for (std::size_t i = 0; i < N; ++i)
            g_vec(i) = grad[i];

        // Inner loop: adjust diagonal_shift until step is accepted
        const int max_inner = 20;
        bool step_accepted = false;
        for (int inner = 0; inner < max_inner; ++inner) {
            Eigen::MatrixXd H_shifted = H;
            H_shifted.diagonal().array() += diagonal_shift;

            delta_alpha = H_shifted.colPivHouseholderQr().solve(g_vec);

            // Clamp to prevent negative alpha
            double step_norm_sq = 0;
            for (std::size_t i = 0; i < N; ++i) {
                double da = delta_alpha(i);
                if (da + alpha_old[i] <= 0) da = -0.9 * alpha_old[i];
                delta_alpha(i) = da;
                alpha[i] = alpha_old[i] + da;
                Y[i] = (0.5 * alpha[i]) * (0.5 * alpha[i]);
                step_norm_sq += da * da;
            }
            double step_size = std::sqrt(step_norm_sq);

            // Check if step is within trust region
            if (step_size > trust_radius && diagonal_shift == 0) {
                // Step too large, add regularization
                diagonal_shift = step_size / trust_radius - 1.0;
                // Restore alpha
                for (std::size_t i = 0; i < N; ++i) {
                    alpha[i] = alpha_old[i];
                    Y[i] = (0.5 * alpha[i]) * (0.5 * alpha[i]);
                }
                continue;
            }

            // Evaluate new objective
            sumY = 0;
            for (std::size_t i = 0; i < N; ++i)
                sumY += Y[i];
            if (!trial_moles_finite(Y)) return false;  // non-conclusive, see trial_moles_finite
            for (std::size_t i = 0; i < N; ++i)
                y_norm[i] = Y[i] / sumY;

            HEOS.SatV->set_mole_fractions(y_norm);
            try {
                solve_trial_rho_warm(*HEOS.SatV, the_T, the_p, rho_warm, true, &_trial_guard_replaced);
            } catch (...) {
                // Density solve failed, shrink trust region
                trust_radius = step_size / 3.0;
                diagonal_shift = 0;
                for (std::size_t i = 0; i < N; ++i) {
                    alpha[i] = alpha_old[i];
                    Y[i] = (0.5 * alpha[i]) * (0.5 * alpha[i]);
                }
                continue;
            }

            double obj_new = 1.0;
            for (std::size_t i = 0; i < N; ++i) {
                double ln_Y = std::log(std::max(Y[i], 1e-300));
                double ln_phi = std::log(HEOS.SatV->fugacity_coefficient(i));
                obj_new += Y[i] * (ln_Y + ln_phi - ln_f_z[i] - 1.0);
            }

            // Quick exit if already found unstable
            if (obj_new < -cntol) {
                is_unstable = true;
                return true;
            }

            // Check actual vs predicted reduction
            if (obj_new > obj_old + 1e-12) {
                // Objective increased, shrink trust region
                trust_radius = step_size / 3.0;
                diagonal_shift = 0;
                for (std::size_t i = 0; i < N; ++i) {
                    alpha[i] = alpha_old[i];
                    Y[i] = (0.5 * alpha[i]) * (0.5 * alpha[i]);
                }
                continue;
            }

            // Compute predicted reduction for trust-region update
            Eigen::VectorXd Hd = H * delta_alpha;
            double predicted = 0.5 * delta_alpha.dot(Hd) - delta_alpha.dot(g_vec);
            double actual = obj_new - obj_old;
            double ratio = (predicted != 0) ? actual / predicted : 1.0;

            if (ratio < 0.25) {
                trust_radius = step_size / 2.0;
            } else if (ratio > 0.75 && diagonal_shift > 0) {
                trust_radius = step_size * 2.0;
            } else {
                trust_radius = step_size;
            }
            diagonal_shift = 0;
            step_accepted = true;
            break;
        }

        if (!step_accepted) {
            // Could not find an acceptable step
            return false;
        }
    }
    return false;  // Reached max iterations without convergence -> non-conclusive (caller decides)
}

void StabilityRoutines::StabilityEvaluationClass::check_stability_legacy() {
    std::vector<double> tpdL, tpdH;

    // Calculate the temperature and pressure to be used
    double the_T = (m_T > 0 && m_p > 0) ? m_T : HEOS.T();
    double the_p = (m_T > 0 && m_p > 0) ? m_p : HEOS.p();

    // If beta value is between epsilon and 1-epsilon, check the TPD
    if (beta > DBL_EPSILON && beta < 1 - DBL_EPSILON) {

        // Set the composition back to the bulk composition for both liquid and vapor phases
        HEOS.SatL->set_mole_fractions(z);
        HEOS.SatV->set_mole_fractions(z);
        HEOS.SatL->calc_reducing_state();
        HEOS.SatV->calc_reducing_state();

        // Update the densities in each class
        double rhoL = HEOS.SatL->solver_rho_Tp_global(the_T, the_p, HEOS.SatL->calc_rhomolar_max_bound());
        double rhoV = HEOS.SatV->solver_rho_Tp_global(the_T, the_p, HEOS.SatV->calc_rhomolar_max_bound());
        HEOS.SatL->update_DmolarT_direct(rhoL, the_T);
        HEOS.SatV->update_DmolarT_direct(rhoV, the_T);

        // Calculate the tpd and the Gibbs energy difference (Gernert, 2014, Eqs. 20-22)
        // The trial compositions are the phase compositions from before
        this->tpd_liq = HEOS.SatL->tangent_plane_distance(the_T, the_p, x, rhomolar_liq);
        this->tpd_vap = HEOS.SatV->tangent_plane_distance(the_T, the_p, y, rhomolar_vap);

        this->DELTAG_nRT = (1 - beta) * tpd_liq + beta * (tpd_vap);
        if (debug) {
            std::cout << format("3) tpd': %g tpd'': %g DELTAG/nRT: %g\n", tpd_liq, tpd_vap, DELTAG_nRT);
        }

        // If any of these cases are met, feed is conclusively unstable, stop!
        if (this->tpd_liq < -DBL_EPSILON || this->tpd_vap < -DBL_EPSILON || this->DELTAG_nRT < -DBL_EPSILON) {
            if (debug) {
                std::cout << format("3) PHASE SPLIT beta in (eps,1-eps) \n");
            }
            _stable = false;
            return;
        }
    }

    // Ok, we aren't sure about stability, need to keep going with the full tpd analysis

    // Use the global density solver to obtain the density root (or the lowest Gibbs energy root if more than one)
    CoolPropDbl rho_bulk = HEOS.solver_rho_Tp_global(the_T, the_p, HEOS.calc_rhomolar_max_bound());
    HEOS.update_DmolarT_direct(rho_bulk, the_T);

    // Calculate the fugacity coefficient at initial composition of the bulk phase.
    std::vector<double> fugacity_coefficient0(z.size()), fugacity0(z.size());
    for (std::size_t i = 0; i < z.size(); ++i) {
        fugacity_coefficient0[i] = exp(MixtureDerivatives::ln_fugacity_coefficient(HEOS, i, XN_DEPENDENT));
        fugacity0[i] = MixtureDerivatives::fugacity_i(HEOS, i, XN_DEPENDENT);
    }

    // Generate light and heavy test compositions (Gernert, 2014, Eq. 23)
    xL.resize(z.size());
    xH.resize(z.size());
    for (std::size_t i = 0; i < z.size(); ++i) {
        xL[i] = z[i] * K0[i];  // Light-phase composition
        xH[i] = z[i] / K0[i];  // Heavy-phase composition
    }
    normalize_vector(xL);
    normalize_vector(xH);

    // For each composition, use successive substitution to try to evaluate stability
    if (debug) {
        std::cout << format("3) SS2: i x' x'' rho' rho'' tpd' tpd''\n");
    }

    // We got this far, we assume stable phases
    _stable = true;

    double diffbulkL = 0, diffbulkH = 0;
    for (int step_count = 0; step_count < 100; ++step_count) {

        // Set the composition
        HEOS.SatL->set_mole_fractions(xH);
        HEOS.SatV->set_mole_fractions(xL);
        HEOS.SatL->calc_reducing_state();
        HEOS.SatV->calc_reducing_state();

        // Do the global density solver for both phases
        rho_TP_global();

        double tpd_L = 0, tpd_H = 0;
        for (std::size_t i = 0; i < xL.size(); ++i) {
            tpd_L += xL[i] * (log(MixtureDerivatives::fugacity_i(*HEOS.SatV, i, XN_DEPENDENT)) - log(fugacity0[i]));
            tpd_H += xH[i] * (log(MixtureDerivatives::fugacity_i(*HEOS.SatL, i, XN_DEPENDENT)) - log(fugacity0[i]));
        }
        tpdL.push_back(tpd_L);
        tpdH.push_back(tpd_H);

        // Calculate the new composition from the fugacity coefficients
        diffbulkL = 0, diffbulkH = 0;
        for (std::size_t i = 0; i < z.size(); ++i) {
            xL[i] = z[i] * fugacity_coefficient0[i] / HEOS.SatV->fugacity_coefficient(i);
            diffbulkL += std::abs(xL[i] - z[i]);
            xH[i] = z[i] * fugacity_coefficient0[i] / HEOS.SatL->fugacity_coefficient(i);
            diffbulkH += std::abs(xH[i] - z[i]);
        }
        normalize_vector(xL);
        normalize_vector(xH);
        if (debug) {
            std::cout << format("3) %d %s %s %g %g %g %g\n", step_count, vec_to_string(xL, "%0.6f").c_str(), vec_to_string(xH, "%0.6f").c_str(),
                                rhomolar_liq, rhomolar_vap, tpd_L, tpd_H);
        }

        // Check if either of the phases have the bulk composition. If so, no phase split
        if (diffbulkL < 1e-2 || diffbulkH < 1e-2) {
            _stable = true;
            return;
        }

        // Check if either tpd is negative, if so, phases definitively split, quit
        if (tpd_L < -1e-12 || tpd_H < -1e-12) {
            _stable = false;
            return;
        }
    }
    if (diffbulkH > 0.25 || diffbulkL > 0.25) {
        // At least one test phase is definitely not the bulk composition, so phase split predicted
        _stable = false;
    }
}

void StabilityRoutines::StabilityEvaluationClass::rho_TP_global() {

    // Calculate the temperature and pressure to be used
    double the_T = (m_T > 0 && m_p > 0) ? m_T : HEOS.T();
    double the_p = (m_T > 0 && m_p > 0) ? m_p : HEOS.p();

    // Calculate covolume of SRK, use it as the maximum density
    double rhoL = HEOS.SatL->solver_rho_Tp_global(the_T, the_p, HEOS.SatL->calc_rhomolar_max_bound());
    double rhoV = HEOS.SatV->solver_rho_Tp_global(the_T, the_p, HEOS.SatV->calc_rhomolar_max_bound());
    HEOS.SatL->update_DmolarT_direct(rhoL, the_T);
    HEOS.SatV->update_DmolarT_direct(rhoV, the_T);

    rhomolar_liq = HEOS.SatL->rhomolar();
    rhomolar_vap = HEOS.SatV->rhomolar();
}

void StabilityRoutines::StabilityEvaluationClass::rho_TP_w_guesses() {

    // Re-calculate the density
    if (m_T > 0 && m_p > 0) {
        HEOS.SatL->update_TP_guessrho(m_T, m_p, rhomolar_liq);
        HEOS.SatV->update_TP_guessrho(m_T, m_p, rhomolar_vap);
    } else {
        HEOS.SatL->update_TP_guessrho(HEOS.T(), HEOS.p(), rhomolar_liq);
        HEOS.SatV->update_TP_guessrho(HEOS.T(), HEOS.p(), rhomolar_vap);
    }
    rhomolar_liq = HEOS.SatL->rhomolar();
    rhomolar_vap = HEOS.SatV->rhomolar();
}

void StabilityRoutines::StabilityEvaluationClass::rho_TP_SRK_translated() {

    // First use cubic as a guess for the density of liquid and vapor phases
    if (m_T > 0 && m_p > 0) {
        rhomolar_liq = HEOS.SatL->solver_rho_Tp_SRK(m_T, m_p, iphase_liquid);  // [mol/m^3]
        rhomolar_vap = HEOS.SatV->solver_rho_Tp_SRK(m_T, m_p, iphase_gas);     // [mol/m^3]
    } else {
        rhomolar_liq = HEOS.SatL->solver_rho_Tp_SRK(HEOS.T(), HEOS.p(), iphase_liquid);  // [mol/m^3]
        rhomolar_vap = HEOS.SatV->solver_rho_Tp_SRK(HEOS.T(), HEOS.p(), iphase_gas);     // [mol/m^3]
    }

    // Apply volume translation to liquid density only
    if (HEOS.backend_name().find("Helmholtz") == 0) {
        // Use Peneloux volume translation to shift liquid volume
        // As in Horstmann :: doi:10.1016/j.fluid.2004.11.002
        double summer_c = 0, v_SRK = 1 / rhomolar_liq;
        for (std::size_t i = 0; i < z.size(); ++i) {
            // Get the parameters for the cubic EOS
            CoolPropDbl Tc = HEOS.get_fluid_constant(i, iT_critical), pc = HEOS.get_fluid_constant(i, iP_critical),
                        rhomolarc = HEOS.get_fluid_constant(i, irhomolar_critical);
            CoolPropDbl R = 8.3144598;
            summer_c += z[i] * (0.40768 * R * Tc / pc * (0.29441 - pc / (rhomolarc * R * Tc)));
        }
        rhomolar_liq = 1 / (v_SRK - summer_c);
    }
}

/**
 * @brief Solves the two-phase isothermal-isobaric flash problem
 *
 * A hybrid implementation that combines:
 * 1. Robust Successive Substitution (SS) for initialization (Michelsen 1982b).
 * 2. Second-Order Gibbs minimization using analytical reduced Hessians for quadratic convergence.
 *
 * Includes a restricted-step line search to handle HEOS density divergence.
 */
void SaturationSolvers::PTflash_twophase::solve() {
    if (get_config_int(MIXTURE_STABILITY_ALGORITHM) != 0) {
        solve_michelsen();
    } else {
        solve_legacy();
    }
}
void SaturationSolvers::PTflash_twophase::solve_michelsen() {
    const std::size_t N = IO.x.size();
    if (!ValidNumber(IO.p)) IO.p = HEOS.p();
    if (!ValidNumber(IO.T)) IO.T = HEOS.T();
    // Reset the convergence-failure flag so it reflects only THIS solve attempt.  IO is held
    // by reference, so a reused options object could otherwise carry a stale nonconvergence=true
    // from a prior attempt into the single-phase gate in PT_flash_mixtures.
    IO.nonconvergence = false;
    // Warm-start density roots for the liquid/vapor phases (tracked across SS + Newton
    // iterations; first solve per phase falls back to the global solver inside the helper).
    // Optional caller-supplied warm starts (PTflash_twophase_options::rho_warm_*_seed; -1 = cold start).
    CoolPropDbl rho_warm_L = IO.rho_warm_liq_seed, rho_warm_V = IO.rho_warm_vap_seed;

    // Store K-factors in log space to prevent overflow for wide-boiling mixtures.
    // lnK[i] = ln(phi_i^L / phi_i^V) = ln(K_i).  See [Michelsen1982b] Eq. 5.
    std::vector<CoolPropDbl> lnK(N);
    for (std::size_t i = 0; i < N; ++i) {
        double ratio = IO.y[i] / std::max(IO.x[i], 1e-300);
        lnK[i] = std::log(std::max(ratio, 1e-300));
    }
    CoolPropDbl beta = IO.beta;
    // Snapshot the stability trial-phase seed (non-trivial by construction) for the V-space
    // Newton fallback below (#3342 part 2 / CoolProp-1tbe.22).
    const std::vector<CoolPropDbl> x0_stab = IO.x, y0_stab = IO.y;

    // Reject a non-finite seed up front.  A stability false-positive at a single-phase point
    // (e.g. below the bubble) can hand in a NaN trial composition; without this guard the NaN
    // propagates through Rachford-Rice into x/y and surfaces as a misleading "lost a phase
    // density solve" error instead of a clean single-phase fallback (#3192).  Reporting
    // nonconvergence routes PT_flash_mixtures to its single-phase branch.
    for (std::size_t i = 0; i < N; ++i) {
        if (!ValidNumber(lnK[i]) || !ValidNumber(IO.x[i]) || !ValidNumber(IO.y[i])) {
            IO.nonconvergence = true;
            throw SolutionError(format("PTflash_twophase::solve_michelsen got a non-finite seed at T = %g K, p = %g Pa", static_cast<double>(IO.T),
                                       static_cast<double>(IO.p)));
        }
    }

    // Helper: solve Rachford-Rice in log-K space with Newton + bisection safeguards
    auto solve_rachford_rice = [&]() {
        CoolPropDbl beta_min = 0, beta_max = 1.0;
        // Guard a non-finite / out-of-range Newton start (e.g. a stale beta carried in from a
        // prior failed iterate): an invalid beta makes denom=1+beta*term hit a pole, poisoning
        // r/dr -> NaN below (#3192).
        if (!ValidNumber(beta) || beta < 0.0 || beta > 1.0) beta = 0.5;
        for (int rr_iter = 0; rr_iter < 50; ++rr_iter) {
            CoolPropDbl r = 0, dr = 0;
            for (std::size_t i = 0; i < N; ++i) {
                // Clamp lnK before exp() so a wide-boiling step (lnK grows unbounded via the
                // GDEM acceleration that feeds this solve) cannot overflow Ki -- nor term*term /
                // denom*denom below -- to +inf and poison r/dr with NaN.  At the clamp Ki
                // dominates, so term/denom -> 1/beta and term^2/denom^2 -> 1/beta^2, i.e. the
                // exact Ki->inf asymptotic limits; 350 keeps term*term (~exp(2*lnK)) in range.
                // CoolPropDbl (not double) matches lnK's storage type.
                CoolPropDbl Ki = std::exp(std::min(lnK[i], static_cast<CoolPropDbl>(350.0)));
                CoolPropDbl term = Ki - 1.0;
                CoolPropDbl denom = 1.0 + beta * term;
                r += IO.z[i] * term / denom;
                dr -= IO.z[i] * term * term / (denom * denom);
            }
            if (r > 0)
                beta_min = beta;
            else
                beta_max = beta;
            if (std::abs(r) < 1e-11) break;
            CoolPropDbl beta_new = beta - r / dr;
            // A non-finite Newton step (dr -> 0, or a denom pole when beta strays to a bracket
            // edge) must fall back to bisection, not slip through: NaN passes BOTH the <= and >=
            // comparisons, so without the ValidNumber guard a NaN beta would poison x/y and the
            // downstream density solve (#3192; same failure class as the #3167 GDEM-ratio guard).
            if (!ValidNumber(beta_new) || beta_new <= beta_min || beta_new >= beta_max) beta_new = 0.5 * (beta_min + beta_max);
            if (std::abs(beta_new - beta) < 1e-11) break;
            beta = beta_new;
        }
        for (std::size_t i = 0; i < N; ++i) {
            // Same clamp as the residual loop: keeps a heavy component's Ki finite so x_i -> 0
            // and y_i -> z_i/beta (the correct Ki->inf limits) instead of inf/NaN.
            CoolPropDbl Ki = std::exp(std::min(lnK[i], static_cast<CoolPropDbl>(350.0)));
            IO.x[i] = IO.z[i] / (1.0 + beta * (Ki - 1.0));
            IO.y[i] = Ki * IO.x[i];
        }
        normalize_vector(IO.x);
        normalize_vector(IO.y);
    };

    // Helper: evaluate phase densities and fugacities.
    // Each phase's root is tracked from the previous iterate, but accepted only if it is mechanically
    // stable and within 1.5x of it; otherwise it is re-solved with the guarded lowest-Gibbs solve
    // (Michelsen: with several roots, take the lower-Gibbs one).  The plain 2x window let the dense
    // CO2-rich "vapor" of a CO2/water liquid-liquid split (~21.7 kmol/m3 at 272.7 K, 6.1 MPa) drop onto
    // a ~11 kmol/m3 root -- SatV carries an imposed GAS phase -- after which lnK blew up and the split
    // collapsed onto the feed.
    constexpr double split_max_jump = 1.5;
    // Last resort when the guarded solve fails for a phase (the global solver can throw for an ordinary
    // single-root phase, e.g. "One stationary point" for a supercritical air-like vapor, before the guard can
    // look for an alternative): the guard's own validated search -- both phase-specified roots, each at the
    // target pressure and mechanically stable, the lower-Gibbs one kept.  No such root: the phase is lost.
    auto phase_specified_fallback = [&](HelmholtzEOSMixtureBackend& phase, CoolPropDbl& rho_warm) -> CoolPropDbl {
        const CoolPropDbl r = lowest_gibbs_phase_specified_root(phase, IO.T, IO.p);
        if (r <= 0) throw ValueError("phase-specified density fallback found no valid root");
        phase.update_DmolarT_direct(r, IO.T);
        rho_warm = r;
        return r;
    };
    auto evaluate_phases = [&]() -> bool {
        HEOS.SatL->set_mole_fractions(IO.x);
        try {
            IO.rhomolar_liq = solve_trial_rho_warm(*HEOS.SatL, IO.T, IO.p, rho_warm_L, true, nullptr, split_max_jump);
        } catch (...) {
            try {
                IO.rhomolar_liq = phase_specified_fallback(*HEOS.SatL, rho_warm_L);
            } catch (...) {
                return false;
            }
        }
        HEOS.SatV->set_mole_fractions(IO.y);
        try {
            IO.rhomolar_vap = solve_trial_rho_warm(*HEOS.SatV, IO.T, IO.p, rho_warm_V, true, nullptr, split_max_jump);
        } catch (...) {
            try {
                IO.rhomolar_vap = phase_specified_fallback(*HEOS.SatV, rho_warm_V);
            } catch (...) {
                return false;
            }
        }
        return true;
    };

    // --- Phase 1: Successive substitution with GDEM acceleration ---
    // K_i^new = phi_i^L(x) / phi_i^V(y).  Exit when K-factors converge or
    // after max_ss_loops.  See [Michelsen1982b] Eq. 5-9 and [M&M2007] Sec. 12.6.
    const int max_ss_loops = 4;  // Each loop: 2 SS steps + 1 GDEM extrapolation
    const double ss_tol = 1e-7;
    bool ss_converged = false;

    for (int loop = 0; loop < max_ss_loops && !ss_converged; ++loop) {
        std::array<double, 2> esq_pair = {0, 0};
        std::vector<CoolPropDbl> err(N);

        for (int kk = 0; kk < 2 && !ss_converged; ++kk) {
            solve_rachford_rice();
            if (!evaluate_phases()) {
                throw SolutionError("PT flash lost a phase density solve during successive substitution");
            }
            double gmax = 0;
            double esq = 0;
            for (std::size_t i = 0; i < N; ++i) {
                double lnK_new = std::log(HEOS.SatL->fugacity_coefficient(i)) - std::log(HEOS.SatV->fugacity_coefficient(i));
                // A phase sits on a spurious root where phi_i overflowed or underflowed in BOTH phases
                // (see solve_trial_rho_warm): inf - inf.  An infinite lnK alone is survivable (Rachford-Rice
                // clamps it); a NaN one would make the K-factors, and every composition after them, NaN.
                if (std::isnan(lnK_new)) {
                    // Report it as non-convergence: PT_flash_mixtures then falls back to the single-phase
                    // solve (as it did when the NaN used to run on into the convergence gate) instead of
                    // failing the flash -- this is almost always a stability false positive.
                    IO.nonconvergence = true;
                    throw SolutionError(format("PT flash: non-finite K-factor during successive substitution at T = %g K, p = %g Pa",
                                               static_cast<double>(IO.T), static_cast<double>(IO.p)));
                }
                double diff = lnK_new - lnK[i];
                err[i] = diff;
                esq += IO.z[i] * diff * diff;
                gmax = std::max(gmax, std::abs(diff));
                lnK[i] = lnK_new;
            }
            esq_pair[kk] = esq;
            if (gmax < ss_tol) {
                ss_converged = true;
            }
        }

        if (ss_converged) break;

        // GDEM extrapolation ([M&M2007] Ch. 12, Sec. 12.6) with a try-then-revert guard, ported
        // from ThermoPack's tp_solver::twoPhaseTPflash.  The extrapolation is SPECULATIVE: the
        // factor ratio/(1-ratio) blows up as ratio -> 1, and applying it to a non-contracting
        // error throws lnK across the liquid/vapor phase boundary and collapses the split (the
        // GitHub #3342 near-dew failure).  So: only extrapolate a genuinely contracting sequence
        // (ThermoPack's k_dem gate lambda < 1), then take one SS step and KEEP the extrapolation
        // only if it reduced the SS error norm; otherwise roll lnK and the phase state back to the
        // pre-extrapolation values.  This preserves the acceleration where it helps and cannot
        // flip or collapse the split where it does not.
        if (esq_pair[0] > 0) {
            double ratio = std::sqrt(esq_pair[1] / esq_pair[0]);
            if (ValidNumber(ratio) && ratio > 0 && ratio < 1.0) {
                const double factor = ratio / (1.0 - ratio);
                // Snapshot the pre-extrapolation state for a possible revert.
                const std::vector<CoolPropDbl> lnK_save = lnK, x_save = IO.x, y_save = IO.y;
                const CoolPropDbl rhoL_save = IO.rhomolar_liq, rhoV_save = IO.rhomolar_vap, beta_save = beta;
                const double esq_before = esq_pair[1];  // SS error norm entering the extrapolation
                for (std::size_t i = 0; i < N; ++i) {
                    lnK[i] += factor * err[i];
                }
                // Take one SS step on the extrapolated K and measure whether it helped.
                solve_rachford_rice();
                double esq_after = _HUGE;
                if (evaluate_phases()) {
                    esq_after = 0;
                    for (std::size_t i = 0; i < N; ++i) {
                        double lnK_new = std::log(HEOS.SatL->fugacity_coefficient(i)) - std::log(HEOS.SatV->fugacity_coefficient(i));
                        double d = lnK_new - lnK[i];
                        esq_after += IO.z[i] * d * d;
                        lnK[i] = lnK_new;
                    }
                }
                if (!(esq_after < esq_before)) {
                    // Extrapolation hurt (or its trial evaluation failed): revert.  The trial's
                    // evaluate_phases() also advanced the warm-start roots rho_warm_L/V to the
                    // rejected extrapolated composition; restore those too, otherwise the required
                    // evaluate_phases() after the SS loop warm-starts from the rejected roots and can
                    // land the restored composition on a different (metastable) density branch,
                    // silently overwriting the reverted state.
                    lnK = lnK_save;
                    IO.x = x_save;
                    IO.y = y_save;
                    IO.rhomolar_liq = rhoL_save;
                    IO.rhomolar_vap = rhoV_save;
                    rho_warm_L = rhoL_save;
                    rho_warm_V = rhoV_save;
                    beta = beta_save;
                }
            }
        }
    }

    // Ensure phases are up-to-date after SS
    solve_rachford_rice();
    if (!evaluate_phases()) {
        throw SolutionError("PT flash lost a phase density solve after successive substitution");
    }

    // --- Phase 2: Second-order Gibbs energy minimization ---
    // See [Michelsen1982b] Appendix B.  The reduced gradient is
    // g_i = beta_L*beta_V*(ln f_i^V - ln f_i^L) and the reduced Hessian
    // uses d(ln phi)/dn derivatives from both phases.

    // Compute Gibbs energy of current state for objective-decrease checking
    auto compute_gibbs = [&]() -> double {
        double G = 0;
        for (std::size_t i = 0; i < N; ++i) {
            if (IO.x[i] > 0) G += (1.0 - beta) * IO.x[i] * (std::log(IO.x[i]) + std::log(HEOS.SatL->fugacity_coefficient(i)));
            if (IO.y[i] > 0) G += beta * IO.y[i] * (std::log(IO.y[i]) + std::log(HEOS.SatV->fugacity_coefficient(i)));
        }
        return G;
    };

    double G_old = compute_gibbs();

    // Convergence target on the equal-fugacity residual max_i |ln f_i^V - ln f_i^L|.
    // The post-loop gate below (GitHub #3168) throws when we exit worse than the SS
    // tolerance, restoring solve_legacy's "no silent wrong answer" contract.
    const double gibbs_tol = 1e-9;
    const int max_gibbs_iter = 50;
    const int max_restart = 2;
    const int max_inner = 40;
    bool converged = false;
    double last_max_g = 1e300;

    for (int restart = 0; restart < max_restart && !converged; ++restart) {
        // Trust-region radius in scaled-variable (u = D*v) units; restart with a
        // tighter radius if a previous pass stalled.
        double trust_radius = (restart == 0) ? 1.0 : 0.2;

        for (int gibbs_iter = 0; gibbs_iter < max_gibbs_iter && !converged; ++gibbs_iter) {
            const CoolPropDbl L_frac = 1.0 - beta;
            const CoolPropDbl V_frac = beta;

            // Re-sync the SatL/SatV backends to the current (IO.x, IO.y) before reading
            // their fugacity coefficients and composition derivatives below.  A rejected
            // or density-failed trial in the previous iteration's inner loop may have
            // left them on a trial composition; re-syncing here keeps the gradient,
            // Hessian, and the convergence residual (max_g) consistent with the state
            // that will actually be published.
            HEOS.SatL->set_mole_fractions(IO.x);
            HEOS.SatL->update_DmolarT_direct(IO.rhomolar_liq, IO.T);
            HEOS.SatV->set_mole_fractions(IO.y);
            HEOS.SatV->update_DmolarT_direct(IO.rhomolar_vap, IO.T);

            // Reduced gradient g_i = beta*(1-beta)*(ln f_i^V - ln f_i^L), reduced
            // Hessian H ([Michelsen1982b] Eq. B6), and the diagonal conditioning
            // scale dia_i = sqrt(z_i/(x_i*y_i)) ([Michelsen1982b] Appendix B).  The
            // raw Newton system is badly conditioned near the mixture critical point
            // and for wide-boiling mixtures, so we scale and then take a Hebden
            // restricted (trust-region) step.
            Eigen::VectorXd g(N), dia(N);
            Eigen::MatrixXd H(N, N);
            CoolPropDbl max_g = 0;
            // Fugacity-COEFFICIENT composition derivatives d(ln phi_i)/dx_j.  The Hessian assembled
            // below adds the ideal-gas contribution itself (the "- 1.0" projection term and the
            // diagonal V_frac/x_i + L_frac/y_i), so it must be fed the coefficient derivative, NOT
            // the full fugacity derivative d(ln f_i)/dx_j = d(ln phi_i)/dx_j + delta_ij/x_i.  Feeding
            // the full derivative (as this site did before) double-counts the ideal term -- off-
            // diagonals become "... - 2" instead of "... - 1" and the diagonal ideal is doubled --
            // degrading the Hessian's conditioning and, for some mixtures (e.g. N2/O2/Ar), stalling
            // Phase 2 short of the strict tolerance so it falls through to the expensive fallback.
            Eigen::MatrixXd DL(N, N), DV(N, N);
            for (std::size_t i = 0; i < N; ++i) {
                for (std::size_t j = 0; j < N; ++j) {
                    DL(i, j) =
                      CoolProp::MixtureDerivatives::dln_fugacity_coefficient_dxj__constT_p_xi(*(HEOS.SatL.get()), i, j, CoolProp::XN_INDEPENDENT);
                    DV(i, j) =
                      CoolProp::MixtureDerivatives::dln_fugacity_coefficient_dxj__constT_p_xi(*(HEOS.SatV.get()), i, j, CoolProp::XN_INDEPENDENT);
                }
            }
            for (std::size_t i = 0; i < N; ++i) {
                CoolPropDbl sum_x_DL = 0, sum_y_DV = 0;
                for (std::size_t k = 0; k < N; ++k) {
                    sum_x_DL += IO.x[k] * DL(i, k);
                    sum_y_DV += IO.y[k] * DV(i, k);
                }
                for (std::size_t j = 0; j < N; ++j) {
                    CoolPropDbl dln_phi_L_dnj = DL(i, j) - sum_x_DL;
                    CoolPropDbl dln_phi_V_dnj = DV(i, j) - sum_y_DV;
                    H(i, j) = V_frac * dln_phi_L_dnj + L_frac * dln_phi_V_dnj - 1.0;
                }
                H(i, i) += (V_frac / IO.x[i]) + (L_frac / IO.y[i]);
                CoolPropDbl l_act = std::log(IO.x[i]) + std::log(HEOS.SatL->fugacity_coefficient(i));
                CoolPropDbl v_act = std::log(IO.y[i]) + std::log(HEOS.SatV->fugacity_coefficient(i));
                g(i) = V_frac * L_frac * (v_act - l_act);
                max_g = std::max(max_g, std::abs(v_act - l_act));
                // Conditioning scale.  The fallback to 1.0 only keeps the scaled system
                // D^{-1} H D^{-1} finite if dia underflows to ~0; it does not make a
                // zero-feed component (z_i = 0) usable here (the H and ln(x_i) terms
                // above already require z_i > 0, as in the original solver).
                CoolPropDbl dia_i = std::sqrt(IO.z[i] / std::max(IO.x[i] * IO.y[i], 1e-300));
                dia(i) = (dia_i > 1e-300) ? dia_i : 1.0;
            }
            last_max_g = max_g;
            if (max_g < gibbs_tol) {
                converged = true;
                break;
            }

            // Scale the Newton system: Hs = D^{-1} H D^{-1}, gs = D^{-1} g (D = diag(dia)).
            Eigen::VectorXd gs(N);
            Eigen::MatrixXd Hs(N, N);
            for (std::size_t i = 0; i < N; ++i) {
                gs(i) = g(i) / dia(i);
                for (std::size_t j = 0; j < N; ++j) {
                    Hs(i, j) = H(i, j) / (dia(i) * dia(j));
                }
            }

            // Hebden restricted step: pick a diagonal shift so that (Hs + shift*I) is
            // positive definite (guaranteeing a descent direction; see [Michelsen1982b]
            // "Positive definiteness of the Hessian matrix") and the scaled step stays
            // within the trust radius.  Accept on a Gibbs decrease, adapting the radius.
            double diagonal_shift = 0.0;
            bool step_ok = false;
            for (int inner = 0; inner < max_inner; ++inner) {
                Eigen::MatrixXd Hl = Hs;
                Hl.diagonal().array() += diagonal_shift;

                // Positive-definiteness guard via the smallest eigenvalue (N is small).
                Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(Hl, Eigen::EigenvaluesOnly);
                double min_eig = es.eigenvalues().minCoeff();
                if (!ValidNumber(min_eig)) break;
                if (min_eig < 1e-8) {
                    // Shift the smallest eigenvalue to 2e-8, not exactly onto the 1e-8 floor: a shift of
                    // (1e-8 - min_eig) can leave the recomputed eigenvalue a rounding error short of 1e-8, and the
                    // next increment (~1e-24) then vanishes below the ULP of the shift (shift ~3.7e-5, ULP ~7e-21) --
                    // no progress for all max_inner passes, a spurious Phase-2 stall, and a missed split that depends
                    // on which way one eigenvalue rounds (COO-111 residual: N2/C1/C2/nC4/nC5 LLE at 112.56 K, 12.2 MPa).
                    diagonal_shift += (2e-8 - min_eig);
                    continue;
                }

                Eigen::VectorXd ds = Hl.ldlt().solve(-gs);
                double step_norm = ds.norm();

                // Enforce the trust region by adding more shift if the step is too long.
                if (step_norm > trust_radius) {
                    diagonal_shift = (diagonal_shift > 0.0) ? diagonal_shift * 3.0 : (step_norm / trust_radius - 1.0) * std::max(min_eig, 1e-3);
                    continue;
                }

                // Unscale to the mole-number step delta_v_i = ds_i / dia_i and clamp to
                // keep vapor/liquid mole numbers positive.
                Eigen::VectorXd delta_v(N);
                for (std::size_t i = 0; i < N; ++i) {
                    delta_v(i) = ds(i) / dia(i);
                }
                CoolPropDbl pos_scale = 1.0;
                for (std::size_t i = 0; i < N; ++i) {
                    CoolPropDbl v_old = beta * IO.y[i];
                    if (delta_v(i) > 0 && v_old + delta_v(i) > IO.z[i]) pos_scale = std::min(pos_scale, 0.99 * (IO.z[i] - v_old) / delta_v(i));
                    if (delta_v(i) < 0 && v_old + delta_v(i) < 0) pos_scale = std::min(pos_scale, 0.99 * (-v_old) / delta_v(i));
                }

                CoolPropDbl V_new = 0, L_new = 0;
                std::vector<CoolPropDbl> v_new(N), l_new(N);
                for (std::size_t i = 0; i < N; ++i) {
                    v_new[i] = beta * IO.y[i] + pos_scale * delta_v(i);
                    l_new[i] = IO.z[i] - v_new[i];
                    V_new += v_new[i];
                    L_new += l_new[i];
                }
                // A phase has vanished (Rachford-Rice pinned beta at 0 or 1, so the reduced gradient
                // beta*(1-beta)*(...) is identically zero): the empty phase's trial composition is
                // 0/0.  No step can be taken; stop and let the convergence gate below classify the
                // collapsed split, rather than burn the remaining inner iterations on NaN density solves.
                if (!(V_new > 0) || !(L_new > 0)) break;
                std::vector<CoolPropDbl> x_trial(N), y_trial(N);
                bool trial_finite = true;
                for (std::size_t i = 0; i < N; ++i) {
                    y_trial[i] = v_new[i] / V_new;
                    x_trial[i] = l_new[i] / L_new;
                    trial_finite = trial_finite && ValidNumber(x_trial[i]) && ValidNumber(y_trial[i]);
                }
                if (!trial_finite) break;

                bool eval_ok = false;
                try {
                    // Guarded (mechanically stable, lowest-Gibbs) roots: the plain global solver can return the
                    // unstable middle root for a water-rich liquid (#3448) and follows SatV's imposed gas phase
                    // for a dense CO2-rich phase.  Unlike evaluate_phases there is no phase-specified fallback
                    // here: where the global solve throws, the step is rejected and Phase 3 takes over.
                    HEOS.SatL->set_mole_fractions(x_trial);
                    CoolPropDbl rL = SaturationSolvers::solve_rho_Tp_global_stable(*HEOS.SatL, IO.T, IO.p);
                    HEOS.SatV->set_mole_fractions(y_trial);
                    CoolPropDbl rV = SaturationSolvers::solve_rho_Tp_global_stable(*HEOS.SatV, IO.T, IO.p);
                    if (ValidNumber(rL) && ValidNumber(rV) && rL > 0 && rV > 0) {
                        HEOS.SatL->update_DmolarT_direct(rL, IO.T);
                        HEOS.SatV->update_DmolarT_direct(rV, IO.T);

                        // Tentatively adopt the trial state and check the Gibbs energy.
                        double beta_save = beta;
                        auto x_save = IO.x;
                        auto y_save = IO.y;
                        CoolPropDbl rL_save = IO.rhomolar_liq, rV_save = IO.rhomolar_vap;
                        beta = V_new;
                        IO.x = x_trial;
                        IO.y = y_trial;
                        IO.rhomolar_liq = rL;
                        IO.rhomolar_vap = rV;
                        double G_new = compute_gibbs();

                        if (G_new < G_old + 1e-12) {
                            G_old = G_new;
                            step_ok = true;
                            eval_ok = true;
                            // Grow the trust region if the step rode its boundary.
                            if (step_norm > 0.8 * trust_radius) trust_radius = std::min(2.0 * trust_radius, 1e3);
                        } else {
                            // Gibbs increased: restore composition and density.  The
                            // SatL/SatV backends are left on the rejected trial, but the
                            // next inner attempt overwrites them and the next outer
                            // iteration re-syncs them to IO.x/IO.y at its top.
                            beta = beta_save;
                            IO.x = x_save;
                            IO.y = y_save;
                            IO.rhomolar_liq = rL_save;
                            IO.rhomolar_vap = rV_save;
                        }
                    }
                } catch (...) {
                    // density solve threw — treated as a rejected step below
                }
                if (eval_ok) break;
                // Density failure or no decrease: shrink the trust region, reset shift.
                trust_radius = 0.5 * step_norm;
                if (trust_radius < 1e-10) break;
                diagonal_shift = 0.0;
            }
            if (!step_ok) break;
        }
    }
    IO.beta = beta;

    // --- Part-2 fallback (#3342 / CoolProp-1tbe.22): Michelsen second-order minority-phase Gibbs Newton ---
    //
    // WHEN INVOKED: only after BOTH phase 1 (SS + GDEM, <= 4 loops) and phase 2 (the reduced-gradient
    // second-order Newton) have failed to converge.  Easy flashes never reach here.  Phase 2 scales
    // its gradient by beta*(1-beta), which vanishes as beta -> 0/1, so it stalls exactly at the
    // near-bubble/near-dew edge where the incipient phase is tiny -- the states master previously
    // published grossly unconverged or collapsed to a wrong single phase (#3342's silent wrong-T).
    //
    // This is an INDEPENDENT implementation of Michelsen's second-order phase-split (the METHOD is
    // published -- see METHOD PROVENANCE below; ThermoPack's tp_solver was read as an open-source
    // REFERENCE, not copied).  The method elements:
    //   * the variables are the INCIPIENT (minority) phase mole numbers a -- the vanishing liquid
    //     near the dew, the vanishing vapour near the bubble.  Its components sit far from the z_i
    //     bound, so the feasible box is not the razor a majority-phase (V ~ z) formulation hits;
    //   * a MODIFIED-Newton descent direction (a spectral variant of Michelsen's modified Cholesky:
    //     eigenvalue flip, below) so an indefinite Hessian still yields a descent step;
    //   * a single-scalar FRACTION-TO-THE-BOUNDARY limit that scales the whole step and so preserves
    //     the Newton direction, plus an ARMIJO line search on the total Gibbs.
    // Where this implementation deliberately DIVERGES from ThermoPack's specific coding: deterministic
    // cold global lowest-Gibbs density roots (vs its LIQPH/VAPPH specified roots) to keep every
    // evaluation on the same stable density sheet; the eigenvalue-flip Hessian modification (vs its
    // modified-Cholesky factorization); a single global minority phase (vs its per-component setV
    // reference-phase toggle); and CoolProp-specific guards (Wilson reseed, Gibbs-descent, VLE
    // ordering) below.
    //
    // LOGIC: seed the incipient composition from the stability trial (or Wilson K-factors when that
    // trial is ~trivial), then iterate -- build the mole-number Gibbs gradient dG/da_i = lnf_i^min -
    // lnf_i^maj and Hessian (1/A_min)[D_min - x.D_min] + (1/A_maj)[D_maj - x.D_maj], diagonalise and
    // floor its eigenvalues at max(|lambda|, eps*max|lambda|) for a guaranteed-descent, curvature-
    // scaled step, apply fraction-to-boundary + Armijo, and exit once genuine.  ADDITIVE AND SAFE:
    // publish only a GENUINE split (equal-fugacity residual <= 1e-5, non-trivial spread, interior
    // beta); on any other outcome restore the exact pre-fallback state, so it can never regress a
    // currently-passing case.
    //
    // METHOD PROVENANCE.  This is Michelsen's second-order phase-split, mirrored via ThermoPack:
    //   [M1982b]  Michelsen, "The isothermal flash problem. Part II. Phase-split calculation",
    //             Fluid Phase Equilib. 9 (1982) 21-40.  The minority/reference-phase mole-number
    //             variables are Eq.14-15 (dependent variable = the phase where the component is most
    //             abundant), the gradient dG/da_i = ln f_i^min - ln f_i^maj is Eq.16, the mole-number
    //             Hessian is Eq.17; the modified-Cholesky descent + Gibbs-decrease-accepted line
    //             search (our eigenvalue-flip is a spectral variant) is the "Second order methods"
    //             section; the Gibbs-descent/"never return to the trivial solution" and phase-removal
    //             rules motivate our genuine/Gibbs/VLE-ordering guards.
    //   [MHA1980b] Mehra, Heidemann & Aziz, "Computation of multiphase equilibria for compositional
    //             simulators", SPE 9232 (1980) -- origin of the yield-fraction/reference-phase choice
    //             adopted by M1982b Eq.14-15.
    //   [Murray1972] W. Murray, "Second derivative methods", in Methods for Unconstrained
    //             Optimization, Academic Press (1972) -- the modified-Cholesky modified-Newton.
    //   [CN1975]  Crowe & Nishio, AIChE J. 21 (1975) 528-533 -- the GDEM acceleration of Phase 1.
    //   [MM2007]  Michelsen & Mollerup, "Thermodynamic Models: Fundamentals & Computational
    //             Aspects", 2nd ed. (2007), Ch.12 -- textbook treatment of the above.
    //   [TP2017]  Wilhelmsen et al., Ind. Eng. Chem. Res. 56 (2017) 3503-3515; ThermoPack
    //             (https://github.com/thermotools/thermopack), tp_solver.f90 + optimizer.f90 --
    //             the implementation mirrored here.
    if (!converged) {
        const std::vector<CoolPropDbl> x_pre = IO.x, y_pre = IO.y;
        const CoolPropDbl beta_pre = beta, rhoL_pre = IO.rhomolar_liq, rhoV_pre = IO.rhomolar_vap;

        const bool minority_is_liquid = (beta_pre >= 0.5);  // near dew -> incipient liquid
        // Incipient composition seed.  Prefer the stability trial phase; but near the dew/bubble
        // the trial handed to this solver can be (near-)trivial (x0_stab ~ z), which makes the
        // incipient phase collapse to the feed (x == y) -- the fallback then "converges" to the
        // trivial split at iteration 0 and no genuine tiny split is ever found.  Detect that and
        // reseed from Wilson K-factors: the incipient liquid near the dew is z_i / K_i (heavy-rich)
        // and the incipient vapour near the bubble is z_i * K_i (light-rich), both genuinely
        // non-trivial, giving the Newton a real starting split to refine.
        std::vector<CoolPropDbl> w = minority_is_liquid ? x0_stab : y0_stab;
        {
            CoolPropDbl sw = 0;
            for (std::size_t i = 0; i < N; ++i)
                sw += std::max(w[i], static_cast<CoolPropDbl>(0));
            if (sw > 0) {
                for (std::size_t i = 0; i < N; ++i)
                    w[i] = std::max(w[i], static_cast<CoolPropDbl>(0)) / sw;
            } else {
                w = IO.z;
            }
            CoolPropDbl wz_spread = 0;
            for (std::size_t i = 0; i < N; ++i)
                wz_spread = std::max(wz_spread, std::abs(w[i] - IO.z[i]));
            if (wz_spread < 1e-3) {  // trial ~ feed -> reseed from Wilson K-factors
                CoolPropDbl sw2 = 0;
                for (std::size_t i = 0; i < N; ++i) {
                    CoolPropDbl Ki = std::exp(Wilson_lnK_factor(HEOS, IO.T, IO.p, i));
                    w[i] = minority_is_liquid ? IO.z[i] / Ki : IO.z[i] * Ki;
                    sw2 += w[i];
                }
                if (sw2 > 0)
                    for (std::size_t i = 0; i < N; ++i)
                        w[i] /= sw2;
                else
                    w = minority_is_liquid ? x0_stab : y0_stab;  // Wilson unusable; keep the trial
            }
        }
        // Active set: the components actually present in the feed.  A component with z_i == 0 cannot
        // appear in either phase (mole balance), so it is NOT a variable of the incipient-phase split
        // -- carrying it would put the ideal-gas term 1/x_i = inf into the fugacity Hessian and
        // log(0) into the gradient.  The Newton below runs on the active set only; inactive
        // components are pinned at a_i = 0.  Previously eval_min required 0 < a_i < z_i for EVERY i,
        // which is unsatisfiable when any z_i == 0 (or when the stability trial gave w_i == 0), so
        // the whole fallback silently no-op'd for such feeds -- e.g. a ternary z = {0.5, 0.5, 0} just
        // inside the dew line still hit the #3342 failure this code exists to fix (Ian Bell review,
        // GH #3357).
        std::vector<std::size_t> act;
        act.reserve(N);
        for (std::size_t i = 0; i < N; ++i)
            if (IO.z[i] > 0) act.push_back(i);
        const std::size_t Na = act.size();

        std::vector<CoolPropDbl> a(N, 0);  // inactive components (z_i == 0) stay pinned at 0
        // Scale the incipient amounts so every active component stays strictly below its feed amount:
        // eval_min requires 0 < a[i] < z[i], and a fixed 1e-3 factor can exceed a TRACE z_i when the
        // seed concentrates that component (e.g. a 1e-4 feed fraction with w_i > 0.1), which would
        // fail the seed evaluation and make the whole fallback silently no-op.  Cap the factor at
        // 1e-3 and at half the tightest z_i / w_i ratio.  An active component the trial left at
        // w_i == 0 is floored to a tiny positive interior seed rather than 0, so it stays a genuine
        // (log-finite) variable the Newton can grow instead of failing the seed evaluation.
        CoolPropDbl seed_frac = 1e-3;
        for (std::size_t i = 0; i < N; ++i)
            if (w[i] > 0 && IO.z[i] > 0) seed_frac = std::min(seed_frac, 0.5 * IO.z[i] / w[i]);
        for (std::size_t i = 0; i < N; ++i) {
            if (!(IO.z[i] > 0)) continue;  // inactive: pinned at 0
            a[i] = seed_frac * w[i];
            if (!(a[i] > 0)) a[i] = 1e-6 * IO.z[i];  // active but w_i == 0: keep it strictly interior
        }
        rho_warm_L = -1;
        rho_warm_V = -1;

        // Bound the total search cost: eval_min forces two cold global density solves per call, and
        // fb_max_iter * max_ls line-search tries would otherwise allow thousands of them per failed
        // flash -- and this fallback fires exactly in the near-dew/near-bubble band that envelope
        // tracing walks through point after point (Ian Bell review, GH #3357).  fb_evals counts every
        // eval_min call; the outer loop and line search stop once the budget is spent.  The final
        // measurement eval_min after the loop is deliberately outside the budget so a last accepted
        // (already-evaluated) step is still published.
        const int fb_max_evals = 500;
        int fb_evals = 0;

        // Evaluate the two-phase state from minority mole numbers a; leaves IO.x/IO.y/rho + SatL/SatV
        // on that state and returns total Gibbs G and equal-fugacity residual mg.
        auto eval_min = [&](const std::vector<CoolPropDbl>& aa, double& G, double& mg) -> bool {
            ++fb_evals;
            CoolPropDbl A = 0, B = 0;
            for (std::size_t i = 0; i < N; ++i) {
                if (!(IO.z[i] > 0)) {
                    if (aa[i] != 0) return false;  // an inactive (z_i == 0) component must stay pinned at 0
                    continue;
                }
                if (!(aa[i] > 0) || !(aa[i] < IO.z[i])) return false;
                A += aa[i];
                B += IO.z[i] - aa[i];
            }
            if (!(A > 0) || !(B > 0)) return false;
            std::vector<CoolPropDbl> mn(N, 0), mj(N, 0);
            for (std::size_t i = 0; i < N; ++i) {
                if (!(IO.z[i] > 0)) continue;  // inactive -> mn/mj stay 0 (component absent from both phases)
                mn[i] = aa[i] / A;
                mj[i] = (IO.z[i] - aa[i]) / B;
            }
            if (minority_is_liquid) {
                IO.x = mn;
                IO.y = mj;
                beta = B;
            } else {
                IO.y = mn;
                IO.x = mj;
                beta = A;
            }
            // Force the cold global (lowest-Gibbs) density solve every FB evaluation.  The warm-
            // start local Newton drifts to a nearby metastable root (within the 0.5x-2x branch
            // guard) after the first call, so the incipient/majority densities land on the wrong
            // sheet -- the objective, gradient and acceptance test then live on a higher-Gibbs
            // surface and the line search stalls.  Global keeps every evaluation on the same
            // stable roots the seed was built on.  (Where the global solve throws, evaluate_phases falls back
            // to the lower-Gibbs of the two phase-specified roots -- not necessarily the global solver's
            // sheet, so an objective mixing both kinds of evaluation can be discontinuous there.)
            rho_warm_L = -1;
            rho_warm_V = -1;
            // The whole density + fugacity evaluation is wrapped: evaluate_phases already catches the
            // density solve, but update_DmolarT_direct / fugacity_coefficient can also throw a
            // CoolPropBaseError.  Returning false on ANY throw keeps the fallback exception-safe --
            // a failed evaluation is handled gracefully (no-step / non-genuine -> restore), never
            // escaping solve_michelsen to turn a graceful single-phase fallback into a hard abort.
            try {
                if (!evaluate_phases()) return false;
                HEOS.SatL->set_mole_fractions(IO.x);
                HEOS.SatL->update_DmolarT_direct(IO.rhomolar_liq, IO.T);
                HEOS.SatV->set_mole_fractions(IO.y);
                HEOS.SatV->update_DmolarT_direct(IO.rhomolar_vap, IO.T);
                mg = 0;
                G = 0;
                for (std::size_t i = 0; i < N; ++i) {
                    // Skip inactive (z_i == 0) components: absent from both phases (x_i == y_i == 0),
                    // so log(0) would poison mg/G.  An active component always has BOTH fractions > 0
                    // (0 < a_i < z_i), so this gate never drops a real equal-fugacity residual term.
                    // Use && (both zero) not || so a hypothetical one-phase-pure component fails closed.
                    if (!(IO.x[i] > 0) && !(IO.y[i] > 0)) continue;
                    CoolPropDbl lV = std::log(IO.y[i]) + std::log(HEOS.SatV->fugacity_coefficient(i));
                    CoolPropDbl lL = std::log(IO.x[i]) + std::log(HEOS.SatL->fugacity_coefficient(i));
                    mg = std::max(mg, std::abs(lV - lL));
                    G += (1.0 - beta) * IO.x[i] * lL;
                    G += beta * IO.y[i] * lV;
                }
            } catch (...) {
                return false;
            }
            return ValidNumber(G) && ValidNumber(mg);
        };

        double fb_G_old = 0, mg = 0;
        bool ok = eval_min(a, fb_G_old, mg);  // seeds IO/SatL/SatV synced to a
        // Globalised Newton on the minority mole numbers a, mirroring ThermoPack
        // tp_solver::mod_newton_search + optimizers::mod_newton: a positive-definite
        // (guaranteed-descent) Newton direction with a steepest-descent safeguard, a single-
        // scalar fraction-to-the-boundary limit that preserves the Newton direction, and an
        // Armijo backtracking line search on the total Gibbs.  Works directly in mole numbers
        // (no 2*sqrt(a) transform) using the mole-number Gibbs Hessian's own z/(x*y)
        // conditioning; eval_min uses the cold global (lowest-Gibbs) density roots so every
        // evaluation stays on the same stable density sheet as the seed.
        const int fb_max_iter = 100;
        const double armijo_c1 = 1e-4;
        const int max_ls = 40;               // Armijo backtracking tries per outer iteration
        const double fb_genuine_tol = 1e-5;  // engineering equal-fugacity tolerance (matches the final gate)
        const int stall_genuine = 3;         // exit once genuine and floored
        double G_cur = fb_G_old;             // consistent with the seed eval_min (cold global roots)
        double mg_best = mg;                 // lowest residual seen so far (the floor)
        int stall = 0;                       // iterations since the floor last improved meaningfully
        for (int it = 0; ok && it < fb_max_iter; ++it) {
            if (fb_evals >= fb_max_evals) break;  // evaluation budget spent (Ian Bell review, GH #3357)
            if (mg < gibbs_tol) break;            // quadratic-converged
            // Stall exit: once the split is GENUINE (mg <= 1e-5) the equal-fugacity residual has
            // floored at ~1e-7 on density-solve accuracy, well before the 1e-9 quadratic target, so
            // exit rather than grind to the maxiter cap.  Track the FLOOR (mg_best), not the previous
            // iterate: near the floor mg micro-oscillates (e.g. 1.43e-6 <-> 1.46e-6), and comparing
            // against the previous value keeps flipping the counter so a genuine split never exits.
            // Only a meaningful (>0.1%) drop in the floor resets the counter.
            if (mg < mg_best * (1.0 - 1e-3)) {
                mg_best = mg;
                stall = 0;
            } else {
                mg_best = std::min(mg_best, mg);
                if (mg < fb_genuine_tol && ++stall >= stall_genuine) break;  // genuine and floored
            }
            CoolPropDbl A = 0;
            for (std::size_t i = 0; i < N; ++i)
                A += a[i];
            CoolPropDbl B = 1.0 - A;                  // z normalized to 1
            if (!(A > 1e-14) || !(B > 1e-14)) break;  // phase amount hit a bound
            // Phase-vanishing bail: if the incipient amount collapses far below any genuine near-dew
            // split (A ~ 1e-4 there) the feed is single-phase at this T -- no split exists -- so stop
            // instead of iterating to the cap on a residual that will never reach genuine.
            if (A < 1e-6 && mg > fb_genuine_tol) break;

            // SatL/SatV are synced to the current a (from the seed or the last accepted line-
            // search step).  Build the mole-number Gibbs gradient dG/da_i = ln f_i^min - ln
            // f_i^maj and the Hessian (1/A)[D_min - x.D_min] + (1/B)[D_maj - x.D_maj].
            HelmholtzEOSMixtureBackend* Smin = minority_is_liquid ? HEOS.SatL.get() : HEOS.SatV.get();
            HelmholtzEOSMixtureBackend* Smaj = minority_is_liquid ? HEOS.SatV.get() : HEOS.SatL.get();
            std::vector<CoolPropDbl> mnc(N, 0), mjc(N, 0);
            for (std::size_t ia = 0; ia < Na; ++ia) {
                const std::size_t i = act[ia];
                mnc[i] = a[i] / A;
                mjc[i] = (IO.z[i] - a[i]) / B;
            }
            // Build the gradient and mole-number Gibbs Hessian on the ACTIVE set only (indices with
            // z_i > 0).  An inactive component carries 1/x_i = inf in the fugacity derivative's ideal
            // term and log(0) in the gradient, so it is dropped from the variable set rather than
            // pinned with a patched identity row (Ian Bell review, GH #3357).  For an all-active feed
            // (Na == N) this is byte-identical to the previous full-N system.
            Eigen::MatrixXd Dmin(Na, Na), Dmaj(Na, Na), Hm(Na, Na);
            Eigen::VectorXd grad(Na);
            // Fugacity composition derivatives d(ln f_i)/dx_j.  XN_INDEPENDENT is the correct
            // convention for the mole-number Hessian below (all x_i independent, then projected); the
            // last-component ideal-term bug that used to corrupt row N-1 here is now fixed at the
            // source in MixtureDerivatives::dln_fugacity_dxj__constT_p_xi (GH #3342, FD-verified).
            for (std::size_t ia = 0; ia < Na; ++ia) {
                const std::size_t i = act[ia];
                for (std::size_t ja = 0; ja < Na; ++ja) {
                    const std::size_t j = act[ja];
                    Dmin(ia, ja) = CoolProp::MixtureDerivatives::dln_fugacity_dxj__constT_p_xi(*Smin, i, j, CoolProp::XN_INDEPENDENT);
                    Dmaj(ia, ja) = CoolProp::MixtureDerivatives::dln_fugacity_dxj__constT_p_xi(*Smaj, i, j, CoolProp::XN_INDEPENDENT);
                }
            }
            for (std::size_t ia = 0; ia < Na; ++ia) {
                const std::size_t i = act[ia];
                CoolPropDbl lnf_min = std::log(mnc[i]) + std::log(Smin->fugacity_coefficient(i));
                CoolPropDbl lnf_maj = std::log(mjc[i]) + std::log(Smaj->fugacity_coefficient(i));
                grad(ia) = lnf_min - lnf_maj;  // dG/da_i
            }
            std::vector<CoolPropDbl> sMinV(Na, 0), sMajV(Na, 0);
            for (std::size_t ia = 0; ia < Na; ++ia)
                for (std::size_t ka = 0; ka < Na; ++ka) {
                    sMinV[ia] += mnc[act[ka]] * Dmin(ia, ka);
                    sMajV[ia] += mjc[act[ka]] * Dmaj(ia, ka);
                }
            for (std::size_t ia = 0; ia < Na; ++ia)
                for (std::size_t ja = 0; ja < Na; ++ja)
                    Hm(ia, ja) = (Dmin(ia, ja) - sMinV[ia]) / A + (Dmaj(ia, ja) - sMajV[ia]) / B;
            // Symmetrize away finite-difference asymmetry before the SPD solve.
            Hm = (0.5 * (Hm + Hm.transpose())).eval();

            // Eigenvalue-modified Newton direction.  The mole-number Gibbs Hessian is (a) genuinely
            // INDEFINITE far from the solution -- the dominant component's diagonal can be negative,
            // so LM diag scaling can never make it PD -- and (b) severely ill-conditioned near the
            // dew (a stiff ~1e5 trace-component direction alongside a soft phase-amount mode).
            // Diagonalise Hm (symmetric) and floor its eigenvalues at a fraction of the largest:
            // this both guarantees a descent direction (ThermoPack's modified-Cholesky role) and
            // caps the condition number, so the step along the soft mode stays bounded and the
            // single fraction-to-the-boundary scalar no longer has to throttle the stiff directions.
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(Hm);
            if (es.info() != Eigen::Success) break;  // eigensolve failed
            const Eigen::VectorXd& evals = es.eigenvalues();
            const Eigen::MatrixXd& Q = es.eigenvectors();
            // Gill-Murray-style modification: replace each eigenvalue lambda_k by max(|lambda_k|,
            // floor).  Taking the ABSOLUTE value of a negative eigenvalue (rather than flooring it
            // to ~0) turns negative curvature into a curvature-scaled DESCENT step of moderate
            // length -- flooring to ~0 instead gives a huge step along that mode that the boundary
            // limit then throttles to nothing.  The relative floor only caps the condition number.
            const double efloor = 1e-10 * std::max(evals.cwiseAbs().maxCoeff(), 1e-300);
            Eigen::VectorXd gq = Q.transpose() * grad;
            for (std::size_t ia = 0; ia < Na; ++ia)
                gq(ia) /= std::max(std::abs(evals(ia)), efloor);
            Eigen::VectorXd d = -(Q * gq);  // = -(modified Hm)^{-1} grad, guaranteed descent

            // Fraction-to-the-boundary (ThermoPack limitDV): one scalar keeps every active
            // 0 < a_i + t*d_i < z_i, preserving the Newton direction (a per-component clamp would
            // not -- that is what pinned trace components in the previous formulation).
            double t = 1.0;
            for (std::size_t ia = 0; ia < Na; ++ia) {
                const std::size_t i = act[ia];
                double di = d(ia);
                if (a[i] + di <= 0.0)
                    t = std::min(t, -static_cast<double>(a[i]) / di);
                else if (a[i] + di >= IO.z[i])
                    t = std::min(t, (static_cast<double>(IO.z[i]) - static_cast<double>(a[i])) / di);
            }
            if (t < 1.0) d *= (t * (1.0 - 1e-10));

            const double gTd = grad.dot(d);  // directional derivative (< 0 for a descent step)

            // Armijo backtracking line search on the total Gibbs.
            double alpha = 1.0;
            bool step_accepted = false;
            std::vector<CoolPropDbl> at(N);
            for (int ls = 0; ls < max_ls; ++ls) {
                if (fb_evals >= fb_max_evals) break;  // evaluation budget spent (Ian Bell review, GH #3357)
                at = a;                               // inactive components stay pinned at their (zero) value
                for (std::size_t ia = 0; ia < Na; ++ia)
                    at[act[ia]] = a[act[ia]] + alpha * d(ia);
                double G_new = 0, mg_new = 0;
                if (eval_min(at, G_new, mg_new) && G_new <= G_cur + armijo_c1 * alpha * gTd) {
                    a = at;
                    G_cur = G_new;
                    mg = mg_new;
                    step_accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
            if (!step_accepted) break;  // line search could not find a Gibbs-decreasing step
        }
        // Re-sync IO/SatL/SatV to the final iterate a and measure the split we would publish.  The
        // line search stops at a genuine equal-fugacity equilibrium (mg ~ 1e-7) but rarely reaches
        // the ultra-strict 1e-9 quadratic-convergence target, so accept the fallback when it
        // produced a GENUINE two-phase split -- non-trivial composition spread, an interior phase
        // fraction, and an equal-fugacity residual at engineering tolerance.  The non-trivial +
        // interior guard is applied to EVERY acceptance (not just the near-1e-9 path): the line
        // search can also drive x -> y, which trivially satisfies equal fugacity (mg -> 0) but is a
        // collapsed single-phase state that must never be published as two-phase (GH #3168 /
        // CoolProp-zgpy).  Restore the exact pre-fallback state otherwise, so a failed fallback can
        // never regress the caller.
        double G_fin = 0, mg_fin = 0;
        const bool fb_eval_ok = eval_min(a, G_fin, mg_fin);
        CoolPropDbl fb_spread = 0;
        for (std::size_t i = 0; i < N; ++i)
            fb_spread = std::max(fb_spread, std::abs(IO.x[i] - IO.y[i]));
        // Gibbs-descent guard: publish a two-phase split ONLY if its reduced Gibbs lies below the
        // single-phase (feed) Gibbs.  Now that the fallback is a competent optimiser it can converge
        // to a genuine equal-fugacity split even for a stability FALSE POSITIVE (a subcooled liquid
        // or superheated vapour, e.g. GH #3168 methanol-benzene) -- but that split is METASTABLE
        // (higher Gibbs than the single phase) and must not be published as two-phase.  Compute the
        // single-phase reference at the feed with the same cold global (lowest-Gibbs) root eval_min
        // uses, so the comparison is on one consistent surface.
        double G_single = HUGE_VAL;
        {
            HEOS.SatL->set_mole_fractions(IO.z);
            // Single-phase feed Gibbs at a given density root (HUGE_VAL if the root/eval is unusable).
            auto feed_gibbs = [&](CoolPropDbl rz) -> double {
                if (!(rz > 0)) return HUGE_VAL;
                try {
                    HEOS.SatL->update_DmolarT_direct(rz, IO.T);
                    double gs = 0;
                    for (std::size_t i = 0; i < N; ++i)
                        if (IO.z[i] > 0)
                            gs +=
                              static_cast<double>(IO.z[i]) * (std::log(static_cast<double>(IO.z[i])) + std::log(HEOS.SatL->fugacity_coefficient(i)));
                    return ValidNumber(gs) ? gs : HUGE_VAL;
                } catch (...) {
                    return HUGE_VAL;
                }
            };
            // Prefer the global lowest-Gibbs root -- it already selects the stable single phase.
            CoolPropDbl rw = -1, rz_global = -1;
            try {
                rz_global = solve_trial_rho_warm(*HEOS.SatL, IO.T, IO.p, rw);
            } catch (...) {
                rz_global = -1;
            }
            if (rz_global > 0) {
                G_single = feed_gibbs(rz_global);
            } else {
                // The global root can fail for a multiparameter mixture when p lies between the
                // spinodal pressures -- the near-dew regime this fallback targets (the same failure
                // check_stability_michelsen guards at ~2108).  Solve BOTH phase-specified roots and
                // take the LOWER-Gibbs one: taking the first that solves (e.g. the gas branch) could
                // pick a higher-Gibbs branch and make the descent guard too lenient, letting a
                // metastable split through.
                for (int which = 0; which < 2; ++which) {
                    const phases fl = (which == 0) ? iphase_gas : iphase_liquid;
                    CoolPropDbl rz = -1;
                    try {
                        const ScopedImposedPhase imposed(*HEOS.SatL, fl);  // restores SatL's own phase on exit
                        rz = HEOS.SatL->solver_rho_Tp(IO.T, IO.p);
                    } catch (...) {
                        rz = -1;
                    }
                    G_single = std::min(G_single, feed_gibbs(rz));
                }
            }
        }
        // Gibbs-descent guard -- fail CLOSED.  The split is accepted only when a FINITE single-phase
        // reference was actually obtained AND the split's Gibbs energy is below it.  If no reference
        // could be computed at all (G_single stays HUGE_VAL -- extremely rare: neither the global nor
        // either phase-specified root solved, a pathological no-root state rather than the
        // between-spinodals case the phase-specified fallback already covers), the guard fails and
        // the fallback does not publish, rather than accepting on a vacuous G_fin < HUGE_VAL compare.
        const bool g_single_valid = ValidNumber(G_single) && G_single < HUGE_VAL;
        const bool fb_lower_gibbs = fb_eval_ok && g_single_valid && ValidNumber(G_fin) && G_fin < G_single - 1e-10;
        // Vapour-liquid ordering: solve_michelsen is a VLE flash, so a genuine split must have the
        // liquid denser than the vapour.  A split with rho_vap >= rho_liq is a mislabeled/spurious
        // liquid-liquid split -- e.g. the poor-binary-parameter methanol-benzene LLE the EOS predicts (GH #3168);
        // the flash finds it (lower Gibbs per the model) but it must not be published as VLE.
        const bool fb_vle_order = IO.rhomolar_liq > IO.rhomolar_vap;
        // Interior-beta bound matched to the CALLER's collapse guard (PT_flash_mixtures uses 1e-10),
        // consistent with the near_converged_genuine relaxation below (Ian Bell review, GH #3357):
        // gate at 1e-8 here would restore (and typically throw) a genuine but extremely-near-dew split
        // whose vanishing incipient amount puts beta within 1e-8 of a bound -- exactly the split the
        // caller would publish.  The spread / equal-fugacity / lower-Gibbs / VLE-ordering guards still
        // reject a collapsed or metastable split; beta-collapse itself is delegated to the caller.
        const bool fb_genuine = fb_eval_ok && ValidNumber(mg_fin) && mg_fin <= 1e-5 && fb_spread >= 1e-4 && beta > 1e-10 && beta < 1.0 - 1e-10
                                && fb_lower_gibbs && fb_vle_order;
        if (fb_genuine) {
            // eval_min left IO.x/IO.y/beta/rho on the accepted split; the always-run recompute block
            // below re-derives `converged` from the published residual, so no need to set it here.
            IO.beta = beta;
        } else {
            IO.x = x_pre;
            IO.y = y_pre;
            beta = beta_pre;
            IO.beta = beta;
            IO.rhomolar_liq = rhoL_pre;
            IO.rhomolar_vap = rhoV_pre;
        }
    }
    // Normalise the phase labels to the VLE convention (liquid = the denser phase) before publishing.
    // Any stage of this solver -- in particular the Phase-2 second-order Newton, which has no
    // ordering guard of its own -- can converge to the correct physical split but with the
    // liquid/vapour labels transposed: x <-> y, the densities swapped, and beta on the wrong side
    // (GH #3357: near-dew natural-gas points otherwise publish Q = 1 - Q_true with x/y inverted).
    // The equal-fugacity split is symmetric in its labels, so this relabeling is exact and the
    // material balance z = (1 - beta) x + beta y is invariant under it.  Doing it here, before the
    // recompute below, re-syncs SatL/SatV to the corrected assignment.  (The fallback's fb_vle_order
    // guard already blocks an inverted split from that stage; this covers the stages without one.)
    if (ValidNumber(IO.rhomolar_liq) && ValidNumber(IO.rhomolar_vap) && IO.rhomolar_liq < IO.rhomolar_vap) {
        std::vector<CoolPropDbl> x_tmp = IO.x;
        IO.x = IO.y;
        IO.y = x_tmp;
        const CoolPropDbl rho_tmp = IO.rhomolar_liq;
        IO.rhomolar_liq = IO.rhomolar_vap;
        IO.rhomolar_vap = rho_tmp;
        beta = 1.0 - beta;
        IO.beta = beta;
    }
    // Recompute the equal-fugacity residual on the FINAL published (IO.x, IO.y) state
    // so the gate below tests exactly what is returned, not a pre-step value captured
    // at the top of the last iteration (which could over-throw a split that converged
    // on its final accepted step).
    {
        HEOS.SatL->set_mole_fractions(IO.x);
        HEOS.SatL->update_DmolarT_direct(IO.rhomolar_liq, IO.T);
        HEOS.SatV->set_mole_fractions(IO.y);
        HEOS.SatV->update_DmolarT_direct(IO.rhomolar_vap, IO.T);
        double final_max_g = 0;
        for (std::size_t i = 0; i < N; ++i) {
            // Skip a component absent from BOTH phases (x_i == y_i == 0): now that the fallback can
            // publish a split for a feed with a zero mole fraction, log(0) here would make the
            // residual term NaN and rely on std::max's argument order to absorb it (the recurring
            // "non-finite absorbed by std::max" trap).  An active component has both fractions > 0, so
            // this drops only the absent-component terms -- mirroring the guard in eval_min.  Use &&
            // (both zero), not || : if a single component were ever pure in one phase (x_i == 0 but
            // y_i > 0 -- unreachable today, since an exact zero fraction only arises from z_i == 0)
            // its real residual is +inf, and && lets that fail CLOSED (non-convergence) instead of
            // silently dropping it.
            if (!(IO.x[i] > 0) && !(IO.y[i] > 0)) continue;
            double l_act = std::log(IO.x[i]) + std::log(HEOS.SatL->fugacity_coefficient(i));
            double v_act = std::log(IO.y[i]) + std::log(HEOS.SatV->fugacity_coefficient(i));
            final_max_g = std::max(final_max_g, std::abs(v_act - l_act));
        }
        last_max_g = final_max_g;
        converged = (final_max_g < gibbs_tol);
    }

    // Convergence gate (GitHub #3168, refined for #3192): never publish a grossly-unconverged
    // or trivial split -- the stability-false-positive signature #3168 targets -- but DO accept
    // a genuine, near-converged equilibrium.  The original hard 1e-7 throw also discarded real
    // wide-boiling splits that converge only to ~1e-6 (SS converges linearly and the second-order
    // stage stalls for stiff mixtures), so a true two-phase state was silently misclassified as
    // single-phase.  Distinguish the two: a genuine split has a non-trivial composition spread
    // AND an interior phase fraction AND an equal-fugacity residual at engineering tolerance; a
    // false positive is trivial (x==y), collapsed (beta -> 0/1), or grossly unconverged.
    CoolPropDbl spread = 0;
    for (std::size_t i = 0; i < N; ++i)
        spread = std::max(spread, std::abs(IO.x[i] - IO.y[i]));
    // Converged-trivial guard (the converged-path half of #3168): a split that is composition-
    // trivial (x == y) satisfies the equal-fugacity residual identically, so converged == true does
    // NOT imply a real two-phase state -- reject it even though the residual is met.  Gate ONLY on
    // the composition spread here, NOT on beta: a genuine dew/bubble split legitimately has beta
    // -> 0/1 (a vanishing incipient phase, the #3342 target -- e.g. a flash AT the dew point returns
    // beta ~ 1 with a full-size composition spread), and collapse of beta to a single phase is
    // handled by the caller's own beta -> 0/1 guard.  The trivial threshold (1e-7) sits far below
    // any genuine split, including near-critical, so this does not reject a real split.
    const bool converged_trivial = !(spread > 1e-7);
    // When NOT at the strict quadratic tolerance, additionally require a genuine near-converged
    // equilibrium -- engineering residual and a non-trivial composition spread -- else throw,
    // restoring the no-silent-wrong-answer contract for wide-boiling splits that stall at ~1e-6.
    // Do NOT gate on beta here (Ian Bell review, GH #3357): as the converged_trivial comment above
    // explains, a genuine dew/bubble split legitimately has beta -> 0/1 (a vanishing incipient
    // phase, the #3342 target), and collapse to a single phase is the CALLER's business -- and the
    // caller (PT_flash_mixtures) only collapses at 1e-10, so a beta gate at 1e-8 here would throw a
    // near-dew split (e.g. residual ~1e-6 at beta = 1 - 1e-9) that the caller would have published.
    const bool near_converged_genuine = ValidNumber(last_max_g) && last_max_g <= 1e-5 && spread >= 1e-4;
    if (converged_trivial || (!converged && !near_converged_genuine)) {
        IO.nonconvergence = true;
        throw SolutionError(format("PTflash_twophase::solve_michelsen failed to converge: max|ln f_V - ln f_L| = %g at T = %g K, p = %g Pa",
                                   last_max_g, static_cast<double>(IO.T), static_cast<double>(IO.p)));
    }
}

void SaturationSolvers::PTflash_twophase::solve_legacy() {
    const std::size_t N = IO.x.size();
    int iter = 0;
    double min_rel_change = NAN;
    do {
        // Build the Jacobian and residual vectors
        build_arrays();

        // Solve for the step; v is the step with the contents
        // [delta(x'_0), delta(x'_1), ..., delta(x'_{N-1}), delta(x''_0), delta(x''_1), ..., delta(x''_{N-1})]

        // Uncomment to see Jacobian and residual at every step
        //std::cout << vec_to_string(J, "%0.12Lg") << std::endl;
        //std::cout << vec_to_string(-r, "%0.12Lg") << std::endl;

        Eigen::VectorXd v = J.colPivHouseholderQr().solve(-r);

        for (unsigned int i = 0; i < N - 1; ++i) {
            err_rel[i] = v[i] / IO.x[i];
            IO.x[i] += v[i];
            err_rel[i + (N - 1)] = v[i + (N - 1)] / IO.y[i];
            IO.y[i] += v[i + (N - 1)];
        }
        IO.x[N - 1] = 1 - std::accumulate(IO.x.begin(), IO.x.end() - 1, 0.0);
        IO.y[N - 1] = 1 - std::accumulate(IO.y.begin(), IO.y.end() - 1, 0.0);

        //std::cout << format("\t%Lg ", this->error_rms) << T << " " << rhomolar_liq << " " << rhomolar_vap << " v " << vec_to_string(v, "%0.10Lg")  << " x " << vec_to_string(x, "%0.10Lg") << " r " << vec_to_string(r, "%0.10Lg") << std::endl;

        min_rel_change = err_rel.cwiseAbs().minCoeff();
        iter++;

        if (iter == IO.Nstep_max) {
            throw ValueError(format("PTflash_twophase::call reached max number of iterations [%d]", IO.Nstep_max));
        }
    } while (this->error_rms > 1e-9 && min_rel_change > 1000 * DBL_EPSILON && iter < IO.Nstep_max);

    // Recover the vapor molar fraction (beta) from the converged overall mass
    // balance z_i = (1 - beta) x_i + beta y_i.  The amount-of-substance
    // residuals in build_arrays() drive (z_i - x_i)/(y_i - x_i) to a single
    // common value across all components, so any component yields the same
    // beta; pick the one with the largest phase separation |y_i - x_i| for
    // numerical robustness.  Without this the caller (PT_flash_mixtures) reads
    // the default beta = 0.5 and reports a wrong vapor quality and bulk density
    // for every two-phase mixture (CoolProp-1tbe.1); solve_michelsen() sets
    // IO.beta with the same convention.
    std::size_t i_best = 0;
    CoolPropDbl sep_best = -1;
    for (std::size_t i = 0; i < N; ++i) {
        CoolPropDbl sep = std::abs(IO.y[i] - IO.x[i]);
        if (sep > sep_best) {
            sep_best = sep;
            i_best = i;
        }
    }
    if (sep_best > 10 * DBL_EPSILON) {
        IO.beta = (IO.z[i_best] - IO.x[i_best]) / (IO.y[i_best] - IO.x[i_best]);
    } else {
        // Degenerate (trivial) split: the phases are numerically identical, so
        // beta is undefined.  Signal a non-split so the caller falls back to
        // the single-phase branch rather than dividing by ~zero.
        IO.beta = 0;
    }
}
void SaturationSolvers::PTflash_twophase::build_arrays() {
    const std::size_t N = IO.x.size();

    r.resize(2 * N - 2);
    J.resize(2 * N - 2, 2 * N - 2);
    err_rel.resize(2 * N - 2);

    HEOS.SatL->set_mole_fractions(IO.x);
    HEOS.SatL->update_TP_guessrho(IO.T, IO.p, IO.rhomolar_liq);

    HEOS.SatV->set_mole_fractions(IO.y);
    HEOS.SatV->update_TP_guessrho(IO.T, IO.p, IO.rhomolar_vap);

    // Independent variables are
    // [delta(x'_0), delta(x'_1), ..., delta(x'_{N-1}), delta(x''_0), delta(x''_1), ..., delta(x''_{N-1})]

    // First N residuals are the iso-fugacity condition
    for (std::size_t k = 0; k < N; ++k) {
        r(k) = log(HEOS.SatL->fugacity(k) / HEOS.SatV->fugacity(k));
        for (std::size_t j = 0; j < N - 1; ++j) {
            if (k == N - 1) {
                J(k, j) = MixtureDerivatives::dln_fugacity_dxj__constT_p_xi(*(HEOS.SatL.get()), k, j, XN_DEPENDENT);
                J(k, j + N - 1) = -MixtureDerivatives::dln_fugacity_dxj__constT_p_xi(*(HEOS.SatV.get()), k, j, XN_DEPENDENT);
            } else {
                J(k, j) = MixtureDerivatives::dln_fugacity_dxj__constT_p_xi(*(HEOS.SatL.get()), k, j, XN_DEPENDENT);
                J(k, j + N - 1) = -MixtureDerivatives::dln_fugacity_dxj__constT_p_xi(*(HEOS.SatV.get()), k, j, XN_DEPENDENT);
            }
        }
    }
    // Next N-2 residuals are amount of substance balances
    for (std::size_t i = 0; i < N - 2; ++i) {
        std::size_t k = i + N;
        r(k) = (IO.z[i] - IO.x[i]) / (IO.y[i] - IO.x[i]) - (IO.z[N - 1] - IO.x[N - 1]) / (IO.y[N - 1] - IO.x[N - 1]);
        for (std::size_t j = 0; j < N - 2; ++j) {
            J(k, j) = (IO.z[j] - IO.x[j]) / POW2(IO.y[j] - IO.x[j]);
            J(k, j + N - 1) = -(IO.z[j] - IO.x[j]) / POW2(IO.y[j] - IO.x[j]);
        }
        std::size_t j = N - 2;
        J(k, j) = -(IO.z[j] - IO.x[j]) / POW2(IO.y[j] - IO.x[j]);
        J(k, j + N - 1) = +(IO.z[j] - IO.x[j]) / POW2(IO.y[j] - IO.x[j]);
    }
    this->error_rms = r.norm();
}
} /* namespace CoolProp*/

#if defined(ENABLE_CATCH)
#    include <catch2/catch_all.hpp>

TEST_CASE("Check the PT flash calculation for two-phase inputs", "[flash][PTflash_twophase]") {
    shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory("HEOS", "Propane&Ethane"));
    AS->set_mole_fractions(std::vector<double>(2, 0.5));
    // Dewpoint calculation
    AS->update(CoolProp::PQ_INPUTS, 101325, 1);

    // Do a dummy calculation at the dewpoint state - make sure all the residuals are zero as they should be
    CoolProp::SaturationSolvers::PTflash_twophase_options o;
    o.x = AS->mole_fractions_liquid();
    o.y = AS->mole_fractions_vapor();
    o.z = AS->get_mole_fractions();
    o.rhomolar_liq = AS->saturated_liquid_keyed_output(CoolProp::iDmolar);
    o.rhomolar_vap = AS->saturated_vapor_keyed_output(CoolProp::iDmolar);
    o.T = AS->T();
    o.p = AS->p();
    o.omega = 1.0;
    CoolProp::SaturationSolvers::PTflash_twophase solver(*static_cast<CoolProp::HelmholtzEOSMixtureBackend*>(AS.get()), o);
    solver.build_arrays();
    // Two iso-fugacity residuals for a binary (r is sized 2*N-2 with N = 2); assert the size so the
    // norm below cannot pass vacuously as 0 if the residual vector ever ends up empty.
    REQUIRE(solver.r.size() == 2);
    double err = solver.r.norm();
    // The state fed in here came from the PQ dewpoint flash above, so this residual can only be as
    // small as THAT solver converged it.  newton_raphson_saturation::call stops on
    // `error_rms > 1e-7` (see its do/while at the end of the function), so 1e-7 is the tightest
    // bound anything upstream guarantees.  Two footnotes on that, measured rather than assumed:
    //
    //  * `error_rms` is set by build_arrays() at the TOP of the do-loop, so at the while-test it is
    //    the residual of the iterate BEFORE the step just taken; the returned point's residual is
    //    never evaluated.  Instrumented here, the loop runs exactly ONE iteration and exits with
    //    error_rms = 7.195841e-10 (the Wilson initial guess was already that good), having applied
    //    a Newton step of relative size 3.4e-14 -- which is why the value this test then measures,
    //    7.195839e-10, is the guess's residual and not something the Newton step produced.  So 1e-7
    //    bounds the pre-step iterate, and the returned point inherits it in practice, not by proof.
    //  * This assertion used to read 1e-10 and FAILED ON MASTER at 7.196e-10.  #3323 attributed the
    //    move to the flash hardening in #3167/#3168/#3187/#3196; a git bisect over
    //    2026-04-22..2026-06-22 names none of those.  The first bad commit is 513f3245f ("Mixture
    //    HSU_P flash + DHSU_T + HSU_D", #3148), which changed saturation_Wilson() in VLERoutines.h
    //    to try bounded Brent before unbounded Secant for the Wilson K-factor initial guess (a
    //    robustness fix carried over from PR #2720) -- squarely on this PQ dewpoint path.  The
    //    better guess lands close enough that the loop exits after one iteration at 7.2e-10 instead
    //    of iterating down to ~1e-12.  Both satisfy the solver's 1e-7; only the landing point moved.
    //
    // The landing point is not stable within a single build either, which is the real reason a
    // tight bound here is unmaintainable.  Sweeping the flash INPUT pressure by +/-6 ULP (relative
    // 1.5e-16) and redoing the whole dewpoint solve gives, in order:
    //
    //   3.05e-12 7.19e-10 5.07e-13 7.21e-10 7.20e-10 2.53e-12 7.20e-10
    //   6.63e-12 7.18e-10 2.69e-13 7.21e-10 7.15e-10 1.18e-11
    //
    // Bimodal, no trend, roughly half the samples above 1e-10.  Rebuilding src/Helmholtz.cpp alone
    // with -ffp-contract=off (no source change at all) moves it to 1.02e-11 -- the same experiment
    // that identifies FMA contraction as the mechanism behind the sibling all_deltaonly failure.
    //
    // 1e-7 still catches what this test exists to catch: if build_arrays() constructed the wrong
    // residual, or the dewpoint state were not a two-phase solution at all, `err` would be O(1) --
    // not O(1e-9).  One thing it cannot catch, so nobody over-trusts it: r(k) = log(f_liq / f_vap),
    // so a symmetric sign error -- log(f_vap / f_liq) -- negates every component, leaving r.norm()
    // identical to rounding.  It was not a sign-error detector at 1e-10 either.
    CAPTURE(err);
    REQUIRE(std::abs(err) < 1e-7);

    // Now, perturb the solution a little bit and actually do the solve
    std::vector<double> x0 = o.x;
    o.x[0] *= 1.1;
    o.x[1] = 1 - o.x[0];
    solver.solve();
    // Make sure we end up with the same liquid composition
    double diffx0 = o.x[0] - x0[0];
    // This half of the test could not run between 513f3245f and #3323 -- the REQUIRE above aborted
    // first -- and when #3323 let it through it landed at 8.718615e-11 against a 1e-10 bound, 87% of
    // the way there.  It rides the same lottery as `err`: over the same +/-6 ULP input-pressure
    // sweep, diffx0 is perfectly correlated with it and just as bimodal (3.19e-13 / 8.72e-11 /
    // 3.90e-13 / 8.72e-11 / 8.72e-11 / 3.69e-13 / 8.72e-11 / 4.14e-13 / 8.72e-11 / 3.58e-13 /
    // 8.72e-11 / 8.72e-11 / 1.69e-12), so it was the next assertion to block the pre-push gate.
    //
    // The new bound is derived from the FAILURE signature, not from the noise.  The perturbation
    // above is o.x[0] *= 1.1, so a re-solve that does not recover the original liquid composition
    // leaves diffx0 of order 1e-2; the discriminating band is therefore [1e-10, 1e-2] and any bound
    // inside it detects equally well.  Picking one decade above the observed noise (1e-9) would
    // leave only ~11x headroom, and the bisect above documents one ordinary flash change moving the
    // sibling quantity by ~700x -- so a noise-derived bound is queued to re-red on the next
    // initial-guess improvement, which is exactly the churn this is meant to end.  1e-6 sits four
    // orders below the failure signature and four above the noise, and hides nothing: no physical
    // mole-fraction recovery error lands between 1e-9 and 1e-6 here.
    CAPTURE(diffx0);
    REQUIRE(std::abs(diffx0) < 1e-6);

    // Now do the blind flash call with PT as inputs
    AS->update(CoolProp::PT_INPUTS, AS->p(), AS->T() - 2);
    REQUIRE(AS->phase() == CoolProp::iphase_twophase);
}

TEST_CASE("Legacy PT flash recovers the vapor quality (not pinned at 0.5)", "[flash][PTflash_twophase]") {
    // Regression for CoolProp-1tbe.1: solve_legacy() never wrote IO.beta, so
    // a blind PT flash with MIXTURE_STABILITY_ALGORITHM=0 read the default
    // beta = 0.5 and reported a wrong vapor quality (and bulk density) for
    // every two-phase mixture.  Build a reference two-phase point at a known,
    // non-trivial quality, then confirm both stability algorithms recover it.
    const std::string fluids = "Methane&Ethane";
    const std::vector<double> z = {0.6, 0.4};
    const double Qtarget = 0.25;

    // RAII so the global config is restored even if a CHECK below throws.
    struct StabilityAlgoGuard
    {
        int prev;
        StabilityAlgoGuard() : prev(CoolProp::get_config_int(MIXTURE_STABILITY_ALGORITHM)) {}
        StabilityAlgoGuard(const StabilityAlgoGuard&) = delete;
        StabilityAlgoGuard& operator=(const StabilityAlgoGuard&) = delete;
        StabilityAlgoGuard(StabilityAlgoGuard&&) = delete;
        StabilityAlgoGuard& operator=(StabilityAlgoGuard&&) = delete;
        ~StabilityAlgoGuard() {
            CoolProp::set_config_int(MIXTURE_STABILITY_ALGORITHM, prev);
        }
    } stability_guard;

    // Reference point at a known quality, built with the default algorithm.
    double p_ref, T_ref;
    {
        shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory("HEOS", fluids));
        AS->set_mole_fractions(z);
        AS->update(CoolProp::PQ_INPUTS, 2e6, Qtarget);
        p_ref = AS->p();
        T_ref = AS->T();
    }

    auto flash_Q = [&](int algo) {
        CoolProp::set_config_int(MIXTURE_STABILITY_ALGORITHM, algo);
        shared_ptr<CoolProp::AbstractState> AS(CoolProp::AbstractState::factory("HEOS", fluids));
        AS->set_mole_fractions(z);
        AS->update(CoolProp::PT_INPUTS, p_ref, T_ref);
        REQUIRE(AS->phase() == CoolProp::iphase_twophase);
        return AS->Q();
    };

    const double Q_michelsen = flash_Q(1);
    const double Q_legacy = flash_Q(0);

    // Both algorithms recover the target quality...
    CHECK(Q_michelsen == Catch::Approx(Qtarget).margin(0.02));
    CHECK(Q_legacy == Catch::Approx(Qtarget).margin(0.02));
    // ...and the legacy path agrees with Michelsen rather than being pinned
    // at the default 0.5 (the bug).
    CHECK(Q_legacy == Catch::Approx(Q_michelsen).margin(0.01));
    CHECK(std::abs(Q_legacy - 0.5) > 0.1);
}

#endif
