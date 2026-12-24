#ifndef TABULAR_BACKENDS_H
#define TABULAR_BACKENDS_H

#include "CoolProp/AbstractState.h"
#include "CoolProp/detail/msgpack.h"
#include <atomic>
#include <iterator>  // std::distance
#include <memory>
#include <mutex>
using std::shared_ptr;
#include "CoolProp/Exceptions.h"
#include "CoolProp/CoolProp.h"
#include <optional>
#include <utility>
#include "CoolProp/Configuration.h"
#include "Backends/Helmholtz/PhaseEnvelopeRoutines.h"

/** ***MAGIC WARNING***!! X Macros in use
 * See http://stackoverflow.com/a/148610
 * See http://stackoverflow.com/questions/147267/easy-way-to-use-variables-of-enum-types-as-string-in-c#202511
 */
#define LIST_OF_MATRICES \
    X(T)                 \
    X(p)                 \
    X(rhomolar)          \
    X(hmolar)            \
    X(smolar)            \
    X(umolar)            \
    X(dTdx)              \
    X(dTdy)              \
    X(dpdx)              \
    X(dpdy)              \
    X(drhomolardx)       \
    X(drhomolardy)       \
    X(dhmolardx)         \
    X(dhmolardy)         \
    X(dsmolardx)         \
    X(dsmolardy)         \
    X(dumolardx)         \
    X(dumolardy)         \
    X(d2Tdx2)            \
    X(d2Tdxdy)           \
    X(d2Tdy2)            \
    X(d2pdx2)            \
    X(d2pdxdy)           \
    X(d2pdy2)            \
    X(d2rhomolardx2)     \
    X(d2rhomolardxdy)    \
    X(d2rhomolardy2)     \
    X(d2hmolardx2)       \
    X(d2hmolardxdy)      \
    X(d2hmolardy2)       \
    X(d2smolardx2)       \
    X(d2smolardxdy)      \
    X(d2smolardy2)       \
    X(d2umolardx2)       \
    X(d2umolardxdy)      \
    X(d2umolardy2)       \
    X(visc)              \
    X(cond)

/** ***MAGIC WARNING***!! X Macros in use
 * See http://stackoverflow.com/a/148610
 * See http://stackoverflow.com/questions/147267/easy-way-to-use-variables-of-enum-types-as-string-in-c#202511
 */
#define LIST_OF_SATURATION_VECTORS \
    X(TL)                          \
    X(pL)                          \
    X(logpL)                       \
    X(hmolarL)                     \
    X(smolarL)                     \
    X(umolarL)                     \
    X(rhomolarL)                   \
    X(logrhomolarL)                \
    X(viscL)                       \
    X(condL)                       \
    X(logviscL)                    \
    X(TV)                          \
    X(pV)                          \
    X(logpV)                       \
    X(hmolarV)                     \
    X(smolarV)                     \
    X(umolarV)                     \
    X(rhomolarV)                   \
    X(logrhomolarV)                \
    X(viscV)                       \
    X(condV)                       \
    X(logviscV)                    \
    X(cpmolarV)                    \
    X(cpmolarL)                    \
    X(cvmolarV)                    \
    X(cvmolarL)                    \
    X(speed_soundL)                \
    X(speed_soundV)

namespace CoolProp {

class PackablePhaseEnvelopeData : public PhaseEnvelopeData
{

   public:
    int revision;

    PackablePhaseEnvelopeData() : revision(0) {};

    void copy_from_nonpackable(const PhaseEnvelopeData& PED) {
/* Use X macros to auto-generate the copying */
#define X(name) name = PED.name;
        PHASE_ENVELOPE_VECTORS
#undef X
/* Use X macros to auto-generate the copying */
#define X(name) name = PED.name;
          PHASE_ENVELOPE_MATRICES
#undef X
    };

    std::map<std::string, std::vector<double>> vectors;
    std::map<std::string, std::vector<std::vector<double>>> matrices;

    MSGPACK_DEFINE(revision, vectors, matrices);  // write the member variables that you want to pack using msgpack

    /// Take all the vectors that are in the class and pack them into the vectors map for easy unpacking using msgpack
    void pack() {
/* Use X macros to auto-generate the packing code; each will look something like: matrices.insert(std::pair<std::string, std::vector<double> >("T", T)); */
#define X(name) vectors.insert(std::pair<std::string, std::vector<double>>(#name, name));
        PHASE_ENVELOPE_VECTORS
#undef X
/* Use X macros to auto-generate the packing code; each will look something like: matrices.insert(std::pair<std::string, std::vector<std::vector<CoolPropDbl> > >("T", T)); */
#define X(name) matrices.insert(std::pair<std::string, std::vector<std::vector<double>>>(#name, name));
          PHASE_ENVELOPE_MATRICES
#undef X
    };
    std::map<std::string, std::vector<double>>::iterator get_vector_iterator(const std::string& name) {
        auto it = vectors.find(name);
        if (it == vectors.end()) {
            throw UnableToLoadError(format("could not find vector %s", name.c_str()));
        }
        return it;
    }
    std::map<std::string, std::vector<std::vector<double>>>::iterator get_matrix_iterator(const std::string& name) {
        auto it = matrices.find(name);
        if (it == matrices.end()) {
            throw UnableToLoadError(format("could not find matrix %s", name.c_str()));
        }
        return it;
    }
    /// Take all the vectors that are in the class and unpack them from the vectors map
    void unpack() {
/* Use X macros to auto-generate the unpacking code;
         * each will look something like: T = get_vector_iterator("T")->second
         */
#define X(name) name = get_vector_iterator(#name)->second;
        PHASE_ENVELOPE_VECTORS
#undef X
/* Use X macros to auto-generate the unpacking code;
         * each will look something like: T = get_matrix_iterator("T")->second
         **/
#define X(name) name = get_matrix_iterator(#name)->second;
        PHASE_ENVELOPE_MATRICES
#undef X
        // Find the index of the point with the highest temperature
        iTsat_max = std::distance(T.begin(), std::max_element(T.begin(), T.end()));
        // Find the index of the point with the highest pressure
        ipsat_max = std::distance(p.begin(), std::max_element(p.begin(), p.end()));
    };
    void deserialize(msgpack::object& deserialized) {
        PackablePhaseEnvelopeData temp;
        deserialized.convert(temp);
        temp.unpack();
        if (revision > temp.revision) {
            throw ValueError(format("loaded revision [%d] is older than current revision [%d]", temp.revision, revision));
        }
        std::swap(*this, temp);  // Swap if successful
    };
};

/// Get a conversion factor from mass to molar if needed
inline void mass_to_molar(parameters& param, double& conversion_factor, double molar_mass) {
    conversion_factor = 1.0;
    switch (param) {
        case iDmass:
            conversion_factor = molar_mass;
            param = iDmolar;
            break;
        case iHmass:
            conversion_factor /= molar_mass;
            param = iHmolar;
            break;
        case iSmass:
            conversion_factor /= molar_mass;
            param = iSmolar;
            break;
        case iUmass:
            conversion_factor /= molar_mass;
            param = iUmolar;
            break;
        case iCvmass:
            conversion_factor /= molar_mass;
            param = iCvmolar;
            break;
        case iCpmass:
            conversion_factor /= molar_mass;
            param = iCpmolar;
            break;
        case iDmolar:
        case iHmolar:
        case iSmolar:
        case iUmolar:
        case iCvmolar:
        case iCpmolar:
        case iT:
        case iP:
        case ispeed_sound:
        case iisothermal_compressibility:
        case iisobaric_expansion_coefficient:
        case iviscosity:
        case iconductivity:
            return;
        default:
            throw ValueError("TabularBackends::mass_to_molar - I don't know how to convert this parameter");
    }
}

/** \brief This class holds the data for a two-phase table that is log spaced in p
 *
 * It contains very few members or methods, mostly it just holds the data
 */
class PureFluidSaturationTableData
{
   public:
    std::size_t N;
    shared_ptr<CoolProp::AbstractState> AS;

    PureFluidSaturationTableData() : N(1000), revision(1) {}

    /// Build this table
    void build(shared_ptr<CoolProp::AbstractState>& AS);

/* Use X macros to auto-generate the variables; each will look something like: std::vector<double> T; */
#define X(name) std::vector<double> name;
    LIST_OF_SATURATION_VECTORS
#undef X

    int revision;
    std::map<std::string, std::vector<double>> vectors;

    MSGPACK_DEFINE(revision, vectors);  // write the member variables that you want to pack

    /***
         * \brief Determine if a set of inputs are single-phase or inside the saturation table
         * @param main The main variable that is being provided (currently T or P)
         * @param mainval The value of the main variable that is being provided
         * @param other The secondary variable
         * @param val The value of the secondary variable
         * @param iL The index associated with the nearest point for the liquid
         * @param iV The index associated with the nearest point for the vapor
         * @param yL The value associated with the nearest point for the liquid (based on interpolation)
         * @param yV The value associated with the nearest point for the vapor (based on interpolation)

         \note If PQ or QT are inputs, yL and yV will correspond to the other main variable: p->T or T->p
         */
    [[nodiscard]] bool is_inside(parameters main, double mainval, parameters other, double val, std::size_t& iL, std::size_t& iV, CoolPropDbl& yL,
                                 CoolPropDbl& yV) {
        auto [yvecL, yvecV] = [&]() -> std::pair<std::vector<double>*, std::vector<double>*> {
            switch (other) {
                case iT:
                    return {&TL, &TV};
                case iHmolar:
                    return {&hmolarL, &hmolarV};
                case iQ:
                    return {&TL, &TV};
                case iSmolar:
                    return {&smolarL, &smolarV};
                case iUmolar:
                    return {&umolarL, &umolarV};
                case iDmolar:
                    return {&rhomolarL, &rhomolarV};
                default:
                    throw ValueError("invalid input for other in is_inside");
            }
        }();

        // Trivial checks
        if (main == iP) {
            // If p is outside the range (ptriple, pcrit), considered to not be inside
            double pmax = this->pV[pV.size() - 1], pmin = this->pV[0];
            if (mainval > pmax || mainval < pmin) {
                return false;
            }
        } else if (main == iT) {
            // If T is outside the range (Tmin, Tcrit), considered to not be inside
            double Tmax = this->TV[TV.size() - 1], Tmin = this->TV[0];
            if (mainval > Tmax || mainval < Tmin) {
                return false;
            }
        } else {
            throw ValueError("invalid input for other in is_inside");
        }

        // Now check based on a rough analysis using bounding pressure
        std::size_t iLplus, iVplus;
        // Find the indices (iL,iL+1) & (iV,iV+1) that bound the given pressure
        // In general iV and iL will be the same, but if pseudo-pure, they might
        // be different
        if (main == iP) {
            bisect_vector(pV, mainval, iV);
            bisect_vector(pL, mainval, iL);
        } else if (main == iT) {
            bisect_vector(TV, mainval, iV);
            bisect_vector(TL, mainval, iL);
        } else {
            throw ValueError(format("For now, main input in is_inside must be T or p"));
        }

        iVplus = std::min(iV + 1, N - 1);
        iLplus = std::min(iL + 1, N - 1);
        if (other == iQ) {
            // Actually do "saturation" call using cubic interpolation
            if (iVplus < 3) {
                iVplus = 3;
            }
            if (iLplus < 3) {
                iLplus = 3;
            }
            if (main == iP) {
                double logp = log(mainval);
                // Calculate temperature
                yV = CubicInterp(logpV, TV, iVplus - 3, iVplus - 2, iVplus - 1, iVplus, logp);
                yL = CubicInterp(logpL, TL, iLplus - 3, iLplus - 2, iLplus - 1, iLplus, logp);
            } else if (main == iT) {
                // Calculate pressure
                yV = exp(CubicInterp(TV, logpV, iVplus - 3, iVplus - 2, iVplus - 1, iVplus, mainval));
                yL = exp(CubicInterp(TL, logpL, iLplus - 3, iLplus - 2, iLplus - 1, iLplus, mainval));
            }
            return true;
        }
        // Find the bounding values for the other variable
        double ymin = min4((*yvecL)[iL], (*yvecL)[iLplus], (*yvecV)[iV], (*yvecV)[iVplus]);
        double ymax = max4((*yvecL)[iL], (*yvecL)[iLplus], (*yvecV)[iV], (*yvecV)[iVplus]);
        if (val < ymin || val > ymax) {
            return false;
        }
        // Actually do "saturation" call using cubic interpolation
        if (iVplus < 3) {
            iVplus = 3;
        }
        if (iLplus < 3) {
            iLplus = 3;
        }
        if (main == iP) {
            double logp = log(mainval);
            yV = CubicInterp(logpV, *yvecV, iVplus - 3, iVplus - 2, iVplus - 1, iVplus, logp);
            yL = CubicInterp(logpL, *yvecL, iLplus - 3, iLplus - 2, iLplus - 1, iLplus, logp);
        } else if (main == iT) {
            yV = CubicInterp(TV, *yvecV, iVplus - 3, iVplus - 2, iVplus - 1, iVplus, mainval);
            yL = CubicInterp(TL, *yvecL, iLplus - 3, iLplus - 2, iLplus - 1, iLplus, mainval);
        }

        if (!is_in_closed_range(yV, yL, static_cast<CoolPropDbl>(val))) {
            return false;
        } else {
            iL = iLplus - 1;
            iV = iVplus - 1;
            return true;
        }
    }
    /// Resize all the vectors
    void resize(std::size_t N) {
/* Use X macros to auto-generate the code; each will look something like: T.resize(N); std::fill(T.begin(), T.end(), _HUGE); */
#define X(name)     \
    name.resize(N); \
    std::fill(name.begin(), name.end(), _HUGE);
        LIST_OF_SATURATION_VECTORS
#undef X
    };
    /// Take all the vectors that are in the class and pack them into the vectors map for easy unpacking using msgpack
    void pack() {
/* Use X macros to auto-generate the packing code; each will look something like: matrices.insert(std::pair<std::vector<std::vector<double> > >("T", T)); */
#define X(name) vectors.insert(std::pair<std::string, std::vector<double>>(#name, name));
        LIST_OF_SATURATION_VECTORS
#undef X
    };
    std::map<std::string, std::vector<double>>::iterator get_vector_iterator(const std::string& name) {
        auto it = vectors.find(name);
        if (it == vectors.end()) {
            throw UnableToLoadError(format("could not find vector %s", name.c_str()));
        }
        return it;
    }
    /// Take all the vectors that are in the class and unpack them from the vectors map
    void unpack() {
/* Use X macros to auto-generate the unpacking code; each will look something like: T = get_vector_iterator("T")->second */
#define X(name) name = get_vector_iterator(#name)->second;
        LIST_OF_SATURATION_VECTORS
#undef X
        N = TL.size();
    };
    void deserialize(msgpack::object& deserialized) {
        PureFluidSaturationTableData temp;
        deserialized.convert(temp);
        temp.unpack();
        if (N != temp.N) {
            throw ValueError(format("old [%d] and new [%d] sizes don't agree", temp.N, N));
        } else if (revision > temp.revision) {
            throw ValueError(format("loaded revision [%d] is older than current revision [%d]", temp.revision, revision));
        }
        std::swap(*this, temp);  // Swap
        this->AS = temp.AS;      // Reconnect the AbstractState pointer
    };
    double evaluate(parameters output, double p_or_T, double Q, std::size_t iL, std::size_t iV) {
        if (iL <= 2) {
            iL = 2;
        } else if (iL + 1 == N) {
            iL = N - 2;
        }
        if (iV <= 2) {
            iV = 2;
        } else if (iV + 1 == N) {
            iV = N - 2;
        }
        double logp = log(p_or_T);
        switch (output) {
            case iP: {
                double _logpV = CubicInterp(this->TV, logpV, iV - 2, iV - 1, iV, iV + 1, p_or_T);
                double _logpL = CubicInterp(this->TL, logpL, iL - 2, iL - 1, iL, iL + 1, p_or_T);
                return Q * exp(_logpV) + (1 - Q) * exp(_logpL);
            }
            case iT: {
                double TV = CubicInterp(logpV, this->TV, iV - 2, iV - 1, iV, iV + 1, logp);
                double TL = CubicInterp(logpL, this->TL, iL - 2, iL - 1, iL, iL + 1, logp);
                return Q * TV + (1 - Q) * TL;
            }
            case iSmolar: {
                double sV = CubicInterp(logpV, smolarV, iV - 2, iV - 1, iV, iV + 1, logp);
                double sL = CubicInterp(logpL, smolarL, iL - 2, iL - 1, iL, iL + 1, logp);
                return Q * sV + (1 - Q) * sL;
            }
            case iHmolar: {
                double hV = CubicInterp(logpV, hmolarV, iV - 2, iV - 1, iV, iV + 1, logp);
                double hL = CubicInterp(logpL, hmolarL, iL - 2, iL - 1, iL, iL + 1, logp);
                return Q * hV + (1 - Q) * hL;
            }
            case iUmolar: {
                double uV = CubicInterp(logpV, umolarV, iV - 2, iV - 1, iV, iV + 1, logp);
                double uL = CubicInterp(logpL, umolarL, iL - 2, iL - 1, iL, iL + 1, logp);
                return Q * uV + (1 - Q) * uL;
            }
            case iDmolar: {
                double rhoV = exp(CubicInterp(logpV, logrhomolarV, iV - 2, iV - 1, iV, iV + 1, logp));
                double rhoL = exp(CubicInterp(logpL, logrhomolarL, iL - 2, iL - 1, iL, iL + 1, logp));
                if (!ValidNumber(rhoV)) {
                    throw ValueError("rhoV is invalid");
                }
                if (!ValidNumber(rhoL)) {
                    throw ValueError("rhoL is invalid");
                }
                return 1 / (Q / rhoV + (1 - Q) / rhoL);
            }
            case iconductivity: {
                double kV = CubicInterp(logpV, condV, iV - 2, iV - 1, iV, iV + 1, logp);
                double kL = CubicInterp(logpL, condL, iL - 2, iL - 1, iL, iL + 1, logp);
                if (!ValidNumber(kV)) {
                    throw ValueError("kV is invalid");
                }
                if (!ValidNumber(kL)) {
                    throw ValueError("kL is invalid");
                }
                return Q * kV + (1 - Q) * kL;
            }
            case iviscosity: {
                double muV = exp(CubicInterp(logpV, logviscV, iV - 2, iV - 1, iV, iV + 1, logp));
                double muL = exp(CubicInterp(logpL, logviscL, iL - 2, iL - 1, iL, iL + 1, logp));
                if (!ValidNumber(muV)) {
                    throw ValueError("muV is invalid");
                }
                if (!ValidNumber(muL)) {
                    throw ValueError("muL is invalid");
                }
                return 1 / (Q / muV + (1 - Q) / muL);
            }
            case iCpmolar: {
                double cpV = CubicInterp(logpV, cpmolarV, iV - 2, iV - 1, iV, iV + 1, logp);
                double cpL = CubicInterp(logpL, cpmolarL, iL - 2, iL - 1, iL, iL + 1, logp);
                if (!ValidNumber(cpV)) {
                    throw ValueError("cpV is invalid");
                }
                if (!ValidNumber(cpL)) {
                    throw ValueError("cpL is invalid");
                }
                return Q * cpV + (1 - Q) * cpL;
            }
            case iCvmolar: {
                double cvV = CubicInterp(logpV, cvmolarV, iV - 2, iV - 1, iV, iV + 1, logp);
                double cvL = CubicInterp(logpL, cvmolarL, iL - 2, iL - 1, iL, iL + 1, logp);
                if (!ValidNumber(cvV)) {
                    throw ValueError("cvV is invalid");
                }
                if (!ValidNumber(cvL)) {
                    throw ValueError("cvL is invalid");
                }
                return Q * cvV + (1 - Q) * cvL;
            }
            case ispeed_sound: {
                double wV = CubicInterp(logpV, speed_soundV, iV - 2, iV - 1, iV, iV + 1, logp);
                double wL = CubicInterp(logpL, speed_soundL, iL - 2, iL - 1, iL, iL + 1, logp);
                if (!ValidNumber(wV)) {
                    throw ValueError("wV is invalid");
                }
                if (!ValidNumber(wL)) {
                    throw ValueError("wL is invalid");
                }
                return Q * wV + (1 - Q) * wL;
            }
            default:
                throw ValueError("Output variable for evaluate is invalid");
        }
    };
    /**
         *  @brief Calculate the first derivative ALONG a saturation curve
         * @param Of1 The parameter that the derivative is to be taken of
         * @param Wrt1 The parameter that the derivative is to be taken with respect to
         * @param Q The vapor quality, 0 or 1
         * @param val The value of the WRT parameter
         * @param i The index in the vectors to be used; must be > 2 and < len-2
         */
    double first_saturation_deriv(parameters Of1, parameters Wrt1, int Q, double val, std::size_t i) {
        if (i < 2 || i > TL.size() - 2) {
            throw ValueError(format("Invalid index (%d) to calc_first_saturation_deriv in TabularBackends", i));
        }
        std::vector<double>*x, *y;
        // Connect pointers for each vector
        switch (Wrt1) {
            case iT:
                x = (Q == 0) ? &TL : &TV;
                break;
            case iP:
                x = (Q == 0) ? &pL : &pV;
                break;
            default:
                throw ValueError(format("Key for Wrt1 is invalid in calc_first_saturation_deriv"));
        }
        CoolPropDbl factor = 1.0;
        switch (Of1) {
            case iT:
                y = (Q == 0) ? &TL : &TV;
                break;
            case iP:
                y = (Q == 0) ? &pL : &pV;
                break;
            case iDmolar:
                y = (Q == 0) ? &rhomolarL : &rhomolarV;
                break;
            case iHmolar:
                y = (Q == 0) ? &hmolarL : &hmolarV;
                break;
            case iSmolar:
                y = (Q == 0) ? &smolarL : &smolarV;
                break;
            case iUmolar:
                y = (Q == 0) ? &umolarL : &umolarV;
                break;
            case iDmass:
                y = (Q == 0) ? &rhomolarL : &rhomolarV;
                factor = AS->molar_mass();
                break;
            case iHmass:
                y = (Q == 0) ? &hmolarL : &hmolarV;
                factor = 1 / AS->molar_mass();
                break;
            case iSmass:
                y = (Q == 0) ? &smolarL : &smolarV;
                factor = 1 / AS->molar_mass();
                break;
            case iUmass:
                y = (Q == 0) ? &umolarL : &umolarV;
                factor = 1 / AS->molar_mass();
                break;
            default:
                throw ValueError(format("Key for Of1 is invalid in calc_first_saturation_deriv"));
        }
        return CubicInterpFirstDeriv((*x)[i - 2], (*x)[i - 1], (*x)[i], (*x)[i + 1], (*y)[i - 2], (*y)[i - 1], (*y)[i], (*y)[i + 1], val) * factor;
    };
    //calc_first_two_phase_deriv(parameters Of, parameters Wrt, parameters Constant);
};

/** \brief This class holds the data for a single-phase interpolation table that is regularly spaced
 *
 * It contains very few members or methods, mostly it just holds the data
 */
class SinglePhaseGriddedTableData
{

   public:
    std::size_t Nx, Ny;
    CoolProp::parameters xkey, ykey;
    shared_ptr<CoolProp::AbstractState> AS;
    std::vector<double> xvec, yvec;
    std::vector<std::vector<std::size_t>> nearest_neighbor_i, nearest_neighbor_j;
    bool logx, logy;
    double xmin, ymin, xmax, ymax;

    virtual void set_limits() = 0;

    SinglePhaseGriddedTableData()
      : revision(0), xkey(INVALID_PARAMETER), ykey(INVALID_PARAMETER), logx(false), logy(false), xmin(_HUGE), xmax(_HUGE), ymin(_HUGE), ymax(_HUGE) {
        const int nx_cfg = get_config_int(TABULAR_NX);
        const int ny_cfg = get_config_int(TABULAR_NY);
        Nx = (nx_cfg > 1) ? static_cast<std::size_t>(nx_cfg) : 200;
        Ny = (ny_cfg > 1) ? static_cast<std::size_t>(ny_cfg) : 200;
    }

/* Use X macros to auto-generate the variables; each will look something like: std::vector< std::vector<double> > T; */
#define X(name) std::vector<std::vector<double>> name;
    LIST_OF_MATRICES
#undef X
    int revision;
    std::map<std::string, std::vector<std::vector<double>>> matrices;
    /// Build this table
    void build(shared_ptr<CoolProp::AbstractState>& AS);

    MSGPACK_DEFINE(revision, matrices, xmin, xmax, ymin, ymax);  // write the member variables that you want to pack
    /// Resize all the matrices
    void resize(std::size_t Nx, std::size_t Ny) {
/* Use X macros to auto-generate the code; each will look something like: T.resize(Nx, std::vector<double>(Ny, _HUGE)); */
#define X(name) name.resize(Nx, std::vector<double>(Ny, _HUGE));
        LIST_OF_MATRICES
#undef X
        make_axis_vectors();
    };
    /// Make vectors for the x-axis values and the y-axis values
    void make_axis_vectors() {
        if (logx) {
            xvec = logspace(xmin, xmax, Nx);
        } else {
            xvec = linspace(xmin, xmax, Nx);
        }
        if (logy) {
            yvec = logspace(ymin, ymax, Ny);
        } else {
            yvec = linspace(ymin, ymax, Ny);
        }
    };
    /// Make matrices of good neighbors if the current value for i,j corresponds to a bad node
    void make_good_neighbors() {
        nearest_neighbor_i.resize(Nx, std::vector<std::size_t>(Ny, std::numeric_limits<std::size_t>::max()));
        nearest_neighbor_j.resize(Nx, std::vector<std::size_t>(Ny, std::numeric_limits<std::size_t>::max()));
        for (std::size_t i = 0; i < xvec.size(); ++i) {
            for (std::size_t j = 0; j < yvec.size(); ++j) {
                nearest_neighbor_i[i][j] = i;
                nearest_neighbor_j[i][j] = j;
                if (!ValidNumber(T[i][j])) {
                    int xoffsets[] = {-1, 1, 0, 0, -1, 1, 1, -1};
                    int yoffsets[] = {0, 0, 1, -1, -1, -1, 1, 1};
                    // Length of offset
                    std::size_t N = sizeof(xoffsets) / sizeof(xoffsets[0]);
                    for (std::size_t k = 0; k < N; ++k) {
                        std::size_t iplus = i + xoffsets[k];
                        std::size_t jplus = j + yoffsets[k];
                        if (0 < iplus && iplus < Nx - 1 && 0 < jplus && jplus < Ny - 1 && ValidNumber(T[iplus][jplus])) {
                            nearest_neighbor_i[i][j] = iplus;
                            nearest_neighbor_j[i][j] = jplus;
                            break;
                        }
                    }
                }
            }
        }
    };
    /// Take all the matrices that are in the class and pack them into the matrices map for easy unpacking using msgpack
    void pack() {
/* Use X macros to auto-generate the packing code; each will look something like: matrices.insert(std::pair<std::vector<std::vector<double> > >("T", T)); */
#define X(name) matrices.insert(std::pair<std::string, std::vector<std::vector<double>>>(#name, name));
        LIST_OF_MATRICES
#undef X
    };
    std::map<std::string, std::vector<std::vector<double>>>::iterator get_matrices_iterator(const std::string& name) {
        auto it = matrices.find(name);
        if (it == matrices.end()) {
            throw UnableToLoadError(format("could not find matrix %s", name.c_str()));
        }
        return it;
    }
    /// Take all the matrices that are in the class and pack them into the matrices map for easy unpacking using msgpack
    void unpack() {
/* Use X macros to auto-generate the unpacking code; each will look something like: T = *(matrices.find("T")).second */
#define X(name) name = get_matrices_iterator(#name)->second;
        LIST_OF_MATRICES
#undef X
        Nx = T.size();
        Ny = T[0].size();
        make_axis_vectors();
        make_good_neighbors();
    };
    /// Check that the native inputs (the inputs the table is based on) are in range
    bool native_inputs_are_in_range(double x, double y) {
        double e = 10 * DBL_EPSILON;
        return x >= xmin - e && x <= xmax + e && y >= ymin - e && y <= ymax + e;
    }
    /// @brief Find the nearest neighbor for native inputs (the inputs the table is based on)
    /// Does not check whether this corresponds to a valid node or not
    /// Use bisection since it is faster than calling a logarithm (surprising, but true)
    void find_native_nearest_neighbor(double x, double y, std::size_t& i, std::size_t& j) {
        bisect_vector(xvec, x, i);
        if (i != Nx - 1) {
            if (!logx) {
                if (x > (xvec[i] + xvec[i + 1]) / 2.0) {
                    i++;
                }
            } else {
                if (x > sqrt(xvec[i] * xvec[i + 1])) {
                    i++;
                }
            }
        }
        bisect_vector(yvec, y, j);
        if (j != Ny - 1) {
            if (!logy) {
                if (y > (yvec[j] + yvec[j + 1]) / 2.0) {
                    j++;
                }
            } else {
                if (y > sqrt(yvec[j] * yvec[j + 1])) {
                    j++;
                }
            }
        }
    }
    /// @brief Find the nearest neighbor for one (given) variable native, one variable non-native
    void find_nearest_neighbor(parameters givenkey, double givenval, parameters otherkey, double otherval, std::size_t& i, std::size_t& j) {
        if (givenkey == ykey) {
            bisect_vector(yvec, givenval, j);
            // This one is problematic because we need to make a slice against the grain in the "matrix"
            // which requires a slightly different algorithm
            try {
                bisect_segmented_vector_slice(get(otherkey), j, otherval, i);
            } catch (...) {
                // Now we go for a less intelligent solution, we simply try to find the one that is the closest
                const std::vector<std::vector<double>>& mat = get(otherkey);
                double closest_diff = 1e20;
                std::size_t closest_i = 0;
                for (std::size_t index = 0; index < mat.size(); ++index) {
                    double diff = std::abs(mat[index][j] - otherval);
                    if (diff < closest_diff) {
                        closest_diff = diff;
                        closest_i = index;
                    }
                }
                i = closest_i;
            }
        } else if (givenkey == xkey) {
            bisect_vector(xvec, givenval, i);
            // This one is fine because we now end up with a vector<double> in the other variable
            const std::vector<std::vector<double>>& v = get(otherkey);
            bisect_vector(v[i], otherval, j);
        }
    }
    /// Find the nearest good neighbor node for inputs that are the same as the grid inputs
    /// If the straightforward node (i,j) obtained by bisection is no good, find its nearest good node
    void find_native_nearest_good_neighbor(double x, double y, std::size_t& i, std::size_t& j) {
        // Get the node that is closest
        find_native_nearest_neighbor(x, y, i, j);
        // Check whether found node is good
        if (!ValidNumber(T[i][j])) {
            // If not, find its nearest good neighbor
            // (nearest good neighbors are precalculated and cached)
            std::size_t inew = nearest_neighbor_i[i][j];
            std::size_t jnew = nearest_neighbor_j[i][j];
            i = inew;
            j = jnew;
        }
    }
    /// Find the nearest cell with lower left coordinate (i,j) where (i,j) is a good node, and so are (i+1,j), (i,j+1), (i+1,j+1)
    /// This is needed for bicubic interpolation
    void find_native_nearest_good_cell(double x, double y, std::size_t& i, std::size_t& j) {
        bisect_vector(xvec, x, i);
        bisect_vector(yvec, y, j);
    }
    const std::vector<std::vector<double>>& get(parameters key) {
        switch (key) {
            case iDmolar:
                return rhomolar;
            case iT:
                return T;
            case iUmolar:
                return umolar;
            case iHmolar:
                return hmolar;
            case iSmolar:
                return smolar;
            case iP:
                return p;
            case iviscosity:
                return visc;
            case iconductivity:
                return cond;
            default:
                throw KeyError(format("invalid key"));
        }
    }
};

/// This class holds the single-phase data for a log(p)-h gridded table
class LogPHTable : public SinglePhaseGriddedTableData
{
   public:
    LogPHTable() {
        xkey = iHmolar;
        ykey = iP;
        logy = true;
        logx = false;
    };
    void set_limits() override {
        if (this->AS.get() == nullptr) {
            throw ValueError("AS is not yet set");
        }
        CoolPropDbl Tmin = std::max(AS->Ttriple(), AS->Tmin());
        // Minimum enthalpy is the saturated liquid enthalpy
        AS->update(QT_INPUTS, 0, Tmin);
        xmin = AS->hmolar();
        ymin = AS->p();

        // Check both the enthalpies at the Tmax isotherm to see whether to use low or high pressure
        AS->update(DmolarT_INPUTS, 1e-10, 1.499 * AS->Tmax());
        CoolPropDbl xmax1 = AS->hmolar();
        AS->update(PT_INPUTS, AS->pmax(), 1.499 * AS->Tmax());
        CoolPropDbl xmax2 = AS->hmolar();
        xmax = std::max(xmax1, xmax2);

        ymax = AS->pmax();
    }
    void deserialize(msgpack::object& deserialized) {
        LogPHTable temp;
        deserialized.convert(temp);
        temp.unpack();
        if (Nx != temp.Nx || Ny != temp.Ny) {
            // Cached file was built at a different grid resolution than requested
            // (TABULAR_NX/TABULAR_NY config or per-instance factory-string options);
            // force a rebuild via check_tables().
            throw UnableToLoadError(format("Cached LogPH grid [%dx%d] does not match requested [%dx%d]; will rebuild", temp.Nx, temp.Ny, Nx, Ny));
        } else if (revision > temp.revision) {
            throw ValueError(format("loaded revision [%d] is older than current revision [%d]", temp.revision, revision));
        } else if ((std::abs(xmin) > 1e-10 && std::abs(xmax) > 1e-10)
                   && (std::abs(temp.xmin - xmin) / xmin > 1e-6 || std::abs(temp.xmax - xmax) / xmax > 1e-6)) {
            throw ValueError(format("Current limits for x [%g,%g] do not agree with loaded limits [%g,%g]", xmin, xmax, temp.xmin, temp.xmax));
        } else if ((std::abs(ymin) > 1e-10 && std::abs(ymax) > 1e-10)
                   && (std::abs(temp.ymin - ymin) / ymin > 1e-6 || std::abs(temp.ymax - ymax) / ymax > 1e-6)) {
            throw ValueError(format("Current limits for y [%g,%g] do not agree with loaded limits [%g,%g]", ymin, ymax, temp.ymin, temp.ymax));
        }
        std::swap(*this, temp);  // Swap
        this->AS = temp.AS;      // Reconnect the AbstractState pointer
    };
};
/// This class holds the single-phase data for a log(p)-T gridded table
class LogPTTable : public SinglePhaseGriddedTableData
{
   public:
    LogPTTable() {
        xkey = iT;
        ykey = iP;
        logy = true;
        logx = false;
        xmin = _HUGE;
        ymin = _HUGE;
        xmax = _HUGE;
        ymax = _HUGE;
    };
    void set_limits() override {
        if (this->AS.get() == nullptr) {
            throw ValueError("AS is not yet set");
        }
        CoolPropDbl Tmin = std::max(AS->Ttriple(), AS->Tmin());
        AS->update(QT_INPUTS, 0, Tmin);
        xmin = Tmin;
        ymin = AS->p();

        xmax = AS->Tmax() * 1.499;
        ymax = AS->pmax();
    }
    void deserialize(msgpack::object& deserialized) {
        LogPTTable temp;
        deserialized.convert(temp);
        temp.unpack();
        if (Nx != temp.Nx || Ny != temp.Ny) {
            // Cached file was built at a different grid resolution than requested
            // (TABULAR_NX/TABULAR_NY config or per-instance factory-string options);
            // force a rebuild via check_tables().
            throw UnableToLoadError(format("Cached LogPT grid [%dx%d] does not match requested [%dx%d]; will rebuild", temp.Nx, temp.Ny, Nx, Ny));
        } else if (revision > temp.revision) {
            throw ValueError(format("loaded revision [%d] is older than current revision [%d]", temp.revision, revision));
        } else if ((std::abs(xmin) > 1e-10 && std::abs(xmax) > 1e-10)
                   && (std::abs(temp.xmin - xmin) / xmin > 1e-6 || std::abs(temp.xmax - xmax) / xmax > 1e-6)) {
            throw ValueError(format("Current limits for x [%g,%g] do not agree with loaded limits [%g,%g]", xmin, xmax, temp.xmin, temp.xmax));
        } else if ((std::abs(ymin) > 1e-10 && std::abs(ymax) > 1e-10)
                   && (std::abs(temp.ymin - ymin) / ymin > 1e-6 || std::abs(temp.ymax - ymax) / ymax > 1e-6)) {
            throw ValueError(format("Current limits for y [%g,%g] do not agree with loaded limits [%g,%g]", ymin, ymax, temp.ymin, temp.ymax));
        }
        std::swap(*this, temp);  // Swap
        this->AS = temp.AS;      // Reconnect the AbstractState pointer
    };
};

/// This structure holds the coefficients for one cell, the coefficients are stored in matrices
/// and can be obtained by the get() function.
class CellCoeffs
{
   private:
    std::size_t alt_i, alt_j;
    bool _valid, _has_valid_neighbor;

   public:
    double dx_dxhat, dy_dyhat;
    CellCoeffs() : _valid(false), _has_valid_neighbor(false), dx_dxhat(_HUGE), dy_dyhat(_HUGE), alt_i(9999999), alt_j(9999999) {}
    std::vector<double> T, rhomolar, hmolar, p, smolar, umolar;
    /// Return a const reference to the desired matrix
    const std::vector<double>& get(const parameters params) const {
        switch (params) {
            case iT:
                return T;
            case iP:
                return p;
            case iDmolar:
                return rhomolar;
            case iHmolar:
                return hmolar;
            case iSmolar:
                return smolar;
            case iUmolar:
                return umolar;
            default:
                throw KeyError(format("Invalid key to get() function of CellCoeffs"));
        }
    };
    /// Set one of the matrices in this class
    void set(parameters params, const std::vector<double>& mat) {
        switch (params) {
            case iT:
                T = mat;
                break;
            case iP:
                p = mat;
                break;
            case iDmolar:
                rhomolar = mat;
                break;
            case iHmolar:
                hmolar = mat;
                break;
            case iSmolar:
                smolar = mat;
                break;
            case iUmolar:
                umolar = mat;
                break;
            default:
                throw KeyError(format("Invalid key to set() function of CellCoeffs"));
        }
    };
    /// Returns true if the cell coefficients seem to have been calculated properly
    [[nodiscard]] bool valid() const {
        return _valid;
    };
    /// Call this function to set the valid flag to true
    void set_valid() {
        _valid = true;
    };
    /// Call this function to set the valid flag to false
    void set_invalid() {
        _valid = false;
    };
    /// Set the neighboring (alternate) cell to be used if the cell is invalid
    void set_alternate(std::size_t i, std::size_t j) {
        alt_i = i;
        alt_j = j;
        _has_valid_neighbor = true;
    }
    /// Get neighboring (alternate) cell indices, or nullopt if none exists
    [[nodiscard]] std::optional<std::pair<std::size_t, std::size_t>> get_alternate() const {
        if (_has_valid_neighbor) {
            return std::make_pair(alt_i, alt_j);
        }
        return std::nullopt;
    }
};

/// This class contains the data for one set of Tabular data including single-phase and two-phase data
class TabularDataSet
{
   public:
    /// True once the tables are complete (loaded from disk, or built, packed
    /// and written).  Atomic because the library reads it under its own mutex
    /// while a builder publishes it under build_mutex.
    std::atomic<bool> tables_loaded;
    /// Serializes the build-pack-write of this dataset (TabularBackend::check_tables)
    /// and build_coeffs(), so concurrent first users of the same dataset build it
    /// exactly once.  Lock order: build_mutex, then TabularDataLibrary::data_mutex;
    /// nothing holding data_mutex takes build_mutex.
    std::mutex build_mutex;
    LogPHTable single_phase_logph;
    LogPTTable single_phase_logpT;
    PureFluidSaturationTableData pure_saturation;
    PackablePhaseEnvelopeData phase_envelope;
    std::vector<std::vector<CellCoeffs>> coeffs_ph, coeffs_pT;
    /// Process-wide count of build_tables() calls, across all datasets.  A test
    /// hook: lets tests assert that concurrent first use builds a dataset once.
    static std::atomic<int> build_count;

    TabularDataSet() : tables_loaded(false) {}
    /// Set the grid resolution of both single-phase tables.  Must be called
    /// before load_tables()/build_tables(); used to apply a per-instance
    /// resolution from factory-string options in place of the
    /// TABULAR_NX/TABULAR_NY configuration globals the tables were
    /// default-constructed from.
    void set_grid(std::size_t Nx, std::size_t Ny) {
        single_phase_logph.Nx = Nx;
        single_phase_logph.Ny = Ny;
        single_phase_logpT.Nx = Nx;
        single_phase_logpT.Ny = Ny;
    }
    /// Write the tables to files on the computer
    void write_tables(const std::string& path_to_tables);
    /// Load the tables from file
    void load_tables(const std::string& path_to_tables, shared_ptr<CoolProp::AbstractState>& AS);
    /// Build the tables (single-phase PH, single-phase PT, phase envelope, etc.)
    void build_tables(shared_ptr<CoolProp::AbstractState>& AS);
    /// Build the \f$a_{i,j}\f$ coefficients for bicubic interpolation
    void build_coeffs(SinglePhaseGriddedTableData& table, std::vector<std::vector<CellCoeffs>>& coeffs);
};

class TabularDataLibrary
{
   private:
    std::map<std::string, TabularDataSet> data;
    /// Serializes get_set_of_tables(): lookup, insert, and the disk load of a
    /// freshly inserted entry.  Held only inside get_set_of_tables, which does
    /// not re-enter the library.
    std::mutex data_mutex;

   public:
    TabularDataLibrary() = default;
    std::string path_to_tables(shared_ptr<CoolProp::AbstractState>& AS) {
        std::vector<std::string> fluids = AS->fluid_names();
        std::vector<CoolPropDbl> fractions = AS->get_mole_fractions();
        std::vector<std::string> components;
        components.reserve(fluids.size());
        for (std::size_t i = 0; i < fluids.size(); ++i) {
            components.push_back(format("%s[%0.10Lf]", fluids[i].c_str(), fractions[i]));
        }
        std::string table_directory = get_home_dir() + "/.CoolProp/Tables/";
        std::string alt_table_directory = get_config_string(ALTERNATIVE_TABLES_DIRECTORY);
        if (!alt_table_directory.empty()) {
            table_directory = alt_table_directory;
        }
        return table_directory + AS->backend_name() + "(" + strjoin(components, "&") + ")";
    }
    /// Return a pointer to the set of tabular datasets and whether tables were already loaded.
    /// Nx/Ny are the requested grid resolution; the in-memory cache is keyed by
    /// (path, Nx, Ny) so instances at different resolutions coexist in one process.
    std::pair<TabularDataSet*, bool> get_set_of_tables(shared_ptr<AbstractState>& AS, std::size_t Nx, std::size_t Ny);
};

/**
 * @brief This class contains the general code for tabular backends (TTSE, bicubic, etc.)
 *
 * This class layout was used in order to move the general code needed for all backends (building,  writing, loading)
 * into a common base class in order to remove code duplication.  DRY!
 */
class TabularBackend : public AbstractState
{
   protected:
    phases imposed_phase_index;
    bool tables_loaded, using_single_phase_table, is_mixture;
    enum selected_table_options
    {
        SELECTED_NO_TABLE = 0,
        SELECTED_PH_TABLE,
        SELECTED_PT_TABLE
    };
    selected_table_options selected_table;
    std::size_t cached_single_phase_i, cached_single_phase_j;
    std::size_t cached_saturation_iL, cached_saturation_iV;
    std::vector<std::vector<double>> const* z;
    std::vector<std::vector<double>> const* dzdx;
    std::vector<std::vector<double>> const* dzdy;
    std::vector<std::vector<double>> const* d2zdx2;
    std::vector<std::vector<double>> const* d2zdxdy;
    std::vector<std::vector<double>> const* d2zdy2;
    std::vector<CoolPropDbl> mole_fractions;
    /// Canonical form of the factory-string options this instance was built
    /// with ("{}" when none were supplied); returned by build_options_json()
    std::string options_canonical;
    /// Per-instance grid resolution from factory-string options; 0 means
    /// "not requested" and the TABULAR_NX/TABULAR_NY configuration globals apply
    std::size_t Nx_requested, Ny_requested;
    /// Largest Nx*Ny a factory-string options blob may request (the schema
    /// only bounds each axis); 1000x1000 is ~600 MB of tables in memory
    static constexpr std::size_t max_grid_points = 1000000;

    /// Validate + canonicalise the options blob and extract the per-instance
    /// grid resolution; called from the constructor only (options are
    /// immutable per instance).  Defined in TabularBackends.cpp
    void parse_options(const std::string& options_json);

   public:
    shared_ptr<CoolProp::AbstractState> AS;
    TabularBackend(shared_ptr<CoolProp::AbstractState> AS) : TabularBackend(std::move(AS), "") {}
    /// Constructor accepting a factory-string options JSON blob; validated
    /// against kTabularOptionsSchemaJson (unknown keys throw at construction)
    TabularBackend(shared_ptr<CoolProp::AbstractState> AS, const std::string& options_json)
      : imposed_phase_index(iphase_not_imposed),
        tables_loaded(false),
        using_single_phase_table(false),
        is_mixture(false),
        selected_table(SELECTED_NO_TABLE),
        cached_single_phase_i(std::numeric_limits<std::size_t>::max()),
        cached_single_phase_j(std::numeric_limits<std::size_t>::max()),
        cached_saturation_iL(std::numeric_limits<std::size_t>::max()),
        cached_saturation_iV(std::numeric_limits<std::size_t>::max()),
        z(nullptr),
        dzdx(nullptr),
        dzdy(nullptr),
        d2zdx2(nullptr),
        d2zdxdy(nullptr),
        d2zdy2(nullptr),
        Nx_requested(0),
        Ny_requested(0),
        AS(std::move(AS)),
        dataset(nullptr) {
        parse_options(options_json);
    };

    /// Grid resolution in effect for this instance: per-instance request if
    /// options supplied one, otherwise the configuration globals (falling
    /// back to the documented default of 200 for nonsense values <= 1, the
    /// same guard the table constructors have always applied)
    std::size_t effective_Nx() const {
        if (Nx_requested > 0) {
            return Nx_requested;
        }
        const int cfg = get_config_int(TABULAR_NX);
        return (cfg > 1) ? static_cast<std::size_t>(cfg) : 200;
    }
    std::size_t effective_Ny() const {
        if (Ny_requested > 0) {
            return Ny_requested;
        }
        const int cfg = get_config_int(TABULAR_NY);
        return (cfg > 1) ? static_cast<std::size_t>(cfg) : 200;
    }
    std::string build_options_json() const override {
        return options_canonical;
    }

    // None of the tabular methods are available from the high-level interface
    bool available_in_high_level() override {
        return false;
    }

    std::string calc_name() override {
        return AS->name();
    }
    std::vector<std::string> calc_fluid_names() override {
        return AS->fluid_names();
    }

    void connect_pointers(parameters output, const SinglePhaseGriddedTableData& table) {
        // Connect the pointers based on the output variable desired
        switch (output) {
            case iT:
                z = &table.T;
                dzdx = &table.dTdx;
                dzdy = &table.dTdy;
                d2zdxdy = &table.d2Tdxdy;
                d2zdx2 = &table.d2Tdx2;
                d2zdy2 = &table.d2Tdy2;
                break;
            case iDmolar:
                z = &table.rhomolar;
                dzdx = &table.drhomolardx;
                dzdy = &table.drhomolardy;
                d2zdxdy = &table.d2rhomolardxdy;
                d2zdx2 = &table.d2rhomolardx2;
                d2zdy2 = &table.d2rhomolardy2;
                break;
            case iSmolar:
                z = &table.smolar;
                dzdx = &table.dsmolardx;
                dzdy = &table.dsmolardy;
                d2zdxdy = &table.d2smolardxdy;
                d2zdx2 = &table.d2smolardx2;
                d2zdy2 = &table.d2smolardy2;
                break;
            case iHmolar:
                z = &table.hmolar;
                dzdx = &table.dhmolardx;
                dzdy = &table.dhmolardy;
                d2zdxdy = &table.d2hmolardxdy;
                d2zdx2 = &table.d2hmolardx2;
                d2zdy2 = &table.d2hmolardy2;
                break;
            case iUmolar:
                z = &table.umolar;
                dzdx = &table.dumolardx;
                dzdy = &table.dumolardy;
                d2zdxdy = &table.d2umolardxdy;
                d2zdx2 = &table.d2umolardx2;
                d2zdy2 = &table.d2umolardy2;
                break;
            case iviscosity:
            case iconductivity:
                // The tables hold no derivatives of the transport properties, so the
                // Taylor-series evaluators that use these pointers cannot serve them
                throw ValueError(format("The tabular backends have no derivative tables for %s", get_parameter_information(output, "short").c_str()));
            default:
                throw ValueError();
        }
    }
    TabularDataSet* dataset;
    /// The mole fractions as path_to_tables() writes them (10 decimals): two compositions
    /// with the same key share one set of tables
    static std::string composition_key(const std::vector<CoolPropDbl>& z) {
        std::string key;
        for (CoolPropDbl zi : z) {
            key += format("%0.10Lf;", zi);
        }
        return key;
    }
    /// Forget the last state: flush the cached table indices, deselect the table and
    /// put Q at the impossible value the saturation accessors refuse
    void invalidate_state() {
        cached_single_phase_i = std::numeric_limits<std::size_t>::max();
        cached_single_phase_j = std::numeric_limits<std::size_t>::max();
        cached_saturation_iL = std::numeric_limits<std::size_t>::max();
        cached_saturation_iV = std::numeric_limits<std::size_t>::max();
        selected_table = SELECTED_NO_TABLE;
        _Q = -1000;
    }

    void recalculate_singlephase_phase() {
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
    }
    /** \brief Specify the phase - this phase will always be used in calculations
        *
        * @param phase_index The index from CoolProp::phases
        */
    void calc_specify_phase(phases phase_index) override {
        imposed_phase_index = phase_index;
    };

    /**\brief Unspecify the phase - the phase is no longer imposed, different solvers can do as they like
        */
    void calc_unspecify_phase() override {
        imposed_phase_index = iphase_not_imposed;
    };

    virtual double evaluate_single_phase_phmolar(parameters output, std::size_t i, std::size_t j) = 0;
    virtual double evaluate_single_phase_pT(parameters output, std::size_t i, std::size_t j) = 0;
    virtual double evaluate_single_phase_phmolar_transport(parameters output, std::size_t i, std::size_t j) = 0;
    virtual double evaluate_single_phase_pT_transport(parameters output, std::size_t i, std::size_t j) = 0;

    /// Vectorized direct evaluation; see AbstractState::fast_evaluate for contract.
    void fast_evaluate(CoolProp::input_pairs input_pair, const double* val1, const double* val2, std::size_t N_inputs,
                       const CoolProp::parameters* outputs, std::size_t N_outputs, double* out_buffer, std::size_t out_buffer_size, int* status_flags,
                       std::size_t status_flags_size, CoolProp::phases imposed_phase = CoolProp::iphase_not_imposed) override;
    virtual double evaluate_single_phase_phmolar_derivative(parameters output, std::size_t i, std::size_t j, std::size_t Nx, std::size_t Ny) = 0;
    virtual double evaluate_single_phase_pT_derivative(parameters output, std::size_t i, std::size_t j, std::size_t Nx, std::size_t Ny) = 0;

    /// Ask the derived class to find the nearest good set of i,j that it wants to use (pure virtual)
    virtual void find_native_nearest_good_indices(SinglePhaseGriddedTableData& table, const std::vector<std::vector<CellCoeffs>>& coeffs, double x,
                                                  double y, std::size_t& i, std::size_t& j) = 0;
    /// Ask the derived class to find the nearest neighbor (pure virtual)
    virtual void find_nearest_neighbor(SinglePhaseGriddedTableData& table, const std::vector<std::vector<CellCoeffs>>& coeffs,
                                       const parameters variable1, const double value1, const parameters other, const double otherval, std::size_t& i,
                                       std::size_t& j) = 0;
    ///
    virtual void invert_single_phase_x(const SinglePhaseGriddedTableData& table, const std::vector<std::vector<CellCoeffs>>& coeffs,
                                       parameters output, double x, double y, std::size_t i, std::size_t j) = 0;
    ///
    virtual void invert_single_phase_y(const SinglePhaseGriddedTableData& table, const std::vector<std::vector<CellCoeffs>>& coeffs,
                                       parameters output, double x, double y, std::size_t i, std::size_t j) = 0;

    phases calc_phase() override {
        return _phase;
    }
    CoolPropDbl calc_T_critical() override {
        return this->AS->T_critical();
    };
    CoolPropDbl calc_Ttriple() override {
        return this->AS->Ttriple();
    };
    CoolPropDbl calc_p_triple() override {
        return this->AS->p_triple();
    };
    CoolPropDbl calc_pmax() override {
        return this->AS->pmax();
    };
    CoolPropDbl calc_Tmax() override {
        return this->AS->Tmax();
    };
    CoolPropDbl calc_Tmin() override {
        return this->AS->Tmin();
    };
    CoolPropDbl calc_p_critical() override {
        return this->AS->p_critical();
    }
    CoolPropDbl calc_rhomolar_critical() override {
        return this->AS->rhomolar_critical();
    }
    bool using_mole_fractions() override {
        return true;
    }
    bool using_mass_fractions() override {
        return false;
    }
    bool using_volu_fractions() override {
        return false;
    }
    void update(CoolProp::input_pairs input_pair, double Value1, double Value2) override;
    void set_mole_fractions(const std::vector<CoolPropDbl>& mole_fractions) override {
        // The tables belong to one composition (path_to_tables is keyed on it), and
        // building a new set costs a phase envelope plus every table, kept on disk and
        // in memory for the life of the process.  So once the tables are loaded the
        // composition is fixed: setting it again to the same values is harmless, any
        // other composition needs a new AbstractState (COO-186).  Checked before the
        // inner backend is touched, so a refused call leaves this one unchanged.
        if (tables_loaded) {
            if (composition_key(mole_fractions) != composition_key(this->AS->get_mole_fractions())) {
                throw ValueError(format("The composition of a %s backend is fixed once its tables are loaded (%s); "
                                        "create a new AbstractState for another composition",
                                        backend_name().c_str(), path_to_tables().c_str()));
            }
            return;
        }
        this->AS->set_mole_fractions(mole_fractions);
        is_mixture = (this->AS->get_mole_fractions().size() > 1);
        // Check the tables and build if necessary (check_tables also builds the coefficients)
        check_tables();
    };
    void set_mass_fractions(const std::vector<CoolPropDbl>& mass_fractions) override {
        // Let the inner backend do the mass→mole conversion, then forward the
        // resulting mole fractions through set_mole_fractions so that the
        // tables and coefficients get built, or the latch refuses them.  A
        // refusal puts the inner backend's mole fractions back as they were.
        const std::vector<CoolPropDbl> previous = this->AS->get_mole_fractions();
        this->AS->set_mass_fractions(mass_fractions);
        const std::vector<CoolPropDbl> converted = this->AS->get_mole_fractions();
        if (tables_loaded) {
            this->AS->set_mole_fractions(previous);
        }
        this->set_mole_fractions(converted);
    };
    const std::vector<CoolPropDbl>& get_mole_fractions() override {
        return AS->get_mole_fractions();
    };
    const std::vector<CoolPropDbl> calc_mass_fractions() override {
        return AS->get_mass_fractions();
    };

    CoolPropDbl calc_molar_mass() override {
        return AS->molar_mass();
    };

    [[nodiscard]] CoolPropDbl calc_saturated_liquid_keyed_output(parameters key) override;
    [[nodiscard]] CoolPropDbl calc_saturated_vapor_keyed_output(parameters key) override;

    /// Returns the path to the tables that shall be written
    std::string path_to_tables();
    /// Load the tables from file; throws UnableToLoadException if there is a problem
    void load_tables();
    void pack_matrices() {
        PackablePhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
        PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
        SinglePhaseGriddedTableData& single_phase_logph = dataset->single_phase_logph;
        SinglePhaseGriddedTableData& single_phase_logpT = dataset->single_phase_logpT;
        single_phase_logph.pack();
        single_phase_logpT.pack();
        pure_saturation.pack();
        phase_envelope.pack();
    }
    /// Write the tables to file
    void write_tables();

    CoolPropDbl phase_envelope_sat(const PhaseEnvelopeData& env, parameters output, parameters iInput1, double value1) {
        const PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
        CoolPropDbl yL = PhaseEnvelopeRoutines::evaluate(phase_envelope, output, iInput1, value1, cached_saturation_iL);
        CoolPropDbl yV = PhaseEnvelopeRoutines::evaluate(phase_envelope, output, iInput1, value1, cached_saturation_iV);
        return _Q * yV + (1 - _Q) * yL;
    }
    CoolPropDbl calc_cpmolar_idealgas() override {
        this->AS->set_T(_T);
        return this->AS->cp0molar();
    }
    /// Calculate the surface tension using the wrapped class (fast enough)
    CoolPropDbl calc_surface_tension() override {
        this->AS->set_T(_T);
        return this->AS->surface_tension();
        this->AS->set_T(_HUGE);
    }
    CoolPropDbl calc_p();
    CoolPropDbl calc_T() override;
    CoolPropDbl calc_rhomolar() override;
    CoolPropDbl calc_hmolar() override;
    CoolPropDbl calc_smolar() override;
    CoolPropDbl calc_umolar() override;
    CoolPropDbl calc_cpmolar() override;
    CoolPropDbl calc_cvmolar() override;
    CoolPropDbl calc_viscosity() override;
    CoolPropDbl calc_conductivity() override;
    /// Calculate the speed of sound using a tabular backend [m/s]
    CoolPropDbl calc_speed_sound() override;
    CoolPropDbl calc_first_partial_deriv(parameters Of, parameters Wrt, parameters Constant) override;
    /** /brief calculate the derivative along the saturation curve, but only if quality is 0 or 1
        */
    CoolPropDbl calc_first_saturation_deriv(parameters Of1, parameters Wrt1) override;
    CoolPropDbl calc_first_two_phase_deriv(parameters Of, parameters Wrt, parameters Constant) override;

    /// If you need all three values (drho_dh__p, drho_dp__h and rho_spline), you should calculate drho_dp__h first to avoid duplicate calculations.
    CoolPropDbl calc_first_two_phase_deriv_splined(parameters Of, parameters Wrt, parameters Constant, CoolPropDbl x_end) override;

    void check_tables() {
        // For mixtures, set_mole_fractions() must be called before the first
        // update(). Without fractions the table path cannot be constructed and
        // path_to_tables() will index into an empty vector and cause segfault.
        if (this->AS->fluid_names().size() > 1 && this->AS->get_mole_fractions().empty()) {
            throw ValueError("Mole fractions not yet set for mixture tabular backend; call set_mole_fractions() before update()");
        }
        if (!tables_loaded) {
            try {
                /// Try to load the tables if you can.
                load_tables();
            } catch (CoolProp::UnableToLoadError& e) {
                if (get_debug_level() > 0) {
                    std::cout << format("Table loading failed with error: %s\n", e.what());
                }
                // load_tables() set `dataset` before throwing.  Only one thread
                // may build a given dataset: the others wait here, then see
                // tables_loaded and skip straight to the load below.
                std::scoped_lock build_lock(dataset->build_mutex);
                if (!dataset->tables_loaded) {
                    /// Check directory size
                    std::string table_path = path_to_tables();
                    double directory_size_in_GB = CalculateDirSize(table_path) / POW3(1024.0);
                    double allowed_size_in_GB = get_config_double(MAXIMUM_TABLE_DIRECTORY_SIZE_IN_GB);
                    if (get_debug_level() > 0) {
                        std::cout << "Tabular directory size is " << directory_size_in_GB << " GB\n";
                    }
                    if (directory_size_in_GB > 1.5 * allowed_size_in_GB) {
                        throw DirectorySizeError(
                          format("Maximum allowed tabular directory size is %g GB, you have exceeded 1.5 times this limit", allowed_size_in_GB));
                    } else if (directory_size_in_GB > allowed_size_in_GB) {
                        set_warning_string(
                          format("Maximum allowed tabular directory size is %g GB, you have exceeded this limit", allowed_size_in_GB));
                    }
                    /// If you cannot load the tables, build them and then write them to file
                    dataset->build_tables(this->AS);
                    pack_matrices();
                    write_tables();
                    // Publish only now that build, pack and write are all done, so a
                    // thread taking the lock-free fast path never sees a half-built set.
                    dataset->tables_loaded = true;
                }
                /// Load the tables back into memory as a consistency check
                load_tables();
            }
            // update() indexes coeffs_pT/coeffs_ph for every tabular backend.  Build them
            // whenever tables are (re)loaded, so no path (constructor, set_mole_fractions,
            // or an update() after an earlier failed load) reaches update() without them.
            // Only here, not on every call: build_coeffs takes the dataset lock, and it
            // returns at once when another backend has already built them.
            dataset->build_coeffs(dataset->single_phase_logph, dataset->coeffs_ph);
            dataset->build_coeffs(dataset->single_phase_logpT, dataset->coeffs_pT);
            // Ready only now: if a build throws, the next call loads (from the
            // in-memory cache) and builds again instead of indexing empty coefficients
            tables_loaded = true;
        }
    };
};

} /* namespace CoolProp*/

#endif
