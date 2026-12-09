// A minimal CoolProp backend: an ideal gas with constant heat capacity.
//
// Every backend derives from AbstractState.  The public getters (T(), hmass(),
// speed_sound(), ...) live in the base class and call the protected calc_*()
// methods, so a backend only overrides what it can actually calculate.
#include "CoolProp/AbstractState.h"
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <memory>
#include <vector>

using namespace CoolProp;

class IdealGasBackend : public AbstractState
{
   private:
    static constexpr double R = 8.314462618;           // J/mol/K
    double M = 0.0280134;                              // kg/mol (nitrogen)
    double cp0 = 3.5 * R;                              // J/mol/K (diatomic gas)
    static constexpr double T0 = 298.15, p0 = 101325;  // reference state: h = s = 0
    std::vector<CoolPropDbl> z{1.0};

   public:
    // ---- Required: AbstractState's pure virtual methods ----
    std::string backend_name() override {
        return "IdealGasBackend";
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
    void set_mole_fractions(const std::vector<CoolPropDbl>&) override {}  // pure fluid
    void set_mass_fractions(const std::vector<CoolPropDbl>&) override {}
    const std::vector<CoolPropDbl>& get_mole_fractions() override {
        return z;
    }

    void update(input_pairs input_pair, double value1, double value2) override {
        clear();  // FIRST: drop every value the base class cached for the old state
        // A real backend also checks its inputs (finite, in range) and refuses to
        // return properties before a successful update; see BollengierBackend.h.
        if (input_pair != PT_INPUTS) {
            throw ValueError("IdealGasBackend only supports PT_INPUTS");
        }
        _p = value1;
        _T = value2;
        _rhomolar = _p / (R * _T);  // p = rho R T
        _Q = -1;                    // not two-phase
        _phase = iphase_gas;
    }

    // ---- Optional: the properties this model can calculate ----
    phases calc_phase() override {
        return _phase;
    }
    CoolPropDbl calc_molar_mass() override {
        return M;
    }
    CoolPropDbl calc_gas_constant() override {
        return R;
    }
    CoolPropDbl calc_cpmolar() override {
        return cp0;
    }
    CoolPropDbl calc_cvmolar() override {
        return cp0 - R;
    }
    CoolPropDbl calc_hmolar() override {
        return cp0 * (_T - T0);
    }
    CoolPropDbl calc_smolar() override {
        return cp0 * std::log(_T / T0) - R * std::log(_p / p0);
    }
    CoolPropDbl calc_speed_sound() override {
        return std::sqrt(cp0 / (cp0 - R) * R * _T / M);
    }
};

int main() {
    // A custom backend is built directly; factory() only knows the built-in backends.
    std::shared_ptr<AbstractState> ideal(new IdealGasBackend());
    std::shared_ptr<AbstractState> heos(AbstractState::factory("HEOS", "Nitrogen"));
    ideal->update(PT_INPUTS, 101325, 300);
    heos->update(PT_INPUTS, 101325, 300);

    std::cout << std::setprecision(6) << ideal->backend_name() << " vs. HEOS for nitrogen at 300 K, 1 atm\n";
    std::cout << "rhomolar:    " << ideal->rhomolar() << " vs. " << heos->rhomolar() << " mol/m^3\n";
    std::cout << "cpmolar:     " << ideal->cpmolar() << " vs. " << heos->cpmolar() << " J/mol/K\n";
    std::cout << "speed_sound: " << ideal->speed_sound() << " vs. " << heos->speed_sound() << " m/s\n";

    // Mass-based properties come free: the base class converts with molar_mass().
    std::cout << "rhomass: " << ideal->rhomass() << " kg/m^3\n";
    std::cout << "hmass:   " << ideal->hmass() << " J/kg\n";
    std::cout << "smass:   " << ideal->smass() << " J/kg/K\n";

    // Anything not overridden falls through to the base class, which throws.
    try {
        ideal->viscosity();
    } catch (std::exception& e) {
        std::cout << "viscosity(): " << e.what() << "\n";
    }
    try {
        ideal->update(HmassP_INPUTS, 1e5, 101325);
    } catch (std::exception& e) {
        std::cout << "update(HmassP_INPUTS): " << e.what() << "\n";
    }
    return EXIT_SUCCESS;
}
