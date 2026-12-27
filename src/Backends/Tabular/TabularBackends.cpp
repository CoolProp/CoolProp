
#if !defined(NO_TABULAR_BACKENDS)

#    include "TabularBackends.h"
#    include <exception>
#    include "CoolProp/CoolProp.h"
#    include "CoolProp/SchemaValidation.h"
#    include "CoolProp/detail/json.h"
#    include "CoolProp/schemas/TabularOptions.h"
#    include <cmath>
#    include <sstream>
#    include <ctime>
#    include "miniz.h"
#    include <fstream>

/// The inverse of the A matrix for the bicubic interpolation (http://en.wikipedia.org/wiki/Bicubic_interpolation)
/// NOTE: The matrix is transposed below
static const double Ainv_data[16 * 16] = {
  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0, 0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0, 0,  0,  0,  0, 0,  0,  0,  0,  0,  -3, 3,  0,  0,  -2,
  -1, 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  2, -2, 0,  0,  1,  1,  0,  0,  0,  0,  0,  0, 0,  0,  0,  0, 0,  0,  0,  0,  0,  0,  0,  0,  1,  0,
  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0, 0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0, 0,  0,  0,  0, 0,  0,  0,  -3, 3,  0,  0,  -2, -1, 0,
  0,  0,  0,  0,  0,  0,  0,  0,  0,  2,  -2, 0, 0,  1,  1,  0,  0,  -3, 0,  3,  0,  0,  0, 0,  0,  -2, 0, -1, 0,  0,  0,  0,  0,  0,  0,  0,  0,
  -3, 0,  3,  0,  0,  0,  0,  0,  -2, 0,  -1, 0, 9,  -9, -9, 9,  6,  3,  -6, -3, 6,  -6, 3, -3, 4,  2,  2, 1,  -6, 6,  6,  -6, -3, -3, 3,  3,  -4,
  4,  -2, 2,  -2, -2, -1, -1, 2,  0,  -2, 0,  0, 0,  0,  0,  1,  0,  1,  0,  0,  0,  0,  0, 0,  0,  0,  0, 2,  0,  -2, 0,  0,  0,  0,  0,  1,  0,
  1,  0,  -6, 6,  6,  -6, -4, -2, 4,  2,  -3, 3, -3, 3,  -2, -1, -2, -1, 4,  -4, -4, 4,  2, 2,  -2, -2, 2, -2, 2,  -2, 1,  1,  1,  1};
static Eigen::Matrix<double, 16, 16> Ainv(Ainv_data);

static CoolProp::TabularDataLibrary library;

namespace CoolProp {

/**
 * @brief
 * @param table
 * @param path_to_tables
 * @param filename
 */
template <typename T>
void load_table(T& table, const std::string& path_to_tables, const std::string& filename) {

    double tic = clock();
    std::string path_to_table = path_to_tables + "/" + filename;
    if (get_debug_level() > 0) {
        std::cout << format("Loading table: %s", path_to_table.c_str()) << '\n';
    }
    std::vector<char> raw;
    try {
        raw = get_binary_file_contents(path_to_table.c_str());
    } catch (...) {
        std::string err = format("Unable to load file %s", path_to_table.c_str());
        if (get_debug_level() > 0) {
            std::cout << "err:" << err << '\n';
        }
        throw UnableToLoadError(err);
    }
    std::vector<unsigned char> newBuffer(raw.size() * 5);
    auto newBufferSize = static_cast<uLong>(newBuffer.size());
    auto rawBufferSize = static_cast<mz_ulong>(raw.size());
    int code = 0;
    do {
        code = uncompress((unsigned char*)(&(newBuffer[0])), &newBufferSize, (unsigned char*)(&(raw[0])), rawBufferSize);
        if (code == Z_BUF_ERROR) {
            // Output buffer is too small, make it bigger and try again
            newBuffer.resize(newBuffer.size() * 5);
            newBufferSize = static_cast<uLong>(newBuffer.size());
        } else if (code != 0) {  // Something else, a big problem
            std::string err = format("Unable to uncompress file %s with miniz code %d", path_to_table.c_str(), code);
            if (get_debug_level() > 0) {
                std::cout << "uncompress err:" << err << '\n';
            }
            throw UnableToLoadError(err);
        }
    } while (code != 0);
    // Copy the buffer from unsigned char to char (yuck)
    std::vector<char> charbuffer(newBuffer.begin(), newBuffer.begin() + newBufferSize);
    try {
        msgpack::unpacked msg;
        msgpack::unpack(msg, &(charbuffer[0]), charbuffer.size());
        msgpack::object deserialized = msg.get();

        // Call the class' deserialize function;  if it is an invalid table, it will cause an exception to be thrown
        table.deserialize(deserialized);
        double toc = clock();
        if (get_debug_level() > 0) {
            std::cout << format("Loaded table: %s in %g sec.", path_to_table.c_str(), (toc - tic) / CLOCKS_PER_SEC) << '\n';
        }
    } catch (std::exception& e) {
        std::string err = format("Unable to msgpack deserialize %s; err: %s", path_to_table.c_str(), e.what());
        if (get_debug_level() > 0) {
            std::cout << "err: " << err << '\n';
        }
        throw UnableToLoadError(err);
    }
}
template <typename T>
void write_table(const T& table, const std::string& path_to_tables, const std::string& name) {
    msgpack::sbuffer sbuf;
    msgpack::pack(sbuf, table);
    std::string tabPath = std::string(path_to_tables + "/" + name + ".bin");
    std::string zPath = tabPath + ".z";
    std::vector<char> buffer(sbuf.size());
    auto outSize = static_cast<uLong>(buffer.size());
    compress((unsigned char*)(&(buffer[0])), &outSize, (unsigned char*)(sbuf.data()), static_cast<mz_ulong>(sbuf.size()));
    std::ofstream ofs2(zPath.c_str(), std::ofstream::binary);
    ofs2.write(&buffer[0], outSize);
    ofs2.close();

    if (CoolProp::get_config_bool(SAVE_RAW_TABLES)) {
        std::ofstream ofs(tabPath.c_str(), std::ofstream::binary);
        ofs.write(sbuf.data(), sbuf.size());
    }
}

}  // namespace CoolProp

void CoolProp::PureFluidSaturationTableData::build(shared_ptr<CoolProp::AbstractState>& AS) {
    const bool debug = get_debug_level() > 5 || false;
    if (debug) {
        std::cout << format("***********************************************\n");
        std::cout << format(" Saturation Table (%s) \n", AS->name().c_str());
        std::cout << format("***********************************************\n");
    }
    resize(N);
    // ------------------------
    // Actually build the table
    // ------------------------
    CoolPropDbl Tmin = std::max(AS->Ttriple(), AS->Tmin());
    AS->update(QT_INPUTS, 0, Tmin);
    CoolPropDbl p_triple = AS->p();
    CoolPropDbl p = NAN, pmin = p_triple, pmax = 0.9999 * AS->p_critical();
    for (std::size_t i = 0; i < N - 1; ++i) {
        if (i == 0) {
            CoolProp::set_config_bool(DONT_CHECK_PROPERTY_LIMITS, true);
        }
        // Log spaced
        p = exp(log(pmin) + (log(pmax) - log(pmin)) / (N - 1) * i);

        // Saturated liquid
        try {
            AS->update(PQ_INPUTS, p, 0);
            pL[i] = p;
            TL[i] = AS->T();
            rhomolarL[i] = AS->rhomolar();
            hmolarL[i] = AS->hmolar();
            smolarL[i] = AS->smolar();
            umolarL[i] = AS->umolar();
            logpL[i] = log(p);
            logrhomolarL[i] = log(rhomolarL[i]);
            cpmolarL[i] = AS->cpmolar();
            cvmolarL[i] = AS->cvmolar();
            speed_soundL[i] = AS->speed_sound();
        } catch (std::exception& e) {
            // That failed for some reason, go to the next pair
            if (debug) {
                std::cout << " " << e.what() << '\n';
            }
            continue;
        }
        // Transport properties - if no transport properties, just keep going
        try {
            viscL[i] = AS->viscosity();
            condL[i] = AS->conductivity();
            logviscL[i] = log(viscL[i]);
        } catch (std::exception& e) {
            if (debug) {
                std::cout << " " << e.what() << '\n';
            }
        }
        // Saturated vapor
        try {
            AS->update(PQ_INPUTS, p, 1);
            pV[i] = p;
            TV[i] = AS->T();
            rhomolarV[i] = AS->rhomolar();
            hmolarV[i] = AS->hmolar();
            smolarV[i] = AS->smolar();
            umolarV[i] = AS->umolar();
            logpV[i] = log(p);
            logrhomolarV[i] = log(rhomolarV[i]);
            cpmolarV[i] = AS->cpmolar();
            cvmolarV[i] = AS->cvmolar();
            speed_soundV[i] = AS->speed_sound();
        } catch (std::exception& e) {
            // That failed for some reason, go to the next pair
            if (debug) {
                std::cout << " " << e.what() << '\n';
            }
            continue;
        }
        // Transport properties - if no transport properties, just keep going
        try {
            viscV[i] = AS->viscosity();
            condV[i] = AS->conductivity();
            logviscV[i] = log(viscV[i]);
        } catch (std::exception& e) {
            if (debug) {
                std::cout << " " << e.what() << '\n';
            }
        }
        if (i == 0) {
            CoolProp::set_config_bool(DONT_CHECK_PROPERTY_LIMITS, false);
        }
    }
    // Last point is at the critical point
    AS->update(PQ_INPUTS, AS->p_critical(), 1);
    std::size_t i = N - 1;

    pV[i] = AS->p();
    TV[i] = AS->T();
    rhomolarV[i] = AS->rhomolar();
    hmolarV[i] = AS->hmolar();
    smolarV[i] = AS->smolar();
    umolarV[i] = AS->umolar();

    pL[i] = AS->p();
    TL[i] = AS->T();
    rhomolarL[i] = AS->rhomolar();
    hmolarL[i] = AS->hmolar();
    smolarL[i] = AS->smolar();
    umolarL[i] = AS->umolar();

    logpV[i] = log(AS->p());
    logrhomolarV[i] = log(rhomolarV[i]);

    logpL[i] = log(AS->p());
    logrhomolarL[i] = log(rhomolarL[i]);
}

void CoolProp::SinglePhaseGriddedTableData::build(shared_ptr<CoolProp::AbstractState>& AS) {
    CoolPropDbl x = NAN, y = NAN;
    const bool debug = get_debug_level() > 5 || false;

    resize(Nx, Ny);

    if (debug) {
        std::cout << format("***********************************************\n");
        std::cout << format(" Single-Phase Table (%s) \n", strjoin(AS->fluid_names(), "&").c_str());
        std::cout << format("***********************************************\n");
    }
    // ------------------------
    // Actually build the table
    // ------------------------
    for (std::size_t i = 0; i < Nx; ++i) {
        // Calculate the x value
        if (logx) {
            // Log spaced
            x = exp(log(xmin) + (log(xmax) - log(xmin)) / (Nx - 1) * i);
        } else {
            // Linearly spaced
            x = xmin + (xmax - xmin) / (Nx - 1) * i;
        }
        xvec[i] = x;
        for (std::size_t j = 0; j < Ny; ++j) {
            // Calculate the x value
            if (logy) {
                // Log spaced
                y = exp(log(ymin) + (log(ymax / ymin)) / (Ny - 1) * j);
            } else {
                // Linearly spaced
                y = ymin + (ymax - ymin) / (Ny - 1) * j;
            }
            yvec[j] = y;

            if (debug) {
                std::cout << "x: " << x << " y: " << y << '\n';
            }

            // Generate the input pair
            CoolPropDbl v1 = NAN, v2 = NAN;
            input_pairs input_pair = generate_update_pair(xkey, x, ykey, y, v1, v2);

            // --------------------
            //   Update the state
            // --------------------
            try {
                AS->update(input_pair, v1, v2);
                if (!ValidNumber(AS->rhomolar())) {
                    throw ValueError("rhomolar is invalid");
                }
            } catch (std::exception& e) {
                // That failed for some reason, go to the next pair
                if (debug) {
                    std::cout << " " << e.what() << '\n';
                }
                continue;
            }

            // Skip two-phase states - they will remain as _HUGE holes in the table
            if (is_in_closed_range(0.0, 1.0, AS->Q())) {
                if (debug) {
                    std::cout << " 2Phase" << '\n';
                }
                continue;
            };

            // --------------------
            //   State variables
            // --------------------
            T[i][j] = AS->T();
            p[i][j] = AS->p();
            rhomolar[i][j] = AS->rhomolar();
            hmolar[i][j] = AS->hmolar();
            smolar[i][j] = AS->smolar();
            umolar[i][j] = AS->umolar();

            // -------------------------
            //   Transport properties
            // -------------------------
            try {
                visc[i][j] = AS->viscosity();
                cond[i][j] = AS->conductivity();
            } catch (std::exception&) {  // NOLINT(bugprone-empty-catch)
                // Failures will remain as holes in table
            }

            // ----------------------------------------
            //   First derivatives of state variables
            // ----------------------------------------
            dTdx[i][j] = AS->first_partial_deriv(iT, xkey, ykey);
            dTdy[i][j] = AS->first_partial_deriv(iT, ykey, xkey);
            dpdx[i][j] = AS->first_partial_deriv(iP, xkey, ykey);
            dpdy[i][j] = AS->first_partial_deriv(iP, ykey, xkey);
            drhomolardx[i][j] = AS->first_partial_deriv(iDmolar, xkey, ykey);
            drhomolardy[i][j] = AS->first_partial_deriv(iDmolar, ykey, xkey);
            dhmolardx[i][j] = AS->first_partial_deriv(iHmolar, xkey, ykey);
            dhmolardy[i][j] = AS->first_partial_deriv(iHmolar, ykey, xkey);
            dsmolardx[i][j] = AS->first_partial_deriv(iSmolar, xkey, ykey);
            dsmolardy[i][j] = AS->first_partial_deriv(iSmolar, ykey, xkey);
            dumolardx[i][j] = AS->first_partial_deriv(iUmolar, xkey, ykey);
            dumolardy[i][j] = AS->first_partial_deriv(iUmolar, ykey, xkey);

            // ----------------------------------------
            //   Second derivatives of state variables
            // ----------------------------------------
            d2Tdx2[i][j] = AS->second_partial_deriv(iT, xkey, ykey, xkey, ykey);
            d2Tdxdy[i][j] = AS->second_partial_deriv(iT, xkey, ykey, ykey, xkey);
            d2Tdy2[i][j] = AS->second_partial_deriv(iT, ykey, xkey, ykey, xkey);
            d2pdx2[i][j] = AS->second_partial_deriv(iP, xkey, ykey, xkey, ykey);
            d2pdxdy[i][j] = AS->second_partial_deriv(iP, xkey, ykey, ykey, xkey);
            d2pdy2[i][j] = AS->second_partial_deriv(iP, ykey, xkey, ykey, xkey);
            d2rhomolardx2[i][j] = AS->second_partial_deriv(iDmolar, xkey, ykey, xkey, ykey);
            d2rhomolardxdy[i][j] = AS->second_partial_deriv(iDmolar, xkey, ykey, ykey, xkey);
            d2rhomolardy2[i][j] = AS->second_partial_deriv(iDmolar, ykey, xkey, ykey, xkey);
            d2hmolardx2[i][j] = AS->second_partial_deriv(iHmolar, xkey, ykey, xkey, ykey);
            d2hmolardxdy[i][j] = AS->second_partial_deriv(iHmolar, xkey, ykey, ykey, xkey);
            d2hmolardy2[i][j] = AS->second_partial_deriv(iHmolar, ykey, xkey, ykey, xkey);
            d2smolardx2[i][j] = AS->second_partial_deriv(iSmolar, xkey, ykey, xkey, ykey);
            d2smolardxdy[i][j] = AS->second_partial_deriv(iSmolar, xkey, ykey, ykey, xkey);
            d2smolardy2[i][j] = AS->second_partial_deriv(iSmolar, ykey, xkey, ykey, xkey);
            d2umolardx2[i][j] = AS->second_partial_deriv(iUmolar, xkey, ykey, xkey, ykey);
            d2umolardxdy[i][j] = AS->second_partial_deriv(iUmolar, xkey, ykey, ykey, xkey);
            d2umolardy2[i][j] = AS->second_partial_deriv(iUmolar, ykey, xkey, ykey, xkey);
        }
    }
    // A freshly built table is used in this process as it is (load_tables() hands
    // back the in-memory dataset, it does not go through unpack()), so the
    // nearest-good-neighbor matrices that unpack() would make must be made here too
    make_good_neighbors();
}
void CoolProp::TabularBackend::parse_options(const std::string& options_json) {
    if (options_json.empty()) {
        options_canonical = "{}";
        return;
    }
    validate_json_against_schema(options_json, kTabularOptionsSchemaJson);
    options_canonical = to_canonical_json_str(options_json);
    const nlohmann::json opts = cpjson::parse(options_canonical);
    if (opts.contains("grid")) {
        const nlohmann::json& grid = opts.at("grid");
        if (grid.contains("Nx")) {
            Nx_requested = grid.at("Nx").get<std::size_t>();
        }
        if (grid.contains("Ny")) {
            Ny_requested = grid.at("Ny").get<std::size_t>();
        }
        // The schema bounds each axis on its own; JSON Schema cannot bound their
        // product.  The two single-phase tables hold 2 x 38 x Nx x Ny doubles
        // (3 TB at 100000 x 100000), all allocated in the constructor, so cap the
        // number of grid points here before any table is sized.  Written as a
        // division so the product cannot wrap on 32-bit size_t.
        if (Ny_requested != 0 && Nx_requested > max_grid_points / Ny_requested) {
            throw ValueError(
              format("Tabular grid Nx*Ny = %zux%zu exceeds the maximum of %zu grid points", Nx_requested, Ny_requested, max_grid_points));
        }
    }
}

std::string CoolProp::TabularBackend::path_to_tables() {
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

void CoolProp::TabularBackend::write_tables() {
    std::string path_to_tables = this->path_to_tables();
    make_dirs(path_to_tables);
    dataset = library.get_set_of_tables(this->AS, effective_Nx(), effective_Ny()).first;
    PackablePhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
    PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
    SinglePhaseGriddedTableData& single_phase_logph = dataset->single_phase_logph;
    SinglePhaseGriddedTableData& single_phase_logpT = dataset->single_phase_logpT;
    write_table(single_phase_logph, path_to_tables, "single_phase_logph");
    write_table(single_phase_logpT, path_to_tables, "single_phase_logpT");
    write_table(pure_saturation, path_to_tables, "pure_saturation");
    write_table(phase_envelope, path_to_tables, "phase_envelope");
}
void CoolProp::TabularBackend::load_tables() {
    auto [ds, loaded] = library.get_set_of_tables(this->AS, effective_Nx(), effective_Ny());
    dataset = ds;
    if (!loaded) {
        throw UnableToLoadError("Could not load tables");
    }
    if (get_debug_level() > 0) {
        std::cout << "Tables loaded" << '\n';
    }
}

/// The saturation-table lookups below are only valid once an update() on that path has
/// returned normally: every such branch sets Q in [0, 1] and the cached saturation
/// indices.  A Q outside [0, 1] (or NaN) means the last update threw or none was made
/// and the indices are SIZE_MAX, so the lookup would read out of bounds.  A mixture
/// created without fractions does not even have tables: dataset stays null until
/// set_mole_fractions() or the first update() has loaded them.  Refuse both.  The
/// check keys on Q rather than on _phase, which update() does not reset and so can be
/// stale; the bound is exact, matching the strict is_in_closed_range(0, 1) in update().
static void check_saturation_state_defined(const CoolProp::TabularDataSet* dataset, double Q) {
    if (dataset == nullptr) {
        throw CoolProp::ValueError("Tabular backend has no tables yet; call set_mole_fractions() and update() before requesting outputs");
    }
    if (!(Q >= 0 && Q <= 1)) {  // exact: update() range-checks Q strictly
        throw CoolProp::ValueError(format("Tabular backend has no valid state (Q = %g); the last update failed or none was made", Q));
    }
}

CoolPropDbl CoolProp::TabularBackend::calc_saturated_vapor_keyed_output(parameters key) {
    check_saturation_state_defined(dataset, _Q);
    PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
    PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
    double factor = 1.0;
    mass_to_molar(key, factor, molar_mass());
    if (is_mixture) {
        return phase_envelope_sat(phase_envelope, key, iP, _p) * factor;
    } else {
        return pure_saturation.evaluate(key, _p, 1, cached_saturation_iL, cached_saturation_iV) * factor;
    }
}
CoolPropDbl CoolProp::TabularBackend::calc_saturated_liquid_keyed_output(parameters key) {
    check_saturation_state_defined(dataset, _Q);
    PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
    PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
    double factor = 1.0;
    mass_to_molar(key, factor, molar_mass());
    if (is_mixture) {
        return phase_envelope_sat(phase_envelope, key, iP, _p) * factor;
    } else {
        return pure_saturation.evaluate(key, _p, 0, cached_saturation_iL, cached_saturation_iV) * factor;
    }
};

CoolPropDbl CoolProp::TabularBackend::calc_p() {
    if (using_single_phase_table) {
        return _p;
    } else {
        if (is_mixture) {
            check_saturation_state_defined(dataset, _Q);
            return phase_envelope_sat(dataset->phase_envelope, iP, iT, _T);
        } else {
            return _p;
        }
    }
}
CoolPropDbl CoolProp::TabularBackend::calc_T() {
    if (using_single_phase_table) {
        switch (selected_table) {
            case SELECTED_PH_TABLE:
                return evaluate_single_phase_phmolar(iT, cached_single_phase_i, cached_single_phase_j);
            case SELECTED_PT_TABLE:
                return _T;
            case SELECTED_NO_TABLE:
                throw ValueError("table not selected");
        }
        return _HUGE;  // not needed, will never be hit, just to make compiler happy
    } else {
        check_saturation_state_defined(dataset, _Q);
        PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
        PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
        if (is_mixture) {
            return phase_envelope_sat(phase_envelope, iT, iP, _p);
        } else {
            if (ValidNumber(_T)) {
                return _T;
            } else {
                return pure_saturation.evaluate(iT, _p, _Q, cached_saturation_iL, cached_saturation_iV);
            }
        }
    }
}
CoolPropDbl CoolProp::TabularBackend::calc_rhomolar() {
    if (using_single_phase_table) {
        switch (selected_table) {
            case SELECTED_PH_TABLE:
                return evaluate_single_phase_phmolar(iDmolar, cached_single_phase_i, cached_single_phase_j);
            case SELECTED_PT_TABLE:
                return evaluate_single_phase_pT(iDmolar, cached_single_phase_i, cached_single_phase_j);
            case SELECTED_NO_TABLE:
                throw ValueError("table not selected");
        }
        return _HUGE;  // not needed, will never be hit, just to make compiler happy
    } else {
        check_saturation_state_defined(dataset, _Q);
        PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
        PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
        if (is_mixture) {
            return phase_envelope_sat(phase_envelope, iDmolar, iP, _p);
        } else {
            return pure_saturation.evaluate(iDmolar, _p, _Q, cached_saturation_iL, cached_saturation_iV);
        }
    }
}
CoolPropDbl CoolProp::TabularBackend::calc_hmolar() {
    if (using_single_phase_table) {
        switch (selected_table) {
            case SELECTED_PH_TABLE:
                return _hmolar;
            case SELECTED_PT_TABLE:
                return evaluate_single_phase_pT(iHmolar, cached_single_phase_i, cached_single_phase_j);
            case SELECTED_NO_TABLE:
                throw ValueError("table not selected");
        }
        return _HUGE;  // not needed, will never be hit, just to make compiler happy
    } else {
        check_saturation_state_defined(dataset, _Q);
        PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
        PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
        if (is_mixture) {
            return phase_envelope_sat(phase_envelope, iHmolar, iP, _p);
        } else {
            return pure_saturation.evaluate(iHmolar, _p, _Q, cached_saturation_iL, cached_saturation_iV);
        }
    }
}
CoolPropDbl CoolProp::TabularBackend::calc_smolar() {
    if (using_single_phase_table) {
        switch (selected_table) {
            case SELECTED_PH_TABLE:
                return evaluate_single_phase_phmolar(iSmolar, cached_single_phase_i, cached_single_phase_j);
            case SELECTED_PT_TABLE:
                return evaluate_single_phase_pT(iSmolar, cached_single_phase_i, cached_single_phase_j);
            case SELECTED_NO_TABLE:
                throw ValueError("table not selected");
        }
        return _HUGE;  // not needed, will never be hit, just to make compiler happy
    } else {
        check_saturation_state_defined(dataset, _Q);
        PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
        PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
        if (is_mixture) {
            return phase_envelope_sat(phase_envelope, iSmolar, iP, _p);
        } else {
            return pure_saturation.evaluate(iSmolar, _p, _Q, cached_saturation_iL, cached_saturation_iV);
        }
    }
}
CoolPropDbl CoolProp::TabularBackend::calc_umolar() {
    if (using_single_phase_table) {
        switch (selected_table) {
            case SELECTED_PH_TABLE:
                return evaluate_single_phase_phmolar(iUmolar, cached_single_phase_i, cached_single_phase_j);
            case SELECTED_PT_TABLE:
                return evaluate_single_phase_pT(iUmolar, cached_single_phase_i, cached_single_phase_j);
            case SELECTED_NO_TABLE:
                throw ValueError("table not selected");
        }
        return _HUGE;  // not needed, will never be hit, just to make compiler happy
    } else {
        check_saturation_state_defined(dataset, _Q);
        PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
        PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
        if (is_mixture) {
            // h = u + pv -> u = h - pv
            CoolPropDbl hmolar = phase_envelope_sat(phase_envelope, iHmolar, iP, _p);
            CoolPropDbl rhomolar = phase_envelope_sat(phase_envelope, iDmolar, iP, _p);
            return hmolar - _p / rhomolar;
        } else {
            return pure_saturation.evaluate(iUmolar, _p, _Q, cached_saturation_iL, cached_saturation_iV);
        }
    }
}
CoolPropDbl CoolProp::TabularBackend::calc_cpmolar() {
    if (using_single_phase_table) {
        return calc_first_partial_deriv(iHmolar, iT, iP);
    } else {
        check_saturation_state_defined(dataset, _Q);
        PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
        PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
        if (is_mixture) {
            return phase_envelope_sat(phase_envelope, iCpmolar, iP, _p);
        } else {
            return pure_saturation.evaluate(iCpmolar, _p, _Q, cached_saturation_iL, cached_saturation_iV);
        }
    }
}
CoolPropDbl CoolProp::TabularBackend::calc_cvmolar() {
    if (using_single_phase_table) {
        return calc_first_partial_deriv(iUmolar, iT, iDmolar);
    } else {
        check_saturation_state_defined(dataset, _Q);
        PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
        PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
        if (is_mixture) {
            return phase_envelope_sat(phase_envelope, iCvmolar, iP, _p);
        } else {
            return pure_saturation.evaluate(iCvmolar, _p, _Q, cached_saturation_iL, cached_saturation_iV);
        }
    }
}

/// As for HEOS (#3446): transport properties are undefined for a two-phase state, so
/// refuse 0 < Q < 1 rather than interpolate between the saturated phases.  Q = 0 and
/// Q = 1 (to 1e-9) are the saturated phases.  Called only on the saturation path (not
/// using a single-phase table), after check_saturation_state_defined() has established
/// that Q is in [0, 1].
static void check_transport_property_defined(double Q, const char* property) {
    const double Q_tol = 1e-9;
    if (Q > Q_tol && Q < 1 - Q_tol) {
        throw CoolProp::ValueError(
          format("%s is not defined for two-phase states (Q = %g); evaluate the saturated liquid (Q = 0) or vapor (Q = 1) instead", property, Q));
    }
}

CoolPropDbl CoolProp::TabularBackend::calc_viscosity() {
    if (using_single_phase_table) {
        switch (selected_table) {
            case SELECTED_PH_TABLE:
                return evaluate_single_phase_phmolar_transport(iviscosity, cached_single_phase_i, cached_single_phase_j);
            case SELECTED_PT_TABLE:
                return evaluate_single_phase_pT_transport(iviscosity, cached_single_phase_i, cached_single_phase_j);
            case SELECTED_NO_TABLE:
                throw ValueError("table not selected");
        }
        return _HUGE;  // not needed, will never be hit, just to make compiler happy
    } else {
        check_saturation_state_defined(dataset, _Q);
        PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
        PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
        check_transport_property_defined(_Q, "Viscosity");
        if (is_mixture) {
            return phase_envelope_sat(phase_envelope, iviscosity, iP, _p);
        } else {
            return pure_saturation.evaluate(iviscosity, _p, _Q, cached_saturation_iL, cached_saturation_iV);
        }
    }
}
CoolPropDbl CoolProp::TabularBackend::calc_conductivity() {
    if (using_single_phase_table) {
        switch (selected_table) {
            case SELECTED_PH_TABLE:
                return evaluate_single_phase_phmolar_transport(iconductivity, cached_single_phase_i, cached_single_phase_j);
            case SELECTED_PT_TABLE:
                return evaluate_single_phase_pT_transport(iconductivity, cached_single_phase_i, cached_single_phase_j);
            case SELECTED_NO_TABLE:
                throw ValueError("table not selected");
        }
        return _HUGE;  // not needed, will never be hit, just to make compiler happy
    } else {
        check_saturation_state_defined(dataset, _Q);
        PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
        PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
        check_transport_property_defined(_Q, "Thermal conductivity");
        if (is_mixture) {
            return phase_envelope_sat(phase_envelope, iconductivity, iP, _p);
        } else {
            return pure_saturation.evaluate(iconductivity, _p, _Q, cached_saturation_iL, cached_saturation_iV);
        }
    }
}
CoolPropDbl CoolProp::TabularBackend::calc_speed_sound() {
    if (using_single_phase_table) {
        return sqrt(1 / molar_mass() * cpmolar() / cvmolar() * first_partial_deriv(iP, iDmolar, iT));
    } else {
        check_saturation_state_defined(dataset, _Q);
        PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
        PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
        if (is_mixture) {
            return phase_envelope_sat(phase_envelope, ispeed_sound, iP, _p);
        } else {
            return pure_saturation.evaluate(ispeed_sound, _p, _Q, cached_saturation_iL, cached_saturation_iV);
        }
    }
}
CoolPropDbl CoolProp::TabularBackend::calc_first_partial_deriv(parameters Of, parameters Wrt, parameters Constant) {
    if (using_single_phase_table) {
        CoolPropDbl dOf_dx = NAN, dOf_dy = NAN, dWrt_dx = NAN, dWrt_dy = NAN, dConstant_dx = NAN, dConstant_dy = NAN;

        // If a mass-based parameter is provided, get a conversion factor and change the key to the molar-based key
        double Of_conversion_factor = 1.0, Wrt_conversion_factor = 1.0, Constant_conversion_factor = 1.0, MM = AS->molar_mass();
        mass_to_molar(Of, Of_conversion_factor, MM);
        mass_to_molar(Wrt, Wrt_conversion_factor, MM);
        mass_to_molar(Constant, Constant_conversion_factor, MM);

        switch (selected_table) {
            case SELECTED_PH_TABLE: {
                dOf_dx = evaluate_single_phase_phmolar_derivative(Of, cached_single_phase_i, cached_single_phase_j, 1, 0);
                dOf_dy = evaluate_single_phase_phmolar_derivative(Of, cached_single_phase_i, cached_single_phase_j, 0, 1);
                dWrt_dx = evaluate_single_phase_phmolar_derivative(Wrt, cached_single_phase_i, cached_single_phase_j, 1, 0);
                dWrt_dy = evaluate_single_phase_phmolar_derivative(Wrt, cached_single_phase_i, cached_single_phase_j, 0, 1);
                dConstant_dx = evaluate_single_phase_phmolar_derivative(Constant, cached_single_phase_i, cached_single_phase_j, 1, 0);
                dConstant_dy = evaluate_single_phase_phmolar_derivative(Constant, cached_single_phase_i, cached_single_phase_j, 0, 1);
                break;
            }
            case SELECTED_PT_TABLE: {
                dOf_dx = evaluate_single_phase_pT_derivative(Of, cached_single_phase_i, cached_single_phase_j, 1, 0);
                dOf_dy = evaluate_single_phase_pT_derivative(Of, cached_single_phase_i, cached_single_phase_j, 0, 1);
                dWrt_dx = evaluate_single_phase_pT_derivative(Wrt, cached_single_phase_i, cached_single_phase_j, 1, 0);
                dWrt_dy = evaluate_single_phase_pT_derivative(Wrt, cached_single_phase_i, cached_single_phase_j, 0, 1);
                dConstant_dx = evaluate_single_phase_pT_derivative(Constant, cached_single_phase_i, cached_single_phase_j, 1, 0);
                dConstant_dy = evaluate_single_phase_pT_derivative(Constant, cached_single_phase_i, cached_single_phase_j, 0, 1);
                break;
            }
            case SELECTED_NO_TABLE:
                throw ValueError("table not selected");
        }
        double val = (dOf_dx * dConstant_dy - dOf_dy * dConstant_dx) / (dWrt_dx * dConstant_dy - dWrt_dy * dConstant_dx);
        return val * Of_conversion_factor / Wrt_conversion_factor;
    } else {
        throw ValueError(format("Inputs [rho: %g mol/m3, T: %g K, p: %g Pa] are two-phase; cannot use single-phase derivatives", _rhomolar, _T, _p));
    }
};

CoolPropDbl CoolProp::TabularBackend::calc_first_saturation_deriv(parameters Of1, parameters Wrt1) {
    check_saturation_state_defined(dataset, _Q);
    PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
    if (AS->get_mole_fractions().size() > 1) {
        throw ValueError("calc_first_saturation_deriv not available for mixtures");
    }
    if (std::abs(_Q) < 1e-6) {
        return pure_saturation.first_saturation_deriv(Of1, Wrt1, 0, keyed_output(Wrt1), cached_saturation_iL);
    } else if (std::abs(_Q - 1) < 1e-6) {
        return pure_saturation.first_saturation_deriv(Of1, Wrt1, 1, keyed_output(Wrt1), cached_saturation_iV);
    } else {
        throw ValueError(format("Quality [%Lg] must be either 0 or 1 to within 1 ppm", _Q));
    }
}
CoolPropDbl CoolProp::TabularBackend::calc_first_two_phase_deriv(parameters Of, parameters Wrt, parameters Constant) {
    check_saturation_state_defined(dataset, _Q);
    // The pure-fluid saturation table is the only one this reads.  A mixture's
    // cached saturation indices are phase-envelope point numbers (which can run
    // past that table's 1000 points) or unset after a two-phase D,T update, so
    // the derivative came from unrelated memory (ANT-2026-GVFC8KK3)
    if (is_mixture) {
        throw ValueError("calc_first_two_phase_deriv is not available for mixtures in the tabular backends");
    }
    PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
    if (Of == iDmolar && Wrt == iHmolar && Constant == iP) {
        CoolPropDbl rhoL = pure_saturation.evaluate(iDmolar, _p, 0, cached_saturation_iL, cached_saturation_iV);
        CoolPropDbl rhoV = pure_saturation.evaluate(iDmolar, _p, 1, cached_saturation_iL, cached_saturation_iV);
        CoolPropDbl hL = pure_saturation.evaluate(iHmolar, _p, 0, cached_saturation_iL, cached_saturation_iV);
        CoolPropDbl hV = pure_saturation.evaluate(iHmolar, _p, 1, cached_saturation_iL, cached_saturation_iV);
        return -POW2(rhomolar()) * (1 / rhoV - 1 / rhoL) / (hV - hL);
    } else if (Of == iDmass && Wrt == iHmass && Constant == iP) {
        return first_two_phase_deriv(iDmolar, iHmolar, iP) * POW2(molar_mass());
    } else if (Of == iDmolar && Wrt == iP && Constant == iHmolar) {
        // v = 1/rho; drhodv = -rho^2; dvdrho = -1/rho^2
        CoolPropDbl rhoL = pure_saturation.evaluate(iDmolar, _p, 0, cached_saturation_iL, cached_saturation_iV);
        CoolPropDbl rhoV = pure_saturation.evaluate(iDmolar, _p, 1, cached_saturation_iL, cached_saturation_iV);
        CoolPropDbl hL = pure_saturation.evaluate(iHmolar, _p, 0, cached_saturation_iL, cached_saturation_iV);
        CoolPropDbl hV = pure_saturation.evaluate(iHmolar, _p, 1, cached_saturation_iL, cached_saturation_iV);
        CoolPropDbl dvdrhoL = -1 / POW2(rhoL);
        CoolPropDbl dvdrhoV = -1 / POW2(rhoV);
        CoolPropDbl dvL_dp = dvdrhoL * pure_saturation.first_saturation_deriv(iDmolar, iP, 0, _p, cached_saturation_iL);
        CoolPropDbl dvV_dp = dvdrhoV * pure_saturation.first_saturation_deriv(iDmolar, iP, 1, _p, cached_saturation_iV);
        CoolPropDbl dhL_dp = pure_saturation.first_saturation_deriv(iHmolar, iP, 0, _p, cached_saturation_iL);
        CoolPropDbl dhV_dp = pure_saturation.first_saturation_deriv(iHmolar, iP, 1, _p, cached_saturation_iV);
        CoolPropDbl dxdp_h = (Q() * dhV_dp + (1 - Q()) * dhL_dp) / (hL - hV);
        CoolPropDbl dvdp_h = dvL_dp + dxdp_h * (1 / rhoV - 1 / rhoL) + Q() * (dvV_dp - dvL_dp);
        return -POW2(rhomolar()) * dvdp_h;
    } else if (Of == iDmass && Wrt == iP && Constant == iHmass) {
        return first_two_phase_deriv(iDmolar, iP, iHmolar) * molar_mass();
    } else {
        throw ValueError("These inputs are not supported to calc_first_two_phase_deriv");
    }
}

CoolPropDbl CoolProp::TabularBackend::calc_first_two_phase_deriv_splined(parameters Of, parameters Wrt, parameters Constant, CoolPropDbl x_end) {
    // Reads the pure-fluid saturation table, like calc_first_two_phase_deriv
    if (is_mixture) {
        throw ValueError("calc_first_two_phase_deriv_splined is not available for mixtures in the tabular backends");
    }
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

    if (_Q > x_end) {
        throw ValueError(format("Q [%g] is greater than x_end [%Lg]", _Q, x_end).c_str());
    }
    if (_phase != iphase_twophase) {
        throw ValueError(format("state is not two-phase"));
    }

    // TODO: replace AS with a cloned instance of TTSE or BICUBIC, add "clone()" as mandatory function in base class
    //shared_ptr<TabularBackend>
    //	Liq(this->clone())),
    //	End(this->clone()));
    //
    //Liq->specify_phase(iphase_liquid);
    //Liq->_Q = -1;
    //Liq->update_DmolarT_direct(SatL->rhomolar(), SatL->T());
    //End->update(QT_INPUTS, x_end, SatL->T());

    // Start with quantities needed for all calculations
    check_saturation_state_defined(dataset, _Q);
    PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
    CoolPropDbl hL = pure_saturation.evaluate(iHmolar, _p, 0, cached_saturation_iL, cached_saturation_iV);
    CoolPropDbl hV = pure_saturation.evaluate(iHmolar, _p, 1, cached_saturation_iL, cached_saturation_iV);
    CoolPropDbl hE = pure_saturation.evaluate(iHmolar, _p, x_end, cached_saturation_iL, cached_saturation_iV);

    CoolPropDbl dL = pure_saturation.evaluate(iDmolar, _p, 0, cached_saturation_iL, cached_saturation_iV);
    CoolPropDbl dV = pure_saturation.evaluate(iDmolar, _p, 1, cached_saturation_iL, cached_saturation_iV);
    CoolPropDbl dE = pure_saturation.evaluate(iDmolar, _p, x_end, cached_saturation_iL, cached_saturation_iV);

    CoolPropDbl Delta = Q() * (hV - hL);
    CoolPropDbl Delta_end = hE - hL;

    CoolPropDbl TL = pure_saturation.evaluate(iT, _p, 0, cached_saturation_iL, cached_saturation_iV);
    CoolPropDbl TE = pure_saturation.evaluate(iT, _p, x_end, cached_saturation_iL, cached_saturation_iV);

    // TODO: We cheat here and fake access to a derived class.
    // Liquid state
    AS->specify_phase(iphase_liquid);
    AS->update(DmolarT_INPUTS, dL, TL);
    CoolPropDbl drho_dh_liq__constp = AS->first_partial_deriv(iDmolar, iHmolar, iP);
    CoolPropDbl d2rhodhdp_liq = AS->second_partial_deriv(iDmolar, iHmolar, iP, iP, iHmolar);
    // End of spline
    AS->specify_phase(iphase_twophase);
    AS->update(DmolarT_INPUTS, dE, TE);
    CoolPropDbl drho_dh_end__constp = AS->first_partial_deriv(iDmolar, iHmolar, iP);
    CoolPropDbl d2rhodhdp_end = AS->second_partial_deriv(iDmolar, iHmolar, iP, iP, iHmolar);

    // Spline coordinates a, b, c, d
    CoolPropDbl Abracket = (2 * dL - 2 * dE + Delta_end * (drho_dh_liq__constp + drho_dh_end__constp));
    CoolPropDbl a = 1 / POW3(Delta_end) * Abracket;
    CoolPropDbl b = 3 / POW2(Delta_end) * (-dL + dE) - 1 / Delta_end * (drho_dh_end__constp + 2 * drho_dh_liq__constp);
    CoolPropDbl c = drho_dh_liq__constp;
    CoolPropDbl d = dL;

    // Either the spline value or drho/dh|p can be directly evaluated now
    _rho_spline = a * POW3(Delta) + b * POW2(Delta) + c * Delta + d;
    _drho_spline_dh__constp = 3 * a * POW2(Delta) + 2 * b * Delta + c;
    if (rho_spline) return _rho_spline;
    if (drho_dh__p) return _drho_spline_dh__constp;

    // It's drho/dp|h
    // ... calculate some more things

    // Derivatives *along* the saturation curve using the special internal method
    CoolPropDbl dhL_dp_sat = pure_saturation.first_saturation_deriv(iHmolar, iP, 0, _p, cached_saturation_iL);
    CoolPropDbl dhV_dp_sat = pure_saturation.first_saturation_deriv(iHmolar, iP, 1, _p, cached_saturation_iV);
    CoolPropDbl drhoL_dp_sat = pure_saturation.first_saturation_deriv(iDmolar, iP, 0, _p, cached_saturation_iL);
    CoolPropDbl drhoV_dp_sat = pure_saturation.first_saturation_deriv(iDmolar, iP, 1, _p, cached_saturation_iV);
    //CoolPropDbl rhoV = SatV->keyed_output(rho_key);
    //CoolPropDbl rhoL = SatL->keyed_output(rho_key);
    CoolPropDbl drho_dp_end = POW2(dE) * (x_end / POW2(dV) * drhoV_dp_sat + (1 - x_end) / POW2(dL) * drhoL_dp_sat);

    // Faking single-phase
    //CoolPropDbl drho_dp__consth_liq = Liq->first_partial_deriv(rho_key, p_key, h_key);
    //CoolPropDbl d2rhodhdp_liq = Liq->second_partial_deriv(rho_key, h_key, p_key, p_key, h_key); // ?

    // Derivatives at the end point
    // CoolPropDbl drho_dp__consth_end = End->calc_first_two_phase_deriv(rho_key, p_key, h_key);
    //CoolPropDbl d2rhodhdp_end = End->calc_second_two_phase_deriv(rho_key, h_key, p_key, p_key, h_key);

    // Reminder:
    // Delta = Q()*(hV-hL) = h-hL
    // Delta_end = x_end*(hV-hL);
    CoolPropDbl d_Delta_dp__consth = -dhL_dp_sat;
    CoolPropDbl d_Delta_end_dp__consth = x_end * (dhV_dp_sat - dhL_dp_sat);

    // First pressure derivative at constant h of the coefficients a,b,c,d
    // CoolPropDbl Abracket = (2*rho_liq - 2*rho_end + Delta_end * (drho_dh_liq__constp + drho_dh_end));
    CoolPropDbl d_Abracket_dp_consth = (2 * drhoL_dp_sat - 2 * drho_dp_end + Delta_end * (d2rhodhdp_liq + d2rhodhdp_end)
                                        + d_Delta_end_dp__consth * (drho_dh_liq__constp + drho_dh_end__constp));
    CoolPropDbl da_dp = 1 / POW3(Delta_end) * d_Abracket_dp_consth + Abracket * (-3 / POW4(Delta_end) * d_Delta_end_dp__consth);
    CoolPropDbl db_dp = -6 / POW3(Delta_end) * d_Delta_end_dp__consth * (dE - dL) + 3 / POW2(Delta_end) * (drho_dp_end - drhoL_dp_sat)
                        + (1 / POW2(Delta_end) * d_Delta_end_dp__consth) * (drho_dh_end__constp + 2 * drho_dh_liq__constp)
                        - (1 / Delta_end) * (d2rhodhdp_end + 2 * d2rhodhdp_liq);
    CoolPropDbl dc_dp = d2rhodhdp_liq;
    CoolPropDbl dd_dp = drhoL_dp_sat;

    _drho_spline_dp__consth =
      (3 * a * POW2(Delta) + 2 * b * Delta + c) * d_Delta_dp__consth + POW3(Delta) * da_dp + POW2(Delta) * db_dp + Delta * dc_dp + dd_dp;
    if (drho_dp__h) return _drho_spline_dp__consth;

    throw ValueError("Something went wrong in TabularBackend::calc_first_two_phase_deriv_splined");
    return _HUGE;
}

namespace {
/// Categorize an output key for routing to the appropriate eval kernel inside
/// TabularBackend::fast_evaluate. Values >0 mean the output is supported.
enum FastEvalOutputKind : unsigned char
{
    fe_unsupported = 0,
    fe_single_phase = 1,  // iT, iP, iDmolar, iHmolar, iSmolar, iUmolar
    fe_transport = 2,     // iviscosity, iconductivity
};

FastEvalOutputKind classify_fast_eval_output(CoolProp::parameters key) {
    using namespace CoolProp;
    switch (key) {
        case iT:
        case iP:
        case iDmolar:
        case iHmolar:
        case iSmolar:
        case iUmolar:
            return fe_single_phase;
        case iviscosity:
        case iconductivity:
            return fe_transport;
        default:
            return fe_unsupported;
    }
}
}  // namespace

void CoolProp::TabularBackend::fast_evaluate(CoolProp::input_pairs input_pair, const double* val1, const double* val2, std::size_t N_inputs,
                                             const CoolProp::parameters* outputs, std::size_t N_outputs, double* out_buffer,
                                             std::size_t out_buffer_size, int* status_flags, std::size_t status_flags_size,
                                             CoolProp::phases imposed_phase) {
    // Pre-loop validation. These conditions are programmer errors (mismatched
    // buffers, unsupported keys), not data errors — throw so misuse fails loud.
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
    // Null-pointer check BEFORE the N_outputs==0 early-write path: that path
    // dereferences status_flags, so the check has to dominate it.
    if (val1 == nullptr || val2 == nullptr || outputs == nullptr || out_buffer == nullptr || status_flags == nullptr) {
        throw ValueError("fast_evaluate: null pointer argument");
    }
    if (N_outputs == 0) {
        for (std::size_t k = 0; k < N_inputs; ++k)
            status_flags[k] = CoolProp::fast_evaluate_ok;
        return;
    }

    const bool is_ph = (input_pair == HmolarP_INPUTS);
    const bool is_pT = (input_pair == PT_INPUTS);
    if (!is_ph && !is_pT) {
        throw ValueError(
          format("fast_evaluate: input_pair %s not supported (use HmolarP_INPUTS or PT_INPUTS)", get_input_pair_short_desc(input_pair).c_str()));
    }

    // Validate output keys up-front (caller passes typically a few; fits on stack)
    constexpr std::size_t MAX_FE_OUTPUTS = 64;
    if (N_outputs > MAX_FE_OUTPUTS) {
        throw ValueError(format("fast_evaluate: N_outputs=%zu exceeds compile-time limit %zu", N_outputs, MAX_FE_OUTPUTS));
    }
    FastEvalOutputKind output_kinds[MAX_FE_OUTPUTS];
    for (std::size_t o = 0; o < N_outputs; ++o) {
        output_kinds[o] = classify_fast_eval_output(outputs[o]);
        if (output_kinds[o] == fe_unsupported) {
            throw ValueError(format("fast_evaluate: output[%zu]=%s not supported", o, get_parameter_information(outputs[o], "short").c_str()));
        }
    }

    // Build tables if not already built; this is the only "lazy alloc" we tolerate
    // here, and it happens at most once per AS lifetime — outside the hot loop.
    check_tables();

    // The two tables are concrete derived types of SinglePhaseGriddedTableData;
    // bind through a pointer to the common base for the conditional.
    SinglePhaseGriddedTableData* table_ptr = is_ph ? static_cast<SinglePhaseGriddedTableData*>(&dataset->single_phase_logph)
                                                   : static_cast<SinglePhaseGriddedTableData*>(&dataset->single_phase_logpT);
    SinglePhaseGriddedTableData& table = *table_ptr;
    const std::vector<std::vector<CellCoeffs>>& coeffs = is_ph ? dataset->coeffs_ph : dataset->coeffs_pT;

    // Apply imposed phase for the duration of the call; restore at end. (The
    // existing per-output kernels do not consult imposed_phase_index — they
    // operate on the (i,j) we already located — but downstream callers and
    // diagnostic paths do, so keeping it in sync avoids surprises.)
    const phases saved_imposed_phase = imposed_phase_index;
    if (imposed_phase != iphase_not_imposed) {
        imposed_phase_index = imposed_phase;
    }

    const double NaN = std::numeric_limits<double>::quiet_NaN();

    auto fill_nan_row = [&](std::size_t k) {
        for (std::size_t o = 0; o < N_outputs; ++o) {
            out_buffer[k * N_outputs + o] = NaN;
        }
    };

    for (std::size_t k = 0; k < N_inputs; ++k) {
        // x is the table's primary axis (logh for ph table, logT-equivalent for pT)
        // and y is the secondary (logp). The table internally translates from
        // (h,p) or (T,p) → (x,y); we just pass the raw inputs.
        const double v1 = val1[k];
        const double v2 = val2[k];
        const double x = is_ph ? v1 : v2;  // logph: x=h ; logpT: x=T
        const double y = is_ph ? v2 : v1;  // y is always p

        if (!table.native_inputs_are_in_range(x, y)) {
            status_flags[k] = fast_evaluate_out_of_range;
            fill_nan_row(k);
            continue;
        }

        std::size_t i = 0, j = 0;
        try {
            find_native_nearest_good_indices(table, coeffs, x, y, i, j);
        } catch (const std::exception&) {
            // Cell exists but has no valid neighbour (e.g., deep inside the table's
            // two-phase notch with no alternate). Report and skip.
            status_flags[k] = fast_evaluate_out_of_range;
            fill_nan_row(k);
            continue;
        }

        // The per-output kernels in BicubicBackend / TTSEBackend read from
        // _hmolar/_p (ph) or _T/_p (pT) to recompute the normalised cell coords.
        // We must set those before each call; we restore at the end of the
        // function so the AS's cached state is not silently polluted.
        if (is_ph) {
            _hmolar = v1;
            _p = v2;
        } else {
            _T = v2;
            _p = v1;
        }

        bool eval_failed = false;
        for (std::size_t o = 0; o < N_outputs; ++o) {
            const parameters out_key = outputs[o];
            const FastEvalOutputKind kind = output_kinds[o];
            try {
                double val;
                if (kind == fe_transport) {
                    val = is_ph ? evaluate_single_phase_phmolar_transport(out_key, i, j) : evaluate_single_phase_pT_transport(out_key, i, j);
                } else {
                    // For the (h,p) table requesting iHmolar, or (T,p) table requesting
                    // iT/iP, the answer is just the input — short-circuit to skip
                    // pointless polynomial evaluation. iP is always one of the inputs.
                    if (out_key == iP) {
                        val = is_ph ? v2 : v1;
                    } else if (is_ph && out_key == iHmolar) {
                        val = v1;
                    } else if (is_pT && out_key == iT) {
                        val = v2;
                    } else {
                        val = is_ph ? evaluate_single_phase_phmolar(out_key, i, j) : evaluate_single_phase_pT(out_key, i, j);
                    }
                }
                out_buffer[k * N_outputs + o] = val;
            } catch (const std::exception&) {
                eval_failed = true;
                out_buffer[k * N_outputs + o] = NaN;
            }
        }
        // API contract: when status_flags[k] is non-zero, the entire row is NaN.
        // The per-output catch above only NaNs the specific failing output;
        // finish the job here so callers don't see partial rows.
        if (eval_failed) {
            fill_nan_row(k);
            status_flags[k] = fast_evaluate_internal_error;
        } else {
            status_flags[k] = fast_evaluate_ok;
        }
    }

    // Restore phase override and clear the AS cache so no per-point residue
    // leaks into subsequent keyed_output() / T() / p() calls on this instance.
    imposed_phase_index = saved_imposed_phase;
    clear();
}

void CoolProp::TabularBackend::update(CoolProp::input_pairs input_pair, double val1, double val2) {

    if (get_debug_level() > 0) {
        std::cout << format("update(%s,%g,%g)\n", get_input_pair_short_desc(input_pair).c_str(), val1, val2);
    }

    // Clear cached variables
    clear();

    // Convert to mass-based units if necessary
    CoolPropDbl ld_value1 = val1, ld_value2 = val2;
    mass_to_molar_inputs(input_pair, ld_value1, ld_value2);
    val1 = ld_value1;
    val2 = ld_value2;

    // Check the tables, build if necessary
    check_tables();

    // Flush the cached indices (set to large number) and deselect the table, and set
    // quality to a value that is impossible.
    // The indices belong to the selected table, so deselect it with them: a branch below
    // that throws before it has located a cell (e.g. the mixture phase test for inputs
    // outside the phase envelope) must leave the state as a fresh one, not with the
    // previous update's table and the flushed indices, which the accessors would then
    // use to index the table out of bounds.  Each branch selects its table only once
    // the cell has been found.
    invalidate_state();
    // Several branches assign _Q from the inputs before a step that can still throw
    // (e.g. PQ/QT outside the saturation table); the saturation accessors key on _Q,
    // so put it back to the impossible value whenever update() exits by an exception.
    struct InvalidateQOnThrow
    {
        double& Q;
        const int uncaught = std::uncaught_exceptions();
        explicit InvalidateQOnThrow(double& q) : Q(q) {}
        InvalidateQOnThrow(const InvalidateQOnThrow&) = delete;
        InvalidateQOnThrow& operator=(const InvalidateQOnThrow&) = delete;
        InvalidateQOnThrow(InvalidateQOnThrow&&) = delete;
        InvalidateQOnThrow& operator=(InvalidateQOnThrow&&) = delete;
        ~InvalidateQOnThrow() {
            if (std::uncaught_exceptions() > uncaught) {
                Q = -1000;
            }
        }
    } invalidate_Q_on_throw{_Q};

    PureFluidSaturationTableData& pure_saturation = dataset->pure_saturation;
    PhaseEnvelopeData& phase_envelope = dataset->phase_envelope;
    SinglePhaseGriddedTableData& single_phase_logph = dataset->single_phase_logph;
    SinglePhaseGriddedTableData& single_phase_logpT = dataset->single_phase_logpT;

    switch (input_pair) {
        case HmolarP_INPUTS: {
            _hmolar = val1;
            _p = val2;
            if (!single_phase_logph.native_inputs_are_in_range(_hmolar, _p)) {
                // Use the AbstractState instance
                using_single_phase_table = false;
                if (get_debug_level() > 5) {
                    std::cout << "inputs are not in range";
                }
                throw ValueError(format("inputs are not in range, hmolar=%Lg, p=%Lg", static_cast<CoolPropDbl>(_hmolar), _p));
            } else {
                using_single_phase_table = true;  // Use the table !
                std::size_t iL = std::numeric_limits<std::size_t>::max(), iV = std::numeric_limits<std::size_t>::max(), iclosest = 0;
                CoolPropDbl hL = 0, hV = 0;
                SimpleState closest_state;
                bool is_two_phase = false;
                // If phase is imposed, use it, but only if it's single phase:
                //   - Imposed two phase still needs to determine saturation limits by calling pure_saturation.is_inside().
                //   - There's no speed increase to be gained by imposing two phase.
                if ((imposed_phase_index == iphase_not_imposed) || (imposed_phase_index == iphase_twophase)) {
                    if (is_mixture) {
                        is_two_phase = PhaseEnvelopeRoutines::is_inside(phase_envelope, iP, _p, iHmolar, _hmolar, iclosest, closest_state);
                    } else {
                        is_two_phase = pure_saturation.is_inside(iP, _p, iHmolar, _hmolar, iL, iV, hL, hV);
                    }
                }
                // Phase determined or imposed, now interpolate results
                if (is_two_phase) {
                    using_single_phase_table = false;
                    _Q = (static_cast<double>(_hmolar) - hL) / (hV - hL);
                    if (!is_in_closed_range(0.0, 1.0, static_cast<double>(_Q))) {
                        throw ValueError(
                          format("vapor quality is not in (0,1) for hmolar: %g p: %g, hL: %g hV: %g ", static_cast<double>(_hmolar), _p, hL, hV));
                    } else {
                        cached_saturation_iL = iL;
                        cached_saturation_iV = iV;
                        _phase = iphase_twophase;
                    }
                } else {
                    // Find and cache the indices i, j
                    find_native_nearest_good_indices(single_phase_logph, dataset->coeffs_ph, _hmolar, _p, cached_single_phase_i,
                                                     cached_single_phase_j);
                    selected_table = SELECTED_PH_TABLE;
                    // Recalculate the phase
                    recalculate_singlephase_phase();
                }
            }
            break;
        }
        case PT_INPUTS: {
            _p = val1;
            _T = val2;
            if (!single_phase_logpT.native_inputs_are_in_range(_T, _p)) {
                // Use the AbstractState instance
                using_single_phase_table = false;
                if (get_debug_level() > 5) {
                    std::cout << "inputs are not in range";
                }
                throw ValueError(format("inputs are not in range, p=%g Pa, T=%g K", _p, _T));
            } else {
                using_single_phase_table = true;  // Use the table !
                std::size_t iL = 0, iV = 0, iclosest = 0;
                CoolPropDbl TL = 0, TV = 0;
                SimpleState closest_state;
                bool is_two_phase = false;
                // Phase is imposed, use it
                if (imposed_phase_index != iphase_not_imposed) {
                    is_two_phase = (imposed_phase_index == iphase_twophase);
                } else {
                    if (is_mixture) {
                        is_two_phase = PhaseEnvelopeRoutines::is_inside(phase_envelope, iP, _p, iT, _T, iclosest, closest_state);
                    } else {
                        is_two_phase = pure_saturation.is_inside(iP, _p, iT, _T, iL, iV, TL, TV);
                    }
                }
                if (is_two_phase) {
                    using_single_phase_table = false;
                    throw ValueError(format("P,T with TTSE cannot be two-phase for now"));
                } else {
                    // Find and cache the indices i, j
                    find_native_nearest_good_indices(single_phase_logpT, dataset->coeffs_pT, _T, _p, cached_single_phase_i, cached_single_phase_j);

                    if (_p < this->AS->p_critical()) {
                        // Below the critical pressure the saturation handling that follows treats (i, j) as the
                        // lower-left node of a cell: it reads the nodes i + 1 and j + 1 and indexes the
                        // (Nx-1) x (Ny-1) coefficient array coeffs_pT. TTSE's lookup returns the nearest node,
                        // which can be the last one in either direction, so clamp to the last cell.
                        cached_single_phase_i = std::min(cached_single_phase_i, single_phase_logpT.Nx - 2);
                        cached_single_phase_j = std::min(cached_single_phase_j, single_phase_logpT.Ny - 2);
                    }

                    if (imposed_phase_index != iphase_not_imposed) {
                        double rhoc = rhomolar_critical();
                        // Lambda: validate the bumped cell. If the imposed-phase walk lands on a
                        // table cell with no bicubic coefficients (i.e., inside the two-phase
                        // notch of the table), evaluate_single_phase_pT will dereference an
                        // empty alpha[] vector and segfault. Resolve to a good neighbour or
                        // throw cleanly. Same fix idiom as the non-imposed branch below.
                        auto ensure_bumped_cell_valid = [&](const char* context) {
                            const auto& cell = dataset->coeffs_pT[cached_single_phase_i][cached_single_phase_j];
                            if (!cell.valid()) {
                                if (auto alt = cell.get_alternate()) {
                                    auto [ai, aj] = *alt;
                                    cached_single_phase_i = ai;
                                    cached_single_phase_j = aj;
                                } else {
                                    throw ValueError(
                                      format("Imposed phase %s: bumped cell (%zu, %zu) has no bicubic coefficients and no good neighbour "
                                             "(p=%g Pa, T=%g K)",
                                             context, cached_single_phase_i, cached_single_phase_j, _p, static_cast<double>(_T)));
                                }
                            }
                        };
                        if (imposed_phase_index == iphase_liquid && cached_single_phase_i > 0) {
                            // We want a liquid solution, but we got a vapor solution
                            if (_p < this->AS->p_critical()) {
                                while (cached_single_phase_i > 0
                                       && single_phase_logpT.rhomolar[cached_single_phase_i + 1][cached_single_phase_j] < rhoc) {
                                    // Bump to lower temperature
                                    cached_single_phase_i--;
                                }
                                ensure_bumped_cell_valid("liquid");
                                double rho = evaluate_single_phase_pT(iDmolar, cached_single_phase_i, cached_single_phase_j);
                                if (rho < rhoc) {
                                    // Didn't work
                                    throw ValueError("Bump unsuccessful");
                                } else {
                                    _rhomolar = rho;
                                }
                            }
                        } else if ((imposed_phase_index == iphase_gas || imposed_phase_index == iphase_supercritical_gas)
                                   && cached_single_phase_i > 0) {

                            // We want a gas solution, but we got a liquid solution
                            if (_p < this->AS->p_critical()) {
                                while (cached_single_phase_i > 0 && cached_single_phase_i < single_phase_logpT.Nx - 2
                                       && single_phase_logpT.rhomolar[cached_single_phase_i][cached_single_phase_j + 1] > rhoc) {
                                    // Bump to lower temperature
                                    cached_single_phase_i++;
                                }
                                ensure_bumped_cell_valid("gas");
                                double rho = evaluate_single_phase_pT(iDmolar, cached_single_phase_i, cached_single_phase_j);
                                if (rho > rhoc) {
                                    // Didn't work
                                    throw ValueError("Bump unsuccessful");
                                } else {
                                    _rhomolar = rho;
                                }
                            }
                        }
                    } else {

                        // If p < pc, you might be getting a liquid solution when you want a vapor solution or vice versa
                        // if you are very close to the saturation curve, so we figure out what the saturation temperature
                        // is for the given pressure
                        if (_p < this->AS->p_critical()) {
                            double Ts = pure_saturation.evaluate(iT, _p, _Q, iL, iV);
                            double TL = single_phase_logpT.T[cached_single_phase_i][cached_single_phase_j];
                            double TR = single_phase_logpT.T[cached_single_phase_i + 1][cached_single_phase_j];
                            if (TL < Ts && Ts < TR) {
                                if (_T < Ts) {
                                    if (cached_single_phase_i == 0) {
                                        throw ValueError(format("P, T are near saturation, but cannot move the cell to the left"));
                                    }
                                    // It's liquid, move the cell to the left
                                    cached_single_phase_i--;
                                } else {
                                    // i + 1 must still be a cell (coeffs_pT has Nx - 1 rows)
                                    if (cached_single_phase_i + 1 > single_phase_logpT.Nx - 2) {
                                        throw ValueError(format("P,T are near saturation, but cannot move the cell to the right"));
                                    }
                                    // It's vapor, move to the right
                                    cached_single_phase_i++;
                                }
                                // The bumped cell may land in the table's two-phase region where
                                // CellCoeffs has no bicubic alpha[] populated. Subsequent
                                // evaluate_single_phase dereferences alpha[] without checking
                                // validity → segfault (#1950: N2 BICUBIC at PT=2e5,78 K).
                                // Resolve the same way find_native_nearest_good_indices does:
                                // try the cell's alternate; otherwise throw cleanly.
                                const auto& bumped_cell = dataset->coeffs_pT[cached_single_phase_i][cached_single_phase_j];
                                if (!bumped_cell.valid()) {
                                    if (auto alt = bumped_cell.get_alternate()) {
                                        auto [ai, aj] = *alt;
                                        cached_single_phase_i = ai;
                                        cached_single_phase_j = aj;
                                    } else {
                                        throw ValueError(
                                          format("P,T near saturation: bumped cell (%zu, %zu) has no bicubic coefficients and no good neighbour "
                                                 "(p=%g Pa, T=%g K, Tsat=%g K)",
                                                 cached_single_phase_i, cached_single_phase_j, _p, static_cast<double>(_T), Ts));
                                    }
                                }
                            }
                        }
                    }
                    selected_table = SELECTED_PT_TABLE;
                    // Recalculate the phase
                    recalculate_singlephase_phase();
                }
            }
            break;
        }
        case PUmolar_INPUTS:
        case PSmolar_INPUTS:
        case DmolarP_INPUTS: {
            CoolPropDbl otherval = NAN;
            parameters otherkey;
            switch (input_pair) {
                case PUmolar_INPUTS:
                    _p = val1;
                    _umolar = val2;
                    otherval = val2;
                    otherkey = iUmolar;
                    break;
                case PSmolar_INPUTS:
                    _p = val1;
                    _smolar = val2;
                    otherval = val2;
                    otherkey = iSmolar;
                    break;
                case DmolarP_INPUTS:
                    _rhomolar = val1;
                    _p = val2;
                    otherval = val1;
                    otherkey = iDmolar;
                    break;
                default:
                    throw ValueError("Bad (impossible) pair");
            }

            using_single_phase_table = true;  // Use the table (or first guess is that it is single-phase)!
            std::size_t iL = std::numeric_limits<std::size_t>::max(), iV = std::numeric_limits<std::size_t>::max();
            CoolPropDbl zL = 0, zV = 0;
            std::size_t iclosest = 0;
            SimpleState closest_state;
            bool is_two_phase = false;
            // If phase is imposed, use it, but only if it's single phase:
            //   - Imposed two phase still needs to determine saturation limits by calling is_inside().
            //   - There's no speed increase to be gained by imposing two phase.
            if ((imposed_phase_index == iphase_not_imposed) || (imposed_phase_index == iphase_twophase)) {
                if (is_mixture) {
                    is_two_phase = PhaseEnvelopeRoutines::is_inside(phase_envelope, iP, _p, otherkey, otherval, iclosest, closest_state);
                    if (is_two_phase) {
                        std::vector<std::pair<std::size_t, std::size_t>> intersect =
                          PhaseEnvelopeRoutines::find_intersections(phase_envelope, iP, _p);
                        if (intersect.size() < 2) {
                            throw ValueError(format("p [%g Pa] is not within phase envelope", _p));
                        }
                        iV = intersect[0].first;
                        iL = intersect[1].first;
                        zL = PhaseEnvelopeRoutines::evaluate(phase_envelope, otherkey, iP, _p, iL);
                        zV = PhaseEnvelopeRoutines::evaluate(phase_envelope, otherkey, iP, _p, iV);
                    }
                } else {
                    is_two_phase = pure_saturation.is_inside(iP, _p, otherkey, otherval, iL, iV, zL, zV);
                }
            }
            // Phase determined or imposed, now interpolate results
            if (is_two_phase) {
                using_single_phase_table = false;
                if (otherkey == iDmolar) {
                    _Q = (1 / otherval - 1 / zL) / (1 / zV - 1 / zL);
                } else {
                    _Q = (otherval - zL) / (zV - zL);
                }
                if (!is_in_closed_range(0.0, 1.0, static_cast<double>(_Q))) {

                    throw ValueError(format("vapor quality is not in (0,1) for %s: %g p: %g", get_parameter_information(otherkey, "short").c_str(),
                                            otherval, static_cast<double>(_p)));
                } else {
                    // For a mixture these are phase-envelope point numbers, as after P,Q;
                    // left unset, every output of the state read just before the envelope
                    // arrays (COO-250)
                    cached_saturation_iL = iL;
                    cached_saturation_iV = iV;
                }
                _phase = iphase_twophase;
            } else {
                // Find and cache the indices i, j
                find_nearest_neighbor(single_phase_logph, dataset->coeffs_ph, iP, _p, otherkey, otherval, cached_single_phase_i,
                                      cached_single_phase_j);
                // Now find hmolar given P, X for X in Smolar, Umolar, Dmolar
                invert_single_phase_x(single_phase_logph, dataset->coeffs_ph, otherkey, otherval, _p, cached_single_phase_i, cached_single_phase_j);
                selected_table = SELECTED_PH_TABLE;
                // Recalculate the phase
                recalculate_singlephase_phase();
            }
            break;
        }
        case SmolarT_INPUTS:
        case DmolarT_INPUTS: {
            CoolPropDbl otherval = NAN;
            parameters otherkey;
            switch (input_pair) {
                case SmolarT_INPUTS:
                    _smolar = val1;
                    _T = val2;
                    otherval = val1;
                    otherkey = iSmolar;
                    break;
                case DmolarT_INPUTS:
                    _rhomolar = val1;
                    _T = val2;
                    otherval = val1;
                    otherkey = iDmolar;
                    break;
                default:
                    throw ValueError("Bad (impossible) pair");
            }

            using_single_phase_table = true;  // Use the table (or first guess is that it is single-phase)!
            std::size_t iL = std::numeric_limits<std::size_t>::max(), iV = std::numeric_limits<std::size_t>::max();
            CoolPropDbl zL = 0, zV = 0;
            std::size_t iclosest = 0;
            SimpleState closest_state;
            bool is_two_phase = false;
            // If phase is imposed, use it, but only if it's single phase:
            //   - Imposed two phase still needs to determine saturation limits by calling is_inside().
            //   - There's no speed increase to be gained by imposing two phase.
            if ((imposed_phase_index == iphase_not_imposed) || (imposed_phase_index == iphase_twophase)) {
                if (is_mixture) {
                    is_two_phase = PhaseEnvelopeRoutines::is_inside(phase_envelope, iT, _T, otherkey, otherval, iclosest, closest_state);
                    if (is_two_phase) {
                        std::vector<std::pair<std::size_t, std::size_t>> intersect =
                          PhaseEnvelopeRoutines::find_intersections(phase_envelope, iT, _T);
                        if (intersect.size() < 2) {
                            throw ValueError(format("T [%g K] is not within phase envelope", _T));
                        }
                        iV = intersect[0].first;
                        iL = intersect[1].first;
                        zL = PhaseEnvelopeRoutines::evaluate(phase_envelope, otherkey, iT, _T, iL);
                        zV = PhaseEnvelopeRoutines::evaluate(phase_envelope, otherkey, iT, _T, iV);
                    }
                } else {
                    is_two_phase = pure_saturation.is_inside(iT, _T, otherkey, otherval, iL, iV, zL, zV);
                }
            }
            if (is_two_phase) {
                using_single_phase_table = false;
                if (otherkey == iDmolar) {
                    _Q = (1 / otherval - 1 / zL) / (1 / zV - 1 / zL);
                } else {
                    _Q = (otherval - zL) / (zV - zL);
                }
                if (!is_in_closed_range(0.0, 1.0, static_cast<double>(_Q))) {
                    throw ValueError(format("vapor quality is not in (0,1) for %s: %g T: %g", get_parameter_information(otherkey, "short").c_str(),
                                            otherval, static_cast<double>(_T)));
                }
                _phase = iphase_twophase;
                if (!is_mixture) {
                    cached_saturation_iL = iL;
                    cached_saturation_iV = iV;
                    _p = pure_saturation.evaluate(iP, _T, _Q, iL, iV);
                } else {
                    // Mixture
                    std::vector<std::pair<std::size_t, std::size_t>> intersect = PhaseEnvelopeRoutines::find_intersections(phase_envelope, iT, _T);
                    if (intersect.size() < 2) {
                        throw ValueError(format("T [%g K] is not within phase envelope", _T));
                    }
                    iV = intersect[0].first;
                    iL = intersect[1].first;
                    // Phase-envelope point numbers, as after P,Q; see the P-input branch
                    cached_saturation_iL = iL;
                    cached_saturation_iV = iV;
                    CoolPropDbl pL = PhaseEnvelopeRoutines::evaluate(phase_envelope, iP, iT, _T, iL);
                    CoolPropDbl pV = PhaseEnvelopeRoutines::evaluate(phase_envelope, iP, iT, _T, iV);
                    _p = _Q * pV + (1 - _Q) * pL;
                }
            } else {
                // Find and cache the indices i, j
                find_nearest_neighbor(single_phase_logpT, dataset->coeffs_pT, iT, _T, otherkey, otherval, cached_single_phase_i,
                                      cached_single_phase_j);
                // Now find the y variable (Dmolar or Smolar in this case)
                invert_single_phase_y(single_phase_logpT, dataset->coeffs_pT, otherkey, otherval, _T, cached_single_phase_i, cached_single_phase_j);
                selected_table = SELECTED_PT_TABLE;
                // Recalculate the phase
                recalculate_singlephase_phase();
            }
            break;
        }
        case PQ_INPUTS: {
            std::size_t iL = 0, iV = 0;
            _p = val1;
            _Q = val2;
            using_single_phase_table = false;
            if (!is_in_closed_range(0.0, 1.0, static_cast<double>(_Q))) {
                throw ValueError(format("vapor quality [%g] is not in (0,1)", static_cast<double>(val2)));
            } else {
                CoolPropDbl TL = _HUGE, TV = _HUGE;
                if (is_mixture) {
                    std::vector<std::pair<std::size_t, std::size_t>> intersect = PhaseEnvelopeRoutines::find_intersections(phase_envelope, iP, _p);
                    if (intersect.size() < 2) {
                        throw ValueError(format("p [%g Pa] is not within phase envelope", _p));
                    }
                    iV = intersect[0].first;
                    iL = intersect[1].first;
                    TL = PhaseEnvelopeRoutines::evaluate(phase_envelope, iT, iP, _p, iL);
                    TV = PhaseEnvelopeRoutines::evaluate(phase_envelope, iT, iP, _p, iV);
                } else {
                    bool it_is_inside = pure_saturation.is_inside(iP, _p, iQ, _Q, iL, iV, TL, TV);
                    if (!it_is_inside) {
                        throw ValueError("Not possible to determine whether pressure is inside or not");
                    }
                }
                _T = _Q * TV + (1 - _Q) * TL;
                cached_saturation_iL = iL;
                cached_saturation_iV = iV;
                _phase = iphase_twophase;
            }
            break;
        }
        case QT_INPUTS: {
            std::size_t iL = 0, iV = 0;
            _Q = val1;
            _T = val2;

            using_single_phase_table = false;
            if (!is_in_closed_range(0.0, 1.0, static_cast<double>(_Q))) {
                throw ValueError(format("vapor quality [%g] is not in (0,1)", static_cast<double>(val1)));
            } else {
                CoolPropDbl pL = _HUGE, pV = _HUGE;
                if (is_mixture) {
                    std::vector<std::pair<std::size_t, std::size_t>> intersect = PhaseEnvelopeRoutines::find_intersections(phase_envelope, iT, _T);
                    if (intersect.size() < 2) {
                        throw ValueError(format("T [%g K] is not within phase envelope", _T));
                    }
                    iV = intersect[0].first;
                    iL = intersect[1].first;
                    pL = PhaseEnvelopeRoutines::evaluate(phase_envelope, iP, iT, _T, iL);
                    pV = PhaseEnvelopeRoutines::evaluate(phase_envelope, iP, iT, _T, iV);
                } else {
                    if (!pure_saturation.is_inside(iT, _T, iQ, _Q, iL, iV, pL, pV)) {
                        throw ValueError(format("T [%g K] is not within the saturation table", _T));
                    }
                }
                _p = _Q * pV + (1 - _Q) * pL;
                cached_saturation_iL = iL;
                cached_saturation_iV = iV;
                _phase = iphase_twophase;
            }
            break;
        }
        case HmolarSmolar_INPUTS :{

           std::size_t iL = 0, iV = 0;
             // A bit trickier than the HEOS case. Iterate on P
            // in order to find s

            _hmolar  = val1;
            _smolar  = val2;
            class Residual : public FuncWrapper1D
            {
            public:
                CoolProp::TabularBackend& HEOS;
                CoolPropDbl hmolar, smolar;
                PureFluidSaturationTableData& pure_saturation = HEOS.dataset->pure_saturation;
                PhaseEnvelopeData& phase_envelope = HEOS.dataset->phase_envelope;
                SinglePhaseGriddedTableData& single_phase_logph = HEOS.dataset->single_phase_logph;
                SinglePhaseGriddedTableData& single_phase_logpT = HEOS.dataset->single_phase_logpT;
                
                Residual(CoolProp::TabularBackend& HEOS,CoolPropDbl hmolar_spec, CoolPropDbl smolar_spec)
                : HEOS(HEOS), hmolar(hmolar_spec), smolar(smolar_spec){};
                double call(double P) {
                                        CoolPropDbl  smolar_calc;
                                        HEOS._p = P;
                                        HEOS._hmolar = hmolar;    
                                        HEOS._smolar = smolar;
                                        
                                        HEOS.using_single_phase_table = true;  // Use the table !
                                        std::size_t iL = std::numeric_limits<std::size_t>::max(), iV = std::numeric_limits<std::size_t>::max(), iclosest = 0;
                                        CoolPropDbl hL = 0, hV = 0;
                                        SimpleState closest_state;
                                        bool is_two_phase = false;
                                        // If phase is imposed, use it, but only if it's single phase:
                                        //   - Imposed two phase still needs to determine saturation limits by calling pure_saturation.is_inside().
                                        //   - There's no speed increase to be gained by imposing two phase.
                                        if ((HEOS.imposed_phase_index == iphase_not_imposed) || (HEOS.imposed_phase_index == iphase_twophase)) {
                                            if (HEOS.is_mixture) {
                                                is_two_phase = PhaseEnvelopeRoutines::is_inside(phase_envelope, iP, HEOS._p, iHmolar, HEOS._hmolar, iclosest, closest_state);
                                            } else {
                                                is_two_phase = pure_saturation.is_inside(iP, HEOS._p, iHmolar, HEOS._hmolar, iL, iV, hL, hV);
                                            }
                                        }
                                        // Phase determined or imposed, now interpolate results
                                        if (is_two_phase) {
                                            HEOS.using_single_phase_table = false;
                                            HEOS._Q = (static_cast<double>(HEOS._hmolar) - hL) / (hV - hL);
                                            if (!is_in_closed_range(0.0, 1.0, static_cast<double>(HEOS._Q))) {
                                                throw ValueError(
                                                format("vapor quality is not in (0,1) for hmolar: %g p: %g, hL: %g hV: %g ", static_cast<double>(HEOS._hmolar), HEOS._p, hL, hV));
                                            } else {
                                                HEOS.cached_saturation_iL = iL;
                                                HEOS.cached_saturation_iV = iV;
                                                HEOS._phase = iphase_twophase;
                                            }
                                            if (HEOS.is_mixture) {
                                            HEOS.phase_envelope_sat(phase_envelope, iSmolar, iP, HEOS._p); }
                                            else {
                                            smolar_calc=pure_saturation.evaluate(iSmolar, HEOS._p, HEOS._Q, HEOS.cached_saturation_iL, HEOS.cached_saturation_iV);
                                            }
                                        } else {
                                            HEOS.selected_table = SELECTED_PH_TABLE;
                                            // Find and cache the indices i, j
                                            HEOS.find_native_nearest_good_indices(single_phase_logph, HEOS.dataset->coeffs_ph, HEOS._hmolar, HEOS._p, HEOS.cached_single_phase_i,
                                                                            HEOS.cached_single_phase_j);
                                            // Recalculate the phase
                                            HEOS.recalculate_singlephase_phase();
                                            smolar_calc=HEOS.evaluate_single_phase_phmolar(iSmolar, HEOS.cached_single_phase_i, HEOS.cached_single_phase_j);
                                        }
                    double r = smolar_calc - smolar;
                    return r;
                }
            }  resid(*this,_hmolar, _smolar);
            std::string errstr;
            // Find minimum pressure
            bool good_Pmin = false;
            double Pmin = this->AS->p_triple();
            double rmin;
            do {
                try {
                    rmin = resid.call(Pmin);
                    good_Pmin = true;
                } catch (...) {
                    Pmin = Pmin*1.5;
                }
                if (Pmin > this->AS->pmax()) {
                    throw ValueError("Cannot find good Pmin");
                }
            } while (!good_Pmin);

            // Find maximum temperature
            bool good_Pmax = false;
            double Pmax = this->AS->pmax() ;  // Just a little above, so if we use Tmax as input, it should still work
            double rmax;
            do {
                try {
                    rmax = resid.call(Pmax);
                    good_Pmax = true;
                } catch (...) {
                    Pmax = Pmax*0.99;
                }
                if (Pmax < Pmin) {
                    throw ValueError("Cannot find good Pmax");
                }
            } while (!good_Pmax);
            if (rmin * rmax > 0 && std::abs(rmax) < std::abs(rmin)) {
                throw CoolProp::ValueError(format("HS inputs correspond to temperature above maximum pressure of EOS [%g Pa]", this->AS->pmax()));
            }
            Brent(resid, Pmin, Pmax, DBL_EPSILON, 1e-10, 100);
            break;
        }
        default:
            throw ValueError("Sorry, but this set of inputs is not supported for Tabular backend");
    }
}




void CoolProp::TabularDataSet::write_tables(const std::string& path_to_tables) {
    make_dirs(path_to_tables);
    write_table(single_phase_logph, path_to_tables, "single_phase_logph");
    write_table(single_phase_logpT, path_to_tables, "single_phase_logpT");
    write_table(pure_saturation, path_to_tables, "pure_saturation");
    write_table(phase_envelope, path_to_tables, "phase_envelope");
}

void CoolProp::TabularDataSet::load_tables(const std::string& path_to_tables, shared_ptr<CoolProp::AbstractState>& AS) {
    single_phase_logph.AS = AS;
    single_phase_logpT.AS = AS;
    pure_saturation.AS = AS;
    single_phase_logph.set_limits();
    single_phase_logpT.set_limits();
    load_table(single_phase_logph, path_to_tables, "single_phase_logph.bin.z");
    load_table(single_phase_logpT, path_to_tables, "single_phase_logpT.bin.z");
    load_table(pure_saturation, path_to_tables, "pure_saturation.bin.z");
    load_table(phase_envelope, path_to_tables, "phase_envelope.bin.z");
    tables_loaded = true;
    if (get_debug_level() > 0) {
        std::cout << "Tables loaded" << '\n';
    }
};

std::atomic<int> CoolProp::TabularDataSet::build_count{0};

void CoolProp::TabularDataSet::build_tables(shared_ptr<CoolProp::AbstractState>& AS) {
    build_count.fetch_add(1, std::memory_order_relaxed);
    // Pure or pseudo-pure fluid
    if (AS->get_mole_fractions().size() == 1) {
        pure_saturation.build(AS);
    } else {
        // Call function to actually construct the phase envelope
        AS->build_phase_envelope("");
        // Copy constructed phase envelope into this class
        PhaseEnvelopeData PED = AS->get_phase_envelope_data();
        // Convert into packable form
        phase_envelope.copy_from_nonpackable(PED);
        // Resize so that it will load properly
        pure_saturation.resize(pure_saturation.N);
    }
    single_phase_logph.build(AS);
    single_phase_logpT.build(AS);
    // tables_loaded is published by TabularBackend::check_tables() once the
    // tables are also packed and written, not here.
}

/// Return the set of tabular datasets and whether tables were already loaded
std::pair<CoolProp::TabularDataSet*, bool> CoolProp::TabularDataLibrary::get_set_of_tables(shared_ptr<AbstractState>& AS, const std::size_t Nx,
                                                                                           const std::size_t Ny) {
    const std::string path = path_to_tables(AS);
    // Key the in-memory cache by (path, resolution) so backend instances built
    // at different per-instance grid resolutions coexist in one process instead
    // of evicting each other.  The on-disk directory stays resolution-agnostic;
    // deserialize() rejects a mis-sized file and triggers a rebuild.
    const std::string key = path + "@" + std::to_string(Nx) + "x" + std::to_string(Ny);
    // Concurrent first loads would otherwise race on the std::map insert and on
    // the new entry's tables_loaded flag.  The lock also covers the disk load so
    // a second thread never observes a half-loaded entry; load_tables() only
    // touches this dataset and the caller's AbstractState, never the library.
    std::scoped_lock lock(data_mutex);
    // Try to find tabular set if it is already loaded
    auto it = data.find(key);
    if (it != data.end()) {
        // Defense-in-depth: the cached dataset's grid must match the resolution
        // embedded in its key (set_grid pins it at insert; deserialize rejects
        // mis-sized files; build uses the pinned sizes).  A mismatch means the
        // invariant was broken somewhere.  Do NOT evict-and-rebuild here: live
        // backend instances hold raw pointers into this map, so erasing would
        // be a use-after-free for them.  Fail loud instead.
        const TabularDataSet& cached = it->second;
        const bool grid_matches = (cached.single_phase_logph.Nx == Nx && cached.single_phase_logph.Ny == Ny && cached.single_phase_logpT.Nx == Nx
                                   && cached.single_phase_logpT.Ny == Ny);
        if (!grid_matches) {
            throw ValueError(format("Internal error: cached tabular dataset grid %zux%zu does not match its cache key %s",
                                    cached.single_phase_logph.Nx, cached.single_phase_logph.Ny, key.c_str()));
        }
        return {&(it->second), it->second.tables_loaded};
    }
    // Not in the map -- build a fresh entry at the requested resolution
    // TabularDataSet holds a mutex, so construct it in place
    TabularDataSet& dataset = data[key];
    dataset.set_grid(Nx, Ny);
    bool loaded = false;
    try {
        if (!dataset.tables_loaded) {
            dataset.load_tables(path, AS);
        }
        loaded = true;
    } catch (std::exception&) {
        loaded = false;
    }
    return {&(dataset), loaded};
}

void CoolProp::TabularDataSet::build_coeffs(SinglePhaseGriddedTableData& table, std::vector<std::vector<CellCoeffs>>& out) {
    // Every backend sharing this dataset calls this after check_tables(); the
    // lock makes the first caller fill coeffs and the rest wait, then skip.
    std::scoped_lock lock(build_mutex);
    if (!out.empty()) {
        return;
    }
    // Fill a local and move it into `out` only once complete: a throw part-way
    // (allocation) must leave `out` empty, or the check above would skip the retry
    std::vector<std::vector<CellCoeffs>> coeffs;
    const bool debug = get_debug_level() > 5 || false;
    const int param_count = 6;
    parameters param_list[param_count] = {iDmolar, iT, iSmolar, iHmolar, iP, iUmolar};
    std::vector<std::vector<double>>*f = nullptr, *fx = nullptr, *fy = nullptr, *fxy = nullptr;

    clock_t t1 = clock();

    // Resize the coefficient structures
    coeffs.resize(table.Nx - 1, std::vector<CellCoeffs>(table.Ny - 1));

    // A cell is valid only if the coefficients of every tabulated parameter could be
    // calculated: start from valid and let the loop below only clear the flag, so that
    // a later parameter can never re-validate a cell an earlier one left without coefficients
    for (auto& row : coeffs) {
        for (auto& cell : row) {
            cell.set_valid();
        }
    }

    int valid_cell_count = 0;
    for (auto param : param_list) {
        if (param == table.xkey || param == table.ykey) {
            continue;
        }  // Skip tables that match either of the input variables

        switch (param) {
            case iT:
                f = &(table.T);
                fx = &(table.dTdx);
                fy = &(table.dTdy);
                fxy = &(table.d2Tdxdy);
                break;
            case iP:
                f = &(table.p);
                fx = &(table.dpdx);
                fy = &(table.dpdy);
                fxy = &(table.d2pdxdy);
                break;
            case iDmolar:
                f = &(table.rhomolar);
                fx = &(table.drhomolardx);
                fy = &(table.drhomolardy);
                fxy = &(table.d2rhomolardxdy);
                break;
            case iSmolar:
                f = &(table.smolar);
                fx = &(table.dsmolardx);
                fy = &(table.dsmolardy);
                fxy = &(table.d2smolardxdy);
                break;
            case iHmolar:
                f = &(table.hmolar);
                fx = &(table.dhmolardx);
                fy = &(table.dhmolardy);
                fxy = &(table.d2hmolardxdy);
                break;
            case iUmolar:
                f = &(table.umolar);
                fx = &(table.dumolardx);
                fy = &(table.dumolardy);
                fxy = &(table.d2umolardxdy);
                break;
            default:
                throw ValueError("Invalid variable type to build_coeffs");
        }
        for (std::size_t i = 0; i < table.Nx - 1; ++i)  // -1 since we have one fewer cells than nodes
        {
            for (std::size_t j = 0; j < table.Ny - 1; ++j)  // -1 since we have one fewer cells than nodes
            {
                if (ValidNumber((*f)[i][j]) && ValidNumber((*f)[i + 1][j]) && ValidNumber((*f)[i][j + 1]) && ValidNumber((*f)[i + 1][j + 1])) {

                    // This will hold the scaled f values for the cell
                    Eigen::Matrix<double, 16, 1> F;
                    // The output values (do not require scaling
                    F(0) = (*f)[i][j];
                    F(1) = (*f)[i + 1][j];
                    F(2) = (*f)[i][j + 1];
                    F(3) = (*f)[i + 1][j + 1];
                    // Scaling parameter
                    // d(f)/dxhat = df/dx * dx/dxhat, where xhat = (x-x_i)/(x_{i+1}-x_i)
                    coeffs[i][j].dx_dxhat = table.xvec[i + 1] - table.xvec[i];
                    double dx_dxhat = coeffs[i][j].dx_dxhat;
                    F(4) = (*fx)[i][j] * dx_dxhat;
                    F(5) = (*fx)[i + 1][j] * dx_dxhat;
                    F(6) = (*fx)[i][j + 1] * dx_dxhat;
                    F(7) = (*fx)[i + 1][j + 1] * dx_dxhat;
                    // Scaling parameter
                    // d(f)/dyhat = df/dy * dy/dyhat, where yhat = (y-y_j)/(y_{j+1}-y_j)
                    coeffs[i][j].dy_dyhat = table.yvec[j + 1] - table.yvec[j];
                    double dy_dyhat = coeffs[i][j].dy_dyhat;
                    F(8) = (*fy)[i][j] * dy_dyhat;
                    F(9) = (*fy)[i + 1][j] * dy_dyhat;
                    F(10) = (*fy)[i][j + 1] * dy_dyhat;
                    F(11) = (*fy)[i + 1][j + 1] * dy_dyhat;
                    // Cross derivatives are doubly scaled following the examples above
                    F(12) = (*fxy)[i][j] * dy_dyhat * dx_dxhat;
                    F(13) = (*fxy)[i + 1][j] * dy_dyhat * dx_dxhat;
                    F(14) = (*fxy)[i][j + 1] * dy_dyhat * dx_dxhat;
                    F(15) = (*fxy)[i + 1][j + 1] * dy_dyhat * dx_dxhat;
                    // Calculate the alpha coefficients
                    Eigen::MatrixXd alpha = Ainv.transpose() * F;  // 16x1; Watch out for the transpose!
                    std::vector<double> valpha = eigen_to_vec1D(alpha);
                    coeffs[i][j].set(param, valpha);
                    valid_cell_count++;
                } else {
                    coeffs[i][j].set_invalid();
                }
            }
        }
        double elapsed = (clock() - t1) / ((double)CLOCKS_PER_SEC);
        if (debug) {
            std::cout << format("Calculated bicubic coefficients for %d good cells in %g sec.\n", valid_cell_count, elapsed);
        }
    }
    // Now that every parameter has been processed, find invalid cells and give them
    // pointers to a neighboring cell that works. This must run after the loop above:
    // a neighbor that is valid for one parameter may still be invalidated by a later one.
    std::size_t remap_count = 0;
    for (std::size_t i = 0; i < table.Nx - 1; ++i)  // -1 since we have one fewer cells than nodes
    {
        for (std::size_t j = 0; j < table.Ny - 1; ++j)  // -1 since we have one fewer cells than nodes
        {
            // Not a valid cell
            if (!coeffs[i][j].valid()) {
                // Offsets that we are going to try in order (left, right, top, bottom, diagonals)
                int xoffsets[] = {-1, 1, 0, 0, -1, 1, 1, -1};
                int yoffsets[] = {0, 0, 1, -1, -1, -1, 1, 1};
                // Length of offset
                std::size_t N = sizeof(xoffsets) / sizeof(xoffsets[0]);
                for (std::size_t k = 0; k < N; ++k) {
                    std::size_t iplus = i + xoffsets[k];
                    std::size_t jplus = j + yoffsets[k];
                    if (0 < iplus && iplus < table.Nx - 1 && 0 < jplus && jplus < table.Ny - 1 && coeffs[iplus][jplus].valid()) {
                        coeffs[i][j].set_alternate(iplus, jplus);
                        remap_count++;
                        if (debug) {
                            std::cout << format("Mapping %d,%d to %d,%d\n", i, j, iplus, jplus);
                        }
                        break;
                    }
                }
            }
        }
    }
    if (debug) {
        std::cout << format("Remapped %d cells\n", remap_count);
    }
    out = std::move(coeffs);
}

#    if defined(ENABLE_CATCH)
#        include "src/Tests/ScopedTablesDirectory.h"
#        include <catch2/catch_all.hpp>

// Defined global so we only load once
static shared_ptr<CoolProp::AbstractState> ASHEOS, ASTTSE, ASBICUBIC;

/* Use a fixture so that loading of the tables from memory only happens once in the initializer */
class TabularFixture
{
   public:
    TabularFixture() = default;
    void setup() {
        if (ASHEOS.get() == nullptr) {
            ASHEOS.reset(CoolProp::AbstractState::factory("HEOS", "Water"));
        }
        if (ASTTSE.get() == nullptr) {
            ASTTSE.reset(CoolProp::AbstractState::factory("TTSE&HEOS", "Water"));
        }
        if (ASBICUBIC.get() == nullptr) {
            ASBICUBIC.reset(CoolProp::AbstractState::factory("BICUBIC&HEOS", "Water"));
        }
    }
};
TEST_CASE_METHOD(TabularFixture, "Tests for tabular backends with water", "[Tabular]") {
    SECTION("first_saturation_deriv invalid quality") {
        setup();
        ASBICUBIC->update(CoolProp::PQ_INPUTS, 101325, 0.5);
        CHECK_THROWS(ASBICUBIC->first_saturation_deriv(CoolProp::iP, CoolProp::iT));
        ASTTSE->update(CoolProp::PQ_INPUTS, 101325, 0.5);
        CHECK_THROWS(ASTTSE->first_saturation_deriv(CoolProp::iP, CoolProp::iT));
    }

    SECTION("first_saturation_deriv dp/dT") {
        setup();
        ASHEOS->update(CoolProp::PQ_INPUTS, 101325, 1);
        CoolPropDbl expected = ASHEOS->first_saturation_deriv(CoolProp::iP, CoolProp::iT);
        ASTTSE->update(CoolProp::PQ_INPUTS, 101325, 1);
        CoolPropDbl actual_TTSE = ASTTSE->first_saturation_deriv(CoolProp::iP, CoolProp::iT);
        ASTTSE->update(CoolProp::PQ_INPUTS, 101325, 1);
        CoolPropDbl actual_BICUBIC = ASTTSE->first_saturation_deriv(CoolProp::iP, CoolProp::iT);
        CAPTURE(expected);
        CAPTURE(actual_TTSE);
        CAPTURE(actual_BICUBIC);
        CHECK(std::abs((expected - actual_TTSE) / expected) < 1e-6);
        CHECK(std::abs((expected - actual_BICUBIC) / expected) < 1e-6);
    }
    SECTION("first_saturation_deriv dDmolar/dP") {
        setup();
        ASHEOS->update(CoolProp::PQ_INPUTS, 101325, 1);
        CoolPropDbl expected = ASHEOS->first_saturation_deriv(CoolProp::iDmolar, CoolProp::iP);
        ASTTSE->update(CoolProp::PQ_INPUTS, 101325, 1);
        CoolPropDbl actual_TTSE = ASTTSE->first_saturation_deriv(CoolProp::iDmolar, CoolProp::iP);
        ASBICUBIC->update(CoolProp::PQ_INPUTS, 101325, 1);
        CoolPropDbl actual_BICUBIC = ASBICUBIC->first_saturation_deriv(CoolProp::iDmolar, CoolProp::iP);
        CAPTURE(expected);
        CAPTURE(actual_TTSE);
        CAPTURE(actual_BICUBIC);
        CHECK(std::abs((expected - actual_TTSE) / expected) < 1e-6);
        CHECK(std::abs((expected - actual_BICUBIC) / expected) < 1e-6);
    }
    SECTION("first_saturation_deriv dDmass/dP") {
        setup();
        ASHEOS->update(CoolProp::PQ_INPUTS, 101325, 1);
        CoolPropDbl expected = ASHEOS->first_saturation_deriv(CoolProp::iDmass, CoolProp::iP);
        ASTTSE->update(CoolProp::PQ_INPUTS, 101325, 1);
        CoolPropDbl actual_TTSE = ASTTSE->first_saturation_deriv(CoolProp::iDmass, CoolProp::iP);
        ASBICUBIC->update(CoolProp::PQ_INPUTS, 101325, 1);
        CoolPropDbl actual_BICUBIC = ASBICUBIC->first_saturation_deriv(CoolProp::iDmass, CoolProp::iP);
        CAPTURE(expected);
        CAPTURE(actual_TTSE);
        CAPTURE(actual_BICUBIC);
        CHECK(std::abs((expected - actual_TTSE) / expected) < 1e-6);
        CHECK(std::abs((expected - actual_BICUBIC) / expected) < 1e-6);
    }
    SECTION("first_saturation_deriv dHmass/dP") {
        setup();
        ASHEOS->update(CoolProp::PQ_INPUTS, 101325, 1);
        CoolPropDbl expected = ASHEOS->first_saturation_deriv(CoolProp::iHmass, CoolProp::iP);
        ASTTSE->update(CoolProp::PQ_INPUTS, 101325, 1);
        CoolPropDbl actual_TTSE = ASTTSE->first_saturation_deriv(CoolProp::iHmass, CoolProp::iP);
        ASBICUBIC->update(CoolProp::PQ_INPUTS, 101325, 1);
        CoolPropDbl actual_BICUBIC = ASBICUBIC->first_saturation_deriv(CoolProp::iHmass, CoolProp::iP);
        CAPTURE(expected);
        CAPTURE(actual_TTSE);
        CAPTURE(actual_BICUBIC);
        CHECK(std::abs((expected - actual_TTSE) / expected) < 1e-6);
        CHECK(std::abs((expected - actual_BICUBIC) / expected) < 1e-6);
    }
    SECTION("first_saturation_deriv dHmass/dP w/ QT as inputs") {
        setup();
        ASHEOS->update(CoolProp::QT_INPUTS, 1, 370);
        CoolPropDbl expected = ASHEOS->first_saturation_deriv(CoolProp::iHmass, CoolProp::iP);
        ASTTSE->update(CoolProp::QT_INPUTS, 1, 370);
        CoolPropDbl actual_TTSE = ASTTSE->first_saturation_deriv(CoolProp::iHmass, CoolProp::iP);
        ASBICUBIC->update(CoolProp::QT_INPUTS, 1, 370);
        CoolPropDbl actual_BICUBIC = ASBICUBIC->first_saturation_deriv(CoolProp::iHmass, CoolProp::iP);
        CAPTURE(expected);
        CAPTURE(actual_TTSE);
        CAPTURE(actual_BICUBIC);
        CHECK(std::abs((expected - actual_TTSE) / expected) < 1e-6);
        CHECK(std::abs((expected - actual_BICUBIC) / expected) < 1e-6);
    }
    SECTION("first_two_phase_deriv dDmolar/dP|Hmolar") {
        setup();
        ASHEOS->update(CoolProp::PQ_INPUTS, 101325, 0.1);
        CoolPropDbl expected = ASHEOS->first_two_phase_deriv(CoolProp::iDmolar, CoolProp::iP, CoolProp::iHmolar);
        ASTTSE->update(CoolProp::PQ_INPUTS, 101325, 0.1);
        CoolPropDbl actual_TTSE = ASTTSE->first_two_phase_deriv(CoolProp::iDmolar, CoolProp::iP, CoolProp::iHmolar);
        ASBICUBIC->update(CoolProp::PQ_INPUTS, 101325, 0.1);
        CoolPropDbl actual_BICUBIC = ASBICUBIC->first_two_phase_deriv(CoolProp::iDmolar, CoolProp::iP, CoolProp::iHmolar);
        CAPTURE(expected);
        CAPTURE(actual_TTSE);
        CAPTURE(actual_BICUBIC);
        CHECK(std::abs((expected - actual_TTSE) / expected) < 1e-6);
        CHECK(std::abs((expected - actual_BICUBIC) / expected) < 1e-6);
    }
    SECTION("first_two_phase_deriv dDmass/dP|Hmass") {
        setup();
        ASHEOS->update(CoolProp::PQ_INPUTS, 101325, 0.1);
        CoolPropDbl expected = ASHEOS->first_two_phase_deriv(CoolProp::iDmass, CoolProp::iP, CoolProp::iHmass);
        ASTTSE->update(CoolProp::PQ_INPUTS, 101325, 0.1);
        CoolPropDbl actual_TTSE = ASTTSE->first_two_phase_deriv(CoolProp::iDmass, CoolProp::iP, CoolProp::iHmass);
        ASBICUBIC->update(CoolProp::PQ_INPUTS, 101325, 0.1);
        CoolPropDbl actual_BICUBIC = ASBICUBIC->first_two_phase_deriv(CoolProp::iDmass, CoolProp::iP, CoolProp::iHmass);
        CAPTURE(expected);
        CAPTURE(actual_TTSE);
        CAPTURE(actual_BICUBIC);
        CHECK(std::abs((expected - actual_TTSE) / expected) < 1e-6);
        CHECK(std::abs((expected - actual_BICUBIC) / expected) < 1e-6);
    }
    SECTION("first_two_phase_deriv dDmass/dHmass|P") {
        setup();
        ASHEOS->update(CoolProp::PQ_INPUTS, 101325, 0.1);
        CoolPropDbl expected = ASHEOS->first_two_phase_deriv(CoolProp::iDmass, CoolProp::iHmass, CoolProp::iP);
        ASTTSE->update(CoolProp::PQ_INPUTS, 101325, 0.1);
        CoolPropDbl actual_TTSE = ASTTSE->first_two_phase_deriv(CoolProp::iDmass, CoolProp::iHmass, CoolProp::iP);
        ASBICUBIC->update(CoolProp::PQ_INPUTS, 101325, 0.1);
        CoolPropDbl actual_BICUBIC = ASBICUBIC->first_two_phase_deriv(CoolProp::iDmass, CoolProp::iHmass, CoolProp::iP);
        CAPTURE(expected);
        CAPTURE(actual_TTSE);
        CAPTURE(actual_BICUBIC);
        CHECK(std::abs((expected - actual_TTSE) / expected) < 1e-6);
        CHECK(std::abs((expected - actual_BICUBIC) / expected) < 1e-6);
    }
    SECTION("first_partial_deriv dHmass/dT|P") {
        setup();
        ASHEOS->update(CoolProp::PT_INPUTS, 101325, 300);
        double expected = ASHEOS->cpmass();
        ASTTSE->update(CoolProp::PT_INPUTS, 101325, 300);
        double dhdT_TTSE = ASTTSE->first_partial_deriv(CoolProp::iHmass, CoolProp::iT, CoolProp::iP);
        ASBICUBIC->update(CoolProp::PT_INPUTS, 101325, 300);
        double dhdT_BICUBIC = ASBICUBIC->first_partial_deriv(CoolProp::iHmass, CoolProp::iT, CoolProp::iP);
        CAPTURE(expected);
        CAPTURE(dhdT_TTSE);
        CAPTURE(dhdT_BICUBIC);
        CHECK(std::abs((expected - dhdT_TTSE) / expected) < 1e-4);
        CHECK(std::abs((expected - dhdT_BICUBIC) / expected) < 1e-4);
    }
    SECTION("first_partial_deriv dHmolar/dT|P") {
        setup();
        ASHEOS->update(CoolProp::PT_INPUTS, 101325, 300);
        double expected = ASHEOS->cpmolar();
        ASTTSE->update(CoolProp::PT_INPUTS, 101325, 300);
        double dhdT_TTSE = ASTTSE->first_partial_deriv(CoolProp::iHmolar, CoolProp::iT, CoolProp::iP);
        ASBICUBIC->update(CoolProp::PT_INPUTS, 101325, 300);
        double dhdT_BICUBIC = ASBICUBIC->first_partial_deriv(CoolProp::iHmolar, CoolProp::iT, CoolProp::iP);
        CAPTURE(expected);
        CAPTURE(dhdT_TTSE);
        CAPTURE(dhdT_BICUBIC);
        CHECK(std::abs((expected - dhdT_TTSE) / expected) < 1e-4);
        CHECK(std::abs((expected - dhdT_BICUBIC) / expected) < 1e-4);
    }
    SECTION("first_partial_deriv of transport properties is rejected") {
        setup();
        ASTTSE->update(CoolProp::PT_INPUTS, 101325, 300);
        CHECK_THROWS(ASTTSE->first_partial_deriv(CoolProp::iviscosity, CoolProp::iT, CoolProp::iP));
        CHECK_THROWS(ASTTSE->first_partial_deriv(CoolProp::iconductivity, CoolProp::iT, CoolProp::iP));
        CHECK_THROWS(ASTTSE->first_partial_deriv(CoolProp::iHmolar, CoolProp::iviscosity, CoolProp::iP));
        ASBICUBIC->update(CoolProp::PT_INPUTS, 101325, 300);
        CHECK_THROWS(ASBICUBIC->first_partial_deriv(CoolProp::iviscosity, CoolProp::iT, CoolProp::iP));
    }
    SECTION("check isentropic process") {
        setup();
        double T0 = 300;
        double p0 = 1e5;
        double p1 = 1e6;
        ASHEOS->update(CoolProp::PT_INPUTS, p0, 300);
        double s0 = ASHEOS->smolar();
        ASHEOS->update(CoolProp::PSmolar_INPUTS, p1, s0);
        double expected = ASHEOS->T();
        ASTTSE->update(CoolProp::PSmolar_INPUTS, p1, s0);
        double actual_TTSE = ASTTSE->T();
        ASBICUBIC->update(CoolProp::PSmolar_INPUTS, p1, s0);
        double actual_BICUBIC = ASBICUBIC->T();
        CAPTURE(expected);
        CAPTURE(actual_TTSE);
        CAPTURE(actual_BICUBIC);
        CHECK(std::abs((expected - actual_TTSE) / expected) < 1e-2);
        CHECK(std::abs((expected - actual_BICUBIC) / expected) < 1e-2);
    }
    SECTION("check D=1 mol/m3, T=500 K inputs") {
        setup();
        double d = 1;
        CAPTURE(d);
        ASHEOS->update(CoolProp::DmolarT_INPUTS, d, 500);
        double expected = ASHEOS->p();
        ASTTSE->update(CoolProp::DmolarT_INPUTS, d, 500);
        double actual_TTSE = ASTTSE->p();
        ASBICUBIC->update(CoolProp::DmolarT_INPUTS, d, 500);
        double actual_BICUBIC = ASBICUBIC->p();
        CAPTURE(expected);
        CAPTURE(actual_TTSE);
        CAPTURE(actual_BICUBIC);
        CHECK(std::abs((expected - actual_TTSE) / expected) < 1e-3);
        CHECK(std::abs((expected - actual_BICUBIC) / expected) < 1e-3);
    }

    SECTION("fast_evaluate single point matches keyed_output (PT, BICUBIC)") {
        setup();
        const double T = 400, p = 1e6;
        // Reference via the standard path
        ASHEOS->update(CoolProp::PT_INPUTS, p, T);
        const double ref_D = ASHEOS->rhomolar();
        const double ref_H = ASHEOS->hmolar();
        const double ref_S = ASHEOS->smolar();

        const double val1[1] = {p};
        const double val2[1] = {T};
        const CoolProp::parameters outs[3] = {CoolProp::iDmolar, CoolProp::iHmolar, CoolProp::iSmolar};
        double buf[3] = {0, 0, 0};
        int status[1] = {-1};
        ASBICUBIC->fast_evaluate(CoolProp::PT_INPUTS, val1, val2, 1, outs, 3, buf, 3, status, 1);
        CAPTURE(status[0]);
        CHECK(status[0] == CoolProp::fast_evaluate_ok);
        CHECK(std::abs((ref_D - buf[0]) / ref_D) < 1e-3);
        CHECK(std::abs((ref_H - buf[1]) / ref_H) < 1e-3);
        CHECK(std::abs((ref_S - buf[2]) / ref_S) < 1e-3);
    }

    SECTION("fast_evaluate batch — Hmolar/p inputs over a range (BICUBIC)") {
        setup();
        constexpr std::size_t N = 32;
        const double p = 5e5;
        std::vector<double> hs(N), ps(N, p);
        // Pick a band of single-phase enthalpies above saturation at 500 kPa.
        ASHEOS->update(CoolProp::PQ_INPUTS, p, 1.0);
        const double h_satV = ASHEOS->hmolar();
        for (std::size_t k = 0; k < N; ++k) {
            hs[k] = h_satV + 100.0 + k * 50.0;  // walk above saturation
        }
        const CoolProp::parameters outs[2] = {CoolProp::iT, CoolProp::iDmolar};
        std::vector<double> buf(2 * N, 0);
        std::vector<int> status(N, -1);
        ASBICUBIC->fast_evaluate(CoolProp::HmolarP_INPUTS, hs.data(), ps.data(), N, outs, 2, buf.data(), buf.size(), status.data(), status.size());
        for (std::size_t k = 0; k < N; ++k) {
            CAPTURE(k);
            CAPTURE(status[k]);
            CHECK(status[k] == CoolProp::fast_evaluate_ok);
            // Compare against the cached path
            ASBICUBIC->update(CoolProp::HmolarP_INPUTS, hs[k], p);
            CHECK(std::abs((ASBICUBIC->T() - buf[2 * k + 0]) / ASBICUBIC->T()) < 1e-9);
            CHECK(std::abs((ASBICUBIC->rhomolar() - buf[2 * k + 1]) / ASBICUBIC->rhomolar()) < 1e-9);
        }
    }

    SECTION("fast_evaluate validates buffer sizes") {
        setup();
        const double v1[1] = {1e6};
        const double v2[1] = {400};
        const CoolProp::parameters outs[2] = {CoolProp::iDmolar, CoolProp::iHmolar};
        double buf[2] = {0, 0};
        int status[1] = {0};
        // out_buffer too small (1 instead of N*M=2)
        CHECK_THROWS(ASBICUBIC->fast_evaluate(CoolProp::PT_INPUTS, v1, v2, 1, outs, 2, buf, 1, status, 1));
        // status_flags too small (0 instead of N=1)
        CHECK_THROWS(ASBICUBIC->fast_evaluate(CoolProp::PT_INPUTS, v1, v2, 1, outs, 2, buf, 2, status, 0));
        // Unsupported input pair
        CHECK_THROWS(ASBICUBIC->fast_evaluate(CoolProp::QT_INPUTS, v1, v2, 1, outs, 2, buf, 2, status, 1));
    }

    SECTION("fast_evaluate out-of-range point reports NaN + flag, others ok") {
        setup();
        const double v1[2] = {1e6, 1e20};  // p: 1 MPa (ok), 1e20 Pa (out of range)
        const double v2[2] = {400, 400};
        const CoolProp::parameters outs[1] = {CoolProp::iDmolar};
        double buf[2] = {-1, -1};
        int status[2] = {-1, -1};
        ASBICUBIC->fast_evaluate(CoolProp::PT_INPUTS, v1, v2, 2, outs, 1, buf, 2, status, 2);
        CHECK(status[0] == CoolProp::fast_evaluate_ok);
        CHECK(status[1] == CoolProp::fast_evaluate_out_of_range);
        CHECK(std::isnan(buf[1]));
        CHECK(buf[0] > 0);  // a sensible density value
    }
}

TEST_CASE("Tabular backends accept factory-string grid options", "[Tabular],[FactoryOptions]") {
    using namespace CoolProp;
    // Non-default grids: keep them out of the shared table directory (one per SECTION)
    const testing::ScopedTablesDirectory tables_dir("grid-options");

    SECTION("BICUBIC per-instance grid resolution") {
        std::shared_ptr<AbstractState> AS(AbstractState::factory(R"(BICUBIC&HEOS?{"grid":{"Nx":30,"Ny":30}})", "Water"));
        // Canonical options round-trip
        const std::string canonical = AS->build_options_json();
        CHECK(canonical.find("30") != std::string::npos);
        std::shared_ptr<AbstractState> AS2(AbstractState::factory("BICUBIC&HEOS?" + canonical, "Water"));
        CHECK(AS2->build_options_json() == canonical);
        // Coarse table still reproduces a solidly single-phase state
        std::shared_ptr<AbstractState> HEOS(AbstractState::factory("HEOS", "Water"));
        AS->update(PT_INPUTS, 10e6, 500);
        HEOS->update(PT_INPUTS, 10e6, 500);
        CHECK(std::abs(AS->rhomass() / HEOS->rhomass() - 1) < 1e-2);
    }

    SECTION("TTSE per-instance grid resolution") {
        std::shared_ptr<AbstractState> AS(AbstractState::factory(R"(TTSE&HEOS?{"grid":{"Nx":30,"Ny":30}})", "Water"));
        AS->update(PT_INPUTS, 10e6, 500);
        CHECK(AS->rhomass() > 0);
    }

    SECTION("TTSE mixture builds its coefficients in set_mole_fractions") {
        // The constructor defers the coefficients until the fractions are known;
        // an imposed-phase P,T update used to index the empty coeffs_pT
        std::shared_ptr<AbstractState> AS(AbstractState::factory(R"(TTSE&HEOS?{"grid":{"Nx":5,"Ny":5}})", "Methane&Ethane"));
        AS->set_mole_fractions(std::vector<CoolPropDbl>{0.5, 0.5});
        AS->specify_phase(iphase_gas);
        AS->update(PT_INPUTS, 101325, 300);
        CHECK(AS->rhomolar() > 0);
    }

    SECTION("no options preserves default behavior") {
        std::shared_ptr<AbstractState> AS(AbstractState::factory("BICUBIC&HEOS", "Water"));
        CHECK(AS->build_options_json() == "{}");
    }

    SECTION("unknown or misspelled keys throw at construction") {
        // wrong case on Nx
        CHECK_THROWS_AS(std::shared_ptr<AbstractState>(AbstractState::factory(R"(BICUBIC&HEOS?{"grid":{"NX":30}})", "Water")), ValueError);
        // unknown top-level key
        CHECK_THROWS_AS(std::shared_ptr<AbstractState>(AbstractState::factory(R"(TTSE&HEOS?{"Nx":30})", "Water")), ValueError);
        // out-of-range value
        CHECK_THROWS_AS(std::shared_ptr<AbstractState>(AbstractState::factory(R"(BICUBIC&HEOS?{"grid":{"Nx":1,"Ny":30}})", "Water")), ValueError);
        // each axis within range but Nx*Ny over the grid-point cap (must throw
        // before any table is allocated: 100000x100000 would be terabytes)
        CHECK_THROWS_AS(std::shared_ptr<AbstractState>(AbstractState::factory(R"(BICUBIC&HEOS?{"grid":{"Nx":100000,"Ny":100000}})", "Water")),
                        ValueError);
        CHECK_THROWS_AS(std::shared_ptr<AbstractState>(AbstractState::factory(R"(TTSE&HEOS?{"grid":{"Nx":1001,"Ny":1000}})", "Water")), ValueError);
        // one axis without the other (grid requires both so the instance never
        // depends on the globals' later values)
        CHECK_THROWS_AS(std::shared_ptr<AbstractState>(AbstractState::factory(R"(BICUBIC&HEOS?{"grid":{"Nx":30}})", "Water")), ValueError);
    }

    SECTION("instances at different resolutions coexist in one process") {
        std::shared_ptr<AbstractState> coarse(AbstractState::factory(R"(BICUBIC&HEOS?{"grid":{"Nx":30,"Ny":30}})", "Water"));
        std::shared_ptr<AbstractState> fine(AbstractState::factory(R"(BICUBIC&HEOS?{"grid":{"Nx":48,"Ny":48}})", "Water"));
        coarse->update(PT_INPUTS, 10e6, 500);
        const double rho_coarse = coarse->rhomass();
        fine->update(PT_INPUTS, 10e6, 500);
        const double rho_fine = fine->rhomass();
        // Re-query the first instance: its dataset must not have been evicted/resized
        coarse->update(PT_INPUTS, 10.1e6, 505);
        CHECK(coarse->rhomass() > 0);
        std::shared_ptr<AbstractState> HEOS(AbstractState::factory("HEOS", "Water"));
        HEOS->update(PT_INPUTS, 10e6, 500);
        CHECK(std::abs(rho_coarse / HEOS->rhomass() - 1) < 1e-2);
        CHECK(std::abs(rho_fine / HEOS->rhomass() - 1) < 1e-2);
    }

    SECTION("grid with Ny > Nx accepts P,S / P,U / D,P inputs") {
        // These pairs bisect a column of the x-major tables (bisect_segmented_vector_slice),
        // whose length is Nx, not Ny
        std::shared_ptr<AbstractState> HEOS(AbstractState::factory("HEOS", "Water"));
        HEOS->update(PT_INPUTS, 10e6, 500);
        for (const std::string backend : {"BICUBIC", "TTSE"}) {
            CAPTURE(backend);
            std::shared_ptr<AbstractState> AS(AbstractState::factory(backend + R"(&HEOS?{"grid":{"Nx":30,"Ny":60}})", "Water"));
            AS->update(PSmass_INPUTS, HEOS->p(), HEOS->smass());
            CHECK(std::abs(AS->T() / HEOS->T() - 1) < 1e-2);
            AS->update(PUmass_INPUTS, HEOS->p(), HEOS->umass());
            CHECK(std::abs(AS->T() / HEOS->T() - 1) < 1e-2);
            AS->update(DmassP_INPUTS, HEOS->rhomass(), HEOS->p());
            CHECK(std::abs(AS->T() / HEOS->T() - 1) < 1e-2);
        }
    }
}

TEST_CASE("Tabular mixtures refuse a composition change once the tables are loaded", "[Tabular]") {
    using namespace CoolProp;
    // set_mole_fractions() a second time kept the first composition's tables and
    // returned that mixture's properties for the new one (COO-186).  The tables
    // are built for one composition, so the composition is now fixed once they load.
    const testing::ScopedTablesDirectory tables_dir("composition");
    const std::string backend = GENERATE(as<std::string>{}, "TTSE", "BICUBIC");
    CAPTURE(backend);
    const double p = 101325, T = 300;
    const std::vector<CoolPropDbl> z1{0.5, 0.5}, z2{0.2, 0.8};
    std::shared_ptr<AbstractState> HEOS(AbstractState::factory("HEOS", "Methane&Ethane"));
    HEOS->set_mole_fractions(z1);
    HEOS->specify_phase(iphase_gas);
    HEOS->update(PT_INPUTS, p, T);
    const double h1 = HEOS->hmolar();

    std::shared_ptr<AbstractState> AS(AbstractState::factory(backend + R"(&HEOS?{"grid":{"Nx":12,"Ny":12}})", "Methane&Ethane"));
    AS->specify_phase(iphase_gas);
    AS->set_mole_fractions(z1);
    AS->update(PT_INPUTS, p, T);
    const double h_tab = AS->hmolar();
    CHECK(std::abs(h_tab - h1) < 1e-3 * std::abs(h1));

    // Another composition, by mole or by mass, is refused and changes nothing
    CHECK_THROWS_AS(AS->set_mole_fractions(z2), ValueError);
    CHECK_THROWS_AS(AS->set_mass_fractions(z2), ValueError);
    CHECK(AS->get_mole_fractions() == z1);
    CHECK(AS->hmolar() == h_tab);
    AS->update(PT_INPUTS, p, T);
    CHECK(AS->hmolar() == h_tab);

    // The same composition again is accepted, including through mass fractions
    CHECK_NOTHROW(AS->set_mole_fractions(z1));
    CHECK_NOTHROW(AS->set_mass_fractions(HEOS->get_mass_fractions()));
    CHECK(AS->get_mole_fractions() == z1);
    AS->update(PT_INPUTS, p, T);
    CHECK(AS->hmolar() == h_tab);

    // Before the tables load the composition is still free: the first call sets it
    std::shared_ptr<AbstractState> AS2(AbstractState::factory(backend + R"(&HEOS?{"grid":{"Nx":12,"Ny":12}})", "Methane&Ethane"));
    AS2->set_mole_fractions(z2);
    CHECK(AS2->get_mole_fractions() == z2);
    CHECK_THROWS_AS(AS2->set_mole_fractions(z1), ValueError);
    // ...and its properties are those of its own composition, not the first one's
    HEOS->set_mole_fractions(z2);
    HEOS->update(PT_INPUTS, p, T);
    const double h2 = HEOS->hmolar();
    REQUIRE(std::abs(h2 - h1) > 0.05 * std::abs(h1));
    AS2->specify_phase(iphase_gas);
    AS2->update(PT_INPUTS, p, T);
    CAPTURE(h1, h2, AS2->hmolar());
    CHECK(std::abs(AS2->hmolar() - h2) < 1e-3 * std::abs(h2));
}

TEST_CASE("Freshly built single-phase tables have nearest-good-neighbor matrices", "[Tabular]") {
    using namespace CoolProp;
    // TTSE resolves holes (two-phase nodes, nodes outside the EOS limits) through
    // these matrices; a table used in the process that built it never goes
    // through unpack(), so build() must make them itself
    std::shared_ptr<AbstractState> HEOS(AbstractState::factory("HEOS", "Water"));
    LogPHTable table;
    table.Nx = 10;
    table.Ny = 10;
    table.AS = HEOS;
    table.set_limits();
    table.build(HEOS);
    REQUIRE(table.nearest_neighbor_i.size() == table.Nx);
    REQUIRE(table.nearest_neighbor_j.size() == table.Nx);
    bool found_hole = false;
    for (std::size_t i = 0; i < table.Nx; ++i) {
        REQUIRE(table.nearest_neighbor_i[i].size() == table.Ny);
        REQUIRE(table.nearest_neighbor_j[i].size() == table.Ny);
        for (std::size_t j = 0; j < table.Ny; ++j) {
            std::size_t inew = 0, jnew = 0;
            table.find_native_nearest_good_neighbor(table.xvec[i], table.yvec[j], inew, jnew);
            CHECK(inew < table.Nx);
            CHECK(jnew < table.Ny);
            found_hole = found_hole || !ValidNumber(table.T[i][j]);
        }
    }
    // The two-phase region guarantees that the lookup above went through the matrices
    CHECK(found_hole);
}

TEST_CASE("fast_evaluate works with IF97 backend", "[fast_evaluate][IF97]") {
    using namespace CoolProp;
    std::shared_ptr<AbstractState> AS(AbstractState::factory("IF97", "Water"));

    SECTION("PT batch matches the cached path") {
        constexpr std::size_t N = 16;
        std::vector<double> ps(N), Ts(N);
        for (std::size_t k = 0; k < N; ++k) {
            ps[k] = 1e5 + k * 1e4;
            Ts[k] = 500 + k * 5.0;  // superheated vapor / supercritical band
        }
        const parameters outs[3] = {iDmass, iHmass, iSmass};
        std::vector<double> buf(3 * N, 0);
        std::vector<int> status(N, -1);
        AS->fast_evaluate(PT_INPUTS, ps.data(), Ts.data(), N, outs, 3, buf.data(), buf.size(), status.data(), status.size());
        for (std::size_t k = 0; k < N; ++k) {
            CAPTURE(k);
            CHECK(status[k] == fast_evaluate_ok);
            AS->update(PT_INPUTS, ps[k], Ts[k]);
            CHECK(std::abs((AS->rhomass() - buf[3 * k + 0]) / AS->rhomass()) < 1e-12);
            CHECK(std::abs((AS->hmass() - buf[3 * k + 1]) / AS->hmass()) < 1e-12);
            CHECK(std::abs((AS->smass() - buf[3 * k + 2]) / AS->smass()) < 1e-12);
        }
    }
}

TEST_CASE("fast_evaluate is not implemented for HEOS backend", "[fast_evaluate][HEOS]") {
    using namespace CoolProp;
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", "Water"));
    const double v1[1] = {1e6};
    const double v2[1] = {400};
    const parameters outs[1] = {iDmolar};
    double buf[1] = {0};
    int status[1] = {0};
    CHECK_THROWS(AS->fast_evaluate(PT_INPUTS, v1, v2, 1, outs, 1, buf, 1, status, 1));
}
TEST_CASE("Tabular mixtures refuse two-phase derivatives", "[Tabular]") {
    using namespace CoolProp;
    // These read the pure-fluid saturation table through the mixture's cached
    // saturation indices: phase-envelope point numbers after P,Q / Q,T, unset after
    // a two-phase D,T.  The result came from unrelated memory (ANT-2026-GVFC8KK3)
    const testing::ScopedTablesDirectory tables_dir("twophase-deriv");
    const std::string backend = GENERATE(as<std::string>{}, "TTSE", "BICUBIC");
    CAPTURE(backend);
    std::shared_ptr<AbstractState> AS(AbstractState::factory(backend + R"(&HEOS?{"grid":{"Nx":12,"Ny":12}})", "Methane&Ethane"));
    AS->set_mole_fractions({0.5, 0.5});
    // Refused up front, by design.  Without the check these inputs often throw
    // anyway ("rhoV is invalid", once the read lands on the mixture's placeholder
    // saturation table), but a read that lands elsewhere returns a finite garbage
    // value; the bad read itself only shows under ASan or libc++ bounds checking.
    using Catch::Matchers::ContainsSubstring;
    auto check_refused = [&]() {
        CHECK_THROWS_WITH(AS->first_two_phase_deriv(iDmolar, iHmolar, iP), ContainsSubstring("not available for mixtures"));
        CHECK_THROWS_WITH(AS->first_two_phase_deriv(iDmolar, iP, iHmolar), ContainsSubstring("not available for mixtures"));
        CHECK_THROWS_WITH(AS->first_two_phase_deriv_splined(iDmolar, iHmolar, iP, 0.3), ContainsSubstring("not available for mixtures"));
        CHECK_THROWS_WITH(AS->first_two_phase_deriv_splined(iDmolar, iP, iHmolar, 0.3), ContainsSubstring("not available for mixtures"));
    };
    SECTION("after a P,Q update") {
        AS->update(PQ_INPUTS, 2e6, 0.5);
        check_refused();
    }
    SECTION("after a two-phase D,T update") {
        // Halfway between the saturated densities at this temperature
        AS->update(QT_INPUTS, 0, 220);
        const double rhoL = AS->rhomolar(), hL = AS->hmolar();
        AS->update(QT_INPUTS, 1, 220);
        const double rhoV = AS->rhomolar(), hV = AS->hmolar();
        AS->update(DmolarT_INPUTS, 0.5 * (rhoL + rhoV), 220);
        REQUIRE(AS->Q() > 0);
        REQUIRE(AS->Q() < 1);
        check_refused();
        // hmolar() of the state comes from the phase envelope through the cached
        // saturation indices, which this update used to leave unset, reading just
        // before the envelope arrays (COO-250).  The bad read itself shows only under
        // ASan or libc++ bounds checking; here the value is checked to lie between the
        // bubble and dew enthalpies.  (p() returns the stored pressure, so it cannot
        // show the bug.)
        CAPTURE(hL, hV);
        CHECK(AS->hmolar() >= std::min(hL, hV));
        CHECK(AS->hmolar() <= std::max(hL, hV));
    }
}

#    endif  // ENABLE_CATCH

#endif  // !defined(NO_TABULAR_BACKENDS)
