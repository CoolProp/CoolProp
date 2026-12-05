// CoolProp for Google Sheets: the custom functions of the CoolProp Apps Script library.
//
// A spreadsheet uses these through the small forwarding script in ../sheet, because Sheets
// looks for custom functions only in the spreadsheet's own script. Apps Script keeps no
// state between executions: every formula pays one cold start (instantiate the wasm, load
// the fluid), so one formula over a range is far cheaper than one formula per cell.

var COOLPROP_ = null;

/**
 * Returns the CoolProp module, instantiating it on first use in this execution.
 *
 * @return {Object} The Emscripten module with CoolProp's embind exports.
 */
function coolprop_() {
  if (!COOLPROP_) COOLPROP_ = createCoolProp();
  return COOLPROP_;
}

/**
 * Evaluates CoolProp's PropsSI. value1 and value2 may each be a single value or a range;
 * two ranges must have the same shape. Blank input cells give blank outputs.
 *
 * @param {string} output Output key, e.g. "H", "D", "T".
 * @param {string} name1 First input key, e.g. "T".
 * @param {number|Array<Array<number>>} value1 First input value(s), SI units.
 * @param {string} name2 Second input key, e.g. "P".
 * @param {number|Array<Array<number>>} value2 Second input value(s), SI units.
 * @param {string} fluid Fluid name, e.g. "Water", "HEOS::R134a" or "R32[0.5]&R125[0.5]".
 * @return {number|Array<Array<number>>} The output in SI units, shaped like the range input.
 */
function PROPSSI(output, name1, value1, name2, value2, fluid) {
  var cp = coolprop_();
  var isRange1 = Array.isArray(value1), isRange2 = Array.isArray(value2);
  if (isRange1 && isRange2 &&
      (value1.length !== value2.length || value1[0].length !== value2[0].length)) {
    throw new Error('value1 and value2 ranges must have the same shape');
  }
  prepareFluid_(cp, fluid);
  var fast = fastEvaluator_(cp, output, name1, name2, fluid);
  function evaluate(v1, v2) {
    if (v1 === '' || v2 === '') return '';
    if (fast) {
      var quick = fast(Number(v1), Number(v2));
      if (quick !== null) return quick;
    }
    // Slow path, and the one that produces CoolProp's error messages.
    var result = cp.PropsSI(output, name1, Number(v1), name2, Number(v2), fluid);
    // PropsSI signals failure with a non-finite value; surface CoolProp's own message.
    if (!isFinite(result)) throw new Error(cp.get_global_param_string('errstring'));
    return result;
  }
  if (!isRange1 && !isRange2) return evaluate(value1, value2);
  var shape = isRange1 ? value1 : value2;
  return shape.map(function (row, i) {
    return row.map(function (_, j) {
      return evaluate(isRange1 ? value1[i][j] : value1, isRange2 ? value2[i][j] : value2);
    });
  });
}

/**
 * Evaluates CoolProp's Props1SI: a property that needs no state, such as "Tcrit",
 * "pcrit", "molar_mass" or "Ttriple".
 *
 * @param {string} output Output key, e.g. "Tcrit".
 * @param {string} fluid Fluid name, e.g. "R1234yf".
 * @return {number} The output in SI units.
 */
function PROPS1SI(output, fluid) {
  var cp = coolprop_();
  prepareFluid_(cp, fluid);
  var result = cp.Props1SI(String(output), String(fluid));
  if (!isFinite(result)) throw new Error(cp.get_global_param_string('errstring'));
  return result;
}

/**
 * Evaluates CoolProp's HAPropsSI (humid air). Same range rules as PROPSSI, with three inputs.
 *
 * @param {string} output Output key, e.g. "W", "B", "H".
 * @param {string} name1 First input key, e.g. "T".
 * @param {number|Array<Array<number>>} value1 First input value(s), SI units.
 * @param {string} name2 Second input key, e.g. "P".
 * @param {number|Array<Array<number>>} value2 Second input value(s), SI units.
 * @param {string} name3 Third input key, e.g. "R".
 * @param {number|Array<Array<number>>} value3 Third input value(s), SI units.
 * @return {number|Array<Array<number>>} The output in SI units, shaped like the range input.
 */
function HAPROPSSI(output, name1, value1, name2, value2, name3, value3) {
  var cp = coolprop_();
  var shape = null;
  [value1, value2, value3].forEach(function (v) {
    if (!Array.isArray(v)) return;
    if (shape && (v.length !== shape.length || v[0].length !== shape[0].length)) {
      throw new Error('range inputs must have the same shape');
    }
    shape = shape || v;
  });
  function at(v, i, j) { return Array.isArray(v) ? v[i][j] : v; }
  function evaluate(a, b, c) {
    if (a === '' || b === '' || c === '') return '';
    var result = cp.HAPropsSI(output, name1, Number(a), name2, Number(b), name3, Number(c));
    if (!isFinite(result)) throw new Error(cp.get_global_param_string('errstring'));
    return result;
  }
  if (!shape) return evaluate(value1, value2, value3);
  return shape.map(function (row, i) {
    return row.map(function (_, j) {
      return evaluate(at(value1, i, j), at(value2, i, j), at(value3, i, j));
    });
  });
}

/**
 * Lists every fluid this library provides, loaded or not.
 *
 * @return {Array<Array<string>>} One fluid name per row.
 */
function COOLPROP_FLUIDS() {
  return availableFluids_().map(function (name) { return [name]; });
}

/**
 * Returns the CoolProp version and the source commit this library was built from.
 *
 * @return {Array<Array<string>>} Rows of [label, value].
 */
function COOLPROP_VERSION() {
  return [['CoolProp version', coolprop_().get_global_param_string('version')],
          ['source commit', COOLPROP_BUILD_.sha],
          ['built', COOLPROP_BUILD_.date]];
}

/**
 * Times a cold start and 1000 evaluations inside this execution.
 *
 * @return {Array<Array>} Rows of [label, value]; times in milliseconds.
 */
function COOLPROP_BENCH() {
  var t0 = Date.now();
  var cp = coolprop_();
  var t1 = Date.now();
  prepareFluid_(cp, 'Helium');  // not built in; loading it counts toward the first call
  var h = cp.PropsSI('H', 'T', 4.5, 'P', 101325, 'Helium');
  var t2 = Date.now();
  var temperatures = [];
  for (var j = 0; j < 1000; j++) temperatures.push([4.5 + j * 0.01]);
  PROPSSI('H', 'T', temperatures, 'P', 101325, 'Helium');
  var t3 = Date.now();
  return [['CoolProp version', cp.get_global_param_string('version')],
          ['instantiate ms', t1 - t0], ['load Helium + first PropsSI ms', t2 - t1],
          ['1000-cell range PROPSSI ms', t3 - t2], ['H(He, 4.5 K, 1 atm) J/kg', h]];
}

var STATES_ = {};  // fluid name -> AbstractState, reused within one execution

// Each C++ exception that reaches JS leaks about 3 kB of the 64 kB wasm stack (and some
// heap), and the module fails after a few dozen. PropsSI catches its exceptions inside C++
// and leaks nothing, so after this many fast-path exceptions in one execution, every cell
// goes through PropsSI. Executions do not share a module, so the count starts over.
var FAST_PATH_MAX_EXCEPTIONS_ = 5;
var fastPathExceptions_ = 0;

/**
 * Returns a function (x1, x2) -> value that evaluates one cell through a reused
 * AbstractState, or null when this formula must go through PropsSI. PropsSI builds and
 * discards an AbstractState on every call (about 150 us in this build); reusing one costs
 * about 10-30 us. The returned function gives null for any cell it cannot evaluate, and
 * the caller then uses PropsSI for that cell, which also supplies the error message.
 *
 * Mixtures, imposed phases and backends other than HEOS always use PropsSI.
 *
 * @param {Object} cp The CoolProp module.
 * @param {string} output Output key.
 * @param {string} name1 First input key.
 * @param {string} name2 Second input key.
 * @param {string} fluid Fluid string as passed to PropsSI.
 * @return {?function(number, number): ?number} The evaluator, or null.
 */
function fastEvaluator_(cp, output, name1, name2, fluid) {
  if (fastPathExceptions_ >= FAST_PATH_MAX_EXCEPTIONS_) return null;
  var text = String(fluid), name = text, sep = text.indexOf('::');
  if (sep >= 0) {
    if (text.slice(0, sep) !== 'HEOS') return null;  // case-sensitive, as in PropsSI
    name = text.slice(sep + 2);
  }
  if (/[&\[|]/.test(name) || own_(COOLPROP_FLUID_INDEX_.mixtures, name)) return null;
  // Imposed phases ("P|liquid") are PropsSI-only; get_parameter_index would throw.
  if (/\|/.test(String(output) + String(name1) + String(name2))) return null;
  var state, outputKey, pair, swapped;
  try {
    // Input order depends only on the keys, so resolve it once with marker values.
    var resolved = cp.generate_update_pair(String(name1), 1, String(name2), 2);
    if (resolved.pair === cp.input_pairs.INPUT_PAIR_INVALID) return null;
    pair = resolved.pair;
    swapped = resolved.value1 === 2;
    outputKey = cp.get_parameter_index(String(output));
    state = STATES_[name] || (STATES_[name] = cp.factory('HEOS', name));
  } catch (e) {
    fastPathExceptions_++;
    return null;
  }
  return function (x1, x2) {
    if (fastPathExceptions_ >= FAST_PATH_MAX_EXCEPTIONS_) return null;
    try {
      if (swapped) state.update(pair, x2, x1); else state.update(pair, x1, x2);
      var value = state.keyed_output(outputKey);
      return isFinite(value) ? value : null;
    } catch (e) {
      fastPathExceptions_++;
      return null;
    }
  };
}
