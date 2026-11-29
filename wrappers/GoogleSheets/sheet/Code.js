// CoolProp custom functions for this spreadsheet, backed by the CoolProp Apps Script library.
//
// Sheets looks for custom functions only in the spreadsheet's own script, not in
// libraries, so each function here forwards to the library (userSymbol "CoolProp" in
// appsscript.json, which pins the library version). See
// http://www.coolprop.org/coolprop/wrappers/GoogleSheets/index.html
//
// Each formula runs separately and pays a start-up cost of a second or two, so put many
// values in one formula over a range rather than one formula per cell.

/**
 * Evaluates CoolProp's PropsSI. value1 and value2 may each be a single value or a range;
 * two ranges must have the same shape. Blank input cells give blank outputs.
 *
 * @param {string} output Output key, e.g. "H", "D", "T".
 * @param {string} name1 First input key, e.g. "T".
 * @param {number|Array<Array<number>>} value1 First input value(s), SI units.
 * @param {string} name2 Second input key, e.g. "P".
 * @param {number|Array<Array<number>>} value2 Second input value(s), SI units.
 * @param {string} fluid Fluid name, e.g. "Water", "R134a" or "R32[0.5]&R125[0.5]".
 * @return {number|Array<Array<number>>} The output in SI units, shaped like the range input.
 * @customfunction
 */
function PROPSSI(output, name1, value1, name2, value2, fluid) {
  return CoolProp.PROPSSI(output, name1, value1, name2, value2, fluid);
}

/**
 * Evaluates CoolProp's Props1SI: a property that needs no state, e.g. "Tcrit", "pcrit",
 * "molar_mass".
 *
 * @param {string} output Output key, e.g. "Tcrit".
 * @param {string} fluid Fluid name, e.g. "R1234yf".
 * @return {number} The output in SI units.
 * @customfunction
 */
function PROPS1SI(output, fluid) {
  return CoolProp.PROPS1SI(output, fluid);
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
 * @customfunction
 */
function HAPROPSSI(output, name1, value1, name2, value2, name3, value3) {
  return CoolProp.HAPROPSSI(output, name1, value1, name2, value2, name3, value3);
}

/**
 * Lists the fluids CoolProp provides.
 *
 * @return {Array<Array<string>>} One fluid name per row.
 * @customfunction
 */
function COOLPROP_FLUIDS() {
  return CoolProp.COOLPROP_FLUIDS();
}

/**
 * Returns the CoolProp version and the source commit of the library this sheet uses.
 *
 * @return {Array<Array<string>>} Rows of [label, value].
 * @customfunction
 */
function COOLPROP_VERSION() {
  return CoolProp.COOLPROP_VERSION();
}
