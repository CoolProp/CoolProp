// Loading for the CoolProp Apps Script library: the gzipped wasm, and fluids on demand.
//
// Apps Script compiles every script file of a library at the start of every execution, at
// roughly 0.17 s per MB, so as little as possible ships as script:
//   - the wasm is stored gzipped (coolprop_wasm_NN.js) and unpacked by coolpropWasmBytes_;
//   - only Water and Air (needed by humid air) are built in. Every other fluid is fetched
//     from the CoolProp repository at the exact commit this library was built from
//     (COOLPROP_BUILD_.sha, so the data cannot change under a library version), and kept
//     in CacheService for six hours.
// fluid_index.js (generated) maps every name, alias and CAS number CoolProp accepts to the
// fluid's canonical name and its file in dev/fluids.

var FLUID_URLS_ = [
  'https://cdn.jsdelivr.net/gh/CoolProp/CoolProp@{sha}/dev/fluids/{file}.json',
  'https://raw.githubusercontent.com/CoolProp/CoolProp/{sha}/dev/fluids/{file}.json'
];
var FLUID_CACHE_SECONDS_ = 21600;     // CacheService maximum
var FLUID_CACHE_MAX_CHARS_ = 100000;  // CacheService limit per value
var LOADED_FLUIDS_ = null;            // canonical names already in CoolProp, this execution

/** Looks up an own property only, so names like "constructor" find nothing. */
function own_(map, key) {
  return Object.prototype.hasOwnProperty.call(map, key) ? map[key] : undefined;
}

/**
 * Returns the wasm binary, unpacked from the gzipped base64 parts.
 * Called by the Emscripten glue (make_gs.py replaces its embedded base64 with this call).
 *
 * @return {Uint8Array} The wasm bytes.
 */
function coolpropWasmBytes_() {
  var gz = Utilities.base64Decode(COOLPROP_WASM_GZ_PARTS_.join(''));
  var wasm = Utilities.ungzip(Utilities.newBlob(gz, 'application/x-gzip')).getBytes();
  return new Uint8Array(wasm);  // Apps Script bytes are signed; Uint8Array wraps them
}

/**
 * Splits a CoolProp fluid string into component names: drops a backend prefix
 * ("HEOS::"), splits mixtures on "&", drops mole fractions ("R32[0.5]"), and expands
 * predefined mixtures ("R404A.mix").
 *
 * @param {string} fluidString As passed to PropsSI.
 * @return {Array<string>} Component names (possibly aliases or CAS numbers); empty for
 *     backends whose fluids do not come from dev/fluids.
 */
function fluidComponents_(fluidString) {
  var s = String(fluidString);
  var sep = s.indexOf('::');
  if (sep >= 0) {
    // Exact match: CoolProp's backend names are case-sensitive.
    var backend = s.slice(0, sep);
    if (backend !== 'HEOS' && backend !== 'BICUBIC&HEOS' && backend !== 'TTSE&HEOS') return [];
    s = s.slice(sep + 2);
  }
  var components = [];
  s.split('&').forEach(function (part) {
    var name = part.replace(/\[[^\]]*\]$/, '').trim();
    components = components.concat(own_(COOLPROP_FLUID_INDEX_.mixtures, name) || [name]);
  });
  return components;
}

/**
 * Makes sure every component of fluidString is loaded into CoolProp. Names the index does
 * not know are left alone, so CoolProp reports its own error for them.
 *
 * @param {Object} cp The CoolProp module.
 * @param {string} fluidString As passed to PropsSI.
 */
function prepareFluid_(cp, fluidString) {
  if (!LOADED_FLUIDS_) {
    LOADED_FLUIDS_ = {};
    cp.get_global_param_string('FluidsList').split(',').forEach(function (name) {
      LOADED_FLUIDS_[name] = true;
    });
  }
  fluidComponents_(fluidString).forEach(function (component) {
    var name = own_(COOLPROP_FLUID_INDEX_.keys, component);
    if (!name || own_(LOADED_FLUIDS_, name)) return;
    cp.add_fluids_as_JSON('HEOS', '[' + fluidJson_(name) + ']');
    LOADED_FLUIDS_[name] = true;
  });
}

/**
 * Returns one fluid's JSON, from the cache or downloaded at this build's commit.
 *
 * @param {string} name Canonical fluid name.
 * @return {string} The fluid's JSON.
 * @throws {Error} If no source could provide it.
 */
function fluidJson_(name) {
  var file = COOLPROP_FLUID_INDEX_.files[name];
  var cache = CacheService.getScriptCache();
  var key = 'coolprop-fluid:' + COOLPROP_BUILD_.sha + ':' + file;
  try {
    var cached = cache.get(key);
    if (cached) {
      var bytes = Utilities.base64Decode(cached);
      return Utilities.ungzip(Utilities.newBlob(bytes, 'application/x-gzip')).getDataAsString('UTF-8');
    }
  } catch (e) {
    // A cache that fails or holds a bad entry only costs a download.
  }
  var failures = [];
  for (var i = 0; i < FLUID_URLS_.length; i++) {
    var url = FLUID_URLS_[i].replace('{sha}', COOLPROP_BUILD_.sha)
      .replace('{file}', encodeURIComponent(file));
    try {
      var response = UrlFetchApp.fetch(url, {muteHttpExceptions: true});
      if (response.getResponseCode() !== 200) {
        failures.push(url + ': HTTP ' + response.getResponseCode());
        continue;
      }
      var json = JSON.stringify(JSON.parse(response.getContentText('UTF-8')));  // minify
      if (JSON.parse(json).INFO.NAME !== name) {
        failures.push(url + ': not the data for ' + name);
        continue;
      }
      var packed = Utilities.base64Encode(
        Utilities.gzip(Utilities.newBlob(json, 'application/json')).getBytes());
      if (packed.length <= FLUID_CACHE_MAX_CHARS_) {
        try {
          cache.put(key, packed, FLUID_CACHE_SECONDS_);
        } catch (e) {
          // A full cache only costs a download next time.
        }
      }
      return json;
    } catch (e) {
      failures.push(url + ': ' + e.message);
    }
  }
  throw new Error('Could not download CoolProp data for ' + name + '. ' + failures.join('; '));
}

/**
 * Lists every fluid this library can provide, loaded or not.
 *
 * @return {Array<string>} Canonical fluid names, sorted.
 */
function availableFluids_() {
  return Object.keys(COOLPROP_FLUID_INDEX_.files).sort();
}
