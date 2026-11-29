// Tests the CoolProp Apps Script library built by build.sh, in bare V8 contexts that have
// only what Apps Script has: no crypto, performance, TextDecoder, atob, fetch, process or
// require. Apps Script services the library uses are emulated:
//   Utilities     with Node's zlib, returning signed bytes as Apps Script does;
//   UrlFetchApp   serving dev/fluids from this checkout, checking the URL names the
//                 commit the library was built from; a host can be marked down;
//   CacheService  one script cache shared by all executions, with the 100 kB value limit.
// Each "execution" is a fresh context, as each Apps Script execution is.
//
// The oracle is <work_dir>/reference: the same commit built with every fluid built in, so
// results must agree to the last bit or nearly (rtol 1e-12), with no download involved.
//
// Usage: node test_library.cjs <work_dir>     (build.sh <work_dir> --reference first)
// Exits non-zero on any failed check.
'use strict';
const fs = require('fs');
const path = require('path');
const vm = require('vm');
const zlib = require('zlib');

const work = process.argv[2];
if (!work) {
  console.error('usage: node test_library.cjs <work_dir>');
  process.exit(2);
}
const repo = path.resolve(__dirname, '..', '..');
const libraryDir = path.join(work, 'library');
const referenceDir = path.join(work, 'reference');

// ---- Apps Script emulation ------------------------------------------------------------
const toSigned = (buf) => Array.from(buf, (b) => (b > 127 ? b - 256 : b));
const toBuffer = (bytes) => Buffer.from(bytes.map((b) => b & 255));
function blob(bytes) {
  return { getBytes: () => bytes.slice(), getDataAsString: () => toBuffer(bytes).toString('utf8') };
}
const Utilities = {
  base64Decode: (s) => toSigned(Buffer.from(s, 'base64')),
  base64Encode: (bytes) => toBuffer(bytes).toString('base64'),
  newBlob: (data) => blob(typeof data === 'string' ? toSigned(Buffer.from(data, 'utf8')) : data),
  gzip: (b) => blob(toSigned(zlib.gzipSync(toBuffer(b.getBytes())))),
  ungzip: (b) => blob(toSigned(zlib.gunzipSync(toBuffer(b.getBytes())))),
};

const net = { calls: [], down: new Set(), sha: null };
function response(code, text) {
  return { getResponseCode: () => code, getContentText: () => text };
}
const UrlFetchApp = {
  fetch(url) {
    net.calls.push(url);
    const host = new URL(url).host;
    if (net.down.has(host)) return response(503, '');
    if (!url.includes(net.sha)) throw new Error(`URL does not pin the build commit: ${url}`);
    const m = url.match(/\/dev\/fluids\/([^/]+)\.json$/);
    const file = m && path.join(repo, 'dev', 'fluids', decodeURIComponent(m[1]) + '.json');
    if (!file || !fs.existsSync(file)) return response(404, '');
    return response(200, fs.readFileSync(file, 'utf8'));
  },
};
const NO_NETWORK = { fetch(url) { throw new Error(`reference build must not download: ${url}`); } };

const cacheStore = new Map();
const CacheService = {
  getScriptCache: () => ({
    get: (key) => (cacheStore.has(key) ? cacheStore.get(key) : null),
    put: (key, value) => {
      if (value.length > 100000) throw new Error('Argument too large: value');
      cacheStore.set(key, value);
    },
  }),
};

/** Starts a fresh execution of the project in dir; returns an evaluator for expressions. */
function execution(dir, urlFetch) {
  const context = vm.createContext({ console, Utilities, UrlFetchApp: urlFetch, CacheService });
  for (const f of fs.readdirSync(dir).filter((f) => f.endsWith('.js')).sort().reverse()) {
    vm.runInContext(fs.readFileSync(path.join(dir, f), 'utf8'), context, { filename: f });
  }
  return (expr) => vm.runInContext(expr, context);
}

// ---- checks ---------------------------------------------------------------------------
let failures = 0;
function check(label, ok, detail) {
  console.log(`${ok ? 'ok  ' : 'FAIL'} ${label}${detail === undefined ? '' : ': ' + detail}`);
  if (!ok) failures++;
}
const close = (a, b, rtol) => a === b || Math.abs(a - b) <= rtol * Math.abs(b);
function raises(run, expr) {
  try { run(expr); return null; } catch (e) { return String(e.message || e); }
}

const lib = execution(libraryDir, UrlFetchApp);
const ref = execution(referenceDir, NO_NETWORK);
for (const name of ['crypto', 'performance', 'TextDecoder', 'atob', 'fetch', 'process', 'require']) {
  if (lib(`typeof ${name}`) !== 'undefined') throw new Error(`sandbox has ${name}`);
}
net.sha = lib('COOLPROP_BUILD_.sha');
check('build records a commit', /^[0-9a-f]{40}$/.test(net.sha), net.sha);

let t = Date.now();
lib('coolprop_()');
const tInstantiate = Date.now() - t;
check('version rows', lib('COOLPROP_VERSION()')[1][1] === net.sha);
check('gzipped wasm instantiates; only Water and Air built in',
      lib("coolprop_().get_global_param_string('FluidsList')").split(',').sort().join() === 'Air,Water');

const fluids = lib('availableFluids_()');
const refFluids = ref("coolprop_().get_global_param_string('FluidsList')").split(',').sort();
check('COOLPROP_FLUIDS lists every fluid in dev/fluids', JSON.stringify(fluids) === JSON.stringify(refFluids),
      `${fluids.length} vs ${refFluids.length}`);
check('COOLPROP_FLUIDS rows', lib('COOLPROP_FLUIDS()').length === fluids.length);

// Every fluid, all loaded into one execution, against the reference.
let worst = 0;
const differing = [];
t = Date.now();
for (const name of fluids) {
  const q = JSON.stringify(name);
  const Tc = ref(`PROPS1SI("Tcrit", ${q})`), pc = ref(`PROPS1SI("pcrit", ${q})`);
  const args = `"H","T",${1.1 * Tc},"P",${0.5 * pc},${q}`;
  const a = lib(`PROPSSI(${args})`), b = ref(`PROPSSI(${args})`);
  const rel = Math.abs(a - b) / Math.abs(b);
  worst = Math.max(worst, rel);
  if (!close(a, b, 1e-12)) differing.push(`${name}: ${a} vs ${b}`);
  if (lib(`PROPS1SI("Tcrit", ${q})`) !== Tc) differing.push(`${name}: Tcrit differs`);
}
const tAllFluids = Date.now() - t;
check(`all ${fluids.length} fluids match the reference build (worst rel. diff ${worst.toExponential(1)})`,
      differing.length === 0, differing.join('; ') || undefined);
check('one download per fluid not built in', net.calls.length === fluids.length - 2, `${net.calls.length} downloads`);
check('every fluid fits in the cache', cacheStore.size === fluids.length - 2, `${cacheStore.size} cached`);

// A new execution finds the fluid in the cache.
let callsBefore = net.calls.length;
const again = execution(libraryDir, UrlFetchApp);
const h1 = again('PROPSSI("H","T",300,"P",101325,"R1234yf")');
check('cached fluid needs no download', net.calls.length === callsBefore);
check('cached fluid gives the same value', h1 === ref('PROPSSI("H","T",300,"P",101325,"R1234yf")'), h1);

// Fallback host, then no host at all.
cacheStore.clear();
net.down.add('cdn.jsdelivr.net');
callsBefore = net.calls.length;
const fallback = execution(libraryDir, UrlFetchApp);
check('falls back to raw.githubusercontent.com',
      fallback('PROPSSI("H","T",300,"P",101325,"Krypton")') === ref('PROPSSI("H","T",300,"P",101325,"Krypton")') &&
      net.calls.slice(callsBefore).some((u) => u.includes('raw.githubusercontent.com')));
net.down.add('raw.githubusercontent.com');
const offline = execution(libraryDir, UrlFetchApp);
const offlineError = raises(offline, 'PROPSSI("H","T",300,"P",101325,"Neon")');
check('no host: clear error', /Could not download CoolProp data for Neon/.test(offlineError || ''), offlineError);
check('no host: built-in fluids still work', offline('PROPSSI("D","T",300,"P",101325,"Water")') ===
      ref('PROPSSI("D","T",300,"P",101325,"Water")'));
net.down.clear();

// Names CoolProp accepts.
const yf = lib('PROPSSI("H","T",300,"P",101325,"R1234yf")');
check('alias', lib('PROPSSI("H","T",300,"P",101325,"R1234YF")') === yf);
check('CAS number', lib('PROPSSI("H","T",300,"P",101325,"754-12-1")') === yf);
check('backend prefix', lib('PROPSSI("H","T",300,"P",101325,"HEOS::R1234yf")') === yf);
check('file name differs from fluid name (R1224yd(Z))',
      lib('PROPS1SI("Tcrit","R1224YDZ")') === ref('PROPS1SI("Tcrit","R1224YDZ")'));

// Mixtures, incompressibles and humid air go through PropsSI and HAPropsSI.
for (const [args, label] of [
  ['"D","T",300,"P",101325,"R32[0.697615]&R125[0.302385]"', 'mixture R32/R125'],
  ['"D","T",250,"P",5e6,"Methane[0.9]&Ethane[0.1]"', 'mixture methane/ethane'],
  ['"H","T",300,"Q",0,"HEOS::Propane[0.5]&Butane[0.5]"', 'mixture with prefix, saturated'],
  ['"D","T",300,"P",101325,"INCOMP::MEG[0.5]"', 'incompressible'],
]) {
  const a = lib(`PROPSSI(${args})`), b = ref(`PROPSSI(${args})`);
  check(label, close(a, b, 1e-12), `${a} vs ${b}`);
}
check('HAPROPSSI', lib('HAPROPSSI("W","T",298.15,"P",101325,"R",0.5)') ===
      ref('HAPROPSSI("W","T",298.15,"P",101325,"R",0.5)'));
const haRange = lib('HAPROPSSI("H","T",[[290],[300]],"P",101325,"R",0.5)');
check('HAPROPSSI range', haRange.length === 2 && haRange[1][0] === ref('HAPROPSSI("H","T",300,"P",101325,"R",0.5)'));

// Range fast path (one reused AbstractState) against PropsSI cell by cell.
const temps = Array.from({ length: 1000 }, (_, i) => [280 + i * 0.1]);
lib(`var TEMPS_ = ${JSON.stringify(temps)};`);
t = Date.now();
const fastRange = lib('PROPSSI("D","T",TEMPS_,"P",101325,"Nitrogen")');
const tRange = Date.now() - t;
const slowMismatch = temps.findIndex(([T], i) =>
  !close(fastRange[i][0], lib(`coolprop_().PropsSI("D","T",${T},"P",101325,"Nitrogen")`), 1e-12));
check('range fast path matches PropsSI', slowMismatch === -1, slowMismatch === -1 ? undefined : `row ${slowMismatch}`);
check('input order P, T', lib('PROPSSI("D","P",101325,"T",300,"Nitrogen")') ===
      lib('PROPSSI("D","T",300,"P",101325,"Nitrogen")'));
const blank = lib('PROPSSI("D","T",[[300],[""]],"P",101325,"Nitrogen")');
check('blank cell gives blank', blank[1][0] === '');
check('bad cell in a range raises CoolProp\'s error',
      (raises(lib, 'PROPSSI("D","T",[[300],[-5]],"P",101325,"Nitrogen")') || '').length > 0);
check('keys that make no input pair raise CoolProp\'s error',
      /pair|input/i.test(raises(lib, 'PROPSSI("D","T",300,"T",400,"Nitrogen")') || ''));
callsBefore = net.calls.length;
check('unknown fluid raises CoolProp\'s error',
      /NotAFluid/.test(raises(lib, 'PROPSSI("H","T",300,"P",101325,"NotAFluid")') || ''));
check('unknown fluid is not downloaded', net.calls.length === callsBefore);
check('mismatched range shapes raise', /same shape/.test(
  raises(lib, 'PROPSSI("D","T",[[300],[310]],"P",[[101325]],"Nitrogen")') || ''));

// Every C++ exception that reaches JS leaks wasm stack (about 3 kB of 64 kB), so a run
// whose fast path fails many cells must stop using it before the module runs out.
const leaky = execution(libraryDir, UrlFetchApp);
const survived = raises(leaky, `
  prepareFluid_(coolprop_(), "Nitrogen");
  var f = fastEvaluator_(coolprop_(), "D", "T", "P", "Nitrogen");
  for (var i = 0; i < 200; i++) f(-5, 101325);
  if (PROPSSI("D","T",300,"P",101325,"Nitrogen") !== ${lib('PROPSSI("D","T",300,"P",101325,"Nitrogen")')}) {
    throw new Error("wrong value after failures");
  }`);
check('200 failing fast-path cells do not exhaust the wasm stack', survived === null, survived || undefined);

const bench = execution(libraryDir, UrlFetchApp)('COOLPROP_BENCH()');
check('COOLPROP_BENCH', bench[4][1] === ref('PROPSSI("H","T",4.5,"P",101325,"Helium")'));

console.log(`\ntiming (ms, Node): instantiate ${tInstantiate}, all ${fluids.length} fluids ${tAllFluids}, ` +
            `1000-cell range ${tRange}`);
console.log(failures ? `${failures} check(s) failed` : 'all checks passed');
process.exit(failures ? 1 : 0);
