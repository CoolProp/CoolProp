import Module from './coolprop.js'
// Keep the wasm exports so the failed-call test below can read the stack pointer
// and probe the heap directly.
var wasmExports = null;
const origInstantiate = WebAssembly.instantiate;
WebAssembly.instantiate = (...a) => origInstantiate(...a).then(r => { wasmExports = (r.instance || r).exports; return r; });
var coolprop = await Module();
WebAssembly.instantiate = origInstantiate;

// Test basic functions
console.log('32 F in K:', coolprop.F2K(32.0));
console.log('NBP of water in K:', coolprop.PropsSI('T','P',101325,'Q',0,'Water'));

var Tnbp = coolprop.PropsSI('T','P',101325,'Q',0,'Water');
if (Tnbp < 373.124 || Tnbp > 373.125){
  console.error("NBP is invalid");
  process.exit(1);
}

// Test AbstractState
console.log("Testing AbstractState...");
try {
    // Correct way to use the factory function exposed globally or on Module
    var AS = coolprop.factory("HEOS", "Water");
    console.log("Backend name:", AS.backend_name());

    // Test update
    console.log("Updating state to P=101325 Pa, Q=0");
    AS.update(coolprop.input_pairs.PQ_INPUTS, 101325, 0);

    // Test property accessors
    var T = AS.T();
    console.log("T:", T);
    if (Math.abs(T - 373.124) > 0.1) {
        console.error("AbstractState T is invalid");
        process.exit(1);
    }

    console.log("P:", AS.p());
    console.log("rhomolar:", AS.rhomolar());
    console.log("rhomass:", AS.rhomass());
    console.log("hmolar:", AS.hmolar());
    console.log("smolar:", AS.smolar());
    console.log("cpmolar:", AS.cpmolar());
    console.log("viscosity:", AS.viscosity());
    console.log("conductivity:", AS.conductivity());

    // Test parameters enum usage
    console.log("T (via keyed_output):", AS.keyed_output(coolprop.parameters.iT));
    console.log("P (via keyed_output):", AS.keyed_output(coolprop.parameters.iP));

    // Test phases enum
    console.log("Phase (enum value):", coolprop.phases.iphase_twophase.value);

    // Test specific functions
    console.log("Critical T:", AS.T_critical());
    console.log("Gas constant:", AS.gas_constant());
    console.log("Molar mass:", AS.molar_mass());

    // Clean up if necessary (JS GC handles it mostly, but for C++ objects...)
    AS.delete();

    console.log("AbstractState tests passed!");

} catch (e) {
    console.error("AbstractState test failed:", e);
    process.exit(1);
}

// Test mixture composition. Setters take a native JS array; getters return
// a native JS array. Cross-check against PropsSI with explicit composition.
console.log("Testing set_mole_fractions on a binary mixture...");
try {
    var ASmix = coolprop.factory("HEOS", "Methane&Ethane");
    if (!ASmix.using_mole_fractions()) {
        console.error("HEOS mixture should report using_mole_fractions() === true");
        process.exit(1);
    }
    ASmix.set_mole_fractions([0.4, 0.6]);
    ASmix.update(coolprop.input_pairs.PT_INPUTS, 1e6, 250);

    var rho = ASmix.rhomass();
    var rhoRef = coolprop.PropsSI('D', 'P', 1e6, 'T', 250, 'HEOS::Methane[0.4]&Ethane[0.6]');
    console.log("mixture rhomass (set_mole_fractions):", rho);
    console.log("mixture rhomass (PropsSI ref):       ", rhoRef);
    if (Math.abs(rho - rhoRef) > 1e-8 * Math.abs(rhoRef)) {
        console.error("set_mole_fractions did not produce a state matching PropsSI reference");
        process.exit(1);
    }

    // Round-trip the composition through get_mole_fractions(). Returns a
    // native JS Array; read with [i].
    var got = ASmix.get_mole_fractions();
    console.log("mixture composition round-trip:", got);
    if (!Array.isArray(got) || got.length !== 2) {
        console.error("get_mole_fractions should return a JS Array of length 2; got", got);
        process.exit(1);
    }
    if (Math.abs(got[0] - 0.4) > 1e-12 || Math.abs(got[1] - 0.6) > 1e-12) {
        console.error("get_mole_fractions did not round-trip composition");
        process.exit(1);
    }

    ASmix.delete();
    console.log("set_mole_fractions test passed!");
} catch (e) {
    console.error("set_mole_fractions test failed:", e);
    process.exit(1);
}

// Sanity-check that enum entries added in the binding-coverage follow-up
// resolve (catches accidental drops if these enums are edited later).
console.log("Testing enum coverage...");
try {
    var enumProbes = [
        ["parameters.iQmass",                  coolprop.parameters.iQmass],
        ["input_pairs.QmassT_INPUTS",          coolprop.input_pairs.QmassT_INPUTS],
        ["input_pairs.PQmass_INPUTS",          coolprop.input_pairs.PQmass_INPUTS],
        ["input_pairs.DmolarQmass_INPUTS",     coolprop.input_pairs.DmolarQmass_INPUTS],
        ["backend_families.INVALID_BACKEND_FAMILY", coolprop.backend_families.INVALID_BACKEND_FAMILY],
        ["backend_families.SVDSBTL_BACKEND_FAMILY", coolprop.backend_families.SVDSBTL_BACKEND_FAMILY],
    ];
    for (var i = 0; i < enumProbes.length; i++) {
        var name = enumProbes[i][0], v = enumProbes[i][1];
        if (v === undefined || v === null || !Number.isFinite(v.value)) {
            console.error("enum entry missing or non-numeric:", name, "=", v);
            process.exit(1);
        }
        console.log("  " + name + " =", v.value);
    }
    console.log("Enum coverage test passed!");
} catch (e) {
    console.error("Enum coverage test failed:", e);
    process.exit(1);
}

// Test the build_phase_envelope -> get_phase_envelope_data round-trip.
// get_phase_envelope_data returns a plain JS object whose fields are
// native Arrays — read with .length and [i].
console.log("Testing phase envelope round-trip...");
try {
    var ASenv = coolprop.factory("HEOS", "Methane&Ethane");
    ASenv.set_mole_fractions([0.5, 0.5]);
    ASenv.build_phase_envelope("");
    var env = ASenv.get_phase_envelope_data();

    var nT = env.T.length;
    var np = env.p.length;
    console.log("envelope points: T=" + nT + ", p=" + np);
    if (nT < 5 || np !== nT) {
        console.error("envelope returned too few points or T/p size mismatch:", nT, np);
        process.exit(1);
    }
    // Sample the middle point; both must be finite and in plausible ranges
    // for Methane&Ethane.
    var Tmid = env.T[Math.floor(nT/2)];
    var pmid = env.p[Math.floor(np/2)];
    console.log("envelope mid-point: T=" + Tmid + " K, p=" + pmid + " Pa");
    if (!(Number.isFinite(Tmid) && Tmid > 50 && Tmid < 400)) {
        console.error("envelope mid-T out of plausible range:", Tmid);
        process.exit(1);
    }
    if (!(Number.isFinite(pmid) && pmid > 1 && pmid < 1e8)) {
        console.error("envelope mid-p out of plausible range:", pmid);
        process.exit(1);
    }

    ASenv.delete();
    console.log("Phase envelope test passed!");
} catch (e) {
    console.error("Phase envelope test failed:", e);
    process.exit(1);
}

// Test derivative bindings. The point is to exercise each binding's signature
// end-to-end against real backend code; tolerances are loose.
console.log("Testing derivative bindings...");
try {
    var ASd = coolprop.factory("HEOS", "Water");

    // first_partial_deriv: dH/dT|P at single-phase point should equal Cp_molar.
    ASd.update(coolprop.input_pairs.PT_INPUTS, 1e6, 300);
    var dHdT = ASd.first_partial_deriv(coolprop.parameters.iHmolar,
                                       coolprop.parameters.iT,
                                       coolprop.parameters.iP);
    var cp = ASd.cpmolar();
    console.log("dH/dT|P:", dHdT, " cp_molar:", cp);
    if (!Number.isFinite(dHdT) || Math.abs(dHdT - cp) > 1e-6 * Math.abs(cp)) {
        console.error("first_partial_deriv(H,T,P) should equal cpmolar");
        process.exit(1);
    }

    // first_saturation_deriv: dp/dT along the saturation line, Clausius-Clapeyron > 0.
    ASd.update(coolprop.input_pairs.PQ_INPUTS, 101325, 0);
    var dpsatdT = ASd.first_saturation_deriv(coolprop.parameters.iP,
                                             coolprop.parameters.iT);
    console.log("dp/dT|sat at NBP:", dpsatdT);
    if (!(Number.isFinite(dpsatdT) && dpsatdT > 0)) {
        console.error("first_saturation_deriv(P,T) should be positive at the NBP");
        process.exit(1);
    }

    // first_two_phase_deriv_splined: smooth two-phase derivative; just check finite.
    // x_end is the upper bound of the spline region; backend requires Q < x_end.
    ASd.update(coolprop.input_pairs.PQ_INPUTS, 1e5, 0.05);
    var dDdh_spl = ASd.first_two_phase_deriv_splined(coolprop.parameters.iDmolar,
                                                    coolprop.parameters.iHmolar,
                                                    coolprop.parameters.iP,
                                                    0.1);
    console.log("d rho_molar / dh |P (splined, Q=0.05, x_end=0.1):", dDdh_spl);
    if (!Number.isFinite(dDdh_spl)) {
        console.error("first_two_phase_deriv_splined returned non-finite");
        process.exit(1);
    }

    ASd.delete();
    console.log("Derivative bindings test passed!");
} catch (e) {
    console.error("Derivative bindings test failed:", e);
    process.exit(1);
}

// Reuse one AbstractState instead of calling PropsSI per state (PropsSI builds
// and discards an AbstractState on every call).  get_parameter_index and
// generate_update_pair resolve the input keys and the update pair with
// CoolProp's own logic, so the result must match PropsSI for the same inputs,
// whichever order the inputs are given in.
console.log("Testing AbstractState reuse via generate_update_pair...");
try {
    // The pair and values come back in the order update() expects: PT_INPUTS
    // takes p first, so T-before-P must be swapped and P-before-T left alone.
    var gTP = coolprop.generate_update_pair("T", 300, "P", 1e5);
    var gPT = coolprop.generate_update_pair("P", 1e5, "T", 300);
    for (var g of [gTP, gPT]) {
        if (g.pair.value !== coolprop.input_pairs.PT_INPUTS.value || g.value1 !== 1e5 || g.value2 !== 300) {
            console.error("generate_update_pair should give PT_INPUTS, 1e5, 300; got",
                          g.pair.value, g.value1, g.value2);
            process.exit(1);
        }
    }
    // A second pair, so the order check does not rest on PT_INPUTS alone:
    // HmassP_INPUTS takes h first.
    var gHP = coolprop.generate_update_pair("P", 1e6, "Hmass", 2e6);
    if (gHP.pair.value !== coolprop.input_pairs.HmassP_INPUTS.value || gHP.value1 !== 2e6 || gHP.value2 !== 1e6) {
        console.error("generate_update_pair(P, Hmass) should give HmassP_INPUTS, 2e6, 1e6; got",
                      gHP.pair.value, gHP.value1, gHP.value2);
        process.exit(1);
    }
    // Two inputs that do not make a pair return INPUT_PAIR_INVALID (no throw).
    var gBad = coolprop.generate_update_pair("T", 300, "T", 310);
    if (gBad.pair.value !== coolprop.input_pairs.INPUT_PAIR_INVALID.value) {
        console.error("generate_update_pair(T, T) should give INPUT_PAIR_INVALID; got", gBad.pair.value);
        process.exit(1);
    }
    // An unknown key must throw a C++ exception, not resolve to some parameter.
    // A JS TypeError would mean the binding itself is missing, so it does not count.
    for (var [name, call] of [["get_parameter_index", () => coolprop.get_parameter_index("NotAKey")],
                              ["generate_update_pair", () => coolprop.generate_update_pair("NotAKey", 1, "P", 1e5)]]) {
        var threw = false;
        try { call(); } catch (e) { threw = !(e instanceof TypeError); }
        if (!threw) {
            console.error(name + " should throw a C++ exception for an unknown key");
            process.exit(1);
        }
    }
    if (coolprop.get_parameter_index("Hmass").value !== coolprop.parameters.iHmass.value) {
        console.error("get_parameter_index('Hmass') should be parameters.iHmass");
        process.exit(1);
    }

    // [output, key1, value1, key2, value2]; one AbstractState for all of them.
    var cases = [
        ["Dmass", "T", 300, "P", 1e5],
        ["Dmass", "P", 1e5, "T", 300],         // swapped input order
        ["Hmass", "P", 101325, "Q", 0.5],      // two-phase
        ["T", "Hmass", 2e6, "P", 1e6],         // HmassP flash
        ["Smass", "P", 2e7, "T", 700],         // supercritical
    ];
    var ASr = coolprop.factory("HEOS", "Water");
    for (var c of cases) {
        var out = coolprop.get_parameter_index(c[0]);
        var up = coolprop.generate_update_pair(c[1], c[2], c[3], c[4]);
        if (up.pair.value === coolprop.input_pairs.INPUT_PAIR_INVALID.value) {
            console.error("no update pair for", c[1], c[3]);
            process.exit(1);
        }
        ASr.update(up.pair, up.value1, up.value2);
        var got = ASr.keyed_output(out);
        var ref = coolprop.PropsSI(c[0], c[1], c[2], c[3], c[4], "Water");
        console.log("  " + c[0] + "(" + c[1] + "=" + c[2] + ", " + c[3] + "=" + c[4] + "): reused AS",
                    got, " PropsSI", ref);
        if (!Number.isFinite(got) || !Number.isFinite(ref) || Math.abs(got - ref) > 1e-10 * Math.abs(ref)) {
            console.error("reused AbstractState does not match PropsSI");
            process.exit(1);
        }
    }
    ASr.delete();
    console.log("AbstractState reuse test passed!");
} catch (e) {
    console.error("AbstractState reuse test failed:", e);
    process.exit(1);
}

// A C++ exception that escapes into JS used to leave the wasm stack pointer where
// the throw left it (~3 KB per failed update(), 64 KiB stack) and leak the
// exception; a few dozen failures later every call crashed with "memory access
// out of bounds" (COO-231).  exception_guard.js restores the stack, frees the
// exception and rethrows a plain Error.  Without it this loop crashes.
console.log("Testing that failed calls do not exhaust the wasm stack...");
try {
    if (!coolprop.PropsSI.__coolpropGuarded || !coolprop.F2K.__coolpropGuarded || !coolprop.AbstractState.prototype.update.__coolpropGuarded) {
        console.error("exception_guard.js is not installed (PropsSI / F2K / AbstractState.update unguarded)");
        process.exit(1);
    }
    if (!wasmExports || typeof wasmExports.emscripten_stack_get_current !== "function" || typeof wasmExports.malloc !== "function") {
        console.error("could not reach the wasm exports needed to measure the stack and heap");
        process.exit(1);
    }
    var stackPtr = () => wasmExports.emscripten_stack_get_current();
    var heapProbe = () => { var a = wasmExports.malloc(1 << 20); wasmExports.free(a); return a; };
    var ASx = coolprop.factory("HEOS", "Water");
    var bad = [
        ["update below the melting line", () => ASx.update(coolprop.input_pairs.PT_INPUTS, 1e5, -5)],
        ["unknown key", () => coolprop.generate_update_pair("NotAKey", 1, "P", 1e5)],
    ];
    for (var [label, call] of bad) {
        // Stack first, over few enough calls that a leak cannot yet overrun the
        // 64 KiB stack (an overrun can hang rather than crash).
        var sp0 = stackPtr();
        for (var i = 0; i < 10; i++) { try { call(); } catch (e) {} }
        if (stackPtr() !== sp0) {
            console.error(label + ": wasm stack pointer moved by", sp0 - stackPtr(), "bytes over 10 failed calls");
            process.exit(1);
        }
        var heap0 = heapProbe();
        for (var i = 0; i < 2000; i++) {
            var err = null;
            try { call(); } catch (e) { err = e; }
            if (!(err instanceof Error) || "excPtr" in err || !err.message) {
                console.error(label + ": expected a plain Error with a message; got", err);
                process.exit(1);
            }
        }
        // A freed exception leaves the heap flat; a leaked one (~127 B) moves a 1 MiB
        // probe by ~250 KB over 2000 calls.  Embind's string-argument copies
        // (32 B per unknown-key call, not fixed) stay under the bound.
        var heapGrowth = heapProbe() - heap0;
        if (heapGrowth > 100000) {
            console.error(label + ": heap grew by", heapGrowth, "bytes over 2000 failed calls");
            process.exit(1);
        }
        console.log("  2000 x " + label + ": heap growth", heapGrowth, "B; last message:", JSON.stringify(err.message));
    }
    // A number thrown from JS before entering wasm (here by toString() while embind
    // formats its argument TypeError) is not a C++ exception pointer and must pass
    // through as is, not be read as one ("memory access out of bounds").
    for (var v of [12345, 2147483647]) {
        var thrown = null;
        try { coolprop.F2K({ toString() { throw v; } }); } catch (e) { thrown = e; }
        if (thrown !== v) {
            console.error("a number thrown from JS came back as", thrown, "instead of", v);
            process.exit(1);
        }
    }
    ASx.update(coolprop.input_pairs.PT_INPUTS, 1e5, 300);
    var rhoAfter = ASx.rhomass();
    var rhoPropsSI = coolprop.PropsSI("Dmass", "P", 1e5, "T", 300, "Water");
    console.log("  after 4000 failures: AbstractState rho", rhoAfter, " PropsSI rho", rhoPropsSI);
    if (!(Math.abs(rhoAfter - 996.5563403889) < 1e-8 && Math.abs(rhoPropsSI - 996.5563403889) < 1e-8)) {
        console.error("state after many failed calls is wrong");
        process.exit(1);
    }
    ASx.delete();
    console.log("Failed-call stack test passed!");
} catch (e) {
    console.error("Failed-call stack test failed:", e);
    process.exit(1);
}

// specify_phase / unspecify_phase: an imposed single phase skips the phase
// determination of the flash and must give the same state where it is right.
console.log("Testing specify_phase / unspecify_phase...");
try {
    var AS = coolprop.factory("HEOS", "Propane&Butane");
    AS.set_mass_fractions([0.8, 0.2]);
    var PT = coolprop.input_pairs.PT_INPUTS;
    var cases = [  // [p, T, phase that holds there]
        [80e5, 250, coolprop.phases.iphase_supercritical],   // above the cricondenbar
        [80e5, 550, coolprop.phases.iphase_supercritical],
        [10e5, 250, coolprop.phases.iphase_liquid],          // subcooled liquid
        [10e5, 400, coolprop.phases.iphase_gas],             // superheated vapour
    ];
    for (var c of cases) {
        AS.update(PT, c[0], c[1]);
        var h0 = AS.hmass();
        AS.specify_phase(c[2]);
        AS.update(PT, c[0], c[1]);
        var h1 = AS.hmass();
        AS.unspecify_phase();
        if (!(Math.abs(h1 - h0) <= 1e-9 * Math.abs(h0))) {
            console.error("imposed phase changed the state at", c[0], c[1], h0, h1);
            process.exit(1);
        }
    }
    // after unspecify_phase the flash finds the phase again: two-phase inside the envelope
    AS.update(PT, 10e5, 310);   // bubble 305.8 K, dew 313.4 K
    var Q = AS.Q();
    if (!(Q > 0 && Q < 1)) {
        console.error("unspecify_phase did not restore the phase determination, Q =", Q);
        process.exit(1);
    }
    AS.delete();
    console.log("specify_phase test passed!");
} catch (e) {
    console.error("specify_phase test failed:", e);
    process.exit(1);
}

// The guard must already be in place inside a caller's own onRuntimeInitialized,
// the older way to wait for the module, not only after `await Module()`.
console.log("Testing that calls inside onRuntimeInitialized are guarded...");
try {
    var initResult = null;
    await Module({
        onRuntimeInitialized() {
            var AS = this.factory("HEOS", "Water");
            try {
                AS.update(this.input_pairs.PT_INPUTS, 1e5, -5);
                initResult = "no error thrown";
            } catch (e) {
                initResult = (e instanceof Error && !("excPtr" in e) && e.message) ? "ok" : e;
            }
            AS.delete();
        },
    });
    if (initResult !== "ok") {
        console.error("failed update inside onRuntimeInitialized: expected a plain Error with a message; got", initResult);
        process.exit(1);
    }
    console.log("onRuntimeInitialized guard test passed!");
} catch (e) {
    console.error("onRuntimeInitialized guard test failed:", e);
    process.exit(1);
}
