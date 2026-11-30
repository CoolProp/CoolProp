// Linked with --pre-js (see CMakeLists.txt), so this runs inside the Emscripten
// module factory and can see its internals (stackSave, ___cxa_begin_catch, ...).
// Those are assigned later in the factory, so they are looked up only when
// install() and the guards run, never at load.
//
// Why: with JS-based exception handling (-sDISABLE_EXCEPTION_CATCHING=0), a C++
// exception that escapes an embind call into JS is never cleaned up.  The wasm
// stack pointer is not restored (about 3 KB lost per failed AbstractState.update(),
// out of a 64 KiB stack) and the exception object leaks on the heap.  After a few
// dozen failures the module writes past its stack and crashes (COO-231).
//
// Fix: wrap every embind free function and every class prototype method (not yet:
// class_function statics, .property accessors, bound constructors; none exist today).
// On a throw, restore the stack pointer, end the C++ exception the way a C++ catch
// would (so it is freed), and rethrow a plain JS Error carrying the message.
//
// Not covered: embind copies std::string arguments into malloc'd buffers and frees
// them only after a normal return, so a throwing call with string arguments still
// leaks those copies (14-32 B per call for an unknown key).  They live in embind's
// invoker closure, out of reach from here.
(function () {
    "use strict";

    // The C++ exception's pointer, or 0 if the thrown value is not a C++ exception
    // (for example an embind argument TypeError, thrown before entering wasm).
    // With ASSERTIONS (as CMakeLists.txt builds it) C++ exceptions arrive as
    // CppException, so any other value, including a number thrown from JS (say by
    // an argument's toString() while embind formats a type error), passes through
    // untouched.  Only builds without CppException throw the raw pointer, and there
    // a JS-thrown number cannot be told apart from one.
    function cppExceptionPtr(e) {
        if (typeof CppException === "function") return e instanceof CppException ? e.excPtr : 0;
        return typeof e === "number" ? e : 0;
    }

    function toJsError(e) {
        var ptr = cppExceptionPtr(e);
        if (!ptr) return e;
        var name = e && e.name, message = e && e.message;
        if (typeof message !== "string") {
            var info = getExceptionMessage(ptr);  // [type, message]
            name = info[0];
            message = info[1];
        }
        // Equivalent of catch (...) {}: marks it caught and drops the last reference,
        // which runs the destructor and frees it.  Do not touch ptr after this.
        ___cxa_begin_catch(ptr);
        ___cxa_end_catch();
        var err = new Error(message);
        if (name) err.name = name;
        return err;
    }

    function guard(fn) {
        var guarded = function () {
            var sp = stackSave();
            try {
                return fn.apply(this, arguments);
            } catch (e) {
                stackRestore(sp);
                throw toJsError(e);
            }
        };
        // embind's overload dispatch reads these off the installed function at call time
        if (fn.overloadTable) guarded.overloadTable = fn.overloadTable;
        if (fn.argCount !== undefined) guarded.argCount = fn.argCount;
        guarded.__coolpropGuarded = true;
        return guarded;
    }

    function isClass(v) {
        return typeof v === "function" && v.prototype && Object.getPrototypeOf(v.prototype) !== Object.prototype;
    }

    function install() {
        // Fail at startup, not at the first throw, if this Emscripten build lacks a name.
        var missing = [];
        if (typeof stackSave !== "function") missing.push("stackSave");
        if (typeof stackRestore !== "function") missing.push("stackRestore");
        if (typeof getExceptionMessage !== "function") missing.push("getExceptionMessage");
        if (typeof ___cxa_begin_catch !== "function") missing.push("___cxa_begin_catch");
        if (typeof ___cxa_end_catch !== "function") missing.push("___cxa_end_catch");
        if (missing.length) {
            throw new Error("coolprop exception_guard: missing from this Emscripten build: " + missing.join(", "));
        }
        Object.keys(Module).forEach(function (k) {
            var v = Module[k];
            if (typeof v !== "function" || v.__coolpropGuarded) return;
            if (isClass(v)) {
                // Methods bound with class_<...>.function(); ClassHandle's own
                // delete/clone/... live on the parent prototype and are left alone.
                var proto = v.prototype;
                Object.getOwnPropertyNames(proto).forEach(function (m) {
                    if (m === "constructor") return;
                    var d = Object.getOwnPropertyDescriptor(proto, m);
                    if (typeof d.value === "function" && !d.value.__coolpropGuarded) proto[m] = guard(d.value);
                });
            } else if (v.argCount !== undefined || v.overloadTable) {
                // embind free functions; enums and runtime helpers carry neither.
                Module[k] = guard(v);
            }
        });
    }

    // embind registers everything in the static constructors run by initRuntime(),
    // and doRun() calls Module.onRuntimeInitialized right after it.  Install there,
    // before the caller's own onRuntimeInitialized (passed to Module({...})) runs, so
    // calls made inside it are guarded too.  The caller's `await Module()` resumes
    // in a later microtask, also after this.  It has to be a pre-js: emsdk 4 runs
    // run() before the post-js code, and setting onRuntimeInitialized after it was
    // consumed aborts.
    //
    // If install() throws, `await Module()` rejects on the normal path.  When run()
    // was deferred (setStatus, run dependencies) the promise has already resolved,
    // so the throw only surfaces as an uncaught error; a missing name is a property
    // of the Emscripten build, which CI's normal path catches.
    var userInit = Module["onRuntimeInitialized"];
    Module["onRuntimeInitialized"] = function () {
        // Drop our own property so ASSERTIONS' consumedModuleProp still installs its
        // abort-on-late-assignment trap afterwards, as it would without this file.
        delete Module["onRuntimeInitialized"];
        install();
        if (userInit) return userInit.apply(this, arguments);
    };
})();
