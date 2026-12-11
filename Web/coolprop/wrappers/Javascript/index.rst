.. _Javascript:

******************
Javascript Wrapper
******************


Pre-Compiled Binaries
=====================

* Download the precompiled binaries from :sfdownloads:`Javascript`, or the nightly development versions at :sfnightly:`Javascript`. Remember to get both files, ``coolprop.js`` and ``coolprop.wasm``.

* You can load your js file into your website, following the structure of `the example here <https://github.com/CoolProp/CoolProp/blob/master/Web/coolprop/wrappers/Javascript/index.html>`_, which is also included at the above download.

* A live demo of the Javascript library in action can be found in the `Web Thermodynamics Example using CoolProp <https://github.com/dvd101x/web-thermodynamics>`_ repository.


Serving the JS
==============

The .wasm file can cause some problems for hosting emscripten-compiled JS files.  When locally hosting, you need to ensure that the .wasm file extension is served with MIME type ``application/wasm``.  A simple webserver config in Python 3 for testing CoolProp (with proper hosting of the WASM) could read::

    import http.server
    from http.server import BaseHTTPRequestHandler, HTTPServer

    port=8000
    print("Running on port %d" % port)

    http.server.SimpleHTTPRequestHandler.extensions_map['.wasm'] = 'application/wasm'
    httpd = HTTPServer(('localhost', port), http.server.SimpleHTTPRequestHandler)

    print("Mapping \".wasm\" to \"%s\"" %
    http.server.SimpleHTTPRequestHandler.extensions_map['.wasm'])
    httpd.serve_forever()

On Apache, you need to `setup the server appropriately <https://emscripten.org/docs/compiling/WebAssembly.html?highlight=apache#web-server-setup>`_.

Many States: Reuse One AbstractState
====================================

``PropsSI`` builds and throws away an ``AbstractState`` on every call.  With a
Release build of ``coolprop.js`` (as CI builds it) in Node, a water ``PropsSI`` call takes about 0.2 ms, against
15--25 µs to update one ``AbstractState`` that you keep; in a size-optimized (``-Oz``)
build running in Google Apps Script, ``PropsSI`` took about 1 ms per call against
5--25 µs.  When you evaluate many states of the same fluid (a table, a plot, a loop),
build the ``AbstractState`` once and update it.  ``get_parameter_index`` and
``generate_update_pair`` turn ``PropsSI``-style keys into what ``update`` and
``keyed_output`` take, using CoolProp's own logic, so the inputs may come in either
order.  They take plain parameter names such as ``"T"`` or ``"Hmass"``; a ``PropsSI``
phase suffix such as ``"T|liquid"`` is not accepted and throws::

    const coolprop = await Module();
    const AS = coolprop.factory("HEOS", "Water");
    const out = coolprop.get_parameter_index("Dmass");
    for (const T of [300, 350, 400]) {
        // {pair, value1, value2}, already ordered for update(); here PT_INPUTS, p, T
        const up = coolprop.generate_update_pair("T", T, "P", 101325);
        try {
            AS.update(up.pair, up.value1, up.value2);
            console.log(T, AS.keyed_output(out));
        } catch (e) {
            console.log(T, "skipped:", e.message);
        }
    }
    AS.delete();  // free the C++ object; the JS garbage collector does not

If the two keys do not make an input pair, ``up.pair`` is
``coolprop.input_pairs.INPUT_PAIR_INVALID``.  An unknown key makes
``get_parameter_index`` and ``generate_update_pair`` throw.

Imposing the Phase
==================

When you know which phase a state is in, ``specify_phase`` skips the phase
determination of the flash; ``unspecify_phase`` turns it back on.  This matters
most for mixtures, whose PT flash otherwise runs a stability analysis: for
Propane/Butane 0.8/0.2 (mass) above its cricondenbar, a PT flash took about
0.2--0.4 ms without and 12--20 µs with ``iphase_supercritical`` in a Release build
under Node, with the same result.  An imposed phase that does not hold at the state
gives a metastable or failed solution, so impose it only where you know it::

    const AS = coolprop.factory("HEOS", "Propane&Butane");
    AS.set_mass_fractions([0.8, 0.2]);
    AS.specify_phase(coolprop.phases.iphase_supercritical);
    for (const T of [250, 300, 350]) {
        AS.update(coolprop.input_pairs.PT_INPUTS, 80e5, T);
        console.log(T, AS.hmass());
    }
    AS.unspecify_phase();
    AS.delete();

Errors
======

A function or method that fails in CoolProp throws an ordinary JS ``Error`` whose
``message`` is CoolProp's message, so you can catch it and carry on, as in the loop
above.  ``AbstractState.update`` throws for a state it cannot evaluate; ``PropsSI``
does not throw, but returns ``Infinity`` and leaves the message in
``get_global_param_string("errstring")``.  This holds both after ``await Module()``
and inside an ``onRuntimeInitialized`` callback passed to ``Module({...})``.

Before 8.2.0, each caught error left the WebAssembly stack unrestored and leaked the
C++ exception, and after a few dozen of them every call failed with "memory access
out of bounds".

User-Compiled Binaries
======================

Docker
------

We run the emscripten-based builds in a docker container and you can follow `the CI example here <https://github.com/CoolProp/CoolProp/blob/master/.github/workflows/javascript_builder.yml>`_, which is also the script that generates the official downloads.


Linux (deprecated)
------------------
We are following the instructions from `emscripten.org <https://emscripten.org/docs/getting_started/downloads.html>`_ - download the portable emscripten SDK `emsdk` for linux.

1. First download node.js, clang++ and llvm using::

    sudo apt-get install nodejs clang++ llvm

2. Expand the SDK zip file linked above

3. At the console in the folder that contains the file emsdk run the commands::

    emsdk update # This will fetch the list of things to download

    emsdk install latest # This will download and install the full toolchain

4. Go enjoy a nice walk or a cup of coffee - it will be a while

5. Activate the SDK just compiled::

    emsdk activate latest # This will make the file ~/.emscripten with the paths to most of the binaries compiled in SDK

6. Modify the file ``~/.emscripten`` to make NODE_JS path equal to ``which nodejs`` if it doesn't already

7. Make an environmental variable (in ~/.profile) ``export EMSCRIPTEN=/path/to/emsdk`` that points to the folder that contains ``emc++``, ``emcc``, etc.

8. Check out coolprop::

    git clone https://github.com/CoolProp/CoolProp

9. Folder creating::

    mkdir -p build && cd build

10. Build the Javascript module::

     cmake .. -DCOOLPROP_JAVASCRIPT_MODULE=ON -DCMAKE_TOOLCHAIN_FILE=${EMSCRIPTEN}/cmake/Modules/Platform/Emscripten.cmake

Windows (deprecated)
--------------------
1. Download the `EMSDK installer <https://emscripten.org/docs/getting_started/downloads.html>`_, run the web download installer, that will install everything, and get you ready.

2. In the ``%HOME%/.emscripten`` file, make sure that there is only one entry for NODE_JS and it points to the right place.  Mine looks like::

    import os
    SPIDERMONKEY_ENGINE = ''
    LLVM_ROOT='C:/Program Files/Emscripten/clang/e1.21.0_64bit'
    NODE_JS='C:/Program Files/Emscripten/node/0.10.17_64bit/node.exe'
    PYTHON='C:/Program Files/Emscripten/python/2.7.5.3_64bit/python.exe'
    EMSDK_GIT='C:/Program Files/Emscripten/git/1.8.3'
    EMSCRIPTEN_ROOT='C:/Program Files/Emscripten/emscripten/1.21.0'
    V8_ENGINE = ''
    TEMP_DIR = 'c:/users/belli/appdata/local/temp'
    COMPILER_ENGINE = NODE_JS
    JS_ENGINES = [NODE_JS]

3. Open an Emscripten command Prompt (Start->Emscripten->Emscripten command Prompt)

4. Make an environmental variable ``EMSCRIPTEN`` that points to the folder that contains ``emc++``, ``emcc``, etc.

5. Navigate to the root of the source

6. Build the build folder::

    mkdir build && cd build

7. Build the Javascript module::

    cmake ../.. -DCOOLPROP_JAVASCRIPT_MODULE=ON -DCMAKE_TOOLCHAIN_FILE=%EMSCRIPTEN%/cmake/Modules/Platform/Emscripten.cmake
