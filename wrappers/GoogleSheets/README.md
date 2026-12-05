# CoolProp for Google Sheets

CoolProp as custom functions in Google Sheets: `PROPSSI`, `PROPS1SI`, `HAPROPSSI`,
`COOLPROP_FLUIDS` and `COOLPROP_VERSION`. User documentation is
`Web/coolprop/wrappers/GoogleSheets/index.rst`. This file is for maintainers.

## How it fits together

- **The library** (`library/`, plus files `build.sh` generates) is one Apps Script
  project, "CoolProp". It holds CoolProp compiled to WebAssembly and the functions'
  implementation. It is published as an Apps Script library.
- **The sheet script** (`sheet/Code.js`) lives in each spreadsheet. Sheets looks for custom
  functions only in the spreadsheet's own script, so these are one-line functions that
  forward to the library. The manifest, written by `sheet/make_manifest.py`, pins a
  library version.
- **The template spreadsheet** holds the sheet script. Users make a copy of it.

There is no Marketplace add-on. Test deployments of an Editor add-on do not register
custom functions, and a public listing is a permanent commitment with a Google review.
The library route has neither.

## Why it is built this way

These are measurements from a real spreadsheet (COO-227, 2026-11-29).

- **Apps Script compiles every script file of the project and its libraries at the start
  of every execution, at about 0.17 s per MB.** A spike that shipped all fluids as script
  (12.6 MB) spent 2.1 s of a 3.4 s run on this. So:
  - the wasm is stored gzipped (`make_gs.py`; 5.2 MB of wasm becomes about 2 MB of
    script) and unpacked with `Utilities.ungzip`;
  - only Water and Air (which humid air needs) are built in. `Loader.js` downloads any
    other fluid's JSON on first use, from jsDelivr (falling back to
    raw.githubusercontent.com), at the exact commit the library was built from. It is
    kept in `CacheService` for six hours.
- **`PropsSI` builds and throws away an AbstractState on every call**: about 150 µs in
  this build, against about 15 µs to reuse one. A range `PROPSSI` resolves the input pair
  once and updates one cached AbstractState per cell, falling back to `PropsSI` for any
  cell it cannot evaluate (and for mixtures), so errors are CoolProp's own. 1000 cells took
  17 ms in a real sheet.
- **`-O2`, not `-Oz`**: `PropsSI` is 2.5 times faster and loading a fluid 2.7 times faster.
  The extra wasm costs little once it is gzipped.
- Each formula is its own execution and pays a full cold start. Users should give one
  formula a range rather than writing one formula per cell; the user docs say so.

Measured with library version 1 (2026-12-02), one formula over 136 cells of R1234yf: 4.1 s
on the first run, which downloads the fluid, then 2.2-2.5 s with it cached. The spike that
built every fluid in took 3.4 s. The cached run is still well above the 0.7 s that script
compilation and Apps Script's own start-up account for; where the rest goes is not
measured yet (COO-234).

## Build and test

Requires an activated emsdk (Emscripten 7.0.1), Node and Python 3.

```bash
source <emsdk>/emsdk_env.sh
wrappers/GoogleSheets/build.sh <work_dir> --reference
node wrappers/GoogleSheets/test_library.cjs <work_dir>
```

`build.sh` writes the library to `<work_dir>/library`. With `--reference` it also builds
the same commit with every fluid built in, to `<work_dir>/reference`. That build is never
deployed; it is the test oracle.

`test_library.cjs` runs both in bare V8 contexts that have only what Apps Script has. It
emulates `Utilities`, `UrlFetchApp` (serving `dev/fluids` from the checkout) and
`CacheService`. It checks:

- every fluid against the reference build;
- mixtures, incompressibles, humid air, `PROPS1SI`, aliases, CAS numbers and backend
  prefixes;
- the range fast path against `PropsSI`, cell by cell;
- error messages;
- that every fluid fits in the cache;
- the fallback host, and a clear error when no host answers.

CI (`.github/workflows/sheets_builder.yml`) runs both steps and uploads the library as the
`GoogleSheets` artifact, which the release file drop collects.

`build.sh` refuses to build when `dev/fluids` differs from HEAD, because the library would
download the committed data, not the local data.

## Release

Run this from a clean checkout of `master` or a release tag, as the Google account that
owns the projects:

```bash
npm install -g @google/clasp && clasp login      # and enable the Apps Script API at
                                                 # https://script.google.com/home/usersettings
wrappers/GoogleSheets/build.sh <work_dir> --reference
wrappers/GoogleSheets/release.sh <work_dir>
```

`release.sh`:

1. checks that the build is of a clean HEAD, runs `test_library.cjs` on it, and checks
   that HEAD is on CoolProp/CoolProp's `master` or tagged there (fluids are downloaded at
   that commit, so it must stay on GitHub);
2. checks that every fluid downloads from jsDelivr at that commit, which also warms the
   CDN;
3. pushes the library and creates a library version described as
   "CoolProp <version> (<commit>)";
4. pins the template spreadsheet to that version.

Apps Script numbers versions itself (1, 2, 3, ...), so the description and
`COOLPROP_VERSION()` carry the CoolProp version. Existing users' sheets keep their pinned
version until they change it.

The first time, `release.sh --init` creates the library project and the template
spreadsheet and writes their IDs to `deploy.json`; commit that file. Then share both
"anyone with the link can view" in Google Drive, as the script prints. clasp cannot do
that step.
