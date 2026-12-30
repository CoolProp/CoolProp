# Design: a Mathematica paclet that calls CoolProp directly

Date: 2026-12-25
Status: revised 2026-12-26 with every proposed item accepted by the maintainer; the plan is in `docs/superpowers/plans/2026-12-25-mathematica-ffi-paclet.md`
Target: 8.3.0
Tracking: [CoolProp/CoolProp#3653](https://github.com/CoolProp/CoolProp/issues/3653), and Linear COO-261 to COO-265
Related: PR [#2085](https://github.com/CoolProp/CoolProp/pull/2085), issues [#2065](https://github.com/CoolProp/CoolProp/issues/2065) and [#2140](https://github.com/CoolProp/CoolProp/issues/2140)

Every choice here was made or accepted by the CoolProp maintainer who leads this work, called "the maintainer" below.

## Why

The current Mathematica wrapper must be compiled by each user for their own Wolfram version. It offers only `PropsSI` and `HAPropsSI`, gives no error text, and is not built or tested in CI. Wolfram's Foreign Function Interface (FFI) can call CoolProp's ordinary shared library, so the new wrapper needs no compiler and no change to CoolProp's C API.

## Goals

- One paclet, named `CoolProp`, for Windows, Linux, and possibly macOS.
- `PropsSI`, `Props1SI`, `HAPropsSI`, `PhaseSI`, information calls, reference states, and a small set of `AbstractState` functions.
- `Quantity` values in and out, and CoolProp's own error and warning text, reported through Wolfram's message system.
- Full help pages in the Wolfram Documentation Center.

## Not in the first version

- Phase envelopes, cubic parameters, and binary interaction parameters.
- Any change to the C API.
- Functions that read or set CoolProp's configuration variables. The C API can't read them, and can't set whole numbers. The tutorials show how to set them with environment variables instead.
- The public Wolfram paclet repository, unless the maintainer asks for it.

## Never

- A copy of the CoolProp library inside the paclet. The paclet always uses a separately installed shared library.
- Support for CoolProp libraries older than 8.1.0. Their users keep the compiled wrapper that came with those versions.

## What would make this a failure

- A wrong number returned with no message: after a failed call, from a bad unit, or from a mismatched C type.
- A crash of the user's Wolfram kernel caused by an argument that could have been checked first.
- A release in which two wrappers are both presented as current.

## Constraints

- `PacletInfo.wl` states Wolfram 13.3 or later. Only 14.2 (RHEL 9) and 15 (Windows) can be tested here. The README and help pages say so.
- macOS is described as untested unless an outside tester confirms it.
- CoolProp 8.1.0 or later is required, and the paclet is tested with 8.1.0 on Windows and 8.2.0 on Linux. The released 8.1.0 file for Linux needs glibc 2.43, so it does not load on RHEL 9. An older library is refused, with a message that points to the compiled wrapper.
- The other maintainers probably can't run Mathematica, so the results they are shown must be readable without it.

## Approaches considered

**How to call CoolProp**
1. FFI, with the shared library installed separately. **Chosen.** No compiler, and one paclet for every system.
2. Extend the compiled LibraryLink wrapper, as PR #2085 does. It needs a build for each system.
3. .NET/Link. It runs outside the kernel, so each call is much slower, and it is awkward outside Windows.

**The old wrapper**
1. Replace it in one release, and remove its code in the last PR. **Chosen.** Master always has a working wrapper.
2. Keep it for one release as deprecated. This leaves two different `CoolProp.dll` files in use.
3. Remove it first. Master has no wrapper if the new work stalls.

**An `AbstractState` in Wolfram**
1. An object, plus named functions that change it. **Chosen.** Each action has its own help page and usage message.
2. An object only, as in `water["Update", ...]`. The actions share one help page.
3. Functions only, as in `ASkeyedOutput[water, "Dmass"]`. This is the wordiest.

## Structure

The paclet goes in `wrappers/Mathematica/CoolProp`, with `Tests` beside it so that tests are not packed.

| File | Purpose |
|---|---|
| `Kernel/CoolProp.wl` | Public functions, usage messages, and options |
| `Kernel/CoolPropFFI.wl` | The only file that touches memory or the library |
| `Kernel/CoolPropPaths.wl` | Finds the library, and keeps saved choices |
| `Kernel/CoolPropUnits.wl` | `Quantity` in and out |
| `Kernel/CoolPropUnitNames.wl` | Unit names, such as `kPa` |

Wolfram still marks FFI as experimental. Keeping every FFI call in one private file means that a change in Wolfram needs a fix in one place. The public functions take and return only ordinary Wolfram expressions.

**Speed and memory**
- State calls reuse one error-code buffer and one text buffer for the whole session, and warning checks reuse another. Making new buffers for each call takes about seven times as long.
- The buffers are cleared before each call. The call and the reading of its buffers can't be interrupted by an abort or by a `Dynamic` update, so one call never sees another's error. The high-level functions are protected in the same way, from before the call until its error or warning has been read. Without that, a call from a scheduled task or a `Dynamic` can start in the middle of another, which then returns the wrong number with no message. The price is that a `Dynamic` or a scheduled task waits for a whole list. That matters for `HAPropsSI` and `PhaseSI`, which need one call for each point: 1,000 points took 0.1 to 0.3 seconds, and 20,000 wet bulb points took 4 seconds. The help pages of both say so. Freeing a state happens at times Wolfram chooses, so it uses its own buffers.
- Lists go to the library as whole `Real64` arrays. They are checked for infinity and other bad values all at once, not one number at a time.

## Finding the library

1. The choice saved with `SetLibrary`.
2. The `COOLPROP_LIBRARY` environment variable.
3. `%APPDATA%\CoolProp\CoolProp.dll` on Windows. On Linux and macOS, `/usr/local/lib`, then the system library folders.

A saved choice or variable that doesn't work gives a message, and is never skipped silently. The library is loaded by full path and confirmed by asking for its version, because the old wrapper's file is also named `CoolProp.dll`. A library older than 8.1.0 is treated as one that doesn't work.

On Linux, the paclet opens the library with the system's `dlopen`, and keeps its symbols private. `ForeignFunctionLoad` shares them instead, so with two copies in one kernel, the kernel crashed when it closed. That was seen on RHEL 9 with Wolfram 14.2. `dlopen` also opens paths with letters outside ASCII, which `ForeignFunctionLoad` can't. On Windows, only those paths need the system's own loader. macOS still uses `ForeignFunctionLoad`, and is not tested.

**One library per kernel, except on Windows.** Even with `dlopen`, Linux merges some C++ data of all the open copies, so the copy opened last does the calculations for all of them. So once a CoolProp library is open, the paclet never opens a different one:

- `SetLibrary` saves the new choice, keeps the library in use, and gives a message that asks for `Quit[]`. It first checks that the file contains CoolProp's function names. The full check, with the version, comes after the restart.
- The search stops at the first library that would need a restart. If the search has already opened a library that is too old, the message is about that one, and says that `SetLibrary` can choose a newer one.
- Links to the same file count as one library.
- macOS is treated like Linux, because it hasn't been tested. Windows keeps each library separate, so `SetLibrary` works at once.

**REFPROP**
- The paclet doesn't look for REFPROP. CoolProp does that itself, in its usual order: the `COOLPROP_REFPROP_ROOT` environment variable, then CoolProp's `ALTERNATIVE_REFPROP_LIBRARY_PATH` and `ALTERNATIVE_REFPROP_PATH` settings, then its defaults. Each of those settings can also be given as an environment variable that starts with `COOLPROP_`. The paclet changes none of this.
- If REFPROP isn't found, a call that asks for it gives CoolProp's error text. Everything else works.

**Don't load CoolProp and RefpropLink in the same kernel**

RefpropLink 2.0, which is planned but not yet released, runs inside the kernel too, and shares one copy of the REFPROP library with CoolProp. In a test with its development branch, a REFPROP state for Water returned the density of CO2 (1.80 instead of 996.56 kg/m^3), with no error, after RefpropLink had looked up CO2. `PropsSI` was right, and CoolProp alone was right with two fluids.

- **The documentation warns users** in the installation and implementation tutorials, the guide, the `AbstractState` page, the README, and the web page.
- **RefpropLink loaded first:** ``Needs["CoolProp`"]`` gives one message and stops. The message says to evaluate `Quit[]`, and then load only one of the two. Nothing of CoolProp is loaded, and the rest of the cell doesn't run (tested).
- **CoolProp loaded first:** CoolProp can't stop RefpropLink from loading. So a state that uses REFPROP checks for RefpropLink at each call, and gives the same message and `$Failed`, not a number. Other states and `PropsSI` keep working.
- RefpropLink would need the same check to refuse in that order. That is a change in the REFPROP-wrappers repository, and isn't part of this work.

## Public functions

The state functions shorten `AbstractState_` to `AS`, and the next letter is always lower case, so `AbstractState_update` becomes `ASupdate`. The Mathcad wrapper's `AS_update` style isn't possible, because Wolfram reads `_` as a pattern.

| Group | Functions |
|---|---|
| Properties | `PropsSI`, `Props1SI`, `HAPropsSI`, `PhaseSI` |
| Information | `GetGlobalParamString` (a list of names comes back as a list), `GetParameterInformation`, `GetFluidParamString` |
| Units | `cpUnits` |
| Setup | `SetReferenceState`, `SetLibrary` |
| States | `AbstractState`, `ASupdate`, `ASprops`, `ASsetFractions`, `ASspecifyPhase`, `ASunspecifyPhase`, `ASlist`, `ASfree` |

`PropsSI` accepts lists of points and sends them to the library in one call, which is much faster than one call for each point. `ASupdate` takes one point, and `ASprops` takes one point or lists. In a list, a point that fails becomes `Missing["Failed"]`, with one message for the call. This is Wolfram's form for a value that isn't there, where Mathcad uses NaN. `ListPlot` leaves such points out.

## Units

- Inputs with units give outputs with units. Plain numbers are SI, and give plain SI numbers. Mixing the two is an error. This is RefpropLink's rule.
- Dimensionless inputs, such as quality, don't count as mixed.
- `Props1SI` has no numeric input, so it returns a `Quantity` unless `SuppressUnits -> True` is given, as in RefpropLink.
- A state follows its most recent `ASupdate`. `ASprops` follows its own inputs.
- Units come from the library's own parameter information. `HAPropsSI` has its own table.
- **Unit names:** Short names, such as `kPa`, `psi`, and `BTU`, are always loaded with the paclet, so a value can be written as `300 K` or `101.325 kPa`. Both `K` and `R` work, and so do `°K` and `°R`. The names are in their own context, ``CoolProp`CoolPropUnitNames` ``, and are not protected, so a user can give one another meaning.
- `K` is Wolfram's own symbol, with rules for when it is multiplied, divided, or raised to a negative power. A positive power, such as `K^2`, is left alone, because it is more likely a variable. A value would appear in the results of `DSolve`, which uses `K[1]`, and a second `K` in the paclet's context would be shown in red in a notebook. The other names are in no other context.
- `°C` and `°F` are not defined, because Wolfram takes 25 times 1 °C as 6853.75 K. The help pages show `Quantity[25, "DegreesCelsius"]`.
- `μP` is the micropoise.
- **`cpUnits`** lets users convert values themselves, for example around `FindRoot` or `Plot`. It works on numbers, lists, and tables.
  - `cpUnits[14.7 psi]` gives a plain number in SI units. `cpUnits[996.56, "Dmass"]` gives a plain number CoolProp's unit for that parameter.
  - The names are those of `PropsSI`. An optional third argument, `HAPropsSI`, uses the humid air names, because some differ: `"V"` is viscosity in one and volume in the other.
  - A plain number stays as it is without a name. A value that already has units, with a name, gives a message and stays as it is.
  - The property functions don't use it. They check all of their inputs together, so that they can find mixed units.

## States

```wolfram
water = AbstractState["HEOS", "Water"];
ASupdate[water, "T" -> 300, "P" -> 101325];
water["Dmass"]                                   (* 996.557 *)
ASupdate[water, "PT_INPUTS", 101325, 300];       (* the same *)
ASprops[water, "T" -> 300, "P" -> 101325, "Dmass"]   (* 996.557, in one step *)
```

- As in the Mathcad wrapper, `ASupdate` takes one input pair, sets the state, and returns the state itself, not a property. `ASprops` takes an input pair and returns values. `water["Dmass"]` reads the current state, like Mathcad's `AS_get`.
- The object hides CoolProp's integer handle, and frees it after the last use. `ASfree` frees it at once. `ASlist` lists the live ones.
- `copy = water` is a second name for the same state, not a copy. The help page says so.
- After a failed update, reading the state gives a message and `$Failed` until an update succeeds. The library itself can return numbers there, with no error: in 8.1.0, a failed update with an enthalpy of 1.*^9 J/kg left a density of 0.073 kg/m^3 to be read. An update that is aborted counts as failed.
- A state from an earlier session, or one that was freed, gives a clear message.
- In a notebook, a state is shown as a summary box with its backend, fluids, and status. Drawing the box never calls the library.
- A state made inside a calculation that is aborted is freed like any other.
- Each parallel kernel needs its own states. A state sent to another kernel gives the same clear message.

**`ASprops`**

```wolfram
ASprops[water, "T" -> 300, "P" -> 101325, "Dmass"]                       (* 996.557 *)
ASprops[water, "T" -> {300, 310}, "P" -> 101325, "Dmass"]                (* {996.557, 993.384} *)
ASprops[water, "T" -> {300, 310}, "P" -> 101325, {"Hmass", "Smass"}]     (* one row for each point *)
ASprops[water, "T" -> {300}, "P" -> {101325}, {"Hmass", "Smass"}]        (* {{h, s}} *)
```

- **Plain inputs** give one property. A list of outputs with plain inputs gives a message that suggests lists of one point.
- **If either input is a list,** the call gives up to 5 properties at each point, also for a list of one point. This does the work of Mathcad's `AS_props_multi`. More than 5 gives a message.
- A list call sends all the points to the library in one call, through `AbstractState_update_and_1_out` for one output, and `AbstractState_update_and_5_out` for more. `AbstractState_update_and_common_out` isn't used, because the 5-output call gave the same results at the same speed.
- Inputs, pair names, and units work as they do in `ASupdate`.
- The library skips a bad point without an error, and an output that can't be calculated also loses the outputs after it. So the paclet repeats any incomplete point by itself. Only what really fails becomes `Missing`, and the message has CoolProp's text.
- After a list, the state counts as new, and needs an `ASupdate` before it is read. Otherwise the user would have to know which point was last. After plain inputs, the state is at that point, and can be read.

**Solvers**
- For `FindRoot`, `NDSolve`, and similar functions, the help pages show one state made outside the solver and updated inside the function, with `_?NumericQ` arguments. `PropsSI` works there too, but reads the fluid name again for every call.

**Inputs**
- Named inputs work in any order. The paclet asks the library for both orders of the pair name, uses the one that exists, and swaps the values if needed. Short names such as `"D"` work.
- CoolProp's own pair names work, with values in the pair's order.
- `"TP_INPUTS"` is refused, with a message that suggests `"PT_INPUTS"` or named inputs. The same applies to any reversed pair name.

**Quality with enthalpy or entropy**
- CoolProp gives the mass and molar versions of these pairs the same text name: `HQ_INPUTS`, `HQmass_INPUTS`, `QS_INPUTS`, and `QmassS_INPUTS`. The library always takes that name as the molar pair. Full names such as `"HmassQ_INPUTS"` and `"HmolarQ_INPUTS"` don't exist in 8.1.0. This is a CoolProp bug, COO-260. A mass value passed with `HQ_INPUTS` is read as J/mol.
- The backends themselves convert between mass and molar inputs: HEOS works in molar values, and IF97 in mass values. So the paclet converts nothing for any other pair. It converts here only because the mass versions of these pairs can't be reached by name.
- With named inputs, the paclet asks for the full name first, such as `HmassQ_INPUTS`. If the library has it, the values are passed unchanged. If not, the paclet uses the shared name, and multiplies a mass value by the molar mass first. So the workaround stops by itself in a library with COO-260 fixed.
- Plain `"H"` and `"S"` mean the mass values, as elsewhere in CoolProp.
- The four shared names take molar values, and the help page says so. The full names work as pair names only in a library that has them. Otherwise the message suggests named inputs.

**Names and indices**
- Users pass text. The paclet looks up each index once for each library and remembers it. Indices change between CoolProp versions, so they are never written in the code.

**Where this differs from the maintainer's low-level calls guide** (`coolprop-ffi-low-level-calls-v2.md`)

| The guide | Here | Why |
|---|---|---|
| CoolProp libraries packed in the paclet | Never | The maintainer's later decision |
| `CoolPropState`, `CloseCoolPropState` | `AbstractState`, `ASfree` | The names the maintainer chose |
| All indices read when the paclet loads | Each one read once, when first used | The paclet must load without a library, and the speed is the same |
| Text or integer keys from users | Text only | Remembered text is as fast. A number that a user saves can mean something else in another CoolProp version, and would give a wrong value with no message. |
| Automated tests on several Wolfram versions | Tests by hand on 14.2 and 15, and outside testers for others | CI is left out for now (see Building and beta testing) |

## Errors

Errors and warnings use the Wolfram message system, and always carry CoolProp's own text.

```wolfram
PropsSI["D", "T", -5, "P", 101325, "Water"]
    CoolProp: <CoolProp's error text>
    $Failed
PropsSI["V", "T", 300, "P", 101325, "R32[0.7]&R125[0.3]"]
    CoolProp Warning: Mixture model for viscosity is highly approximate
    0.0000127532
```

- **Prefix:** CoolProp's own text starts with "CoolProp:" or "CoolProp Warning:", without the name of the function, so that users can tell it from the paclet's own messages. It is still `PropsSI::cplib` or `PropsSI::cpwarn` for `Quiet`, `Check`, and `Off`. This uses ``Internal`$MessageFormatter``, which Wolfram doesn't document. A Wolfram version without it shows the name, and nothing else changes. The paclet's own messages keep the name.
- **Error:** the call gives one message on the function the user called, and returns `$Failed`.
- **The text itself:** `GetGlobalParamString["errstring"]` and `GetGlobalParamString["warnstring"]` give the last error or warning text in full, also inside `Quiet`. Reading a text clears it, as in CoolProp. The paclet keeps its own copy, because showing the message has already cleared CoolProp's, and the C API can't put it back. A list gives the text for its first bad point. A problem the paclet finds itself leaves `"errstring"` empty, so that an old error isn't taken for it.
- **Long texts:** a message shows a text of up to 2,000 characters whole. A longer one is cut in the middle, and the message says to use `GetGlobalParamString["errstring"]` or `GetGlobalParamString["warnstring"]` for all of it. There is room for 1,000,000 bytes. CoolProp drops a text that doesn't fit, and it can't be read again, so the message only says that it was too long to read.
- **Warning:** CoolProp keeps warnings apart from errors. The call gives a `cpwarn` message, and still returns its result. A list call gives one, because CoolProp keeps only the latest warning.
- `Quiet`, `Check`, `Off`, and `$MessageList` work as they do for built-in functions. Nothing is printed, except the text below when the paclet loads, and no error text is returned as a result.
- **Loading in a notebook:** ``Needs["CoolProp`"]`` finds the library, and shows its version and file in a text block. If there is no library, it gives the message that says how to get one, and the paclet still loads. A script or a parallel kernel shows nothing, and finds the library at its first call.
- Problems the paclet finds itself, such as mixed units or no library, use the same system, with their own message names.
- Text from CoolProp is shown exactly as it is, even if it has characters that Wolfram messages treat as special.

Every argument is checked before the library is called. Section 5 of the handoff lists the traps in the C API, such as `PhaseSI` reporting success when it fails. Each one gets a test.

## Tests

- A Python script calls the same library, and its results are the reference. The paclet must agree to 1e-12, relative.
- Every public function has a case, including bad input.
- Units are compared with what the library reports.
- The comparison tool is itself tested by changing one value at a time.
- Tests run with release 8.1.0 on Windows, and 8.2.0 on RHEL 9.

## Building and beta testing

- CI doesn't build or test the paclet for now, and there is no nightly paclet. The free Wolfram Engine license can't be used on GitHub's own runners, because it is tied to a machine.
- Beta testers download the repository, or the branch of a pull request, and build and install the paclet themselves with `Installation.nb`. So that notebook is in PR 1. This needs the Mathematica or Wolfram desktop program, not only the engine.
- `Installation.nb` checks the computer, builds the paclet, removes any earlier one, installs the new one, and runs one example. The earlier paclet is removed only after a build that worked. The check is in `CheckComputer.wls`, which stops with a message if there is no usable library, or if RefpropLink is loaded.
- The version is `0.9.1`, `0.9.2`, and `0.9.3` in the first three PRs, and `1.0.0` in the last, so a tester's report shows what was tested.
- Paclets are always built by the user. No built paclet is published, for testers or with a release.
- Wolfram 13.3 isn't tested here, unless an outside tester has it. Wolfram's container for it needs a license, so it isn't used.

## Documentation

It follows the unreleased RefpropLink 2.0.0 (branch `wolfram/FFI-Refactor` of REFPROP-wrappers): the same folders, page types, main page, palette, and notebooks. All paths are under `CoolProp/`.

| RefpropLink | CoolProp | Contents |
|---|---|---|
| `Tutorials/RefpropLinkOverview` | `Tutorials/CoolPropOverview` | Main page: a table of contents, with links to each section of the tutorials |
| `Tutorials/RefpropLinkInstallation` | `Tutorials/CoolPropInstallation` | Installing the library on each system, finding it, REFPROP, and building and installing the paclet from GitHub |
| `Tutorials/RefpropLinkImplementation` | `Tutorials/CoolPropImplementation` | Names used, getting started, how FFI calls work, lists, errors and warnings, solvers, parallel kernels, configuration variables, and references |
| `Tutorials/RefpropLinkUnits` | `Tutorials/CoolPropUnits` | Units in and out, `SuppressUnits`, temperatures, and the units of each parameter |
| `Tutorials/PureFluids` | `Tutorials/PureFluids` | Fluid information, constants, limits, state points, saturation, and phase |
| `Tutorials/Mixtures` | `Tutorials/Mixtures` | Predefined mixtures, fractions, and what is approximate |
| The two `...LegacyAPI` tutorials | `Tutorials/AbstractStates` | The low-level interface: states, inputs, `ASprops`, fractions, and phase |
| (none) | `Tutorials/HumidAir` | `HAPropsSI` |
| `Guides/RefpropLink` | `Guides/CoolProp` | Every function, in the groups under Public functions |
| `ReferencePages/Symbols/*` | The same | One page for each public function, 18 in all |
| `FrontEnd/Palettes/RefpropLink.nb` | `FrontEnd/Palettes/CoolProp.nb` | Buttons that paste each function, and open the help |
| `Installation.nb` | `Installation.nb`, `CheckComputer.wls` | Check, build, uninstall, and install |
| `ForDevelopers.nb` | `ForDevelopers.nb` | Working from a local copy, and testing changes |
| `README.md`, `Tests/README.md` | The same | |

- Every page starts from the template that Wolfram's Documentation Tools use for a new Symbol, Guide, or Tech Note page, and keeps its stylesheet, styles, and section order. So the pages look like Wolfram's own, and can be edited with the Documentation Tools palette.
- The guide and the pages of the functions in PR 1 come with PR 1, for the testers. PR 2 adds the pages of the state functions, and PR 3 the tutorials.
- Each function page has usage, details, options, Basic Examples, Scope, Possible Issues, related functions, the guide, and the tutorials. Pages also have Applications where there is something to show. Empty template sections are removed.
- Mathcad users get a short table in `AbstractStates` that matches the `AS_` functions there to the ones here.
- `SuppressUnits` is described on the pages that use it, and in the Units tutorial.
- Notes use RefpropLink's colors.
- For each set of pages, the maintainer approves the text in one Markdown file first, then the look of one page, before the rest is made.

## Review plan

1. Open the public GitHub issue (see Tracking), then contact friederikeboehm on PR #2085, and webelcomau on issue #2140 about testing on macOS.
2. The maintainer writes and posts the notes to the other maintainers, and the request for testers, before most of the code is written. Each links to the GitHub issue.
3. Open four PRs. Each works by itself, and merges before the next one opens.

| PR | Contents |
|---|---|
| 1 | Calling layer, library search, properties, units, tests, build script, guide, 10 function pages, `Installation.nb`, and a short README |
| 2 | `AbstractState`, with its function pages |
| 3 | Tutorials, palette, and `ForDevelopers.nb` |
| 4 | Old wrapper removal, and the new web page |

Testers build each PR with `Installation.nb`. Each PR shows the Python results beside the paclet's results, for reviewers without Mathematica. Only the maintainer's approval is needed to merge. The maintainer gets agreement and test results from the other maintainers and from wrapper users, and also approves every post and push first.

PR 4 removes the `COOLPROP_MATHEMATICA_MODULE` block in `CMakeLists.txt`, the FindMathematica download in `cmake/dependencies.cmake`, `CoolPropMathematica.cpp`, `CoolProp.rc.in`, and `example.nb`. It also rewrites `Web/coolprop/wrappers/Mathematica/index.rst`, which says that users of versions before 8.1.0 get the compiled wrapper from the source of their own version. No CI workflow uses any of these. It also sets the version to 1.0.0, and lists Mathematica under "Fully-featured wrappers" on the website.

## Tracking

| Place | Holds |
|---|---|
| Linear | A parent issue, "Mathematica Overhaul", in the project "Build, CI and packaging", with one sub-issue for each PR |
| GitHub | One short public issue: the goal, what changes for users, how to test, which systems need testers, and a checklist that links the PRs |
| This repository | The design and the plan, linked from both |

- The plan is not copied to GitHub, so there is only one version to keep current.
- Each PR body says `Fixes COO-<n>` for its own sub-issue, and "Part of" the GitHub issue. Only PR 4 says `Fixes` for the GitHub issue.
- Automatic sync between Linear and GitHub is not used.

## Tested so far

On Windows, with Wolfram 15 and release 8.1.0, in milliseconds:

| Call | New buffers | Reused buffers |
|---|---:|---:|
| Read one value from a state | 0.110 | 0.016 |
| Read one value, with both warning checks | not measured | 0.032 |
| Update a state | 0.121 | 0.013 |

| 10,000 points of Water, for each point | Milliseconds |
|---|---:|
| `PropsSI`, one call per point (300 points) | 0.156 |
| Update and read, one point at a time, reused buffers (500 points) | 0.027 |
| One list call, one output | 0.009 |
| One list call, five outputs | 0.015 |

- List calls gave the same numbers as single calls, to 2e-16.
- Protecting a call from aborts and `Dynamic` updates added no measurable time.
- `FindRoot` worked through a state.

On Windows, with Wolfram 15 and CoolProp 7.2.1dev (to be repeated with 8.1.0):
- A remembered index makes text as fast as an index (0.112 ms and 0.113 ms per read). Looking it up every time takes 0.146 ms.
- Named inputs reached 35 of the 43 input pairs, in either order. The other 8 are the quality pairs described under Inputs. They share four names.

From Python:
- In release 8.1.0, a list call gives the same results as single calls.
- In release 8.1.0, quality with entropy, at a quality of 0 or 1, gives the right state from a molar value, or from a mass value times the molar mass.
- In release 8.1.0, mixture viscosity and conductivity give a warning text, through `PropsSI` and through a state. Reading the text clears it, and takes under 1 microsecond from Python.
- Quality with enthalpy gave no result for any case tried: CoolProp allows only a quality of 1, and at 300 K it refuses because two temperatures fit. `PropsSI` refuses quality with entropy.

REFPROP and packing, on Windows with Wolfram 15:
- CoolProp 8.1.0 found REFPROP 10 on this PC, and gave the expected density for Water and CO2.
- The conflict with RefpropLink 2.0.0 described under Finding the library, and the refusal to load after it, in a small test paclet.

Not yet tested: the full function table with release 8.1.0, Linux, macOS, Wolfram 13.3 and 14.2, and building the paclet without help pages.

## Left to the implementer

Internal function names, the layout of the unit table, message wording, and how `water["Phase"]` turns the phase into text.
