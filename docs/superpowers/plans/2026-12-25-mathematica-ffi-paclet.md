# Mathematica FFI Paclet Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the compiled Mathematica wrapper with a paclet, `CoolProp`, that calls CoolProp's ordinary shared library.

**Architecture:** One file calls the C API through a table of signatures. Separate files find the library and convert units. The public file holds only user functions, usage messages, and argument checks. Four pull requests, merged one at a time.

**Tech Stack:** Wolfram Language 13.3+ FFI, CoolProp's C API (`include/CoolProp/CoolPropLib.h`), Python 3 `ctypes` for reference results, and the scripts in the `wolfram-paclet` skill.

**Spec:** `docs/superpowers/specs/2026-12-25-mathematica-ffi-paclet-design.md`. "Handoff" below means `handoff-CoolProp-Mathematica-FFI.md`, a local note that isn't in the repository; its section 5 has the tested calling layer and the list of C API traps.

## Global Constraints

- `PacletInfo.wl` says `"WolframVersion" -> "13.3+"`. Use no function or option added after 13.3.
- CoolProp 8.1.0 is the oldest supported library, and the only one tested. Use only C functions in its header.
- No change to the C API. The paclet never contains a CoolProp library. Users build the paclet; no built one is published.
- Public names are exactly those in the spec. State functions are `AS` followed by a lower case letter.
- Every C argument is checked in Wolfram before the call. A failed call gives one Wolfram message, with CoolProp's text, and `$Failed`. A CoolProp warning gives one message, and the result is still returned. Never use `Print`, except for the library's version when the paclet loads in a notebook.
- Never write an input-pair or parameter number in code. Look it up by name, for each library.
- All FFI calls and memory stay in `CoolPropFFI.wl`. Other files pass and receive ordinary Wolfram values.
- Results agree with the Python reference to 1e-12, relative. Don't loosen this.
- At most two Wolfram kernels at once, or one while the maintainer has Mathematica open. Install nothing in the maintainer's setup without asking.
- The maintainer approves every push, PR, post, and merge. No other approval is needed. Push to `origin`; PRs go to `CoolProp/CoolProp`.
- Commits end with `Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>`.
- Prose uses American spelling and the Oxford comma, with no em or en dashes.

## Review Focus

1. A temperature given as a difference (`Quantity[5, "DegreesCelsiusDifference"]`): a message, never 5 K. Task 6.
2. A library path with spaces or accented letters, as in a user name: it loads. Task 3.
3. Fractions inside the fluid name of a state (`"R32[0.7]&R125[0.3]"`): the library says only that the name is unknown, so the message must point to `ASsetFractions`. Task 10.
4. An empty list of points: returns `{}`, with no library call. Task 5.
5. `SetLibrary` while states are open: old states keep using their own library and its numbers. Task 11.
6. RefpropLink in the same kernel, loaded before or after CoolProp: a message, never the other fluid's value. Tasks 4 and 10.
7. A call that is aborted, or interrupted by a `Dynamic` update: no stale value, and no error text from another call. Tasks 2 and 11.

## Files

All paths are under `wrappers/Mathematica/`.

| File | Task |
|---|---|
| `CoolProp/PacletInfo.wl`, `CoolProp/Kernel/CoolPropFFI.wl` | 2 |
| `CoolProp/Kernel/CoolPropPaths.wl` | 3 |
| `CoolProp/Kernel/CoolProp.wl` | 4, 5, 10 to 13 |
| `CoolProp/Kernel/CoolPropUnits.wl` | 6 |
| `CoolProp/BuildPaclet.wls`, `CoolProp/.gitignore`, `README.md` | 7 |
| `CoolProp/Documentation/` | 7b, 14, 15, 16 |
| `CoolProp/Installation.nb` | 8 |
| `CoolProp/ForDevelopers.nb`, `CoolProp/FrontEnd/Palettes/CoolProp.nb` | 15, 16 |
| `Tests/Reference.py`, `Tests/TestFFI.wls`, `Tests/TestPaths.wls`, `Tests/TestCalls.wls`, `Tests/TestUnits.wls`, `Tests/TestStates.wls` | 1 to 6, 10 to 13 |
| `Tests/{Record.wls,Compare.wl,Compare.wls,CompareTest.wls,Project.wl,Cases.wl,Approved.wl}` | 7 |

Every `Test*.wls` prints each test's name before running it, wraps each `Get` in `Check`, and ends with `PASSED: n of n`, where `n` is written in the file. Any other last line is a failure. Each exits with 0 only on a pass.

Commands run from `wrappers/Mathematica/Tests`. Every test uses release 8.1.0:

| System | Library |
|---|---|
| Windows | `%APPDATA%\CoolProp\CoolProp.dll`, from the installer, with `CoolPropLib.h` beside it |
| RHEL 9 | CoolProp 8.2.0, built for glibc 2.28 and later. The 8.1.0 file from SourceForge needs glibc 2.43, and RHEL 9 has 2.34. |

Results can differ between systems by slightly more than 1e-12, so make the reference file on the same computer as the test. CoolProp's Python package can't be used as the library, because it is a Python extension and not the C library.

---

## Before PR 1: tracking

### Task 0: Issues and branch

Posted 2026-12-26: GitHub issue [CoolProp/CoolProp#3653](https://github.com/CoolProp/CoolProp/issues/3653), and Linear COO-261 (parent), COO-262 (PR 1), COO-263 (PR 2), COO-264 (PR 3), and COO-265 (PR 4).

- [x] **Step 1:** After the maintainer approves the text below, create the Linear parent "Mathematica Overhaul" (team CoolProp, project "Build, CI and packaging", label Improvement, priority 3) and four sub-issues.

| Sub-issue | Description |
|---|---|
| Mathematica paclet 1: calling layer, properties, units, and installation notebook | Tasks 1 to 9 |
| Mathematica paclet 2: AbstractState | Tasks 10 to 14 |
| Mathematica paclet 3: help pages and palette | Tasks 15 to 17 |
| Mathematica paclet 4: remove the compiled wrapper, new web page | Tasks 18 to 20 |

- [x] **Step 2:** After the maintainer approves it, open the GitHub issue:

> **[DEV] Wolfram/Mathematica: replace the compiled wrapper with a paclet (testers wanted)**
>
> The current Mathematica wrapper must be compiled for each Wolfram version, and offers only `PropsSI` and `HAPropsSI`. The plan is to replace it with a paclet that calls the ordinary CoolProp shared library through Wolfram's Foreign Function Interface (FFI).
>
> **Features**
> - Needs only the ordinary CoolProp shared library, installed or built, with no changes to the current release.
> - The paclet builds without a compiler, using only the Wolfram desktop program.
> - A built paclet is portable: the same file works on every tested system that Wolfram supports.
> - Neither a new Wolfram version nor a new CoolProp library should need a rebuild.
> - Simplifies the CMake script, and removes the dependency on `FindMathematica`.
> - Adds `Props1SI`, `PhaseSI`, fluid and parameter information, reference states, and the low-level `AbstractState` interface.
> - Accepts and returns `Quantity` values with units, or plain SI numbers.
> - Takes lists of points in one call, which is much faster than one call for each point.
> - Shows CoolProp's own errors and warnings as Wolfram messages, so `Quiet` and `Check` work.
> - Includes help pages, tutorials, and a palette in the Wolfram Documentation Center.
>
> **Requirements and changes for users**
> - Wolfram 13.3 or later and CoolProp 8.1.0 or later are required.
> - Install the CoolProp shared library, then build and install the paclet with the included `Installation.nb` notebook.
> - The compiled wrapper is removed in the same release. For CoolProp before 8.1.0, keep using the compiled wrapper from that version's source.
>
> **CoolProp and RefpropLink**
> RefpropLink 2.0, which is planned but not yet released, will also run inside the Wolfram kernel. It would share one copy of REFPROP with CoolProp, which can give wrong values, so the two can't be used in the same kernel. By the final pull request, CoolProp's load command (`Needs`) will check for RefpropLink, and stop with a message if it is already loaded. A matching check in RefpropLink itself is outside this plan.
>
> **Testers wanted**
> - macOS (Apple silicon or Intel), and Wolfram 13.3 to 14.1 on any system. Windows with Wolfram 15 and RHEL 9 with Wolfram 14.2 will be tested by the developers.
> - The Mathematica or Wolfram desktop program is needed, not only the Wolfram Engine.
> - To test, download the branch of a pull request listed below, open `Installation.nb`, and follow its steps. Each pull request will have a short list of things to try.
> - To volunteer, comment here with your system and Wolfram version.
>
> **Progress**
> - [ ] Properties, units, and installation notebook
> - [ ] `AbstractState`
> - [ ] Help pages
> - [ ] Remove the compiled wrapper, and update the website
>
> Related: #2065, #2085, and #2140.
>
> *Drafted with Claude Code.*

  The Linear parent has this text:

> **Mathematica Overhaul**
>
> Replace the compiled LibraryLink wrapper in `wrappers/Mathematica` with a paclet named `CoolProp` that calls the shared library through Wolfram's FFI. Target release: 8.3.0.
>
> **Features**
> - Needs only the ordinary CoolProp shared library, installed or built, with no changes to the current release.
> - The paclet builds without a compiler, using only the Wolfram desktop program.
> - A built paclet is portable: the same file works on every tested system that Wolfram supports.
> - Neither a new Wolfram version nor a new CoolProp library should need a rebuild.
> - Simplifies the CMake script, and removes the dependency on `FindMathematica`.
> - Adds `Props1SI`, `PhaseSI`, fluid and parameter information, reference states, and the low-level `AbstractState` interface.
> - Accepts and returns `Quantity` values with units, or plain SI numbers.
> - Takes lists of points in one call, which is much faster than one call for each point.
> - Shows CoolProp's own errors and warnings as Wolfram messages, so `Quiet` and `Check` work.
> - Includes help pages, tutorials, and a palette in the Wolfram Documentation Center.
>
> **Scope**
> - Four pull requests, merged one at a time. Each closes one sub-issue.
> - Requires Wolfram 13.3 or later and CoolProp 8.1.0 or later. No change to the C API.
> - Users build the paclet with `Installation.nb`. CI doesn't build or test it.
> - The design and plan are added to `docs/superpowers` in the first pull request.
> - Public issue: https://github.com/CoolProp/CoolProp/issues/3653
>
> **CoolProp and RefpropLink**
> RefpropLink 2.0, which is planned but not yet released, will also run inside the Wolfram kernel. It would share one copy of REFPROP with CoolProp, which can give wrong values, so the two can't be used in the same kernel. By the final pull request, CoolProp's load command (`Needs`) will check for RefpropLink, and stop with a message if it is already loaded. A matching check in RefpropLink itself is outside this plan.

- [x] **Step 3:** Give the maintainer the issue link for their notes to the other maintainers and testers.
- [ ] **Step 4:** Make a worktree from `upstream/master` with branch `wolfram/ffi-paclet-1`. Commit the spec and this plan as its first commit.

---

## PR 1: calling layer, properties, and units

### Task 1: Python reference results

**Files:** Create `Tests/Reference.py`.

**Produces:** `python Reference.py <library> <out.json>`, writing `{"version": str, "cases": [{"id", "function", "args", "value" | "error", "warning" (if any)}]}`. A value that isn't finite is saved as an `"error"` with the library's text.

- [ ] **Step 1:** Write the script with `ctypes`, using `c_long` and `c_double` as in the header. Cover `PropsSI` (Water; `HEOS::R32[0.697615]&R125[0.302385]`; `R410A.mix`; `INCOMP::MEG-20%`; `d(Hmass)/d(T)|P`; a bad temperature, fluid, and output; and viscosity of the R32 and R125 mixture, saving the text of `warnstring` as `"warning"`), `Props1SI`, `HAPropsSI`, `PhaseSI`, `get_parameter_information_string` for every name in `parameter_list`, and a state (`HEOS`, Water, `PT_INPUTS`, 101325, 300) read for `Dmass`, `Hmass`, and `Smass`.
- [ ] **Step 2:** Run the script on the 8.1.0 library. Expected: exit 0, and `D` of Water at 300 K and 101325 Pa is within 1e-9 of `996.5569352652`.
- [ ] **Step 3:** Commit. The JSON is made on each computer, and isn't committed.

### Task 2: Calling layer

**Files:** Create `CoolProp/PacletInfo.wl`, `CoolProp/Kernel/CoolPropFFI.wl`, `Tests/TestFFI.wls`.

**Produces:** context `` CoolProp`CoolPropFFI` `` with `cpCall[library, name, args...]` returning `{value, all arguments after the call}`, `cpSafe[expr]`, `cpFunction[library, name]`, and `$cpSignatures`. Also two faster calls that reuse buffers: `cpState[library, name, args...]`, for `AbstractState_...` functions, called without their last three arguments, which returns `{value, arguments}`, or throws `cpError[code, text]` with the tag `cpTag`; and `cpWarning[library]`, which returns the text of `warnstring`, or `""`.

- [ ] **Step 1:** Write `TestFFI.wls <library> <reference.json>`. Assertions:
  - Every reference value for the functions in the table matches to 1e-12.
  - Every name in `$cpSignatures` loads, and its row matches the declaration in the 8.1.0 `CoolPropLib.h`. The test reads the header and compares argument count and types.
  - An impossible input gives `Indeterminate`, not a number.
  - These give a message and `$Failed`, with no call: a symbol, `1. + I`, `Indeterminate`, text for a number, `2^40` for a `long` on Windows, text with a zero character, too few arguments, and an unknown function.
  - After 20,000 calls with 50,000-byte buffers, `MemoryInUse[]` grows by less than 5 MB over the last 10,000.
  - `cpState` and `cpCall` give the same value and the same error text. After a failed call, the next good `cpState` call reports no error.
  - 5,000 `cpState` reads take less than half the time of 5,000 `cpCall` reads (0.016 and 0.110 ms were measured).
  - A list with infinity, `Indeterminate`, or text in any position is refused. Infinity and NaN written by C come back as `Indeterminate`, at the first, middle, and last positions.
  - Sending and reading back 100,000 numbers takes less than half the time of the handoff's one-at-a-time version.
  - While 20,000 good `cpState` reads run, a `ScheduledTask` that makes failing calls every 10 ms causes no error or wrong value in them. The test fails if the task never ran during the reads.
- [ ] **Step 2:** Run it. Expected: FAILED, because `CoolPropFFI.wl` isn't there.
- [ ] **Step 3:** Create `CoolPropFFI.wl` from handoff section 5, lines 92 to 186, and add these rows, checked against the header:

```wolfram
"get_fluid_param_string"        -> "l  s s c i",
"set_reference_stateS"          -> "i  s s",
"set_reference_stateD"          -> "i  s d d d d",
"AbstractState_set_fractions"   -> "v  l d* l l* c l",
"AbstractState_specify_phase"   -> "v  l s l* c l",
"AbstractState_unspecify_phase" -> "v  l l* c l",
"AbstractState_phase"           -> "i  l l* c l",
"AbstractState_update_and_5_out" -> "v  l l d* d* l l* d* d* d* d* d* l* c l"
```

  Remove `set_config_bool`, which nothing here uses.

  Change the handoff's code in two ways:
  - **Reused buffers.** `cpState` keeps one `"CLong"` and one 1,000,000-byte text buffer, made at the first call. `cpWarning` keeps its own text buffer and name. Before each call, write 0 to the error code and to the first text byte. Read the text only if the code isn't 0. Code 2 means that the text didn't fit, so repeat nothing and report the code. Put the writes, the call, and the reads together inside `AbortProtect[PreemptProtect[...]]`.
  - **Whole arrays.** `put["d*"]` and `get["d*"]` check a list at once: turn it into bytes with `ExportByteArray[..., "Real64"]`, read them as `"UnsignedInteger16"`, and test the exponent bits (32752) of every fourth value. Only if a check fails, look at the numbers one at a time, to name the bad one or replace it with `Indeterminate`.
- [ ] **Step 4:** Create `PacletInfo.wl`: Name `CoolProp`, Version `0.9.1` (`0.9.2` in PR 2, `0.9.3` in PR 3, and `1.0.0` in PR 4), WolframVersion `13.3+`, SystemID `{"Windows-x86-64", "Linux-x86-64", "Linux-ARM64", "MacOSX-x86-64", "MacOSX-ARM64"}`, Creator `The CoolProp developers`, URL `https://github.com/CoolProp/CoolProp`, and a Kernel extension with context `` CoolProp` ``.
- [ ] **Step 5:** Run the test. Expected: `PASSED: n of n`. Commit.
- [ ] **Step 6: Linux.** Ask the maintainer before making a new exchange folder on `R:` from the skill's templates. Send a git bundle, and run `Reference.py` and `TestFFI.wls` on RHEL 9 with Wolfram 14.2. Expected: PASSED. This checks the 8-byte `long`, and whether the library's C++ runtime works beside Wolfram's.

**Pause: show the maintainer both results.**

### Task 3: Finding the library

**Files:** Create `CoolProp/Kernel/CoolPropPaths.wl`, `Tests/TestPaths.wls`.

**Consumes:** `cpCall`, `cpSafe`.

**Produces:** `cpLocate[]` returning `<|"Library" -> path | None, "Problems" -> {{messageTag, args...}...}|>`; `cpCheckLibrary[path]` returning `<|"Version" -> {8, 1, 0}, "Text" -> "8.1.0"|>` or `{messageTag, args...}`; `cpSave[path | None]` returning `True` or `False`; and `$cpSettings`, which tests set before loading.

- [ ] **Step 1:** Write `TestPaths.wls <library>`, using temporary settings only. Assertions:
  - The saved choice beats `COOLPROP_LIBRARY`, which beats the default folder.
  - A saved choice or variable that doesn't work appears in `"Problems"`.
  - A library copied to a folder named `Müller test` is found, and gives its version.
  - A DLL that isn't CoolProp (Windows: `version.dll` from `System32`) gives `cpnotlib`.
  - Version texts `"7.2.1dev"`, `"8.0.0"`, `"8.1.0"`, `"8.2.0dev"`, and `"10.0.0"`: only the first two give `cpold`.
  - A settings file with broken JSON is reported, and isn't overwritten until the next save.
- [ ] **Step 2:** Run it. Expected: FAILED.
- [ ] **Step 3:** Implement. Settings go in `$UserBaseDirectory/ApplicationData/CoolProp/Settings.json`. Default folders are `%APPDATA%\CoolProp` (Windows), and `/usr/local/lib`, `/usr/local/lib64`, `/usr/lib64`, `/usr/lib`, and `/usr/lib/x86_64-linux-gnu` (Linux and macOS). File names are `CoolProp.dll`, `libCoolProp.so`, and `libCoolProp.dylib`. Always load by full path.
- [ ] **Step 4:** Run it. Expected: PASSED. Commit.

### Task 4: Property and information functions, plain numbers

**Files:** Create `CoolProp/Kernel/CoolProp.wl`, `Tests/TestCalls.wls`.

**Produces (public):**

```wolfram
PropsSI[output, name1, value1, name2, value2, fluid]
Props1SI[fluid, output]
HAPropsSI[output, name1, value1, name2, value2, name3, value3]
PhaseSI[name1, value1, name2, value2, fluid]
GetGlobalParamString[name]
GetParameterInformation[name, "Units" | "LongName" | "ShortName" | "IO"]   (* or [name] for an association of all four *)
GetFluidParamString[fluid, name]
SetReferenceState[fluid, state]      SetReferenceState[fluid, T, rhomolar, hmolar0, smolar0]
SetLibrary[path]   SetLibrary[]   SetLibrary[Automatic]      (* choose, open a dialog, forget the choice *)
```

**Produces (private):** `run[symbol, expr]`, which holds `expr`, catches failures, and gives one message on `symbol`; `lib[]`, the library in use, found when the paclet loads in a notebook, and otherwise at first call; and `errorText[]`, which reads `errstring` once with a 1,000,000-byte buffer.

Messages with CoolProp's own text are shown without the function's name, and begin with "CoolProp:" or "CoolProp Warning:" (changed by the maintainer on 2026-12-28; see Errors in the spec). `GetGlobalParamString` gives a list for the names that are lists.

Message texts are defined on `General`, and issued with `Message` on the function the user called: `cplib` (CoolProp's error text), `cpwarn` (CoolProp's warning text), `cparg` (bad argument), `cpnolib` (not found: how to install it, and `SetLibrary`), `cpnotlib`, and `cpold` (8.1.0 or later is needed; for older versions, use the compiled wrapper from that version).

`run` reads `warnstring` with `cpWarning` before the call, to drop any old text, and again after it. If it isn't empty, `run` gives `cpwarn` and returns the result. If the call failed, only `cplib` is given.

- [ ] **Step 1:** Write `TestCalls.wls`. Assertions:
  - Every high-level reference value matches to 1e-12.
  - Every reference error gives exactly one message, containing CoolProp's text, and `$Failed`.
  - Viscosity of the R32 and R125 mixture gives `PropsSI::cpwarn` once, with the reference warning text, and the reference value. The next call, for Water, gives no message.
  - `Check[PropsSI[...bad...], "caught"]` gives `"caught"`. `Quiet` hides both kinds of message without changing the result. `Off[PropsSI::cplib]` hides errors from `PropsSI` only. Nothing is printed.
  - CoolProp text that contains two backquotes, or a word between them, appears unchanged in the message.
  - `PhaseSI["T", -5, "P", 101325, "Water"]` gives `$Failed`, although the library reports success and returns text that starts with `unknown:`.
  - `PropsSI["D", "T", 300, "P", 101325, "Water"]` and the same call with `600/2` equal the call with `300.`.
  - A wrong number of arguments gives `argrx` or a similar message, and `PropsSI["D", "T", x, "P", 101325, "Water"]` gives `cparg`.
  - With a package named `` RefpropLink` `` already loaded, ``Needs["CoolProp`"]`` gives `General::cprefprop` once and aborts. ``Names["CoolProp`*"]`` is then empty, and `$ContextPath` is unchanged. In a clean kernel, it loads with no message.
  - With no library, a call gives `cpnolib` once, and loading the paclet gives nothing.
  - ``Names["CoolProp`*"]`` is exactly the spec's PR 1 names, plus `SuppressUnits`.
- [ ] **Step 2:** Run it. Expected: FAILED.
- [ ] **Step 3:** Implement, with a `::usage` for every public name before `` Begin["`Private`"] ``. Put this check at the top of `CoolProp.wl`, before `BeginPackage`: if `` RefpropLink` `` is in `$Packages`, give `General::cprefprop` (say why, and to evaluate `Quit[]` and then load only one), and call `Abort[]`.
- [ ] **Step 4:** Run it. Expected: PASSED. Commit.

### Task 5: Lists

**Files:** Modify `CoolProp/Kernel/CoolProp.wl`, `Tests/TestCalls.wls`.

`value1` and `value2` of `PropsSI` may be lists of the same length, or one list and one number. `HAPropsSI` and `PhaseSI` accept lists the same way, one library call per point.

- [ ] **Step 1:** Add tests:
  - For each fluid in Task 1, a two-point list equals the two single calls. This includes the derivative, whose name contains the library's own list separator.
  - Temperatures `{300, -5, 310}` give the two reference densities with `Missing["Failed"]` between them, and one message that names point 2 and includes CoolProp's text.
  - If all points fail, each is `Missing["Failed"]`. An unknown fluid or output gives `$Failed`.
  - `{}` gives `{}`, with no library call. Different lengths give `cparg`.
  - 10,000 points take less than a tenth of the time of 10,000 single calls.
- [ ] **Step 2:** Run it. Expected: FAILED on the new tests.
- [ ] **Step 3:** Implement with `PropsSImulti`. Tested on 8.1.0:
  - Pass the backend (`"?"` if the name has no `::`), the rest of the fluid name unchanged as one name, and the fractions `{1.}`. The library reads fractions inside the name itself, so don't parse them.
  - Fill the output array with -1.*^99 first. A bad point comes back as infinity, or unwritten, and with no text. Call the first bad point again with `PropsSI` to get the text.
  - Both dimensions come back as 0 if the whole call failed. If the text is `No outputs were able to be calculated`, every point failed. Anything else is `$Failed`.
- [ ] **Step 4:** Run it. Expected: PASSED. Commit.

**Pause: the maintainer reviews the function names and formats.**

### Task 6: Units

**Files:** Create `CoolProp/Kernel/CoolPropUnits.wl`, `CoolProp/Kernel/CoolPropUnitNames.wl`, `Tests/TestUnits.wls`. Modify `CoolProp/Kernel/CoolProp.wl`.

**Produces:** `cpUnit[library, parameter]`, a Wolfram unit or `None` if dimensionless; `cpHAUnit[name]`; `cpIn[values, units]`, returning `{plain SI numbers, True if units were used}`; and `cpOut[number, unit, used]`.

- [ ] **Step 1:** Write `TestUnits.wls`. Assertions:
  - Every unit text the library reports has a table entry. An unknown one gives `cpunit`.
  - `PropsSI["D", "T", Quantity[26.85, "DegreesCelsius"], "P", Quantity[1, "Atmospheres"], "Water"]` is a `Quantity` in kg/m^3 that matches the plain result to 1e-12.
  - `Quantity` for one input and a plain number for the other gives `cpmixed`, except when the plain one is dimensionless (`"Q"`, `0.5`).
  - `Quantity[5, "DegreesCelsiusDifference"]` as a temperature, and a molar density for `"Dmass"`, give `cpunits`.
  - `d(Hmass)/d(T)|P` with units is in J/(kg K). A second derivative divides by both units.
  - `Props1SI["Water", "Tcrit"]` is a `Quantity`; with `SuppressUnits -> True` it is a plain number.
  - Lists of quantities, and a `QuantityArray`, work. `Missing["Failed"]` stays as it is.
  - Every unit name in the spec, such as `kPa`, is loaded by ``Needs["CoolProp`"]`` and has the right size in SI units. `°K` and `°R` equal `K` and `R`. `°C` and `°F` are not defined. `DSolve` still works, and no name is in two contexts.
  - `cpUnits[x]`, `cpUnits[x, name]`, and `cpUnits[x, name, HAPropsSI]` work as in the spec, and go both ways for every parameter.
  - Every humid air name in the table of `Web/fluid_properties/HumidAir.rst` has an entry in `cpHAUnit`. `"Hda"` is per kilogram of dry air, and `"Hha"` per kilogram of humid air; both are J/kg.
- [ ] **Step 2:** Run it. Expected: FAILED.
- [ ] **Step 3:** Implement. Build each unit once. In the library's texts, `-` alone means dimensionless, but in `Pa-s` and `C-m` it means multiplication. Convert temperatures with `UnitConvert[..., "Kelvins"]`, after refusing difference units.
- [ ] **Step 4:** Run all the tests. Expected: PASSED. Commit.

**Pause: the maintainer tries it in a notebook.**

### Task 7: Recorded cases, build, and README

**Files:** Create the seven comparison files from the skill's `templates/tests`, `CoolProp/BuildPaclet.wls` from the skill's `scripts`, `CoolProp/.gitignore` (one line: `build/`), and `README.md`.

- [ ] **Step 1:** Fill in `Project.wl` (`$paclet = "CoolProp"`, and temporary settings in `beforeLoad`), and `Cases.wl` with a good, a bad, and a units case for every public function.
- [ ] **Step 2:** Run `Record.wls ../CoolProp new.wl`, `Compare.wls new.wl new.wl`, and `CompareTest.wls new.wl`. Expected: all pass. Delete one case and record again. Expected: FAILED, naming the function.
- [ ] **Step 3:** Run `wolframscript -file BuildPaclet.wls` from `CoolProp`, then the skill's `check_paclet.py`. Expected: exit 0 for both. List the files in the `.paclet`. Expected: no `.dll`, `.so`, or `.dylib`. The build script hasn't been tried without help pages. If it fails for that reason, fix the skill's copy too.
- [ ] **Step 4:** Write `README.md`, 150 lines at most: what it is, how to install the library and paclet, that CoolProp before 8.1.0 needs the compiled wrapper from its own version, five examples with real output, how errors and warnings appear, how to run the tests, and what hasn't been tested (13.3, macOS, and Linux on ARM). Say that reference states apply to the whole kernel, that a crash in the library ends the kernel, and that CoolProp and RefpropLink must not be loaded in the same kernel.
- [ ] **Step 5:** Commit. Run every test again on RHEL 9. Expected: PASSED.

### Task 7b: Guide and function pages

The maintainer added this on 2026-12-28, so that testers have help for the functions in PR 1. The tutorials and palette stay in PR 3. PR 2 adds the pages of its own functions.

**Files:** Create `CoolProp/Documentation/English/Guides/CoolProp.nb`, and `CoolProp/Documentation/English/ReferencePages/Symbols/<name>.nb` for `PropsSI`, `Props1SI`, `HAPropsSI`, `PhaseSI`, `GetGlobalParamString`, `GetParameterInformation`, `GetFluidParamString`, `cpUnits`, `SetReferenceState`, and `SetLibrary`. Modify `CoolProp/PacletInfo.wl`.

**Templates:** Every page starts from the template that Wolfram's Documentation Tools use for a new page, in `AddOns/Applications/DocumentationTools/FrontEnd/TextResources` of the Wolfram installation: `FunctionBaseTemplateExt.nb` for symbols, `GuideBaseTemplateExt.nb` for guides, and `TechNoteBaseTemplateExt.nb` for tutorials. A page keeps the template's stylesheet, cell styles, section order, and metadata, with the paclet's name set, so that the maintainer can edit it with the Documentation Tools palette. Don't invent styles or sections.

- [ ] **Step 1:** Write the text of the guide and the 10 pages in one Markdown file, `Documentation-draft.md`, which isn't committed. Calculate each output with the real function. An example that shows a warning is followed by one that hides it with `Quiet`. A table that doesn't list every name is followed by a link to the full list on the CoolProp website. **Pause: the maintainer approves the text.**
- [ ] **Step 2:** Make the guide and the `PropsSI` page from the templates. Add `{"Documentation", "Language" -> "English", "MainPage" -> "Guides/CoolProp"}` to `PacletInfo.wl`, and build. Open both with the Documentation Tools palette, and check that it accepts them as pages of this paclet. **Pause: the maintainer approves the look.**
- [ ] **Step 3:** Make the other pages. Remove empty template sections and `XXXX` placeholders. `SuppressUnits` is described on the `Props1SI` page, and the table of unit names is on the `cpUnits` page until the Units tutorial exists. No page links to a page that doesn't exist yet.
- [ ] **Step 4:** Compare the pages with ``Names["CoolProp`*"]``. Expected: one page for each name, except `SuppressUnits`. Run the skill's link check. Expected: no broken links. Search for `XXXX` and the maintainer's user name. Expected: none. Build and run `check_paclet.py`. Expected: exit 0 for both.
- [ ] **Step 5:** Add the help pages to `README.md`, and commit. Make a PDF of each page for reviewers without Mathematica.

### Task 8: Installation notebook for testers

**Files:** Create `CoolProp/Installation.nb`.

- [ ] **Step 1:** Make `Installation.nb`, with the chapters of RefpropLink's: initialize, build, uninstall any earlier CoolProp paclet (only after a good build), install, and verify. It uses `BuildPaclet.wls`, finds the paclet folder with `NotebookDirectory[]`, and has no saved outputs. The first step stops with a message if RefpropLink is loaded, or no CoolProp library is found.
- [ ] **Step 2:** Run its input cells in order from a script, on a copy in a folder with a space in its name. `MATHEMATICA_USERBASE` and `WOLFRAM_USERBASE` point to a temporary folder, and the script stops if `$UserBaseDirectory` isn't that folder, so the maintainer's setup isn't touched. Expected: the paclet installs, `FindFile` shows that the installed copy loaded, and `PropsSI` gives the reference density. Run it again. Expected: the same, with one version installed.
- [ ] **Step 3:** Repeat step 2 with no library, and with RefpropLink loaded. Expected: one message each, and nothing installed.
- [ ] **Step 4:** Write the steps for testers in `README.md`: download the branch or the repository, install the library, open `Installation.nb`, and report the system, the Wolfram version, and the paclet version. Commit.

**Pause: the maintainer installs with the notebook, as a tester would, on Windows and RHEL 9.**

### Task 9: Pull request 1

- [ ] **Step 1:** Add lessons to `dev/agent-notes.md`: the size of C `long`, infinity from failed calls, `PhaseSI` reporting success, and missing error text in batch calls.
- [ ] **Step 2:** Run the pre-PR review from `CLAUDE.md` with `model: "opus"`. Fix or answer each finding.
- [ ] **Step 3:** Run the local pre-push gate (`cp-gate.sh upstream/master`). Ask the maintainer, then push.
- [ ] **Step 4:** Ask the maintainer, then open the PR upstream, using the `pr-description` skill. Include a short explanation of FFI, a table of Python and paclet results side by side, what the maintainer checked by hand, what wasn't tested, `Fixes COO-<n>` for the sub-issue, and "Part of" the GitHub issue. Say how to build it with `Installation.nb`, and list a few things to try.
- [ ] **Step 5:** Answer CodeRabbit and any reviewers, with the maintainer's approval. Review any later commits as in step 2. The maintainer gets agreement and test results from the other maintainers and wrapper users, and decides when to merge.

---

## PR 2: AbstractState

### Task 10: Creating and freeing states

**Files:** Modify `CoolProp/Kernel/CoolProp.wl`. Create `Tests/TestStates.wls`.

**Produces:** `AbstractState[backend, fluids]`, giving the object `AbstractState[id_String, m_ManagedObject]`; `ASfree[s]`, giving `Null`; `ASlist[]`, giving a list of `<|"Backend", "Fluids", "Status"|>`; and private `asCall[s, name, args...]`, which checks the state, checks for `` RefpropLink` `` in `$Packages` if the backend uses REFPROP, uses `cpState`, and turns `cpError` into `cplib`.

`$states[id]` holds the library, backend, fluids, status (`"New"`, `"Ready"`, or `"Failed"`), and whether the last update used units. It must **not** hold the managed object, or no state would ever be freed. Use `CreateUUID[]` for the id, so that a state saved in a notebook can't match a new one after a restart.

Make the handle and its managed object together inside `AbortProtect`, so that an abort can't lose a handle. The function that frees a state uses `cpCall`, with its own buffers, because Wolfram can run it in the middle of another call.

The object is shown as a summary box (`` BoxForm`ArrangeSummaryBox ``) with the backend, fluids, and status from `$states`. In a script, it prints as `AbstractState[<HEOS, Water>]`.

- [ ] **Step 1:** Write tests:
  - Two water states are independent, and handle 0 works.
  - After `Clear[s]`, `ASlist[]` is empty. The test runs in a script, where `Out` doesn't keep results.
  - `ASfree[s]` twice, or reading a freed state, gives `cpgone` and no crash. So does an object with an unknown id.
  - `AbstractState["HEOS", "R32[0.7]&R125[0.3]"]` gives a message that mentions `ASsetFractions`.
  - An unknown fluid gives `cplib` with CoolProp's text. Creating and freeing 1,000 states leaves none in `ASlist[]`.
  - A state made in a `Module` that is then aborted (`CheckAbort` and `TimeConstrained`) isn't left in `ASlist[]`.
  - `ToBoxes[s]` contains the backend and fluid, doesn't contain the handle, and makes no library call. It also works for a freed state.
  - With REFPROP installed: a REFPROP state for Water gives 996.557 kg/m^3 to 1e-6. After RefpropLink is loaded second, updating or reading that state gives `cprefprop` and `$Failed`, and creating a new one does too. HEOS states and `PropsSI` with `REFPROP::Water` still work. Without REFPROP, the test says that it was skipped, and the count of tests shows it.
- [ ] **Step 2:** Run (expect FAILED), implement, run (expect PASSED), and commit.

### Task 11: Updating and reading

**Produces:** `ASupdate[s, name1 -> value1, name2 -> value2]` and `ASupdate[s, pair, value1, value2]`, both returning `s`, or `$Failed`; and `s[output]`.

- [ ] **Step 1:** Write tests:
  - `"T" -> 300, "P" -> 101325` in either order, and `"PT_INPUTS", 101325, 300`, all give the reference `Dmass`.
  - `"TP_INPUTS"` gives `cppair`, suggesting `"PT_INPUTS"`. So does every other reversed name. An unknown pair, or the same input twice, also gives `cppair`.
  - Every pair name in `input_pair_list` (`src/DataStructures.cpp`) that the library has is reached from names in both orders, and splits into two parameters in only one way.
  - Quality with enthalpy or entropy follows "Quality with enthalpy or entropy" in the spec. For saturated Water at 300 K, `"Q" -> 0` with the reference `Smolar`, and with `Smass`, each give 300 K to 1e-9. So does `"QS_INPUTS"` with `Smolar`. Quantities in J/(kg K) and J/(mol K) give the same state.
  - With the pair lookup replaced by one that knows `QSmass_INPUTS` (as after COO-260), `"Q" -> 0, "Smass" -> s` picks that pair and leaves `s` unchanged. With the real 8.1.0 lookup, it picks `QS_INPUTS` and `s` times the molar mass.
  - `"QSmass_INPUTS"` on a library without it gives `cppair`, suggesting named inputs.
  - For saturated Water vapor at 300 K, `"Q" -> 1, "Hmass" -> h` gives CoolProp's text about two temperatures. On HEOS, the enthalpy in that text is the molar one, with or without COO-260.
  - Viscosity read from an R32 and R125 state gives `cpwarn` on `AbstractState`, and the value.
  - Reading `s["Dmass"]` 5,000 times, with the `warnstring` checks, takes less than the same reads through `cpCall` without them (0.032 and 0.110 ms were measured for the calls alone). If not, show the maintainer the numbers before going on.
  - `FindRoot` for the temperature at 990 kg/m^3 and 101325 Pa, with one state updated inside a `_?NumericQ` function, gives 318.6566 K to 1e-3.
  - A new state read for `"T"` gives `cpnew`, not minus infinity. Read for `"Tcrit"`, it gives a value.
  - After a failed update (400 K and 1.*^12 Pa), every read gives `cpfailed` and `$Failed`. The next good update fixes it. The same applies to `"Hmass" -> 1.*^9, "P" -> 101325`, for which the library itself still gives a density. An update that is aborted also leaves the state failed: set the status to `"Failed"` before the call, and to `"Ready"` after it.
  - With `Quantity` inputs, reads give quantities. After an update with plain numbers, they give plain numbers.
  - `s["Phase"]` gives the text that `PhaseSI` gives, for liquid, gas, two-phase, and each supercritical region.
  - On Windows, after `SetLibrary` changes to a copy of the library in another folder, the old state still updates and reads correctly. Elsewhere, `SetLibrary` asks for a restart, and the old state still works.
- [ ] **Step 2:** Run (expect FAILED). Implement names and pairs as in the spec: ask the library for both orders, then for the shared quality names, and remember each number by library and name. Keep choosing the pair and values separate from calling `AbstractState_update`, so that the choice can be tested with a replaced lookup. `s["Phase"]` uses `AbstractState_phase` and a table of the `phases` values in `DataStructures.h`. Run (expect PASSED), and commit.

### Task 12: Fractions and phase

**Produces:** `ASsetFractions[s, {x1, x2, ...}]`, `ASspecifyPhase[s, "phase_gas"]`, and `ASunspecifyPhase[s]`. Each returns `s`, or `$Failed`.

- [ ] **Step 1:** Write tests: R32 and R125 at 0.697615 and 0.302385 match the high-level mixture density to 1e-12; an update before setting fractions gives CoolProp's text; wrong lengths, and fractions outside 0 to 1, give `cparg`; an unknown phase gives CoolProp's text; and changing fractions or the phase sets the status back to `"New"`, so that old results can't be read.
- [ ] **Step 2:** Run (expect FAILED), implement, run (expect PASSED), and commit.

### Task 13: `ASprops`

**Consumes:** `cpState`, the pair choice from Task 11, and `cpIn` and `cpOut`.

**Produces:** `ASprops[s, name1 -> value1, name2 -> value2, outputs]` and `ASprops[s, pair, value1, value2, outputs]`.

| Inputs | `outputs` | Result |
|---|---|---|
| Both plain | One name | One value |
| Both plain | A list of names | `cparg`, suggesting lists of one point |
| At least one list | One name | A list |
| At least one list | A list of 1 to 5 names | One row for each point |
| At least one list | More than 5 names | `cparg` |

Lists follow the rules in Task 5.

- [ ] **Step 1:** Write tests:
  - Each row of the table, including inputs `{300}` and `{101325}` with five outputs, which give one row of five.
  - Plain inputs give the same as `ASupdate` and a read. The state can then be read at that point.
  - 100 points of Water, with one, two, and five outputs, equal single updates and reads to 1e-12. Both input orders, and `"PT_INPUTS"`, give the same.
  - Plain inputs that fail give `$Failed` and CoolProp's text, and reading the state then gives `cpfailed`.
  - Temperatures `{300, 400, 310}` with pressures `{101325, 1.*^12, 101325}` give `Missing["Failed"]` for point 2 only, and one message that names point 2 and has CoolProp's text.
  - At 300 K and 101325 Pa, as lists of one point, `{"Dmass", "surface_tension", "Hmass"}` gives the density and enthalpy, and `Missing["Failed"]` for the surface tension only. The library itself leaves out the enthalpy too.
  - An unknown output gives `$Failed`. `{}` as an input gives `{}`, with no library call. Different lengths give `cparg`.
  - `Quantity` inputs give quantities. Quality with mass entropy gives the same as `ASupdate`.
  - After a list, reading the state gives `cpnew` until the next `ASupdate`.
  - 10,000 points with one output take less than half the time of 10,000 `ASupdate` calls and reads.
- [ ] **Step 2:** Run (expect FAILED). Implement plain inputs as an update and one read. For lists, use `AbstractState_update_and_1_out` for one output, and `AbstractState_update_and_5_out` for two to five, with the first output repeated in the unused places. Fill the output arrays with -1.*^99 first. The error code stays 0 for bad points, so repeat each point with an unwritten or infinite value by a single update and separate reads. Run (expect PASSED), and commit.

**Pause: the maintainer tries states and lists in a notebook.**

### Task 14: Pull request 2

- [ ] Make a page for each of the eight state functions, and add them to the guide, as in Task 7b. The maintainer approves the text first. The `AbstractState` page carries the warning about RefpropLink.
- [ ] Check that a failed state call also saves its text for `GetGlobalParamString["errstring"]`, and a warning for `"warnstring"`. Add states to `Cases.wl` and `README.md`. Say that `copy = water` isn't a copy, and that each parallel kernel needs its own states. Repeat Task 7 steps 2, 3, and 5, and all of Task 9, on branch `wolfram/ffi-paclet-2` from the updated `upstream/master`.

---

## PR 3: tutorials and palette

The Documentation section of the spec has the list of pages, and matches each one to its RefpropLink page.

### Task 15: Text, and one trial page

- [ ] **Step 1:** Make the tutorials from Wolfram's Tech Note template (see Task 7b), not by copying RefpropLink's notebooks, which still have empty template sections. Read the note colors from RefpropLink's pages (branch `wolfram/FFI-Refactor`), and use the same ones.
- [ ] **Step 2:** Write all page text in one Markdown file, `Documentation-draft.md`, which isn't committed: 8 tutorials. `CoolPropImplementation` includes a state in `FindRoot` and `NDSolve`, with a comparison to `PropsSI`; a grid of points with `ASprops`; separate states in `ParallelTable`; and why CoolProp and RefpropLink can't share a kernel. The installation tutorial carries the same warning as the guide and the `AbstractState` page. `AbstractStates` includes the table for Mathcad users. **Pause: the maintainer approves the text.**
  The installation tutorial also explains how CoolProp finds REFPROP (added by the maintainer on 2026-12-30):
  - CoolProp doesn't read `RPprefix`. On Linux and macOS, `COOLPROP_REFPROP_ROOT` is set to the REFPROP folder, which holds `librefprop.so` or `librefprop.dylib`, `FLUIDS`, and `MIXTURES`. Without it, CoolProp looks in `/opt/refprop`, and predefined mixtures (`.MIX`) don't work. On Windows, the REFPROP installer usually takes care of it.
  - Mathematica started from the desktop may not see a variable that is set in a shell's startup file. On Linux, a file in `~/.config/environment.d` followed by a new login should work, and so should `SetEnvironment` before the first REFPROP call. Neither is tested yet. Test both on RHEL 9 before writing them down.
  - The way to set it for desktop programs on macOS is different, and needs someone with a Mac to test it. Without that, the text says it isn't tested.
  The implementation tutorial has a section on CoolProp's configuration variables (added by the maintainer on 2026-12-30):
  - The paclet has no functions for them, because the C API can't read them, and can't set whole numbers. They are set with environment variables: `COOLPROP_` and the name of the variable, such as `COOLPROP_TABULAR_NX`. Link to the list of names on the Configuration page of the CoolProp website.
  - Values are texts. For true or false, use `True`, `true`, `False`, or `false`. A value that CoolProp can't read, such as `abc` for a whole number, makes every property call fail, with a message that names the variable without `COOLPROP_`. `TRUE` isn't accepted, and `12abc` is read as 12. A misspelled name is ignored without a message.
  - CoolProp reads them only once. Show both ways: in the system's settings before Mathematica starts, and with `SetEnvironment` in a new kernel before ``Needs["CoolProp`"]``. On Windows, setting one after the library has loaded does nothing, and a notebook loads the library during `Needs`. On Linux it may still work until the first property call; test it on RHEL 9. A later change needs `Quit[]`. The example uses a variable that visibly changes a result. Scripts on Windows with CoolProp 8.1.0 confirmed that a variable works when it is set before Mathematica starts, or with `SetEnvironment` before the library loads; that it does nothing after that; and the failure for `abc`. Repeat it in a notebook, and on RHEL 9, before writing it down.
  - Each parallel kernel loads its own library, so check whether it gets a variable that was set with `SetEnvironment` in the main kernel.
  - Say that `COOLPROP_LIST_STRING_DELIMITER` and `COOLPROP_FLOAT_PUNCTUATION` must not be changed, because the paclet splits CoolProp's lists at commas, and CoolProp would no longer read fractions such as `R32[0.7]&R125[0.3]`.
- [ ] **Step 3:** Make `CoolPropOverview`. Change `"MainPage"` to `"Tutorials/CoolPropOverview"` in `PacletInfo.wl`, and build. **Pause: the maintainer approves the look.**

### Task 16: The remaining pages, palette, and developer notebook

- [ ] **Step 1:** Make the other tutorials, and link them from the function pages and the guide. Move the table of unit names from the `cpUnits` page to the Units tutorial. Calculate every example's output from the real function.
- [ ] **Step 2:** Make the palette, with the groups of the guide, and buttons for the overview and guide. Add `{"FrontEnd"}` to `PacletInfo.wl`. Test each button in a new notebook: it must paste a call that runs once its placeholders are filled in.
- [ ] **Step 3:** Make `ForDevelopers.nb` (load from a local copy, test, and unload), and update `Installation.nb` for the help pages. Repeat Task 8 step 2. Leave no saved outputs that show a local path. Write `Tests/README.md`.
- [ ] **Step 4:** Run the skill's link check. Expected: no broken links, and no links to a misspelled paclet name. Search the notebooks for `XXXX` and for the maintainer's user name. Expected: none. Compare the function pages with ``Names["CoolProp`*"]``. Expected: one page for each name, except `SuppressUnits`. The Units tutorial has a table of every name in ``Names["CoolProp`CoolPropUnitNames`*"]``. Examples use `water` for a state and not `s`, which is seconds.
- [ ] **Step 5:** Build and run `check_paclet.py`. Expected: exit 0. The maintainer tests the installation on Windows and RHEL 9.

### Task 17: Pull request 3

- [ ] Repeat Task 9 on branch `wolfram/ffi-paclet-3`. Attach a PDF of each page for reviewers without Mathematica.

---

## PR 4: remove the compiled wrapper

### Task 18: Remove the code

- [ ] **Step 1:** Delete `CoolPropMathematica.cpp`, `CoolProp.rc.in`, `example.nb`, the `COOLPROP_MATHEMATICA_MODULE` block in `CMakeLists.txt`, and the FindMathematica block in `cmake/dependencies.cmake`.
- [ ] **Step 2:** Configuring with `-DCOOLPROP_MATHEMATICA_MODULE=ON` must stop with a message that names the paclet, and says that versions before 8.1.0 use the compiled wrapper from their own source, not build nothing without a word. Add that check in place of the old block.
- [ ] **Step 3:** Run `git grep -nE "MATHEMATICA_MODULE|FindMathematica|CoolPropMathematica"`. Expected: only the new check, and old plans or changelog entries. Configure and build with `-DCOOLPROP_SHARED_LIBRARY=ON`. Expected: success.

### Task 19: Web page

- [ ] **Step 1:** Rewrite `Web/coolprop/wrappers/Mathematica/index.rst` in the third person and present tense: requirements, installing the library, building and installing the paclet with `Installation.nb`, examples, errors and warnings, moving from the compiled wrapper, using CoolProp before 8.1.0 (the compiled wrapper from that version's source), the warning about RefpropLink, and limits. Remove "Future Work". Include the REFPROP instructions of Task 15 step 2 for Linux and macOS in short form, with a link to `Web/coolprop/REFPROP.rst`. Say that configuration variables are set with environment variables, with a link to `Web/coolprop/Configuration.rst`.
- [ ] **Step 2:** Update the Mathematica row in `Web/coolprop/wrappers/index.rst`. In `Web/index.rst`, move Mathematica from "High-level interface only" to "Fully-featured wrappers".
- [ ] **Step 3:** Build the docs. Expected: no new warnings.

### Task 20: Pull request 4

- [ ] Set the version to `1.0.0` in `PacletInfo.wl`.
- [ ] Repeat Task 9 on branch `wolfram/ffi-paclet-4`. This PR also says `Fixes` for the GitHub issue. The maintainer handles #2065, #2085, and #2140.

---

## After the first version

Phase envelopes, and cubic and binary interaction parameters. File Linear issues for these when PR 2 merges.
