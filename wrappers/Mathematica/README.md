# CoolProp for Mathematica

`CoolProp` is a Wolfram paclet that calculates properties of fluids, mixtures, and humid air. It calls the ordinary CoolProp shared library through Wolfram's Foreign Function Interface (FFI), so there is no wrapper to compile. It works in Mathematica and in other Wolfram Language products.

This is version 0.9.1, a test version. States (`AbstractState`), tutorials, and a palette come in later versions.

The older wrapper, which has to be compiled, is still in this folder (`CoolPropMathematica.cpp` and `example.nb`). It will be removed when the paclet is complete.

## What you need

- Wolfram 13.3 or later
- The CoolProp shared library, version 8.1.0 or later

For a CoolProp version before 8.1.0, use the compiled wrapper from the source code of that version.

## Install the library

The paclet doesn't contain the library. Get it from [SourceForge](https://sourceforge.net/projects/coolprop/files/CoolProp/), in the `shared_library` folder of a release, or [build it](https://coolprop.org/coolprop/wrappers/SharedLibrary/index.html). Put it in one of these folders, where the paclet looks for it:

| System | File | Folders |
|---|---|---|
| Windows | `CoolProp.dll`, 64-bit | `%APPDATA%\CoolProp` (the Windows installer can put it there) |
| Linux | `libCoolProp.so` or `libCoolProp.so.8` | `/usr/local/lib`, `/usr/local/lib64`, `/usr/lib64`, `/usr/lib`, `/usr/lib/x86_64-linux-gnu`, `/usr/lib/aarch64-linux-gnu` |
| macOS | `libCoolProp.dylib` | The same as Linux |

The library can also be anywhere else, for example if you can't write to the Linux folders without `sudo`. Give its path to `SetLibrary["path"]`, which remembers it, or set the environment variable `COOLPROP_LIBRARY`. The paclet uses the first library it finds, in this order: the choice that `SetLibrary` remembered, `COOLPROP_LIBRARY`, and then the folders above. `SetLibrary[Automatic]` forgets the choice.

On older Linux systems, a library that was built on a newer one doesn't load. The 8.1.0 file on SourceForge needs glibc 2.43, and RHEL 9 has 2.34. CoolProp 8.2.0 works on RHEL 9.

## Build and install the paclet

1. Download or clone this repository. To test a pull request, use its branch: choose the branch on GitHub, and then **Code > Download ZIP**. Unpack the file.
2. Install the CoolProp library, as described above.
3. Open `wrappers/Mathematica/CoolProp/Installation.nb` in Mathematica, and evaluate its cells one at a time, from top to bottom. It checks for the library, builds the paclet, removes any earlier version, installs the new one, and calculates an example.

This needs the Mathematica or Wolfram desktop program, because the help pages can't be built without it.

### Report what you found

Reports from testers are welcome in the [issues](https://github.com/CoolProp/CoolProp/issues), or on the pull request, also if everything worked. Please include the operating system, and the versions of Wolfram, the paclet, and the CoolProp library. The end of Step 5 in `Installation.nb` shows all of them. It also shows the folder where the paclet is installed, so remove your user name from that.

### Without the notebook

Evaluate this in any notebook, with the path of your copy, such as `C:/Users/me/CoolProp/...` or `/home/me/CoolProp/...`:

```wolfram
folder = "/path/to/CoolProp/wrappers/Mathematica/CoolProp";
paclet = None;
paclet = Get[FileNameJoin[{folder, "BuildPaclet.wls"}]]
If[StringQ[paclet] && FileExistsQ[paclet],   (* only after a good build *)
 PacletUninstall /@ PacletFind["CoolProp"];   (* any earlier version *)
 PacletInstall[paclet]]
```

The paclet can also be built from a terminal, with `wolframscript -file BuildPaclet.wls` in the paclet's folder. The file is then in its `build` folder. Each build deletes this folder first, so don't keep files of your own in it.

To try it without installing anything, use `PacletDirectoryLoad[folder]` in place of these lines. It lasts until the kernel ends.

Then load it. If CoolProp was already loaded in this kernel, evaluate `Quit[]` first, or the earlier version stays in use. An installed paclet stays installed. If you use `PacletDirectoryLoad`, set `folder` and evaluate `PacletDirectoryLoad[folder]` again after `Quit[]`:

```wolfram
Needs["CoolProp`"]
```

A notebook shows the version of the library that was found, and its file.

## Examples

Plain numbers are in SI units, and give plain numbers:

```wolfram
PropsSI["D", "T", 300, "P", 101325, "Water"]
(* 996.557 *)
```

Values with units give results with units. Short names, such as `K`, `kPa`, and `psi`, load with the paclet. So `3 K` is a temperature, and a variable needs another name than `K`:

```wolfram
PropsSI["D", "T", Quantity[25, "DegreesCelsius"], "P", 14.7 psi, "Water"]
(* 997.048 kg/m^3 *)
```

A list of points is calculated in one call:

```wolfram
PropsSI["D", "T", {300, 310, 320}, "P", 101325, "Water"]
(* {996.557, 993.384, 989.427} *)
```

Several properties are given as a text with commas, or as a list of names such as `{"D", "H", "S"}`.  With units, each result has its own unit:

```wolfram
PropsSI["D,H,S", "T", 300, "P", 101325, "Water"]
(* {996.557, 112655., 393.062} *)
```

Constants of a fluid come with their unit, unless you add `SuppressUnits -> True`:

```wolfram
Props1SI["R134a", "Tcrit"]
(* 374.212 K *)
```

Humid air has its own function. This is the humidity ratio at 50% relative humidity:

```wolfram
HAPropsSI["W", "T", 298.15, "P", 101325, "R", 0.5]
(* 0.00992574 *)
```

The other functions are `PhaseSI`, `GetGlobalParamString`, `GetParameterInformation`, `GetFluidParamString`, `SetReferenceState`, `SetLibrary`, and `cpUnits`.

## Documentation

The paclet has a guide page, and a help page with more examples for each function. When the paclet is installed and loaded, there are two ways to view them:

1. Open the Help Center (**Help > Wolfram Documentation**) and search for "CoolProp", then select a function name from the list.
2. Place the cursor on a function in the notebook, and hover over it with the mouse. Press F1 to open its help page, or
   - select the dropdown button on the left for a brief description of the function, or
   - select the dropdown button on the right to open the documentation page for that function.

A brief description is also shown by `?`, such as `?cpUnits`.

## Errors and warnings

An error gives a Wolfram message with CoolProp's own text, and the result is `$Failed`:

```wolfram
PropsSI["D", "T", -5, "P", 101325, "Water"]
(* CoolProp: For now, we don't support T [-5 K] below Tmelt(p) [273.153 K] : ... *)
(* $Failed *)
```

A warning gives a message that starts with "CoolProp Warning:", and the result is still returned. A message that starts with the name of a function, such as `PropsSI::cpmixed`, comes from the paclet and not from CoolProp. In a list, a point that fails becomes `Missing["Failed"]`. `Quiet` and `Check` work as usual, and `GetGlobalParamString["errstring"]` or `GetGlobalParamString["warnstring"]` gives the last text in full.

## Good to know

- **Don't use CoolProp and RefpropLink in the same kernel.** They share one copy of REFPROP there, and one could get the other's values with no error.
- **A reference state applies to the whole kernel.** `SetReferenceState` changes every later calculation for that fluid, in every notebook that uses the kernel.
- **A crash in the library ends the kernel**, because the library runs inside it. Save your notebooks.
- **On Linux and macOS, only one library can be open in a kernel.** After `SetLibrary` chooses another, evaluate `Quit[]` and load CoolProp again.

## Tests

Run these from the `Tests` folder, one at a time. `Reference.py` needs only Python 3, and gets its results from the library without Wolfram. Make a new `ref.json` for each library and computer. On Windows, the command is usually `python`.

```
python3 Reference.py <library> ref.json
wolframscript -file TestFFI.wls <library> ref.json
wolframscript -file TestPaths.wls <library>
wolframscript -file TestCalls.wls <library> ref.json
wolframscript -file TestUnits.wls <library>
wolframscript -file TestInstall.wls <library>
```

Each script ends with `PASSED: n of n`. Anything else is a failure.

To see what a change to the paclet does, record the results before and after it, and compare them:

```
wolframscript -file Record.wls ../CoolProp old.wl
wolframscript -file Record.wls ../CoolProp new.wl
wolframscript -file Compare.wls old.wl new.wl
```

The cases are in `Cases.wl`. A difference that is meant to be there needs a rule in `Approved.wl`.

## What has been tested

| System | Wolfram | CoolProp |
|---|---|---|
| Windows 11 | 15 | 8.1.0 |
| RHEL 9 | 14.2 | 8.2.0 |

Only Wolfram 14.2 and 15.0 have been tested. macOS and Linux on ARM have not. Reports are welcome in the [issues](https://github.com/CoolProp/CoolProp/issues).
