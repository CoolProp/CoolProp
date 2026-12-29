(* ::Package:: *)

(* The test cases.  Record.wls loads this after the paclet, so its functions can be used here.

   case[id, prep, expr] adds one case:
     id     unique name, used to match old and new results
     prep   state to set up first, so that a case does not depend on earlier cases.
            It must give True.  Use True itself if there is nothing to set up.
     expr   the call to record

   Every public function must appear in at least one expr.  Record.wls checks this.
   Each function has a good call, a bad one, and one with units if it takes them.  A call with the
   wrong number of arguments stays as it is, which Record.wls refuses, so TestCalls.wls tests those. *)

$cases = {};
SetAttributes[case, HoldAll];
case[id_, prep_, expr_] := AppendTo[$cases, {id, Hold[prep], Hold[expr]}];

(* The library that is in use.  If there is none, this gives a message, and Record.wls stops. *)
$path = SetLibrary[Automatic];

(* Texts that identify the library, asked from the library itself.  Two results files are
   compared only if these are the same. *)
libraryVersion[] := <|"Version" -> GetGlobalParamString["version"], "Revision" -> GetGlobalParamString["gitrevision"]|>;

(* Folders whose names differ between computers, and the label to save instead *)
libraryFolders[] := {DirectoryName[$path] -> "<LIBRARY>/"};

$mixture = "HEOS::R32[0.697615]&R125[0.302385]";
$room = Quantity[26.85, "DegreesCelsius"];
defaultState[] := SetReferenceState["R134a", "DEF"] === Null;
enthalpy[] := PropsSI["Hmolar", "T", 300, "Dmolar", 5000, "R134a"];
noOldTexts[] := (GetGlobalParamString["errstring"]; GetGlobalParamString["warnstring"]; True);

(* PropsSI *)
case["props-density", True, PropsSI["D", "T", 300, "P", 101325, "Water"]];
case["props-from-quality", True, PropsSI["Hmass", "P", 101325, "Q", 1, "Water"]];
case["props-from-enthalpy", True, PropsSI["T", "P", 101325, "H", 1.*^5, "Water"]];
case["props-exact-numbers", True, PropsSI["D", "T", 601/2, "P", 101325, "Water"]];
case["props-derivative", True, PropsSI["d(Hmass)/d(T)|P", "T", 300, "P", 101325, "Water"]];
case["props-mixture", True, PropsSI["D", "T", 300, "P", 101325, $mixture]];
case["props-predefined-mixture", True, PropsSI["D", "T", 300, "P", 101325, "R410A.mix"]];
case["props-incompressible", True, PropsSI["D", "T", 300, "P", 101325, "INCOMP::MEG-20%"]];
case["props-warning", True, PropsSI["V", "T", 300, "P", 101325, $mixture]];
case["props-list", True, PropsSI["D", "T", {300, 310, 400}, "P", 101325, "Water"]];
case["props-two-lists", True, PropsSI["D", "T", {300, 310}, "P", {1.*^5, 2.*^5}, "Water"]];
case["props-derivative-list", True, PropsSI["d(Hmass)/d(T)|P", "T", {300, 310}, "P", 101325, "Water"]];
case["props-empty-list", True, PropsSI["D", "T", {}, "P", 101325, "Water"]];
case["props-units", True, PropsSI["D", "T", $room, "P", 1 atm, "Water"]];
case["props-unit-names", True, PropsSI["Smass", "T", 300 K, "P", 101.325 kPa, "Water"]];
case["props-units-derivative", True, PropsSI["d(Hmass)/d(T)|P", "T", 300 K, "P", 1 atm, "Water"]];
case["props-units-list", True, PropsSI["D", "T", {300, 310} K, "P", 1 atm, "Water"]];
case["props-units-quality", True, PropsSI["H", "T", 300 K, "Q", 0.5, "Water"]];
case["props-outputs", True, PropsSI["D,H,S", "T", 300, "P", 101325, "Water"]];
case["props-outputs-list", True, PropsSI[{"D", "H", "S"}, "T", {300, 310}, "P", 101325, "Water"]];
case["props-outputs-units", True, PropsSI["D,Z,d(Hmass)/d(T)|P", "T", 300 K, "P", 1 atm, "Water"]];
case["props-outputs-one-fails", True, PropsSI["D,I", "T", 300, "P", 101325, "Water"]];
case["props-outputs-bad-point", True, PropsSI["D,H", "T", {300, -5}, "P", 101325, "Water"]];
case["props-outputs-bad-name", True, PropsSI["D,NotAnOutput", "T", 300, "P", 101325, "Water"]];
case["props-bad-temperature", True, PropsSI["D", "T", -5, "P", 101325, "Water"]];
case["props-bad-fluid", True, PropsSI["D", "T", 300, "P", 101325, "NotAFluid"]];
case["props-bad-output", True, PropsSI["NotAnOutput", "T", 300, "P", 101325, "Water"]];
case["props-bad-input-name", True, PropsSI["D", "Tx", 300, "P", 101325, "Water"]];
case["props-symbol", True, PropsSI["D", "T", x, "P", 101325, "Water"]];
case["props-complex", True, PropsSI["D", "T", 300 + 2 I, "P", 101325, "Water"]];
case["props-indeterminate", True, PropsSI["D", "T", Indeterminate, "P", 101325, "Water"]];
case["props-infinite", True, PropsSI["D", "T", 300, "P", Infinity, "Water"]];
case["props-text-for-number", True, PropsSI["D", "T", "300", "P", 101325, "Water"]];
case["props-number-for-fluid", True, PropsSI["D", "T", 300, "P", 101325, 7]];
case["props-bad-point", True, PropsSI["D", "T", {300, -5, 310}, "P", 101325, "Water"]];
case["props-all-points-bad", True, PropsSI["D", "T", {-5, -6}, "P", 101325, "Water"]];
case["props-lists-of-different-length", True, PropsSI["D", "T", {300, 310}, "P", {1.*^5, 2.*^5, 3.*^5}, "Water"]];
case["props-mixed-units", True, PropsSI["D", "T", 300 K, "P", 101325, "Water"]];
case["props-wrong-unit", True, PropsSI["D", "T", 300 kPa, "P", 1 atm, "Water"]];
case["props-temperature-difference", True, PropsSI["D", "T", Quantity[5, "DegreesCelsiusDifference"], "P", 1 atm, "Water"]];

(* Props1SI *)
case["props1-units", True, Props1SI["Water", "Tcrit"]];
case["props1-plain", True, Props1SI["Water", "Tcrit", SuppressUnits -> True]];
case["props1-no-unit", True, Props1SI["Water", "acentric"]];
case["props1-either-order", True, Props1SI["Tcrit", "Water"]];
case["props1-bad-fluid", True, Props1SI["NotAFluid", "Tcrit"]];
case["props1-bad-output", True, Props1SI["Water", "NotAnOutput"]];

(* HAPropsSI *)
case["humid-enthalpy", True, HAPropsSI["Hda", "T", 298.15, "P", 101325, "R", 0.5]];
case["humid-ratio", True, HAPropsSI["W", "T", 298.15, "P", 101325, "Tdp", 285]];
case["humid-list", True, HAPropsSI["Twb", "T", {290, 300}, "P", 101325, "R", 0.5]];
case["humid-units", True, HAPropsSI["Vda", "T", Quantity[25, "DegreesCelsius"], "P", 1 atm, "R", 0.5]];
case["humid-mixed-units", True, HAPropsSI["W", "T", 298.15, "P", 1 atm, "R", 0.5]];
case["humid-bad-humidity", True, HAPropsSI["W", "T", 298.15, "P", 101325, "R", 2]];
case["humid-bad-name", True, HAPropsSI["NotAnOutput", "T", 298.15, "P", 101325, "R", 0.5]];
case["humid-bad-point", True, HAPropsSI["W", "T", 298.15, "P", 101325, "R", {0.5, 2}]];

(* PhaseSI *)
case["phase", True, PhaseSI["T", 300, "P", 101325, "Water"]];
case["phase-list", True, PhaseSI["T", {300, 400}, "P", 101325, "Water"]];
case["phase-units", True, PhaseSI["T", 700 K, "P", 25 MPa, "Water"]];
case["phase-bad-fluid", True, PhaseSI["T", 300, "P", 101325, "NotAFluid"]];
case["phase-bad-value", True, PhaseSI["T", x, "P", 101325, "Water"]];

(* Information *)
case["global-parameters", True, GetGlobalParamString["parameter_list"]];
case["global-fluids", True, GetGlobalParamString["fluids_list"]];
case["global-bad-name", True, GetGlobalParamString["NotAName"]];
case["global-not-text", True, GetGlobalParamString[5]];
case["global-error-text", noOldTexts[] && PropsSI["D", "T", 300, "P", 101325, "NotAFluid"] === $Failed,
  {GetGlobalParamString["errstring"], GetGlobalParamString["errstring"]}];
case["global-warning-text", noOldTexts[] && NumberQ[PropsSI["V", "T", 300, "P", 101325, $mixture]],
  {GetGlobalParamString["warnstring"], GetGlobalParamString["warnstring"]}];
case["parameter", True, GetParameterInformation["Dmass"]];
case["parameter-kind", True, GetParameterInformation["T", "Units"]];
case["parameter-bad-name", True, GetParameterInformation["NotAParameter"]];
case["parameter-bad-kind", True, GetParameterInformation["T", "Color"]];
case["fluid-aliases", True, GetFluidParamString["Water", "aliases"]];
case["fluid-cas", True, GetFluidParamString["R134a", "CAS"]];
case["fluid-bad-fluid", True, GetFluidParamString["NotAFluid", "CAS"]];
case["fluid-bad-name", True, GetFluidParamString["Water", "NotAName"]];

(* Reference states.  Each case ends with the default one, because a reference state applies to the whole kernel. *)
case["reference-name", defaultState[], {enthalpy[], SetReferenceState["R134a", "NBP"], enthalpy[], defaultState[], enthalpy[]}];
case["reference-numbers", defaultState[], {SetReferenceState["R134a", 300, 5000, 1000, 1], enthalpy[], defaultState[]}];
case["reference-units", defaultState[], {SetReferenceState["R134a", 300 K, 5 mol/L, 1 kJ/mol, 1 J/mol/K], enthalpy[], defaultState[]}];
case["reference-bad-name", defaultState[], SetReferenceState["R134a", "NotAState"]];
case["reference-bad-number", defaultState[], SetReferenceState["R134a", 300, x, 1000, 1]];

(* The library.  Each case ends with the same library in use. *)
case["library-file", True, SetLibrary[$path]];
case["library-folder", True, SetLibrary[DirectoryName[$path]]];
case["library-automatic", True, SetLibrary[Automatic]];
case["library-missing", SetLibrary[Automatic] === $path, {SetLibrary[FileNameJoin[{DirectoryName[$path], "NotALibrary"}]], PropsSI["D", "T", 300, "P", 101325, "Water"]}];
case["library-not-a-path", True, SetLibrary[42]];

(* cpUnits *)
case["units-to-plain", True, cpUnits[14.7 psi]];
case["units-add", True, cpUnits[996.56, "Dmass"]];
case["units-humid-air", True, {cpUnits[0.85, "V", HAPropsSI], cpUnits[0.85, "V"]}];
case["units-table", True, cpUnits[{{1 kPa, 2 bar}, {Quantity[25, "DegreesCelsius"], Missing["Failed"]}}]];
case["units-already", True, cpUnits[14.7 psi, "P"]];
case["units-bad-name", True, cpUnits[1, "NotAName"]];
case["units-bad-value", True, cpUnits[x]];
case["units-difference", True, cpUnits[Quantity[5, "DegreesCelsiusDifference"]]];
