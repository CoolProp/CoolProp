#!/usr/bin/env wolframscript
(* Tests units in and out of the public functions.
   Usage: wolframscript -file TestUnits.wls <library> *)

args = Rest[$ScriptCommandLine];
If[Length[args] =!= 1, Print["Usage: TestUnits.wls <library>"]; Exit[2]];
lib = ExpandFileName[First[args]];
paclet = ExpandFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "CoolProp"}]];
expected = 36;

passed = 0; run = 0;
SetAttributes[test, HoldRest];
test[name_, cond_] := Module[{r}, run++; WriteString["stdout", "  ", name, " ... "]; r = cond;
  If[r === True, passed++; WriteString["stdout", "ok\n"], WriteString["stdout", "FAILED: ", StringTake[ToString[r, InputForm], UpTo[900]], "\n"]]];
finish[] := (If[passed === run === expected, Print["PASSED: ", passed, " of ", expected]; Exit[0],
  Print["FAILED: ", passed, " passed, ", run, " run, ", expected, " expected"]; Exit[1]]);

Off[General::stop];
(* watch[expr] gives {result, {"symbol::tag"...} of the messages shown} *)
SetAttributes[watch, HoldFirst];
watch[expr_] := Module[{names = {}, r},
  r = Internal`HandlerBlock[{"Message", Replace[#, Hold[Message[m_MessageName, ___], True] :> AppendTo[names, ToString[Unevaluated[m], InputForm]]] &},
    Block[{$Messages = {}}, expr]];
  {r, names}];
SetAttributes[refuses, HoldFirst];
refuses[expr_, tag_] := With[{w = watch[expr]}, If[w === {$Failed, {tag}}, True, w]];
same[q_, x_, unit_] := If[MatchQ[q, Quantity[_Real, _]] && QuantityUnit[q] === QuantityUnit[Quantity[1., unit]] && Abs[QuantityMagnitude[q] - x] <= 1.*^-12 Abs[x], True, {q, x}];

CoolProp`CoolPropPaths`$cpSettings = FileNameJoin[{CreateDirectory[], "Settings.json"}];
SetEnvironment["COOLPROP_LIBRARY" -> lib];
PacletDirectoryLoad[paclet];
test["loads with no message", watch[Needs["CoolProp`"]][[2]] === {}];
Needs["CoolProp`CoolPropUnits`"];

density = "Kilograms"/"Meters"^3; heat = "Joules"/("Kilograms" "Kelvins"); energy = "Joules"/"Kilograms";
room = Quantity[26.85, "DegreesCelsius"]; atm = Quantity[1, "Atmospheres"];
plain = PropsSI["D", "T", 300, "P", 101325, "Water"];

(* Tables *)
names = StringSplit[GetGlobalParamString["parameter_list"], ","];
texts = DeleteDuplicates[GetParameterInformation[#, "Units"] & /@ names];
test["every unit that the library uses is known", With[{b = Select[names, ! MatchQ[cpUnit[lib, #], None | _String | _Times | _Power] &]}, If[b === {} && Length[names] > 100, True, b]]];
test["every known unit is a real one, with the right dimensions", With[{b = Select[texts, With[{u = cpUnitFromText[#]}, u =!= None && ! QuantityQ[Quantity[1., u]]] &]}, If[b === {} && Length[texts] > 10, True, b]]];
test["a hyphen alone means no unit, and otherwise means times", {cpUnitFromText["-"], cpUnitFromText["Pa-s"], cpUnitFromText["C-m"]} === {None, "Pascals" "Seconds", "Coulombs" "Meters"}];
test["an unknown unit is reported, not guessed", First[cpUnitFromText["furlong"]] === "cpunit"];
test["an unknown parameter has no unit", cpUnit[lib, "NotAParameter"] === $Failed];
humid = {"B", "Twb", "T_wb", "WetBulb", "C", "cp", "Cha", "cp_ha", "CV", "CVha", "cv_ha", "D", "Tdp", "DewPoint", "T_dp", "H", "Hda", "Enthalpy", "Hha", "K", "k", "Conductivity",
  "M", "Visc", "mu", "psi_w", "Y", "P", "P_w", "R", "RH", "RelHum", "S", "Sda", "Entropy", "Sha", "T", "Tdb", "T_db", "V", "Vda", "Vha", "W", "Omega", "HumRat", "Z",
  "U", "Uda", "InternalEnergy", "Uha", "speed_of_sound", "isentropic_exponent"};
test["every humid air name has an entry", With[{b = Select[humid, FailureQ[cpHAUnit[#]] &]}, If[b === {}, True, b]] && cpHAUnit["NotAName"] === $Failed];
test["humid air names give the right units", cpHAUnit /@ {"Hda", "Hha", "Tdp", "P_w", "RH", "W", "Vda", "mu", "k", "D"} ===
  {energy, energy, "Kelvins", "Pascals", None, None, "Meters"^3/"Kilograms", "Pascals" "Seconds", "Watts"/("Meters" "Kelvins"), "Kelvins"}];

(* PropsSI *)
test["values with units give a result with units", same[PropsSI["D", "T", room, "P", atm, "Water"], plain, density]];
test["plain numbers give a plain number", NumberQ[plain]];
test["every temperature scale works", And @@ (same[PropsSI["D", "T", #, "P", atm, "Water"], plain, density] & /@ {Quantity[300, "Kelvins"], Quantity[80.33, "DegreesFahrenheit"], Quantity[540, "DegreesRankine"]})];
test["a value without units among others with units is refused", {refuses[PropsSI["D", "T", room, "P", 101325, "Water"], "PropsSI::cpmixed"], refuses[PropsSI["D", "T", 300, "P", atm, "Water"], "PropsSI::cpmixed"]} === {True, True}];
sat = PropsSI["H", "T", 300, "Q", 0.5, "Water"];
test["a quality needs no unit", same[PropsSI["H", "T", room, "Q", 0.5, "Water"], sat, energy]];
test["a quality can be a percentage", same[PropsSI["H", "T", room, "Q", Quantity[50, "Percent"], "Water"], sat, energy] && PropsSI["H", "T", 300, "Q", Quantity[50, "Percent"], "Water"] === sat];
test["a result without a unit is a plain number", NumberQ[PropsSI["Z", "T", room, "P", atm, "Water"]]];
test["a temperature difference is refused", refuses[PropsSI["D", "T", Quantity[5, "DegreesCelsiusDifference"], "P", atm, "Water"], "PropsSI::cpunits"]];
test["a unit of the wrong kind is refused", {refuses[PropsSI["T", "P", atm, "Dmass", Quantity[5, "Moles"/"Meters"^3], "Water"], "PropsSI::cpunits"], refuses[PropsSI["D", "T", atm, "P", atm, "Water"], "PropsSI::cpunits"],
  refuses[PropsSI["H", "T", room, "Q", Quantity[1, "Meters"], "Water"], "PropsSI::cpunits"]} === {True, True, True}];
test["a unit that Wolfram doesn't know is refused", Quiet[bad = Quantity[1, "NotAUnit"]]; refuses[PropsSI["D", "T", bad, "P", atm, "Water"], "PropsSI::cpunits"]];
test["a value that is not a number is refused", refuses[PropsSI["D", "T", Quantity[x, "Kelvins"], "P", atm, "Water"], "PropsSI::cparg"]];
test["an unknown name gives CoolProp's error", {refuses[PropsSI["D", "Tx", room, "P", atm, "Water"], "PropsSI::cplib"], refuses[PropsSI["NotAnOutput", "T", room, "P", atm, "Water"], "PropsSI::cplib"]} === {True, True}];
test["a failed calculation gives $Failed, not a quantity", refuses[PropsSI["D", "T", Quantity[-5, "Kelvins"], "P", atm, "Water"], "PropsSI::cplib"]];
test["entropy as an input, in other units", same[PropsSI["T", "P", atm, "S", Quantity[0.4184, "Kilojoules"/("Kilograms" "Kelvins")], "Water"], PropsSI["T", "P", 101325, "S", 418.4, "Water"], "Kelvins"]];

(* Derivatives *)
slope = PropsSI["d(Hmass)/d(T)|P", "T", 300, "P", 101325, "Water"]; curve = PropsSI["d(d(Hmass)/d(T)|P)/d(T)|P", "T", 300, "P", 101325, "Water"];
test["a derivative divides the units", same[PropsSI["d(Hmass)/d(T)|P", "T", room, "P", atm, "Water"], slope, heat]];
test["a second derivative divides by both", same[PropsSI["d(d(Hmass)/d(T)|P)/d(T)|P", "T", room, "P", atm, "Water"], curve, "Joules"/("Kilograms" "Kelvins"^2)]];
test["a second derivative with two different units", cpUnit[lib, "d(d(P)/d(Dmolar)|T)/d(T)|Dmolar"] === "Pascals" "Meters"^3/("Moles" "Kelvins")];

(* Lists *)
points = PropsSI["D", "T", {300, 310}, "P", 101325, "Water"];
test["a list of quantities works", QuantityMagnitude[PropsSI["D", "T", {Quantity[300, "Kelvins"], Quantity[36.85, "DegreesCelsius"]}, "P", atm, "Water"]] - points // Abs // Max[#] < 1.*^-9 &];
test["a QuantityArray works", PropsSI["D", "T", QuantityArray[{300., 310.}, "Kelvins"], "P", atm, "Water"] === (Quantity[#, density] & /@ points)];
test["a bad point stays Missing", watch[PropsSI["D", "T", Quantity[{300., -5.}, "Kelvins"], "P", atm, "Water"]] === {{Quantity[First[points], density], Missing["Failed"]}, {"PropsSI::cppoints"}}];
test["a list with and without units is refused", refuses[PropsSI["D", "T", {Quantity[300, "Kelvins"], 310}, "P", atm, "Water"], "PropsSI::cpmixed"]];
test["an empty list still gives an empty list", watch[PropsSI["D", "T", {}, "P", atm, "Water"]] === {{}, {}}];
test["10,000 points with units take less than 2 seconds", With[{t = First[AbsoluteTiming[PropsSI["D", "T", Quantity[N[Subdivide[280, 360, 9999]], "Kelvins"], "P", atm, "Water"]]]}, If[t < 2, True, t]]];

(* The other functions *)
critical = Props1SI["Water", "Tcrit", SuppressUnits -> True];
test["Props1SI gives units unless told not to", NumberQ[critical] && same[Props1SI["Water", "Tcrit"], critical, "Kelvins"] && NumberQ[Props1SI["Water", "acentric"]]];
humidity = HAPropsSI["Hda", "T", 298.15, "P", 101325, "R", 0.5];
test["HAPropsSI takes and gives units", same[HAPropsSI["Hda", "T", Quantity[25, "DegreesCelsius"], "P", atm, "R", 0.5], humidity, energy]];
test["HAPropsSI refuses a mixture of values, and an unknown name", {refuses[HAPropsSI["W", "T", 298.15, "P", atm, "R", 0.5], "HAPropsSI::cpmixed"], First[watch[HAPropsSI["W", "Tx", room, "P", atm, "R", 0.5]]]} === {True, $Failed}];
test["PhaseSI takes units", PhaseSI["T", {room, Quantity[400, "Kelvins"]}, "P", atm, "Water"] === {"liquid", "gas"}];
h[] := PropsSI["Hmolar", "T", 300, "Dmolar", 5000, "R134a"];
SetReferenceState["R134a", 300, 5000, 1000, 1]; h1 = h[]; SetReferenceState["R134a", "DEF"];
test["SetReferenceState takes units", watch[SetReferenceState["R134a", room, Quantity[5, "Moles"/"Liters"], Quantity[1, "Kilojoules"/"Moles"], Quantity[1, "Joules"/("Moles" "Kelvins")]]] === {Null, {}} && Abs[h[] - h1] < 1.*^-6 Abs[h1]];
finish[];
