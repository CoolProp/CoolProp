#!/usr/bin/env wolframscript
(* Tests units in and out of the public functions.
   Usage: wolframscript -file TestUnits.wls <library> *)

args = Rest[$ScriptCommandLine];
If[Length[args] =!= 1, Print["Usage: TestUnits.wls <library>"]; Exit[2]];
lib = ExpandFileName[First[args]];
paclet = ExpandFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "CoolProp"}]];
expected = 70;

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
  r = Internal`HandlerBlock[{"Message", Replace[#, Hold[Message[message_MessageName, ___], True] :> AppendTo[names, ToString[Unevaluated[message], InputForm]]] &},
    Block[{$Messages = {}}, expr]];
  {r, names}];
SetAttributes[refuses, HoldFirst];
refuses[expr_, tag_] := With[{w = watch[expr]}, If[w === {$Failed, {tag}}, True, w]];
same[q_, x_, unit_] := If[MatchQ[q, Quantity[_Real, _]] && QuantityUnit[q] === QuantityUnit[Quantity[1., unit]] && Abs[QuantityMagnitude[q] - x] <= 1.*^-12 Abs[x], True, {q, x}];

CoolProp`CoolPropPaths`$cpSettings = FileNameJoin[{CreateDirectory[], "Settings.json"}];
SetEnvironment["COOLPROP_LIBRARY" -> lib];
PacletDirectoryLoad[paclet];
test["loads with no message, and with the unit names", watch[Needs["CoolProp`"]][[2]] === {} && MemberQ[$ContextPath, "CoolProp`CoolPropUnitNames`"] && FreeQ[$ContextPath, "CoolProp`CoolPropUnits`"]];
Needs["CoolProp`CoolPropUnits`"];

density = "Kilograms"/"Meters"^3; heat = "Joules"/("Kilograms" "Kelvins"); energy = "Joules"/"Kilograms";
room = Quantity[26.85, "DegreesCelsius"]; oneAtm = Quantity[1, "Atmospheres"];
plain = PropsSI["D", "T", 300, "P", 101325, "Water"];

(* Tables *)
names = GetGlobalParamString["parameter_list"];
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
test["values with units give a result with units", same[PropsSI["D", "T", room, "P", oneAtm, "Water"], plain, density]];
test["plain numbers give a plain number", NumberQ[plain]];
test["every temperature scale works", And @@ (same[PropsSI["D", "T", #, "P", oneAtm, "Water"], plain, density] & /@ {Quantity[300, "Kelvins"], Quantity[80.33, "DegreesFahrenheit"], Quantity[540, "DegreesRankine"]})];
test["a value without units among others with units is refused", {refuses[PropsSI["D", "T", room, "P", 101325, "Water"], "PropsSI::cpmixed"], refuses[PropsSI["D", "T", 300, "P", oneAtm, "Water"], "PropsSI::cpmixed"]} === {True, True}];
sat = PropsSI["H", "T", 300, "Q", 0.5, "Water"];
test["a quality needs no unit", same[PropsSI["H", "T", room, "Q", 0.5, "Water"], sat, energy]];
test["a quality can be a percentage", same[PropsSI["H", "T", room, "Q", Quantity[50, "Percent"], "Water"], sat, energy] && PropsSI["H", "T", 300, "Q", Quantity[50, "Percent"], "Water"] === sat];
test["a result without a unit is a plain number", NumberQ[PropsSI["Z", "T", room, "P", oneAtm, "Water"]]];
test["a temperature difference is refused", refuses[PropsSI["D", "T", Quantity[5, "DegreesCelsiusDifference"], "P", oneAtm, "Water"], "PropsSI::cpunits"]];
test["a unit of the wrong kind is refused", {refuses[PropsSI["T", "P", oneAtm, "Dmass", Quantity[5, "Moles"/"Meters"^3], "Water"], "PropsSI::cpunits"], refuses[PropsSI["D", "T", oneAtm, "P", oneAtm, "Water"], "PropsSI::cpunits"],
  refuses[PropsSI["H", "T", room, "Q", Quantity[1, "Meters"], "Water"], "PropsSI::cpunits"]} === {True, True, True}];
test["a unit that Wolfram doesn't know is refused", Quiet[bad = Quantity[1, "NotAUnit"]]; refuses[PropsSI["D", "T", bad, "P", oneAtm, "Water"], "PropsSI::cpunits"]];
test["a value that is not a number is refused", refuses[PropsSI["D", "T", Quantity[x, "Kelvins"], "P", oneAtm, "Water"], "PropsSI::cparg"]];
test["an unknown name gives CoolProp's error", {refuses[PropsSI["D", "Tx", room, "P", oneAtm, "Water"], "PropsSI::cplib"], refuses[PropsSI["NotAnOutput", "T", room, "P", oneAtm, "Water"], "PropsSI::cplib"]} === {True, True}];
test["a failed calculation gives $Failed, not a quantity", refuses[PropsSI["D", "T", Quantity[-5, "Kelvins"], "P", oneAtm, "Water"], "PropsSI::cplib"]];
test["entropy as an input, in other units", same[PropsSI["T", "P", oneAtm, "S", Quantity[0.4184, "Kilojoules"/("Kilograms" "Kelvins")], "Water"], PropsSI["T", "P", 101325, "S", 418.4, "Water"], "Kelvins"]];

(* Derivatives *)
slope = PropsSI["d(Hmass)/d(T)|P", "T", 300, "P", 101325, "Water"]; curve = PropsSI["d(d(Hmass)/d(T)|P)/d(T)|P", "T", 300, "P", 101325, "Water"];
test["a derivative divides the units", same[PropsSI["d(Hmass)/d(T)|P", "T", room, "P", oneAtm, "Water"], slope, heat]];
test["a second derivative divides by both", same[PropsSI["d(d(Hmass)/d(T)|P)/d(T)|P", "T", room, "P", oneAtm, "Water"], curve, "Joules"/("Kilograms" "Kelvins"^2)]];
test["a second derivative with two different units", cpUnit[lib, "d(d(P)/d(Dmolar)|T)/d(T)|Dmolar"] === "Pascals" "Meters"^3/("Moles" "Kelvins")];

(* A phase after the name of a value doesn't change its unit *)
test["an imposed phase works with units", same[PropsSI["D", "T|liquid", room, "P", oneAtm, "Water"], PropsSI["D", "T|liquid", 300, "P", 101325, "Water"], density] &&
  same[PropsSI["D", "T", room, "P|liquid", oneAtm, "Water"], PropsSI["D", "T", 300, "P|liquid", 101325, "Water"], density] && refuses[PropsSI["D", "Tx|liquid", room, "P", oneAtm, "Water"], "PropsSI::cplib"]];

(* Lists *)
points = PropsSI["D", "T", {300, 310}, "P", 101325, "Water"];
test["each of several outputs has its own unit", With[{r = PropsSI["D,H,Z,d(Hmass)/d(T)|P", "T", room, "P", oneAtm, "Water"], p = PropsSI["D,H,Z,d(Hmass)/d(T)|P", "T", 300, "P", 101325, "Water"]},
  And[same[r[[1]], p[[1]], density], same[r[[2]], p[[2]], energy], NumberQ[r[[3]]], same[r[[4]], p[[4]], heat]]]];
test["also in each row for a list of points, and for a list of names", With[{r = PropsSI[{"D", "Z", "H"}, "T", {300, 310} K, "P", oneAtm, "Water"], p = PropsSI["D,Z,H", "T", {300, 310}, "P", 101325, "Water"]},
  Dimensions[r, 2] === {2, 3} && AllTrue[{1, 2}, same[r[[#, 1]], p[[#, 1]], density] && NumberQ[r[[#, 2]]] && same[r[[#, 3]], p[[#, 3]], energy] &]]];
test["an output that fails has no unit", With[{w = watch[PropsSI["D,I", "T", room, "P", oneAtm, "Water"]]}, same[w[[1, 1]], plain, density] && w[[1, 2]] === Missing["Failed"] && w[[2]] === {"PropsSI::cpresults"}]];
test["plain values give plain results, and no points give an empty list", watch[PropsSI["D,H", "T", {}, "P", oneAtm, "Water"]] === {{}, {}} && VectorQ[PropsSI["T,P", "D", 50, "Q", 0.1, "Water"], NumberQ]];
test["a list of quantities works", QuantityMagnitude[PropsSI["D", "T", {Quantity[300, "Kelvins"], Quantity[36.85, "DegreesCelsius"]}, "P", oneAtm, "Water"]] - points // Abs // Max[#] < 1.*^-9 &];
test["a QuantityArray works", PropsSI["D", "T", QuantityArray[{300., 310.}, "Kelvins"], "P", oneAtm, "Water"] === (Quantity[#, density] & /@ points)];
test["a bad point stays Missing", watch[PropsSI["D", "T", Quantity[{300., -5.}, "Kelvins"], "P", oneAtm, "Water"]] === {{Quantity[First[points], density], Missing["Failed"]}, {"PropsSI::cppoints"}}];
test["a list with and without units is refused", refuses[PropsSI["D", "T", {Quantity[300, "Kelvins"], 310}, "P", oneAtm, "Water"], "PropsSI::cpmixed"]];
test["an empty list still gives an empty list", watch[PropsSI["D", "T", {}, "P", oneAtm, "Water"]] === {{}, {}}];
test["10,000 points with units take less than 2 seconds", With[{t = First[AbsoluteTiming[PropsSI["D", "T", Quantity[N[Subdivide[280, 360, 9999]], "Kelvins"], "P", oneAtm, "Water"]]]}, If[t < 2, True, t]]];

(* The other functions *)
critical = Props1SI["Water", "Tcrit", SuppressUnits -> True];
test["Props1SI gives units unless told not to", NumberQ[critical] && same[Props1SI["Water", "Tcrit"], critical, "Kelvins"] && NumberQ[Props1SI["Water", "acentric"]]];
humidity = HAPropsSI["Hda", "T", 298.15, "P", 101325, "R", 0.5];
test["HAPropsSI takes and gives units", same[HAPropsSI["Hda", "T", Quantity[25, "DegreesCelsius"], "P", oneAtm, "R", 0.5], humidity, energy]];
test["HAPropsSI refuses a mixture of values, and an unknown name", {refuses[HAPropsSI["W", "T", 298.15, "P", oneAtm, "R", 0.5], "HAPropsSI::cpmixed"], First[watch[HAPropsSI["W", "Tx", room, "P", oneAtm, "R", 0.5]]]} === {True, $Failed}];
test["PhaseSI takes units", PhaseSI["T", {room, Quantity[400, "Kelvins"]}, "P", oneAtm, "Water"] === {"liquid", "gas"}];
h[] := PropsSI["Hmolar", "T", 300, "Dmolar", 5000, "R134a"];
SetReferenceState["R134a", 300, 5000, 1000, 1]; h1 = h[]; SetReferenceState["R134a", "DEF"];
test["SetReferenceState takes units", watch[SetReferenceState["R134a", room, Quantity[5, "Moles"/"Liters"], Quantity[1, "Kilojoules"/"Moles"], Quantity[1, "Joules"/("Moles" "Kelvins")]]] === {Null, {}} && Abs[h[] - h1] < 1.*^-6 Abs[h1]];

(* Unit names, such as kPa.  The values here are the size of each in SI units, written independently of the paclet. *)
unitNames = "CoolProp`CoolPropUnitNames`";
inch = 0.0254; foot = 0.3048; pound = 0.45359237; force = pound 9.80665; btu = 1055.05585262;
sizes = <|
  "Meters" -> <|"km" -> 1000, "m" -> 1, "cm" -> 0.01, "mm" -> 0.001, "\[Mu]m" -> 1.*^-6, "micron" -> 1.*^-6, "nm" -> 1.*^-9, "in" -> inch, "ft" -> foot, "mi" -> 5280 foot, "mil" -> inch/1000|>,
  "Meters"^3 -> <|"L" -> 0.001, "cc" -> 1.*^-6, "gal" -> 231 inch^3|>,
  "Seconds" -> <|"s" -> 1, "min" -> 60, "hr" -> 3600, "ms" -> 0.001, "\[Mu]s" -> 1.*^-6, "ns" -> 1.*^-9|>,
  "Meters"/"Seconds" -> <|"mph" -> 5280 foot/3600, "kph" -> 1/3.6|>,
  "Kilograms" -> <|"gm" -> 0.001, "kg" -> 1, "lb" -> pound|>,
  "Newtons" -> <|"Newton" -> 1, "mN" -> 0.001, "lbf" -> force|>,
  "Pascals" -> <|"psi" -> force/inch^2, "ksi" -> 1000 force/inch^2, "psf" -> force/foot^2, "atm" -> 101325, "Pa" -> 1, "\[Mu]Pa" -> 1.*^-6, "kPa" -> 1000, "MPa" -> 1.*^6,
    "bar" -> 100000, "torr" -> 101325/760, "mmHg" -> 133.322, "inHg" -> 3386.39, "inH2O" -> 249.089|>,
  "Kelvins" -> <|"K" -> 1, "\[Degree]K" -> 1, "R" -> 5/9, "\[Degree]R" -> 5/9|>,
  "Moles" -> <|"mol" -> 1, "kmol" -> 1000|>,
  "Joules" -> <|"J" -> 1, "kJ" -> 1000, "MJ" -> 1.*^6, "ergs" -> 1.*^-7, "BTU" -> btu, "kBTU" -> 1000 btu, "MBTU" -> 1.*^6 btu|>,
  "Watts" -> <|"W" -> 1, "mW" -> 0.001, "kW" -> 1000, "MW" -> 1.*^6|>,
  "Pascals" "Seconds" -> <|"poise" -> 0.1, "cP" -> 0.001, "\[Mu]P" -> 1.*^-7|>,
  "Coulombs" "Meters" -> <|"debye" -> 3.33564*^-30|>|>;
wrongSize = Flatten[KeyValueMap[Function[{unit, table}, KeyValueMap[Function[{name, size}, With[{q = Quiet[UnitConvert[ToExpression[name], unit]]},
  If[MatchQ[q, _Quantity] && Abs[QuantityMagnitude[q]/size - 1] < 2.*^-5, Nothing, {name, q}]]], table]], sizes], 1];
test["every unit name has the right size", If[wrongSize === {}, True, wrongSize]];
test["there are no other unit names, and K is Wolfram's own",
  Sort[Last[StringSplit[#, "`"]] & /@ Names[unitNames <> "*"]] === Sort[DeleteCases[Flatten[Keys /@ Values[sizes]], "K"]]];
(* A notebook shows a name that is in two contexts in red *)
test["no unit name is also one of Wolfram's", Names["System`" <> #] & /@ DeleteCases[Flatten[Keys /@ Values[sizes]], "K"] // Flatten // # === {} &];
test["every unit name has a usage message", With[{b = Select[Names[unitNames <> "*"], ! StringQ[ToExpression[#, InputForm, Function[x, x::usage, HoldFirst]]] &]}, If[b === {}, True, b]]];
test["values can be written with unit names", same[PropsSI["D", "T", 300 K, "P", 101.325 kPa, "Water"], plain, density] && same[PropsSI["D", "T", 540 R, "P", 1 atm, "Water"], plain, density]];
test["the degree sign can be used with K and R", {300 \[Degree]K, 540 \[Degree]R} === {300 K, 540 R}];
test["unit names can be combined", same[PropsSI["T", "P", 1 atm, "S", 0.4184 kJ/kg/K, "Water"], PropsSI["T", "P", 101325, "S", 418.4, "Water"], "Kelvins"]];
test["results can be converted to a unit name's unit", Abs[QuantityMagnitude[UnitConvert[PropsSI["P", "T", 300 K, "Q", 0, "Water"], kPa]] - PropsSI["P", "T", 300, "Q", 0, "Water"]/1000] < 1.*^-9];
test["\[Degree]C and \[Degree]F are not units, and are refused", {refuses[PropsSI["D", "T", 25 \[Degree]C, "P", 1 atm, "Water"], "PropsSI::cparg"], refuses[PropsSI["D", "T", 77 \[Degree]F, "P", 1 atm, "Water"], "PropsSI::cparg"]} === {True, True}];
test["DSolve still works, since it uses K[1]", FreeQ[{DSolveValue[y'[x] == 3 x g[x], y[x], x], DSolveValue[y'[x] + g[x] y[x] == 0, y[x], x]}, Quantity]];
test["K works in products, quotients, and lists", {K/2, 5 K + 3 K, 1/K, 6 W/(m^2 K^4), 6 W/m/K, {300, 310} K, UnitConvert[Quantity[300., "Kelvins"], K]} ===
  {Quantity[0.5, "Kelvins"], Quantity[8., "Kelvins"], Quantity[1., 1/"Kelvins"], Quantity[6., "Watts"/("Meters"^2 "Kelvins"^4)], Quantity[6., "Watts"/("Meters" "Kelvins")], {Quantity[300., "Kelvins"], Quantity[310., "Kelvins"]}, Quantity[300., "Kelvins"]}];
test["K as a variable: its positive powers are left alone", {K^2, Integrate[K^2, {K, 0, 1}], Sort[K /. Solve[K^2 == 4, K]]} === {HoldForm[K^2] // ReleaseHold, 1/3, {-2, 2}} && FreeQ[K^2, Quantity]];
test["1 K, which Wolfram shortens to K, is a temperature", refuses[PropsSI["D", "T", 1 K, "P", 1 atm, "Water"], "PropsSI::cplib"] &&
  watch[PropsSI["D", "T", {1, 300} K, "P", 1 atm, "Water"]] === {{Missing["Failed"], PropsSI["D", "T", 300 K, "P", 1 atm, "Water"]}, {"PropsSI::cppoints"}}];
test["a unit name can be used for something else", watch[Block[{m = 5, s = 2, R = 3}, {m + s + R, PropsSI["D", "T", 300 K, "P", 1 atm, "Water"]}]] === {{10, PropsSI["D", "T", 300 K, "P", 1 atm, "Water"]}, {}}];

(* cpUnits *)
near[a_, b_] := NumberQ[a] && Abs[a - b] <= 1.*^-12 Abs[b];
test["cpUnits gives a plain SI number for a value with units", near[cpUnits[14.7 psi], 14.7 force/inch^2] && near[cpUnits[Quantity[25, "DegreesCelsius"]], 298.15] &&
  near[cpUnits[4.184 kJ/kg/K], 4184] && near[cpUnits[5 mol/L], 5000] && near[cpUnits[Quantity[50, "Percent"]], 0.5] && cpUnits[1 K] == 1];
test["cpUnits gives every unit name its SI size", With[{b = Flatten[KeyValueMap[Function[{unit, table}, Select[Keys[table], ! TrueQ[Abs[cpUnits[2. ToExpression[#]]/(2 table[#]) - 1] < 2.*^-5] &]], sizes]]}, If[b === {}, True, b]]];
test["cpUnits adds the unit of a parameter", same[cpUnits[996.56, "Dmass"], 996.56, density] && same[cpUnits[2, "d(Hmass)/d(T)|P"], 2., heat] && same[cpUnits[300, "T", PropsSI], 300., "Kelvins"]];
test["a parameter without a unit gives a plain number", {cpUnits[0.5, "Q"], cpUnits[0.5, "R", HAPropsSI]} === {0.5, 0.5}];
test["cpUnits knows the humid air names", same[cpUnits[0.85, "V", HAPropsSI], 0.85, "Meters"^3/"Kilograms"] && same[cpUnits[0.85, "V"], 0.85, "Pascals" "Seconds"] && same[cpUnits[290, "D", HAPropsSI], 290., "Kelvins"]];
test["cpUnits goes both ways for every parameter", With[{b = Select[names, ! near[cpUnits[cpUnits[2.5, #]], 2.5] &]}, If[b === {}, True, b]]];
test["values that are already as asked for come back unchanged", watch[{cpUnits[300], cpUnits[{1, 2.5}], cpUnits[{}], cpUnits[{}, "T"]}] === {{300, {1, 2.5}, {}, {}}, {}} &&
  watch[cpUnits[14.7 psi, "P"]] === {14.7 psi, {"cpUnits::cpunitstoo"}}];
test["cpUnits works on lists, tables, and QuantityArrays", cpUnits[{300 K, Quantity[25, "DegreesCelsius"], 7}] === {300., 298.15, 7} && cpUnits[{{1 kPa, 2 kPa}, {3 kPa, 4 kPa}}] == {{1000., 2000.}, {3000., 4000.}} &&
  cpUnits[QuantityArray[{{1., 2.}, {3., 4.}}, "Kilopascals"]] == {{1000., 2000.}, {3000., 4000.}} && cpUnits[{{1, 2}, {3, 4}}, "T"] === {{1. K, 2. K}, {3. K, 4. K}}];
test["a missing point stays missing both ways", cpUnits[{300 K, Missing["Failed"]}] === {300., Missing["Failed"]} && cpUnits[{300, Missing["Failed"]}, "T"] === {300 K, Missing["Failed"]}];
test["cpUnits refuses a temperature difference, and units it can't convert", AllTrue[{Quantity[5, "DegreesCelsiusDifference"], bad, {300 K, Quantity[5, "DegreesFahrenheitDifference"]}}, refuses[cpUnits[#], "cpUnits::cpnosi"] === True &]];
test["cpUnits refuses what isn't a number", AllTrue[{x, "300", I, Infinity, Quantity[x, "Kelvins"], {1, x}, 25 \[Degree]C}, refuses[cpUnits[#], "cpUnits::cparg"] === True &] && refuses[cpUnits[x, "T"], "cpUnits::cparg"]];
test["cpUnits refuses a wrong name or function", {refuses[cpUnits[1, "NotAName"], "cpUnits::cplib"], refuses[cpUnits[1, "Dmass", HAPropsSI], "cpUnits::cparg"], refuses[cpUnits[1, T], "cpUnits::cparg"], refuses[cpUnits[1, "T", PhaseSI], "cpUnits::cparg"]} === {True, True, True, True}];
test["cpUnits with too many arguments, or none, gives a message", {watch[cpUnits[]][[2]], watch[cpUnits[1, "T", PropsSI, 4]][[2]]} === {{"cpUnits::argb"}, {"cpUnits::argb"}}];
test["plain numbers from cpUnits give the same property", same[cpUnits[PropsSI["D", "T", cpUnits[room], "P", cpUnits[1 atm], "Water"], "D"], plain, density]];
test["cpUnits takes less than a second for 10,000 values each way", With[{t = First[AbsoluteTiming[cpUnits[cpUnits[N[Range[10000]], "T"]]]]}, If[t < 1, True, t]]];
finish[];
