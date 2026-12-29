(* ::Package:: *)

(* Units in and out.  The units come from the library itself, except for humid air, where the library has no table.
   A problem is returned as {message name, arguments...}. *)

BeginPackage["CoolProp`CoolPropUnits`", {"CoolProp`CoolPropFFI`"}];
cpUnit::usage = "cpUnit[library, parameter] gives the Wolfram unit of a parameter or derivative, None if it has no unit, $Failed if the library doesn't know the name, or a problem.";
cpUnitFromText::usage = "cpUnitFromText[text] gives the Wolfram unit for one of CoolProp's unit texts, None, or a problem.";
cpHAUnit::usage = "cpHAUnit[name] gives the Wolfram unit of a humid air parameter, None if it has no unit, or $Failed if the name is unknown.";
cpHasUnits::usage = "cpHasUnits[values] is True if any of the values has a unit.";
cpIn::usage = "cpIn[values, units, names] returns {values as plain SI numbers, True if units were used}, or a problem. Each value may be a list.";
cpOut::usage = "cpOut[result, unit, used] gives the result with its unit if used is True.";
cpSI::usage = "cpSI[x] gives a value, or lists of values, with any units converted to SI units and removed, or a problem.";
cpAttach::usage = "cpAttach[x, unit] gives a number, or lists of numbers, with a unit.";
Begin["`Private`"];

(* A hyphen alone means that there is no unit.  In Pa-s and C-m it means times. *)
$units = <|
  "-" -> None, "" -> None, "mol/mol" -> None, "kg/kg" -> None,
  "K" -> "Kelvins", "1/K" -> 1/"Kelvins",
  "Pa" -> "Pascals", "1/Pa" -> 1/"Pascals", "Pa-s" -> "Pascals" "Seconds",
  "kg/m^3" -> "Kilograms"/"Meters"^3, "mol/m^3" -> "Moles"/"Meters"^3, "kg/mol" -> "Kilograms"/"Moles",
  "J/kg" -> "Joules"/"Kilograms", "J/mol" -> "Joules"/"Moles",
  "J/kg/K" -> "Joules"/("Kilograms" "Kelvins"), "J/mol/K" -> "Joules"/("Moles" "Kelvins"),
  "W/m/K" -> "Watts"/("Meters" "Kelvins"), "N/m" -> "Newtons"/"Meters", "m/s" -> "Meters"/"Seconds", "C-m" -> "Coulombs" "Meters"
|>;
cpUnitFromText[text_String] := Lookup[$units, text, {"cpunit", text}];

cpUnit[library_, name_String] := Module[{parts, r},
  (* d(d(a)/d(b)|c)/d(e)|f: the first part is as long as possible, so it can be a derivative too *)
  parts = StringCases[name, StartOfString ~~ "d(" ~~ a__ ~~ ")/d(" ~~ b : Except["(" | ")"] .. ~~ ")|" ~~ Except["|"] .. ~~ EndOfString :> {a, b}];
  r = If[parts =!= {}, ratio @@ (cpUnit[library, #] & /@ First[parts]),
    With[{t = cpCall[library, "get_parameter_information_string", name, {"units", 2000}, 2000]}, If[First[t] === 1, cpUnitFromText[t[[2, 2]]], $Failed]]];
  If[r === $Failed || ListQ[r], r, cpUnit[library, name] = r]];
ratio[a_, b_] := Which[
  a === $Failed || b === $Failed, $Failed, ListQ[a], a, ListQ[b], b,
  True, With[{u = (a /. None -> 1)/(b /. None -> 1)}, If[u === 1, None, u]]];

(* From Web/fluid_properties/HumidAir.rst and src/HumidAirProp.cpp.  "Per kilogram of dry air" and "per kilogram of
   humid air" are both J/kg here, because a unit can't show the difference. *)
$humid = Association[Flatten[Thread[#[[1]] -> #[[2]]] & /@ {
  {"T", "Tdb", "T_db", "B", "Twb", "T_wb", "WetBulb", "D", "Tdp", "T_dp", "DewPoint"} -> "K",
  {"P", "P_w"} -> "Pa",
  {"H", "Hda", "Enthalpy", "Hha", "U", "Uda", "InternalEnergy", "Uha"} -> "J/kg",
  {"S", "Sda", "Entropy", "Sha", "C", "cp", "Cha", "cp_ha", "CV", "CVha", "cv_ha"} -> "J/kg/K",
  {"K", "k", "Conductivity"} -> "W/m/K",
  {"M", "Visc", "mu"} -> "Pa-s",
  {"speed_of_sound"} -> "m/s",
  {"V", "Vda", "Vha"} -> "m^3/kg",
  {"psi_w", "Y", "R", "RH", "RelHum", "W", "Omega", "HumRat", "Z", "isentropic_exponent"} -> "-"}]];
cpHAUnit[name_] := With[{t = Lookup[$humid, name, $Failed]}, Which[t === $Failed, $Failed, t === "m^3/kg", "Meters"^3/"Kilograms", True, cpUnitFromText[t]]];

(* A QuantityArray's head depends on the Wolfram version *)
plainList[x_] := If[MemberQ[{StructuredArray, QuantityArray}, Head[x]], Normal[x], x];
cpHasUnits[values_] := AnyTrue[plainList /@ values, ! Developer`PackedArrayQ[#] && ! FreeQ[#, Quantity] &];

(* Values without a unit, such as a quality, and empty lists don't count as mixed with the others *)
kind[{}] := "none";
kind[x_List] := With[{q = Count[x, _Quantity]}, Which[q === 0, "plain", q === Length[x], "units", True, "both"]];
kind[_Quantity] := "units";
kind[_] := "plain";
cpIn[values_, units_, names_] := Catch[Module[{v = plainList /@ values, kinds, used},
  kinds = kind /@ v;
  used = Pick[kinds, # =!= None & /@ units];
  If[MemberQ[kinds, "both"] || SubsetQ[used, {"units", "plain"}], Throw[{"cpmixed"}, problem]];
  {MapThread[If[#2 === "units", convert[##], #1] &, {v, kinds, units, names}], MemberQ[used, "units"]}], problem];

(* A list is converted in one step for each different unit in it *)
convert[x_List, _, unit_, name_] := Module[{from = unitPart /@ x, r = QuantityMagnitude /@ x, at},
  Do[at = Flatten[Position[from, u, {1}, Heads -> False]]; r[[at]] = magnitudes[r[[at]], u, unit, name], {u, DeleteDuplicates[from]}]; r];
convert[x_, _, unit_, name_] := First[magnitudes[{QuantityMagnitude[x]}, unitPart[x], unit, name]];
unitPart[q_] := If[QuantityQ[q], QuantityUnit[q], Last[q]];  (* Wolfram leaves a unit that it doesn't know as it is *)
magnitudes[x_, from_, unit_, name_] := Module[{to = If[unit === None, "DimensionlessUnit", unit], r},
  If[! FreeQ[x, QuantityMagnitude], wrong[from, name, unit]];
  If[from === to, Return[x, Module]];
  (* A difference of 5 degrees would become 5 K, so it isn't a temperature *)
  If[(to === "Kelvins" && StringQ[from] && StringEndsQ[from, "Difference"]) || ! TrueQ[Quiet[CompatibleUnitQ[from, to]]], wrong[from, name, unit]];
  (* Wolfram gives a message, and a wrong number, for a unit such as joules per degree on the Celsius scale *)
  r = Quiet[Check[UnitConvert[Quantity[N[x], from], to], $Failed]];
  If[r === $Failed, wrong[from, name, unit]];
  If[ListQ[r], If[MatchQ[#, _Quantity], QuantityMagnitude[#], #] & /@ r, wrong[from, name, unit]]];
wrong[from_, name_, unit_] := Throw[{"cpunits", shown[from], name, If[unit === None, "has no unit", "is in " <> shown[unit]]}, problem];
shown[unit_] := ToString[unit, InputForm];

(* CoolProp's units are all SI, so a value can be converted without knowing which parameter it is *)
cpSI[x_] := Catch[plainSI[plainList[x]], problem, Function[{p, tag}, {"cpnosi", p[[2]]}]];
plainSI[x_List] := Which[
  Developer`PackedArrayQ[x] || FreeQ[x, Quantity], x,
  AnyTrue[x, ListQ], plainSI /@ x,
  True, Module[{r = x, at = Flatten[Position[x, _Quantity, {1}, Heads -> False]]}, r[[at]] = convertSI[x[[at]]]; r]];
plainSI[x_Quantity] := First[convertSI[{x}]];
plainSI[x_] := x;
convertSI[x_] := Module[{from = unitPart /@ x, r = QuantityMagnitude /@ x, at},
  Do[at = Flatten[Position[from, u, {1}, Heads -> False]]; r[[at]] = magnitudes[r[[at]], u, baseUnit[u], ""], {u, DeleteDuplicates[from]}]; r];
baseUnit[u_] := With[{q = Quiet[Check[UnitConvert[Quantity[1., u], "SIBase"], $Failed]]},
  Which[MatchQ[q, _Quantity], QuantityUnit[q], NumberQ[q], None, True, wrong[u, "", None]]];

cpAttach[x_List, unit_] := If[AnyTrue[x, ListQ], cpAttach[#, unit] & /@ x, cpOut[x, unit, True]];
cpAttach[x_, unit_] := If[MissingQ[x], x, cpOut[x, unit, True]];

cpOut[r_, None, _] := r;
cpOut[r_Missing, _, _] := r;
cpOut[r_, _, False] := r;
cpOut[r_List, unit_, True] := If[FreeQ[r, _Missing], If[r === {}, r, Quantity[r, unit]], If[MissingQ[#], #, Quantity[#, unit]] & /@ r];
cpOut[r_, unit_, True] := Quantity[r, unit];

End[];
EndPackage[];
