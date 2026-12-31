(* ::Package:: *)

(* The public functions.  Everything that touches the library is in CoolPropFFI.wl. *)

(* CoolProp and RefpropLink would share one copy of REFPROP in this kernel, and could give each other's
   values with no error.  Stop before anything is defined. *)
If[MemberQ[$Packages, "RefpropLink`"],
  General::cprefprop = "CoolProp and RefpropLink can't be used in the same kernel, because they would share one copy of REFPROP and could give wrong values. Evaluate Quit[], and then load only one of them.";
  Message[General::cprefprop]; Abort[]];

BeginPackage["CoolProp`"];

PropsSI::usage = "PropsSI[output, name1, value1, name2, value2, fluid] gives a property of a fluid from two known properties. Lists of values give a list of results.\nPropsSI[\"output1,output2,...\", ...] or PropsSI[{output1, output2, ...}, ...] gives a list of several properties.\nPlain numbers are in SI units. Values with units give results with units.";
Props1SI::usage = "Props1SI[fluid, output] gives a constant of a fluid, such as its critical temperature, with its unit. With SuppressUnits -> True, it is a plain number in SI units.";
HAPropsSI::usage = "HAPropsSI[output, name1, value1, name2, value2, name3, value3] gives a property of humid air from three known properties.\nPlain numbers are in SI units. Values with units give results with units.";
PhaseSI::usage = "PhaseSI[name1, value1, name2, value2, fluid] gives the name of the phase of a fluid.";
GetGlobalParamString::usage = "GetGlobalParamString[name] gives a text from CoolProp, such as \"version\". A list of names, such as \"fluids_list\" or \"parameter_list\", is given as a list.\nGetGlobalParamString[\"errstring\"] and GetGlobalParamString[\"warnstring\"] give the text of the last error or warning, also if its message was hidden, and clear it.";
GetParameterInformation::usage = "GetParameterInformation[name] gives an association that describes a parameter.\nGetParameterInformation[name, kind] gives its \"Units\", \"LongName\", \"ShortName\", or \"IO\".";
GetFluidParamString::usage = "GetFluidParamString[fluid, name] gives a text about a fluid, such as its \"aliases\", \"CAS\", or \"formula\".";
SetReferenceState::usage = "SetReferenceState[fluid, state] sets the reference state of a fluid to \"IIR\", \"ASHRAE\", \"NBP\", or \"DEF\".\nSetReferenceState[fluid, T, rhomolar, hmolar0, smolar0] sets the molar enthalpy and entropy at a temperature and molar density.\nA reference state applies to every calculation in this kernel.";
SetLibrary::usage = "SetLibrary[path] uses the CoolProp library in a file or folder, and saves the choice.\nSetLibrary[] opens a dialog to choose the file.\nSetLibrary[Automatic] forgets the choice, and searches for the library again.";
cpUnits::usage = "cpUnits[x] converts a value with units to CoolProp's SI units, and gives a plain number.\ncpUnits[x, name] gives a plain number the unit of a parameter, such as \"Dmass\" or \"T\".\ncpUnits[x, name, HAPropsSI] uses the parameter names of HAPropsSI, where some have another meaning.\nx can also be a list.";
SuppressUnits::usage = "SuppressUnits is an option. With SuppressUnits -> True, Props1SI gives a plain number in SI units.";

General::cplib = "CoolProp: `1`";
General::cpwarn = "CoolProp Warning: `1`";
General::cppoints = "`1` of `2` points failed. Point `3`: CoolProp: `4`";
General::cpresults = "`1` of `2` results failed. The first is \"`3`\"`4`: CoolProp: `5`";
General::cparg = "`1` is not `2`.";
General::cpcall = "The call to the CoolProp library could not be made.";
General::cpnolib = "No CoolProp library was found. Install the CoolProp shared library, version 8.1.0 or later. If it is not in the usual folder, use SetLibrary to choose the file.";
General::cpnotlib = "`1` was not found, or is not a CoolProp library that this computer can use.";
General::cpold = "`1` is CoolProp `2`. This paclet needs CoolProp 8.1.0 or later. If you also have a newer library, use SetLibrary to choose it. For an older version, use the compiled Mathematica wrapper from the source code of that version.";
General::cprestart = "`1` will be used after the kernel restarts, because only one CoolProp library can be open at a time on this system. Evaluate Quit[], and then load CoolProp again.";
General::cpnotkept = "`1` can only be used after the kernel restarts, and the choice could not be saved for then.";
General::cpsettings = "The saved choice of a library in `1` could not be read. Use SetLibrary to choose it again.";
General::cpnosave = "`1` is in use, but the choice could not be saved for the next session.";
General::cpmixed = "Some values have units and others don't. Give units for all of them, or for none.";
General::cpunits = "A value in `1` can't be used for \"`2`\", which `3`.";
General::cpnosi = "A value in `1` can't be converted to a plain number in SI units.";
General::cpunitstoo = "`1` already has units, so it was not changed.";
General::cpunit = "CoolProp gives a unit that this paclet doesn't know: `1`. Use plain numbers in SI units.";
General::cpnofe = "A file dialog needs a notebook. Use SetLibrary with the path of the file.";

Begin["`Private`"];
Needs["CoolProp`CoolPropFFI`"];
Needs["CoolProp`CoolPropPaths`"];
Needs["CoolProp`CoolPropUnits`"];

(* Messages and failures *)

(* Wolfram shortens long text in a message.  CoolProp's text must be shown whole. *)
issue[symbol_, tag : "cplib" | "cpwarn", args___] := Block[{$MessagePrePrint = Identity, Internal`$MessageFormatter = bare}, Message[MessageName[symbol, tag], args]];
issue[symbol_, tag_, args___] := Block[{$MessagePrePrint = Identity}, Message[MessageName[symbol, tag], args]];
(* CoolProp's own text starts with "CoolProp:" or "CoolProp Warning:", and not with the function and the tag, which are
   the paclet's.  It is still that message for Quiet, Check, and Off.  Wolfram gives its formatter the message's name and
   its text, for these messages and for its own General::stop, which keeps its name.  The formatter isn't documented:
   a Wolfram version without it shows the name, as in PropsSI::cplib, and nothing else changes. *)
SetAttributes[bare, HoldFirst];
bare[_[_, "cplib" | "cpwarn"], StringForm[template_String, t_String]] := plain[StringReplace[template, "`1`" -> t]];
bare[name_, filled_] := plain[ToString[HoldForm[name]] <> ": " <> ToString[filled, PageWidth -> Infinity]];
(* The screen, a file, and a notebook each show a text in another way.  These give it without quotation marks. *)
plain[t_] := If[TrueQ[$Notebooks], OutputForm[t], TextForm[t]];
note[tag_, args___] := Replace[caller, Hold[symbol_] :> issue[symbol, tag, args]];  (* a message that doesn't end the call *)
fail[tag_, args___] := Throw[failure[tag, args], failTag];

(* Reading CoolProp's error or warning text clears it, and it is always read for the message.  So the last ones are
   saved here, for GetGlobalParamString.  A failure that isn't CoolProp's saves "", so that an old error isn't taken for it. *)
$texts = <|"errstring" -> "", "warnstring" -> ""|>;
(* save[name, text] gives the text for the message.  A very long one is cut in the middle, because CoolProp puts names
   that the user gave before and after the reason. *)
save[name_, t_] := ($texts[name] = t; If[StringLength[t] <= 2000, t,
  StringTake[t, 1000] <> " ... " <> StringTake[t, -500] <> "\nThis is part of a text of " <> ToString[StringLength[t]] <> " characters. GetGlobalParamString[\"" <> name <> "\"] gives all of it."]);

(* run[symbol, expr] gives the value of expr, or one message on symbol and $Failed.  The library keeps the text of an
   error or a warning until it is read, so old ones are dropped first, and a new warning is shown with the result.
   All of it is one step for a scheduled task or a Dynamic, which could otherwise take the text, or leave its own.
   So nothing in expr may wait for the user. *)
SetAttributes[run, HoldAll];
run[symbol_, expr_] := PreemptProtect[Block[{caller = Hold[symbol]}, Module[{r, warning},
  If[StringQ[$library], Quiet[cpSafe[cpForget[$library]]]];
  r = Catch[Quiet[cpSafe[expr], {cpCall::nolib, cpCall::nofun, cpCall::nargs, cpCall::badarg, cpCall::failed}], failTag];
  If[Head[r] === cpError, r = failure["cplib", errorOr[Last[r]]]];
  Switch[r, failure["cplib", _], r = failure["cplib", save["errstring", Last[r]]], _failure | $Failed, save["errstring", ""]];
  Switch[r,
    _failure, issue[symbol, Sequence @@ r]; $Failed,
    $Failed, issue[symbol, "cpcall"]; $Failed,
    _, warning = If[StringQ[$library], cpWarning[$library], ""];
      If[warning =!= "", issue[symbol, "cpwarn", save["warnstring", StringTrim[warning]]]]; r]]]];
errorOr[text_] := With[{t = StringTrim[text]}, If[t === "", "the calculation failed, and no reason was given.", t]];
$room = 1000000;  (* CoolProp drops a text that doesn't fit *)
errorText[] := With[{r = cpCall[lib[], "get_global_param_string", "errstring", {"", $room}, $room]},
  If[First[r] === 1, errorOr[r[[2, 2]]], "The text of the error was too long to read."]];

(* f[a, b] with the wrong number of arguments gives a message, and stays as it is, like a built-in function *)
SetAttributes[expects, HoldFirst];
expects[symbol_, n_Integer] := symbol[a___] := Null /; (If[Length[{a}] =!= n,
  If[Length[{a}] === 1, Message[symbol::argr, symbol, n], Message[symbol::argrx, symbol, Length[{a}], n]]]; False);
expects[symbol_, {least_, most_}] := symbol[a___] := Null /; (
  If[Length[{a}] === 1, Message[symbol::argtu, symbol, least, most], Message[symbol::argt, symbol, Length[{a}], least, most]]; False);

(* The library.  It is found when the paclet loads in a notebook, and otherwise at the first call. *)

$library = None;
lib[] := If[StringQ[$library], $library, find[]];
find[] := Module[{found = cpLocate[]},
  If[found["Library"] === None, If[found["Problems"] === {}, fail["cpnolib"], fail @@ Last[found["Problems"]]]];
  Scan[note @@ # &, found["Problems"]];
  $library = found["Library"]];

SetLibrary[path_String] := run[SetLibrary, use[path]];
SetLibrary[] := If[$FrontEnd === Null, run[SetLibrary, fail["cpnofe"]],  (* the dialog is not in run, because it waits for the user *)
  With[{file = SystemDialogInput["FileOpen", First[$cpFolders, $HomeDirectory]]}, If[StringQ[file], SetLibrary[file], $Canceled]]];
SetLibrary[Automatic] := run[SetLibrary, If[! cpSave[None], fail["cpsettings", $cpSettings]]; automatic[]];
SetLibrary[other_] := run[SetLibrary, fail["cparg", shown[other], "the path of a file, or Automatic"]];
SetLibrary[a___] := Null /; (Message[SetLibrary::argt, SetLibrary, Length[{a}], 0, 1]; False);
use[path_] := Module[{full = cpResolve[path], check},
  check = cpCheckLibrary[full];
  If[MatchQ[check, {"cprestart", _}], If[! cpSave[full], fail["cpnotkept", full]]; Return[restart[full], Module]];
  If[ListQ[check], fail @@ check];
  If[! cpSave[full], note["cpnosave", full]];
  $library = full];
restart[path_] := If[StringQ[$library], note["cprestart", path]; $library, fail["cprestart", path]];  (* the library in use stays in use *)
automatic[] := Module[{wait = SelectFirst[cpLocate[]["Problems"], First[#] === "cprestart" &]},
  If[ListQ[wait], restart[Last[wait]], $library = None; lib[]]];

(* Shows which library was found, or a message that says how to get one *)
welcome[] := With[{path = run[SetLibrary, lib[]]}, If[StringQ[path],
  Print[Framed["Found CoolProp library version " <> GetGlobalParamString["version"] <> "\n" <> path, Background -> LightGreen, FrameStyle -> None]]]];

(* Arguments *)

shown[x_] := StringTake[ToString[x, InputForm, PageWidth -> Infinity], UpTo[200]];
text[x_] := If[StringQ[x] && x =!= "" && StringFreeQ[x, FromCharacterCode[0]], x, fail["cparg", shown[x], "a name in quotation marks"]];
number[x_] := With[{v = If[NumericQ[x], Quiet[N[x]], x]}, If[Head[v] === Real && MachineNumberQ[v], v, fail["cparg", shown[x], "a real number"]]];

(* Values given as lists become lists of the same length; plain numbers stay as they are if there are no lists *)
aligned[values__] := Module[{v = If[ListQ[#], numbers[#], number[#]] & /@ {values}, sizes},
  sizes = DeleteDuplicates[Length /@ Select[v, ListQ]];
  Which[
    sizes === {}, v,
    Length[sizes] > 1, fail["cparg", "A set of lists with " <> StringRiffle[Length /@ Select[v, ListQ], ", ", " and "] <> " values", "a set of lists of the same length"],
    True, If[ListQ[#], #, ConstantArray[#, First[sizes]]] & /@ v]];
numbers[x_] := With[{v = Developer`ToPackedArray[N[x]]}, If[Developer`PackedArrayQ[v, Real, 1], v, number /@ x]];

(* withUnits[f, values, names, unitOf, output] gives f[values as plain numbers], with the unit of the output if the
   values had units.  Nothing is looked up for plain numbers. *)
withUnits[f_, given_, names_, unitOf_, output_] := With[{values = kelvin /@ given}, If[! cpHasUnits[values], f[values],
  Module[{in, r},
    Scan[If[! cpHasUnits[{#}], aligned[#]] &, values];  (* so that 25 x is reported as not a number, and not as one without a unit *)
    in = cpIn[values, unitOf[withoutPhase[#]] & /@ names, names];
    If[StringQ[First[in]], fail @@ in];
    r = f[First[in]];
    Which[
      output === None || ! Last[in] || r === {}, r,
      StringQ[output], cpOut[r, unitOf[output], True],
      MatrixQ[r], Transpose[MapThread[cpOut[#1, unitOf[#2], True] &, {Transpose[r], output}]],  (* one row for each point *)
      True, MapThread[cpOut[#1, unitOf[#2], True] &, {r, output}]]]]];
(* Wolfram shortens 1 K to K *)
kelvin[x_] := Which[x === K, Quantity[1., "Kelvins"], ListQ[x] && ! Developer`PackedArrayQ[x] && MemberQ[x, K], Replace[x, K -> Quantity[1., "Kelvins"], {1}], True, x];
(* "T|liquid" is a temperature, with a phase that the user imposes.  The library has units for "T" only. *)
withoutPhase[name_] := If[StringQ[name] && ! StringStartsQ[name, "d("], First[StringSplit[name, "|", 2]], name];
(* A name that the library doesn't know gives the library's own text *)
unitOf[name_] := Replace[cpUnit[lib[], name], {$Failed :> fail["cplib", errorText[]], p_List :> fail @@ p}];
humidUnitOf[name_] := Replace[cpHAUnit[name], $Failed :> fail["cparg", shown[name], "a humid air parameter"]];

(* One call for each point, or for the only point.  A point that fails in CoolProp becomes Missing["Failed"]. *)
pointwise[f_, v : {__List}] := Module[{r = MapThread[Catch[f[##], failTag] &, v]},
  Scan[Replace[#, bad : Except[failure["cplib", _], _failure] :> Throw[bad, failTag]] &, r];
  report[Replace[r, _failure -> Missing["Failed"], {1}], Replace[SelectFirst[r, Head[#] === failure &], failure[_, t_] :> t]]];
pointwise[f_, v_List] := f @@ v;
report[r_, reason_] := With[{bad = Flatten[Position[r, Missing["Failed"], {1}, Heads -> False]]},
  If[bad =!= {}, note["cppoints", Length[bad], Length[r], First[bad], save["errstring", reason]]]; r];

(* A text result can be longer than expected, so a second try has room for the longest one *)
textFrom[name_, args__] := Module[{r = cpCall[lib[], name, args, {"", 10000}, 10000]},
  If[First[r] =!= 1, errorText[]; r = cpCall[lib[], name, args, {"", 4000000}, 4000000]];
  If[First[r] === 1, r[[2, -2]], fail["cplib", errorText[]]]];
value[r_] := If[r === Indeterminate, fail["cplib", errorText[]], r];

(* Properties *)

PropsSI[output_, name1_, value1_, name2_, value2_, fluid_] := run[PropsSI, With[{wanted = outputs[output]},
  Scan[text, {name1, name2, fluid}];
  withUnits[propsSI[wanted, name1, name2, fluid, aligned @@ #] &, {value1, value2}, {name1, name2}, unitOf, wanted]]];
(* One name stays a text, and gives one result for each point.  "D,H" and {"D", "H"} become a list, and give a list. *)
outputs[x_String] /; StringContainsQ[x, ","] := With[{names = StringTrim[StringSplit[x, ",", All]]},
  If[MemberQ[names, ""], fail["cparg", shown[x], "a list of names with one comma between them"], text /@ names]];
outputs[{}] := fail["cparg", "{}", "a name or a list of names"];
outputs[x_List] := If[StringQ[#] && StringContainsQ[#, ","], fail["cparg", shown[#], "a single name"], text[#]] & /@ x;
outputs[x_] := text[x];

propsPoint[output_, name1_, name2_, fluid_][v1_, v2_] := value[First[cpCall[lib[], "PropsSI", output, name1, v1, name2, v2, fluid]]];
(* CoolProp's text for a result that failed in propsTable, which gives none *)
propsReason[args__][v1_, v2_] := Replace[Catch[propsPoint[args][v1, v2], failTag], {failure[_, t_] :> t, _ -> errorOr[""]}];

(* All of the results in one call: every output at the first point, then at the second, and so on.
   The library splits the outputs at commas.  A result that failed is Missing["Failed"]. *)
propsTable[names_, name1_, name2_, fluid_, {v1_, v2_}] := Module[
  (* The library knows the old names, such as REFPROP-Water, only in its other functions *)
  {n = Length[v1], m = Length[names], parts = StringSplit[StringReplace[fluid, StartOfString ~~ "REFPROP-MIX:" | "REFPROP-" -> "REFPROP::"], "::", 2], r, reason},
  (* The marker shows which results the library didn't write.  Fractions stay in the fluid's name. *)
  r = cpCall[lib[], "PropsSImulti", StringRiffle[names, ","], name1, v1, n, name2, v2, n,
    If[Length[parts] === 2, First[parts], "?"], Last[parts], {1.}, 1, ConstantArray[-1.*^99, n m], {n}, {m}][[2]];
  If[r[[-2 ;;]] === {{n}, {m}},
    r = r[[-3]],
    reason = errorText[];
    If[! StringContainsQ[reason, "No outputs were able to be calculated"],
      (* For a single result, the library gives this text for a bad name and for a bad value.  With the point given twice,
         only a bad name still ends the call. *)
      If[n m === 1, Return[Take[propsTable[names, name1, name2, fluid, {Join[v1, v1], Join[v2, v2]}], 1], Module]];
      fail["cplib", reason]];
    r = ConstantArray[Indeterminate, n m]];
  If[FreeQ[r, Indeterminate | -1.*^99], r, Replace[r, Indeterminate | -1.*^99 -> Missing["Failed"], {1}]]];

propsSI[_, _, _, _, {{}, {}}] := {};
propsSI[output_String, name1_, name2_, fluid_, v : {_List, _List}] := With[{r = propsTable[{output}, name1, name2, fluid, v]},
  If[FreeQ[r, _Missing], r, report[r, propsReason[output, name1, name2, fluid] @@ v[[All, firstMissing[r]]]]]];
propsSI[output_String, name1_, name2_, fluid_, v_] := propsPoint[output, name1, name2, fluid] @@ v;
propsSI[names_List, name1_, name2_, fluid_, v_] := Module[{lists = ListQ[First[v]], points, r, m = Length[names], first, reason},
  points = If[lists, v, List /@ v];
  r = propsTable[names, name1, name2, fluid, points];
  If[! FreeQ[r, _Missing],
    first = QuotientRemainder[firstMissing[r] - 1, m] + 1;  (* the point and the output *)
    reason = propsReason[names[[Last[first]]], name1, name2, fluid] @@ points[[All, First[first]]];
    If[! lists && FreeQ[r, _Real], fail["cplib", reason]];
    note["cpresults", Count[r, _Missing], Length[r], names[[Last[first]]], If[lists, " at point " <> ToString[First[first]], ""], save["errstring", reason]]];
  If[lists, Partition[r, m], r]];
firstMissing[r_] := First[FirstPosition[r, _Missing, {1}, {1}, Heads -> False]];
expects[PropsSI, 6];

Options[Props1SI] = {SuppressUnits -> False};
Props1SI[fluid_, output : Except[_Rule | _RuleDelayed], OptionsPattern[]] := run[Props1SI, With[
  {r = value[First[cpCall[lib[], "Props1SI", text[fluid], text[output]]]]},
  If[TrueQ[OptionValue[SuppressUnits]], r,
    (* The library takes the two names in either order *)
    cpOut[r, If[cpUnit[lib[], output] === $Failed, unitOf[fluid], unitOf[output]], True]]]];
expects[Props1SI, 2];

HAPropsSI[output_, name1_, value1_, name2_, value2_, name3_, value3_] := run[HAPropsSI,
  Scan[text, {output, name1, name2, name3}];
  withUnits[pointwise[humidPoint[output, name1, name2, name3], aligned @@ #] &, {value1, value2, value3}, {name1, name2, name3}, humidUnitOf, output]];
humidPoint[output_, name1_, name2_, name3_][v1_, v2_, v3_] := value[First[cpCall[lib[], "HAPropsSI", output, name1, v1, name2, v2, name3, v3]]];
expects[HAPropsSI, 7];

(* PhaseSI reports success even when it fails, and returns "unknown: <error>" *)
PhaseSI[name1_, value1_, name2_, value2_, fluid_] := run[PhaseSI,
  Scan[text, {name1, name2, fluid}];
  withUnits[pointwise[phasePoint[name1, name2, fluid], aligned @@ #] &, {value1, value2}, {name1, name2}, unitOf, None]];
phasePoint[name1_, name2_, fluid_][v1_, v2_] := Module[{r = cpCall[lib[], "PhaseSI", name1, v1, name2, v2, fluid, {"", $room}, $room], phase},
  phase = r[[2, -2]];
  Which[
    StringStartsQ[phase, "unknown"], fail["cplib", errorOr[StringDelete[phase, StartOfString ~~ "unknown" ~~ ":" | ""]]],
    First[r] =!= 1 || phase === "", fail["cplib", errorText[]],
    True, phase]];
expects[PhaseSI, 5];

(* Units *)

cpUnits[x_] := run[cpUnits, With[{r = cpSI[kelvins[x]]}, If[MatchQ[r, {"cpnosi", _}], fail @@ r]; valid[r]; r]];
cpUnits[x_, name_, function_ : PropsSI] := run[cpUnits, Module[{unit, v = kelvins[x]},
  unit = Switch[function, PropsSI, unitOf, HAPropsSI, humidUnitOf, _, fail["cparg", shown[function], "PropsSI or HAPropsSI"]][text[name]];
  If[cpHasUnits[{v}], note["cpunitstoo", shown[x]]; x, valid[v]; If[unit === None, x, cpAttach[N[v], unit]]]]];
cpUnits[a___] := Null /; (Message[cpUnits::argb, cpUnits, Length[{a}], 1, 3]; False);
kelvins[x_] := If[Developer`PackedArrayQ[x], x, Replace[x, K -> Quantity[1., "Kelvins"], {0, -1}]];
(* A point that failed is Missing, and stays so *)
valid[x_List] := If[! Developer`PackedArrayQ[x, Integer] && ! Developer`PackedArrayQ[x, Real], Scan[valid, x]];
valid[_Missing] := Null;
valid[x_] := number[x];

(* Information *)

GetGlobalParamString[name : "errstring" | "warnstring"] := PreemptProtect[With[{t = $texts[name]}, save[name, ""]; t]];
(* These texts are lists of names with commas.  They come back as a list. *)
$lists = {"fluids_list", "FluidsList", "fluidslist", "incompressible_list_pure", "incompressible_list_solution", "mixture_binary_pairs_list", "parameter_list", "predefined_mixtures", "cubic_fluids_list"};
GetGlobalParamString[name_] := run[GetGlobalParamString, With[{t = textFrom["get_global_param_string", text[name]]}, If[MemberQ[$lists, name], StringSplit[t, ","], t]]];
expects[GetGlobalParamString, 1];

GetFluidParamString[fluid_, name_] := run[GetFluidParamString, textFrom["get_fluid_param_string", text[fluid], text[name]]];
expects[GetFluidParamString, 2];

$kinds = <|"Units" -> "units", "LongName" -> "long", "ShortName" -> "short", "IO" -> "IO"|>;
information[name_, kind_] := With[{r = cpCall[lib[], "get_parameter_information_string", name, {$kinds[kind], 2000}, 2000]},
  If[First[r] === 1, r[[2, 2]], fail["cplib", errorText[]]]];
GetParameterInformation[name_] := run[GetParameterInformation, With[{n = text[name]}, AssociationMap[information[n, #] &, Keys[$kinds]]]];
GetParameterInformation[name_, kind_] := run[GetParameterInformation,
  If[! KeyExistsQ[$kinds, kind], fail["cparg", shown[kind], "\"Units\", \"LongName\", \"ShortName\", or \"IO\""]]; information[text[name], kind]];
expects[GetParameterInformation, {1, 2}];

(* Reference states *)

SetReferenceState[fluid_, state_] := run[SetReferenceState,
  If[First[cpCall[lib[], "set_reference_stateS", text[fluid], text[state]]] =!= 1, fail["cplib", errorText[]]]];
SetReferenceState[fluid_, t_, rhomolar_, hmolar0_, smolar0_] := run[SetReferenceState,
  text[fluid];
  withUnits[If[First[cpCall[lib[], "set_reference_stateD", fluid, Sequence @@ (number /@ #)]] =!= 1, fail["cplib", errorText[]]] &,
    {t, rhomolar, hmolar0, smolar0}, {"T", "Dmolar", "Hmolar", "Smolar"}, unitOf, None]];
SetReferenceState[a___] := Null /; (If[Length[{a}] === 1, Message[SetReferenceState::argtu, SetReferenceState, 2, 5], Message[SetReferenceState::argt, SetReferenceState, Length[{a}], 2, 5]]; False);

End[];
EndPackage[];

(* Unit names, such as kPa, for the user.  They load last, so that none of the code above can use one by mistake. *)
Needs["CoolProp`CoolPropUnitNames`"];

(* Only in a notebook: the text would get into a script's output, and each parallel kernel would show its own *)
If[TrueQ[$Notebooks], CoolProp`Private`welcome[]];
