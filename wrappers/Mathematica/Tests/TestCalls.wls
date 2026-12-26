#!/usr/bin/env wolframscript
(* Tests the public functions against the Python reference.
   Usage: wolframscript -file TestCalls.wls <library> <reference.json> *)

args = Rest[$ScriptCommandLine];
If[Length[args] =!= 2, Print["Usage: TestCalls.wls <library> <reference.json>"]; Exit[2]];
lib = ExpandFileName[First[args]]; ref = Import[Last[args], "RawJSON"];
paclet = ExpandFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "CoolProp"}]];
expected = 40;

passed = 0; run = 0;
SetAttributes[test, HoldRest];
test[name_, cond_] := Module[{r}, run++; WriteString["stdout", "  ", name, " ... "]; r = cond;
  If[r === True, passed++; WriteString["stdout", "ok\n"], WriteString["stdout", "FAILED: ", StringTake[ToString[r, InputForm], UpTo[900]], "\n"]]];
finish[] := (If[passed === run === expected, Print["PASSED: ", passed, " of ", expected]; Exit[0],
  Print["FAILED: ", passed, " passed, ", run, " run, ", expected, " expected"]; Exit[1]]);

Off[General::stop];  (* it hides a message after three of the same kind *)
temp = CreateDirectory[];
(* watch[expr] gives {result, {"symbol::tag"...} of the messages shown, their text as the user sees it, anything printed} *)
SetAttributes[watch, HoldFirst];
watch[expr_] := Module[{names = {}, r, shown = OpenWrite[FileNameJoin[{temp, "messages.txt"}], PageWidth -> Infinity, CharacterEncoding -> "UTF-8"],
    printed = OpenWrite[FileNameJoin[{temp, "printed.txt"}]]},
  r = Internal`HandlerBlock[{"Message", Replace[#, Hold[Message[m_MessageName, ___], True] :> AppendTo[names, ToString[Unevaluated[m], InputForm]]] &},
    Block[{$Messages = {shown}, $Output = {printed}}, CheckAbort[expr, "aborted"]]];
  {r, names, Import[Close[shown], "Text", CharacterEncoding -> "UTF-8"], Import[Close[printed], "Text"]}];
squash[t_] := StringReplace[t, WhitespaceCharacter .. -> " "];
shows[w_, text_] := StringContainsQ[squash[w[[3]]], squash[text]];
close[a_, b_] := NumberQ[a] && Abs[a - b] <= 1.*^-12 Abs[b];

(* Loading *)
CoolProp`CoolPropPaths`$cpSettings = FileNameJoin[{temp, "Settings.json"}];
SetEnvironment["COOLPROP_LIBRARY" -> None];
PacletDirectoryLoad[paclet];
BeginPackage["RefpropLink`"]; EndPackage[];
path = $ContextPath;
w = watch[Needs["CoolProp`"]];
test["refuses to load after RefpropLink, with one message", w[[1 ;; 2]] === {"aborted", {"General::cprefprop"}} && shows[w, "Quit[]"]];
test["nothing is left behind by a refused load", Names["CoolProp`*"] === {} && $ContextPath === path];
Unprotect[$Packages]; $Packages = DeleteCases[$Packages, "RefpropLink`"]; $ContextPath = DeleteCases[$ContextPath, "RefpropLink`"];
w = watch[Needs["CoolProp`"]];
test["loads with no message and no output", w[[2 ;;]] === {{}, "", ""}];
test["the copy under test is the one loaded", StringStartsQ[ExpandFileName[FindFile["CoolProp`"]], paclet]];
test["only the documented names are public", Sort[Last[StringSplit[#, "`"]] & /@ Names["CoolProp`*"]] ===
  Sort[{"PropsSI", "Props1SI", "HAPropsSI", "PhaseSI", "GetGlobalParamString", "GetParameterInformation", "GetFluidParamString", "SetReferenceState", "SetLibrary", "SuppressUnits"}]];
test["every public name has a usage message", With[{b = Select[Names["CoolProp`*"], ! StringQ[ToExpression[#, InputForm, Function[s, MessageName[s, "usage"], HoldFirst]]] &]}, If[b === {} && Names["CoolProp`*"] =!= {}, True, b]]];

(* Choosing the library *)
CoolProp`CoolPropPaths`$cpFolders = {};
w = watch[PropsSI["D", "T", 300, "P", 101325, "Water"]];
test["no library: one message that names SetLibrary", w[[1 ;; 2]] === {$Failed, {"PropsSI::cpnolib"}} && shows[w, "SetLibrary"]];
w = watch[SetLibrary["C:/no/such.dll"]];
test["SetLibrary refuses a bad file", w[[1 ;; 2]] === {$Failed, {"SetLibrary::cpnotlib"}}];
test["SetLibrary returns the path it uses", watch[SetLibrary[lib]][[1 ;; 2]] === {lib, {}}];
test["SetLibrary saves the choice", CoolProp`CoolPropPaths`cpLocate[]["Library"] === lib];
test["SetLibrary with no front end gives one message", watch[SetLibrary[]][[1 ;; 2]] === {$Failed, {"SetLibrary::cpnofe"}}];
test["SetLibrary refuses something that is not text", watch[SetLibrary[5]][[1 ;; 2]] === {$Failed, {"SetLibrary::cparg"}}];
CoolProp`CoolPropPaths`$cpFolders = {DirectoryName[lib]};
test["SetLibrary[Automatic] forgets the choice", watch[SetLibrary[Automatic]][[1 ;; 2]] === {lib, {}} && Import[CoolProp`CoolPropPaths`$cpSettings, "RawJSON"] === <||>];
SetEnvironment["COOLPROP_LIBRARY" -> "C:/no/such.dll"]; SetLibrary[Automatic] // watch;
CoolProp`Private`$library = None;
w = watch[PropsSI["D", "T", 300, "P", 101325, "Water"]];
test["a variable that doesn't work is reported once, and the result still given", Abs[w[[1]] - 996.5569352652] < 1.*^-6 && w[[2]] === {"PropsSI::cpnotlib"}];
SetEnvironment["COOLPROP_LIBRARY" -> None];

(* Every high-level reference result *)
kinds = <|"units" -> "Units", "long" -> "LongName", "short" -> "ShortName", "IO" -> "IO"|>;
public = <|"PropsSI" -> PropsSI, "Props1SI" -> Props1SI, "HAPropsSI" -> HAPropsSI, "PhaseSI" -> PhaseSI, "get_global_param_string" -> GetGlobalParamString,
  "get_fluid_param_string" -> GetFluidParamString, "get_parameter_information_string" -> (GetParameterInformation[#1, kinds[#2]] &)|>;
plain = SuppressUnits -> True;  (* Props1SI gives units unless told not to *)
call[c_] := With[{f = public[c["function"]], a = c["args"]}, If[c["function"] === "Props1SI", f[Sequence @@ a, plain], f @@ a]];
wrongs[f_, check_] := With[{cases = Select[ref["cases"], #["function"] === f &]}, If[cases === {}, "no cases", With[{b = Select[cases, ! TrueQ[check[#, watch[call[#]]]] &]}, If[b === {}, True, Lookup[b, "id"]]]]];
right[c_, w_] := If[KeyExistsQ[c, "error"],
  w[[1]] === $Failed && Length[w[[2]]] === 1 && StringEndsQ[First[w[[2]]], "::cplib"] && shows[w, StringTrim[c["error"]]],
  If[StringQ[c["value"]], w[[1]] === c["value"], close[w[[1]], c["value"]]] &&
    If[KeyExistsQ[c, "warning"], w[[2]] === {c["function"] <> "::cpwarn"} && shows[w, c["warning"]], w[[2]] === {}]] && w[[4]] === "";
Do[test["reference: " <> f, wrongs[f, right]], {f, Keys[public]}];

(* Messages *)
bad := PropsSI["D", "T", -5, "P", 101325, "Water"];
mixture := PropsSI["V", "T", 300, "P", 101325, "HEOS::R32[0.697615]&R125[0.302385]"];
test["a warning doesn't appear again on the next call", mixture // watch; watch[PropsSI["D", "T", 300, "P", 101325, "Water"]][[2]] === {}];
test["a failed call gives the error only", watch[PropsSI["V", "T", -5, "P", 101325, "HEOS::R32[0.697615]&R125[0.302385]"]][[2]] === {"PropsSI::cplib"}];
test["Check catches an error", watch[Check[bad, "caught"]][[1]] === "caught"];
test["Quiet hides an error and a warning, and changes no result", watch[{Quiet[bad], Quiet[mixture]}][[{1, 2}]] === {{$Failed, First[watch[mixture]]}, {}}];
Off[PropsSI::cplib];
test["Off works for one function", {watch[bad][[1 ;; 2]], watch[PhaseSI["T", -5, "P", 101325, "Water"]][[2]]} === {{$Failed, {}}, {"PhaseSI::cplib"}}];
On[PropsSI::cplib];
test["CoolProp's text is shown exactly", With[{t = "a `1` b `` c `name` <<3>> \\n %d \"q\" " <> StringJoin[Table["long ", 300]] <> "end"}, shows[watch[CoolProp`Private`issue[PropsSI, "cplib", t]], t]]];
test["PhaseSI doesn't return its error as a result", watch[PhaseSI["T", -5, "P", 101325, "Water"]][[1 ;; 2]] === {$Failed, {"PhaseSI::cplib"}}];

(* Arguments *)
one = PropsSI["D", "T", 300., "P", 101325., "Water"];
test["integers and fractions work like decimals", {PropsSI["D", "T", 300, "P", 101325, "Water"], PropsSI["D", "T", 600/2, "P", 101325, "Water"]} === {one, one}];
test["a symbol gives cparg", watch[PropsSI["D", "T", x, "P", 101325, "Water"]][[1 ;; 2]] === {$Failed, {"PropsSI::cparg"}}];
test["other bad values give cparg", AllTrue[{1. + I, Infinity, Indeterminate, "300", 10^400, None}, watch[PropsSI["D", "T", #, "P", 101325, "Water"]][[1 ;; 2]] === {$Failed, {"PropsSI::cparg"}} &]];
test["a name that isn't text gives cparg", AllTrue[{5, Water, "Water" <> FromCharacterCode[0], ""}, watch[PropsSI["D", "T", 300, "P", 101325, #]][[1 ;; 2]] === {$Failed, {"PropsSI::cparg"}} &]];
wrongCount = {Hold[PropsSI["D"]], Hold[Props1SI["Water"]], Hold[HAPropsSI["W", "T"]], Hold[PhaseSI["T", 300]], Hold[GetGlobalParamString[]], Hold[GetParameterInformation[]],
  Hold[GetFluidParamString["Water"]], Hold[SetReferenceState["Water"]], Hold[SetLibrary["a", "b"]]};
test["the wrong number of arguments gives a message, for each function", With[{b = Select[wrongCount, With[{m = watch[ReleaseHold[#]][[2]]}, ! (Length[m] === 1 && StringContainsQ[First[m], "::arg"])] &]}, If[b === {}, True, b]]];

(* Information *)
test["GetParameterInformation gives all four kinds", GetParameterInformation["Dmass"] === <|"Units" -> "kg/m^3", "LongName" -> GetParameterInformation["Dmass", "LongName"], "ShortName" -> "Dmass", "IO" -> "IO"|>];
test["GetParameterInformation refuses an unknown kind", watch[GetParameterInformation["Dmass", "Color"]][[1 ;; 2]] === {$Failed, {"GetParameterInformation::cparg"}}];
test["a very long fluid text is returned whole", With[{r = watch[GetFluidParamString["Water", "JSON"]]}, r[[2]] === {} && StringLength[r[[1]]] > 10000 && ListQ[ImportString[r[[1]], "RawJSON"]]]];

(* Reference states *)
h[] := PropsSI["Hmass", "T", 300, "Q", 0, "R134a"]; h0 = h[];
test["SetReferenceState changes the enthalpy", watch[SetReferenceState["R134a", "NBP"]][[1 ;; 2]] === {Null, {}} && Abs[h[] - h0] > 1000];
test["SetReferenceState with numbers works", watch[SetReferenceState["R134a", 300, 5000, 1000, 1]][[1 ;; 2]] === {Null, {}} && NumberQ[h[]]];
test["SetReferenceState can go back", SetReferenceState["R134a", "DEF"]; Abs[h[] - h0] < 1.*^-6 Abs[h0]];
test["SetReferenceState gives CoolProp's error", watch[SetReferenceState["R134a", "NotAState"]][[1 ;; 2]] === {$Failed, {"SetReferenceState::cplib"}}];
finish[];
