#!/usr/bin/env wolframscript
(* Tests the public functions against the Python reference.
   Usage: wolframscript -file TestCalls.wls <library> <reference.json> *)

args = Rest[$ScriptCommandLine];
If[Length[args] =!= 2, Print["Usage: TestCalls.wls <library> <reference.json>"]; Exit[2]];
lib = ExpandFileName[First[args]]; ref = Import[Last[args], "RawJSON"];
paclet = ExpandFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "CoolProp"}]];
expected = 117;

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
  r = Internal`HandlerBlock[{"Message", Replace[#, Hold[Message[message_MessageName, ___], True] :> AppendTo[names, ToString[Unevaluated[message], InputForm]]] &},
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
  Sort[{"PropsSI", "Props1SI", "HAPropsSI", "PhaseSI", "GetGlobalParamString", "GetParameterInformation", "GetFluidParamString", "SetReferenceState", "SetLibrary", "SuppressUnits", "cpUnits"}]];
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

(* A library that can't be opened until the kernel restarts.  This happens on Linux and macOS only, so it is imitated here. *)
second = CopyFile[lib, FileNameJoin[{CreateDirectory[], First[CoolProp`CoolPropPaths`$cpFileNames]}]];
keep = {CoolProp`Private`$library, CoolProp`CoolPropPaths`$cpFolders};
saved[] := Import[CoolProp`CoolPropPaths`$cpSettings, "RawJSON"];
Block[{CoolProp`CoolPropFFI`cpBlocked = (# === second &)},
  w = watch[SetLibrary[second]];
  test["SetLibrary saves a second library, asks for a restart, and keeps the first", w[[1 ;; 2]] === {lib, {"SetLibrary::cprestart"}} && shows[w, "Quit[]"] && saved[]["Library"] === second &&
    watch[PropsSI["D", "T", 300, "P", 101325, "Water"]][[2]] === {}];
  CoolProp`Private`$library = None;
  test["with no library in use, a call asks for the restart", watch[PropsSI["D", "T", 300, "P", 101325, "Water"]][[1 ;; 2]] === {$Failed, {"PropsSI::cprestart"}}];
  CoolProp`Private`$library = lib; CoolProp`CoolPropPaths`$cpFolders = {DirectoryName[second]};
  test["SetLibrary[Automatic] asks for a restart too", watch[SetLibrary[Automatic]][[1 ;; 2]] === {lib, {"SetLibrary::cprestart"}} && saved[] === <||>];
  Block[{CoolProp`CoolPropPaths`$cpSettings = FileNameJoin[{second, "Settings.json"}]},
    test["a choice that can't be saved is not promised", watch[SetLibrary[second]][[1 ;; 2]] === {$Failed, {"SetLibrary::cpnotkept"}}]]];
{CoolProp`Private`$library, CoolProp`CoolPropPaths`$cpFolders} = keep;

(* Every high-level reference result *)
kinds = <|"units" -> "Units", "long" -> "LongName", "short" -> "ShortName", "IO" -> "IO"|>;
public = <|"PropsSI" -> PropsSI, "Props1SI" -> Props1SI, "HAPropsSI" -> HAPropsSI, "PhaseSI" -> PhaseSI, "get_global_param_string" -> GetGlobalParamString,
  "get_fluid_param_string" -> GetFluidParamString, "get_parameter_information_string" -> (GetParameterInformation[#1, kinds[#2]] &)|>;
plain = SuppressUnits -> True;  (* Props1SI gives units unless told not to *)
call[c_] := With[{f = public[c["function"]], a = c["args"]}, If[c["function"] === "Props1SI", f[Sequence @@ a, plain], f @@ a]];
wrongs[f_, check_] := With[{cases = Select[ref["cases"], #["function"] === f &]}, If[cases === {}, "no cases", With[{b = Select[cases, ! TrueQ[check[#, watch[call[#]]]] &]}, If[b === {}, True, Lookup[b, "id"]]]]];
(* A list of names comes back as a list, and in C as one text with commas *)
joined[x_] := If[ListQ[x], StringRiffle[x, ","], x];
right[c_, w_] := If[KeyExistsQ[c, "error"],
  w[[1]] === $Failed && Length[w[[2]]] === 1 && StringEndsQ[First[w[[2]]], "::cplib"] && shows[w, StringTrim[c["error"]]],
  If[StringQ[c["value"]], joined[w[[1]]] === c["value"], close[w[[1]], c["value"]]] &&
    If[KeyExistsQ[c, "warning"], w[[2]] === {c["function"] <> "::cpwarn"} && shows[w, c["warning"]], w[[2]] === {}]] && w[[4]] === "";
Do[test["reference: " <> f, wrongs[f, right]], {f, Keys[public]}];

(* Messages *)
bad := PropsSI["D", "T", -5, "P", 101325, "Water"];
mixture := PropsSI["V", "T", 300, "P", 101325, "HEOS::R32[0.697615]&R125[0.302385]"];
test["a warning doesn't appear again on the next call", mixture // watch; watch[PropsSI["D", "T", 300, "P", 101325, "Water"]][[2]] === {}];
test["a failed call gives the error only", watch[PropsSI["V", "T", -5, "P", 101325, "HEOS::R32[0.697615]&R125[0.302385]"]][[2]] === {"PropsSI::cplib"}];
starts[w_, text_] := StringStartsQ[StringTrim[squash[w[[3]]]], text];
test["CoolProp's own error and warning are shown without the name of the function", {starts[watch[bad], "CoolProp: For now"], starts[watch[mixture], "CoolProp Warning: Mixture"]} === {True, True}];
test["so is an error from the other functions", AllTrue[{Hold[Props1SI["Water", "NotAnOutput"]], Hold[PhaseSI["T", -5, "P", 101325, "Water"]], Hold[HAPropsSI["W", "T", 298.15, "P", 101325, "R", 2]], Hold[GetFluidParamString["Water", "NotAName"]], Hold[SetReferenceState["R134a", "NotAState"]]},
  starts[watch[ReleaseHold[#]], "CoolProp: "] &]];
test["a problem that the paclet finds has the name of the function", {starts[watch[PropsSI["D", "T", x, "P", 101325, "Water"]], "PropsSI::cparg:"], starts[watch[PropsSI["D", "T", {300, -5}, "P", 101325, "Water"]], "PropsSI::cppoints:"]} === {True, True}];
test["Wolfram's own messages are not changed", On[General::stop]; w = watch[Do[CoolProp`Private`issue[manyTimes, "cplib", "For now"], 5]];  (* a name that no earlier test has used, because Wolfram counts them *)
  Off[General::stop];
  StringCount[squash[w[[3]]], "CoolProp: For now"] === 3 && StringCount[squash[w[[3]]], "General::stop: Further output of manyTimes::cplib"] === 1 && starts[watch[bad; Message[General::argx, f, 2]], "CoolProp: "] && shows[watch[Message[General::argx, f, 2]], "General::argx:"]];
(* watch writes to a file, where Wolfram formats a message in another way than on the screen or in a notebook *)
onScreen[] := Module[{s = OpenWrite[FileNameJoin[{temp, "screen.txt"}], FormatType -> ScriptForm, PageWidth -> Infinity]}, Block[{$Messages = {s}}, bad; mixture]; StringTrim[Import[Close[s], "Text"]]];
test["a script's own output has the plain text", With[{t = squash[onScreen[]]}, If[StringStartsQ[t, "CoolProp: For now"] && StringContainsQ[t, "\"Water\") CoolProp Warning: Mixture"] && StringEndsQ[t, "approximate"], True, t]]];
test["a notebook gets a cell that holds the plain text", With[{given = Hold[PropsSI::cpwarn], filled = StringForm["CoolProp Warning: `1`", "some [text] \"x\""]},
  Block[{$Notebooks = True}, CoolProp`Private`bare @@ Join[given, Hold[filled]]] === OutputForm["CoolProp Warning: some [text] \"x\""]]];
test["Check catches an error", watch[Check[bad, "caught"]][[1]] === "caught"];
test["Quiet hides an error and a warning, and changes no result", watch[{Quiet[bad], Quiet[mixture]}][[{1, 2}]] === {{$Failed, First[watch[mixture]]}, {}}];
Off[PropsSI::cplib];
test["Off works for one function", {watch[bad][[1 ;; 2]], watch[PhaseSI["T", -5, "P", 101325, "Water"]][[2]]} === {{$Failed, {}}, {"PhaseSI::cplib"}}];
On[PropsSI::cplib];
test["CoolProp's text is shown exactly", With[{t = "a `1` b `` c `name` <<3>> \\n %d \"q\" " <> StringJoin[Table["long ", 300]] <> "end"}, shows[watch[CoolProp`Private`issue[PropsSI, "cplib", t]], t]]];
test["PhaseSI doesn't return its error as a result", watch[PhaseSI["T", -5, "P", 101325, "Water"]][[1 ;; 2]] === {$Failed, {"PhaseSI::cplib"}}];

(* The last error and warning text, for a program that hides the messages.  Reading a text clears it, as in CoolProp. *)
last[] := GetGlobalParamString /@ {"errstring", "warnstring"};
reason[id_] := With[{c = SelectFirst[ref["cases"], #["id"] === id &]}, StringTrim[Lookup[c, "error", c["warning"]]]];
cold = reason["PropsSI:bad-temperature"]; approximate = reason["PropsSI:mixture-viscosity"];
last[];
test["the last error can be read once, also with Quiet", {watch[bad; GetGlobalParamString["errstring"]][[1]], GetGlobalParamString["errstring"], Quiet[bad]; last[], last[]} === {cold, "", {cold, ""}, {"", ""}}];
test["the last warning can be read once, also with Quiet", {Quiet[mixture]; last[], last[]} === {{"", approximate}, {"", ""}}];
test["the texts stay until they are read, whatever is called", Quiet[bad; mixture]; {one = PropsSI["D", "T", 300., "P", 101325., "Water"]; Props1SI["Water", "Tcrit"]; GetGlobalParamString["version"]; last[], last[]} === {{cold, approximate}, {"", ""}}];
test["a newer error replaces the last one", Quiet[bad; PhaseSI["T", 300, "P", 101325, "NotAFluid"]]; StringContainsQ[First[last[]], "NotAFluid"]];
test["a list gives the text for its first bad point", Quiet[PropsSI["D", "T", {300, -5, -6}, "P", 101325, "Water"]]; last[] === {cold, ""}];
test["a problem that the paclet finds leaves no old error behind", Quiet[bad; PropsSI["D", "T", x, "P", 101325, "Water"]]; last[] === {"", ""}];
test["a call that works leaves no error", Props1SI["Tcrit", "Water"]; PropsSI["Z", "T", 300, "P", 101325, "Water"]; last[] === {"", ""}];
longName = "Water" <> StringRepeat["x", 60000];
points[w_, name_] := shows[w, "GetGlobalParamString[\"" <> name <> "\"]"] && StringLength[StringJoin[w[[3]]]] < 2500;
w = watch[PropsSI["D", "T", 300, "P", 101325, longName]]; text = First[last[]];
test["a very long error is kept whole", StringLength[text] > 180000 && StringEndsQ[text, longName <> "\")"]];
test["its message has the beginning and the end, and says how to get the rest", w[[2]] === {"PropsSI::cplib"} && points[w, "errstring"] && shows[w, StringTake[text, 900]] && shows[w, StringTake[text, -400]] && shows[w, ToString[StringLength[text]]]];
test["so does the message for a list", points[watch[PropsSI["d(Hmass)/d(T)|P", "T", {300, 310}, "P", 101325, longName]], "errstring"]];
last[]; long = "start " <> StringRepeat["long ", 1000] <> "end";
test["so does a very long warning", w = Block[{CoolProp`CoolPropFFI`cpWarning = (long &)}, watch[PropsSI["D", "T", 300, "P", 101325, "Water"]]]; w[[1 ;; 2]] === {PropsSI["D", "T", 300, "P", 101325, "Water"], {"PropsSI::cpwarn"}} && points[w, "warnstring"] && last[] === {"", long}];
test["a message of the usual length doesn't mention it", With[{w = watch[bad; mixture]}, shows[w, cold] && shows[w, approximate] && ! shows[w, "GetGlobalParamString"]]]; last[];
test["a text that even the library's reader has no room for is reported as such", Block[{CoolProp`Private`$room = 50}, shows[watch[bad], "too long to read"]]]; last[];
test["so is one from PhaseSI", Quiet[PhaseSI["T", 300, "P", 101325, longName]]; StringContainsQ[First[last[]], longName]];

(* Arguments *)
one = PropsSI["D", "T", 300., "P", 101325., "Water"];
test["integers and fractions work like decimals", {PropsSI["D", "T", 300, "P", 101325, "Water"], PropsSI["D", "T", 600/2, "P", 101325, "Water"]} === {one, one}];
test["a symbol gives cparg", watch[PropsSI["D", "T", x, "P", 101325, "Water"]][[1 ;; 2]] === {$Failed, {"PropsSI::cparg"}}];
test["other bad values give cparg", AllTrue[{1. + I, Infinity, Indeterminate, "300", 10^400, None}, watch[PropsSI["D", "T", #, "P", 101325, "Water"]][[1 ;; 2]] === {$Failed, {"PropsSI::cparg"}} &]];
test["a name that isn't text gives cparg", AllTrue[{5, Water, "Water" <> FromCharacterCode[0], ""}, watch[PropsSI["D", "T", 300, "P", 101325, #]][[1 ;; 2]] === {$Failed, {"PropsSI::cparg"}} &]];
wrongCount = {Hold[PropsSI["D"]], Hold[Props1SI["Water"]], Hold[HAPropsSI["W", "T"]], Hold[PhaseSI["T", 300]], Hold[GetGlobalParamString[]], Hold[GetParameterInformation[]],
  Hold[GetFluidParamString["Water"]], Hold[SetReferenceState["Water"]], Hold[SetLibrary["a", "b"]]};
test["the wrong number of arguments gives a message, for each function", With[{b = Select[wrongCount, With[{m = watch[ReleaseHold[#]][[2]]}, ! (Length[m] === 1 && StringContainsQ[First[m], "::arg"])] &]}, If[b === {}, True, b]]];

(* Lists *)
two = Select[ref["cases"], #["function"] === "PropsSI" && StringEndsQ[#["id"], "-310K"] &];
test["a list of two points equals two single calls, for each fluid and output", With[{b = Select[two, With[{a = #["args"]},
   PropsSI[a[[1]], a[[2]], {300, 310}, a[[4]], a[[5]], a[[6]]] =!= {PropsSI[a[[1]], a[[2]], 300, a[[4]], a[[5]], a[[6]]], PropsSI @@ a} // Quiet] &]}, If[b === {} && Length[two] >= 7, True, Lookup[b, "id"]]]];
test["both values can be lists", PropsSI["D", "T", {300, 310}, "P", {101325, 2.*^5}, "Water"] === {one, PropsSI["D", "T", 310, "P", 2.*^5, "Water"]}];
test["the second value alone can be a list", PropsSI["D", "T", 300, "P", {101325, 2.*^5}, "Water"] === {one, PropsSI["D", "T", 300, "P", 2.*^5, "Water"]}];
test["a list of one gives a list of one", PropsSI["D", "T", {300}, "P", 101325, "Water"] === {one}];
w = watch[PropsSI["D", "T", {300, -5, 310}, "P", 101325, "Water"]];
failure = SelectFirst[ref["cases"], #["id"] === "PropsSI:bad-temperature" &]["error"];
test["a bad point is Missing, with one message that names it", w[[1 ;; 2]] === {{one, Missing["Failed"], PropsSI["D", "T", 310, "P", 101325, "Water"]}, {"PropsSI::cppoints"}} && shows[w, "Point 2"] && shows[w, failure]];
test["a bad point first or last is Missing too", Quiet[{PropsSI["D", "T", {-5, 300}, "P", 101325, "Water"], PropsSI["D", "T", {300, -5}, "P", 101325, "Water"]}] === {{Missing["Failed"], one}, {one, Missing["Failed"]}}];
w = watch[PropsSI["D", "T", {-5, -6}, "P", 101325, "Water"]];
test["if every point fails, each is Missing", w[[1 ;; 2]] === {{Missing["Failed"], Missing["Failed"]}, {"PropsSI::cppoints"}} && shows[w, failure]];
test["a derivative with a bad point works the same way", watch[PropsSI["d(Hmass)/d(T)|P", "T", {300, -5}, "P", 101325, "Water"]][[1 ;; 2]] === {{PropsSI["d(Hmass)/d(T)|P", "T", 300, "P", 101325, "Water"], Missing["Failed"]}, {"PropsSI::cppoints"}}];
test["an unknown fluid or output gives $Failed", {watch[PropsSI["D", "T", {300, 310}, "P", 101325, "NotAFluid"]][[1 ;; 2]], watch[PropsSI["NotAnOutput", "T", {300, 310}, "P", 101325, "Water"]][[1 ;; 2]]} === {{$Failed, {"PropsSI::cplib"}}, {$Failed, {"PropsSI::cplib"}}}];
test["the reason for an unknown fluid is CoolProp's", shows[watch[PropsSI["D", "T", {300, 310}, "P", 101325, "NotAFluid"]], "[NotAFluid] was not found"]];
test["a warning in a list appears once", watch[PropsSI["V", "T", {300, 310}, "P", 101325, "HEOS::R32[0.697615]&R125[0.302385]"]][[2]] === {"PropsSI::cpwarn"}];
test["lists of different lengths, and a matrix, give cparg", {watch[PropsSI["D", "T", {300, 310}, "P", {1.*^5, 2.*^5, 3.*^5}, "Water"]][[1 ;; 2]], watch[PropsSI["D", "T", {{300, 310}}, "P", 1.*^5, "Water"]][[1 ;; 2]], watch[PropsSI["D", "T", {300, x}, "P", 1.*^5, "Water"]][[1 ;; 2]]} === Table[{$Failed, {"PropsSI::cparg"}}, 3]];
keep = CoolProp`Private`$library; folders = CoolProp`CoolPropPaths`$cpFolders;
CoolProp`Private`$library = None; CoolProp`CoolPropPaths`$cpFolders = {};
test["an empty list gives an empty list, without the library", watch[{PropsSI["D", "T", {}, "P", 101325, "Water"], PropsSI["D", "T", {}, "P", {}, "Water"], PhaseSI["T", {}, "P", 101325, "Water"], HAPropsSI["W", "T", {}, "P", 101325, "R", 0.5]}][[1 ;; 2]] === {{{}, {}, {}, {}}, {}}];
CoolProp`Private`$library = keep; CoolProp`CoolPropPaths`$cpFolders = folders;
test["PhaseSI takes lists", watch[PhaseSI["T", {300, -5, 400}, "P", 101325, "Water"]][[1 ;; 2]] === {{"liquid", Missing["Failed"], "gas"}, {"PhaseSI::cppoints"}}];
test["HAPropsSI takes lists for any value", {HAPropsSI["W", "T", {298.15, 300}, "P", 101325, "R", 0.5], HAPropsSI["W", "T", 298.15, "P", 101325, "R", {0.5, 0.6}]} === {{HAPropsSI["W", "T", 298.15, "P", 101325, "R", 0.5], HAPropsSI["W", "T", 300, "P", 101325, "R", 0.5]}, {HAPropsSI["W", "T", 298.15, "P", 101325, "R", 0.5], HAPropsSI["W", "T", 298.15, "P", 101325, "R", 0.6]}}];
w = watch[HAPropsSI["W", "T", 298.15, "P", 101325, "R", {0.5, 2.5}]];
test["a bad humid air point is Missing", w[[1 ;; 2]] === {{HAPropsSI["W", "T", 298.15, "P", 101325, "R", 0.5], Missing["Failed"]}, {"HAPropsSI::cppoints"}} && shows[w, "Point 2"]];
many = N[Subdivide[280, 360, 9999]];
batch = First[AbsoluteTiming[PropsSI["D", "T", many, "P", 101325, "Water"]]]; singles = 10 First[AbsoluteTiming[PropsSI["D", "T", #, "P", 101325, "Water"] & /@ many[[;; ;; 10]]]];
test["a list of 10,000 points takes less than a tenth of the time of single calls", If[batch < singles/10, True, {batch, singles}]];

w = watch[{PropsSI["D", "T", {-5}, "P", 101325, "Water"], PropsSI["d(Hmass)/d(T)|P", "T", {-5}, "P", 101325, "Water"], PropsSI[{"D"}, "T", {-5}, "P", 101325, "Water"], PropsSI["D,H", "T", {-5}, "P", 101325, "Water"]}];
test["a list of one failed point is a list too", w[[1 ;; 2]] === {{{Missing["Failed"]}, {Missing["Failed"]}, {{Missing["Failed"]}}, {{Missing["Failed"], Missing["Failed"]}}}, {"PropsSI::cppoints", "PropsSI::cppoints", "PropsSI::cpresults", "PropsSI::cpresults"}} && shows[w, failure]];
test["an unknown fluid or output gives $Failed for a list of one as well", {watch[PropsSI["D", "T", {300}, "P", 101325, "NotAFluid"]][[1 ;; 2]], watch[PropsSI["NotAnOutput", "T", {300}, "P", 101325, "Water"]][[1 ;; 2]]} === Table[{$Failed, {"PropsSI::cplib"}}, 2]];
(* The library knows two old ways to write REFPROP:: at one point only.  Without REFPROP, every form fails, so the values
   show nothing then.  The error for a fluid that doesn't exist names the backend, with or without REFPROP. *)
old[fluid_, new_] := With[{r = Quiet[PropsSI["D", "T", 300, "P", 101325, #] & /@ {fluid, new}], l = Quiet[{PropsSI["D", "T", {300, 310}, "P", 101325, #], PropsSI["D,H", "T", 300, "P", 101325, #]} & /@ {fluid, new}]},
  If[SameQ @@ r && SameQ @@ l && (NumberQ[First[r]] === VectorQ[l[[1, 1]], NumberQ] === VectorQ[l[[1, 2]], NumberQ]), True, {r, l}]];
asked[fluid_] := With[{w = watch[{PropsSI["D", "T", {300, 310}, "P", 101325, fluid], PropsSI["D,H", "T", 300, "P", 101325, fluid]}]},
  If[w[[1 ;; 2]] === {{$Failed, $Failed}, {"PropsSI::cplib", "PropsSI::cplib"}} && StringCount[squash[w[[3]]], "backend: \"REFPROP\", fluid: \"NotAFluid"] === 2, True, w]];
test["the old names for REFPROP reach its backend in lists too", {asked["REFPROP-NotAFluid"], asked["REFPROP-MIX:NotAFluid[0.7]&Water[0.3]"]} === {True, True}];
test["the old names for REFPROP work in lists too", {old["REFPROP-Water", "REFPROP::Water"], old["REFPROP-MIX:R32[0.7]&R125[0.3]", "REFPROP::R32[0.7]&R125[0.3]"]} === {True, True}];

(* Several outputs *)
at[t_, p_ : 101325] := PropsSI[#, "T", t, "P", p, "Water"] & /@ {"D", "H", "S"};
closeAll[a_, b_] := Dimensions[a] === Dimensions[b] && AllTrue[Transpose[{Flatten[a], Flatten[b]}], close @@ # &];
test["outputs in a text with commas give a list", watch[PropsSI["D,H,S", "T", 300, "P", 101325, "Water"]][[2 ;;]] === {{}, "", ""} && closeAll[PropsSI["D,H,S", "T", 300, "P", 101325, "Water"], at[300]]];
three = PropsSI["D,H,S", "T", 300, "P", 101325, "Water"];
test["spaces around the names are allowed", PropsSI[" D, H ,S ", "T", 300, "P", 101325, "Water"] === three && VectorQ[three, NumberQ]];
test["a list of names gives the same", PropsSI[{"D", "H", "S"}, "T", 300, "P", 101325, "Water"] === three];
test["a list of one name gives a list of one", closeAll[PropsSI[{"D"}, "T", 300, "P", 101325, "Water"], {one}]];
test["lists of points give one row for each point", closeAll[PropsSI["D,H,S", "T", {300, 310}, "P", 101325, "Water"], at /@ {300, 310}] && closeAll[PropsSI[{"D", "H", "S"}, "T", {300}, "P", {101325}, "Water"], {at[300]}]];
many12 = {"T", "P", "D", "H", "S", "U", "C", "O", "V", "L", "A", "Prandtl"};
test["more than five outputs work", closeAll[PropsSI[many12, "T", 300, "P", 101325, "Water"], PropsSI[#, "T", 300, "P", 101325, "Water"] & /@ many12]];
test["derivatives work among others", closeAll[PropsSI["D,d(Hmass)/d(T)|P", "T", {300, 310}, "P", 101325, "Water"], Table[PropsSI[o, "T", t, "P", 101325, "Water"], {t, {300, 310}}, {o, {"D", "d(Hmass)/d(T)|P"}}]]];
test["mixtures and other backends work", AllTrue[{"HEOS::R32[0.7]&R125[0.3]", "R410A.mix", "IF97::Water", "INCOMP::MEG-20%"}, closeAll[PropsSI["D,H", "T", 300, "P", 101325, #], Function[f, PropsSI[#, "T", 300, "P", 101325, f] & /@ {"D", "H"}][#]] &]];
w = watch[PropsSI["D,I,H", "T", 300, "P", 101325, "Water"]];
test["an output that fails is Missing, with one message that names it", closeAll[w[[1, {1, 3}]], at[300][[;; 2]]] && w[[1, 2]] === Missing["Failed"] && w[[2]] === {"PropsSI::cpresults"} && shows[w, "1 of 3 results failed. The first is \"I\": CoolProp: "]];
test["its text can be read afterward", StringLength[First[last[]]] > 10 && last[] === {"", ""}];
w = watch[PropsSI["D,H", "T", {300, -5, 310}, "P", 101325, "Water"]];
test["a bad point is a row of Missing", closeAll[w[[1, {1, 3}]], {at[300], at[310]}[[All, ;; 2]]] && w[[1, 2]] === {Missing["Failed"], Missing["Failed"]} && w[[2]] === {"PropsSI::cpresults"} && shows[w, "2 of 6 results failed. The first is \"D\" at point 2: CoolProp: " <> failure]];
w = watch[PropsSI["D,H", "T", {-5, -6}, "P", 101325, "Water"]];
test["if every point fails, each row is Missing", w[[1 ;; 2]] === {ConstantArray[Missing["Failed"], {2, 2}], {"PropsSI::cpresults"}} && shows[w, "4 of 4"]];
w = watch[PropsSI["D,H", "T", -5, "P", 101325, "Water"]];
test["a single point that fails completely gives $Failed", w[[1 ;; 2]] === {$Failed, {"PropsSI::cplib"}} && shows[w, failure]];
test["an unknown name or fluid gives $Failed", {watch[PropsSI["D,NotAnOutput", "T", 300, "P", 101325, "Water"]], watch[PropsSI["D,NotAnOutput", "T", {300, 310}, "P", 101325, "Water"]], watch[PropsSI["D,H", "T", 300, "P", 101325, "NotAFluid"]]}[[All, ;; 2]] === Table[{$Failed, {"PropsSI::cplib"}}, 3]];
test["the message names the unknown output", shows[watch[PropsSI["D,NotAnOutput", "T", 300, "P", 101325, "Water"]], "[NotAnOutput]"]];
test["empty names, no names, and commas inside a list give cparg", With[{b = Select[{"D,,H", "D,", ",", {}, {"D", ""}, {"D,H"}, {"D", 5}, {{"D"}}}, watch[PropsSI[#, "T", 300, "P", 101325, "Water"]][[1 ;; 2]] =!= {$Failed, {"PropsSI::cparg"}} &]}, If[b === {}, True, b]]];
test["an empty list of points gives an empty list", watch[PropsSI["D,H", "T", {}, "P", 101325, "Water"]][[1 ;; 2]] === {{}, {}}];
test["a warning with several outputs appears once", watch[PropsSI["D,V", "T", 300, "P", 101325, "HEOS::R32[0.697615]&R125[0.302385]"]][[2]] === {"PropsSI::cpwarn"}];
test["one point with five outputs takes no longer than ten single calls", With[{t = First[AbsoluteTiming[Do[PropsSI["D,H,S,U,C", "T", 300, "P", 101325, "Water"], 50]]], s = First[AbsoluteTiming[Do[PropsSI["D", "T", 300, "P", 101325, "Water"], 500]]]}, If[t < s, True, {t, s}]]];
test["a list of derivatives goes in one call", With[{t = First[AbsoluteTiming[PropsSI["d(Hmass)/d(T)|P", "T", many, "P", 101325, "Water"]]]}, If[t < singles/3, True, {t, singles}]]];

(* A call that starts while another one is running, as from a scheduled task or a Dynamic, must not change its result or its error *)
SetAttributes[during, HoldAll];
during[taskCall_, call_, seconds_ : 4] := Module[{ran = 0, results = <||>, end, task, r},
  task = SessionSubmit[ScheduledTask[ran++; Quiet[taskCall], Quantity[0.01, "Seconds"]]];
  end = AbsoluteTime[] + seconds;
  While[AbsoluteTime[] < end, r = call; results[r] = Lookup[results, Key[r], 0] + 1];
  TaskRemove[task]; {ran, results}];
steady[{ran_, results_}, right_] := If[ran > 20 && Keys[results] === {right} && First[results] > 100, True, {ran, results}];
test["another call can't change a result", steady[during[PropsSI["D", "T", 310, "P", 101325, "Water"], PropsSI["D", "T", 300, "P", 101325, "Water"]], one]];
test["or a list", With[{r = PropsSI["D,H", "T", {300, 305}, "P", 101325, "Water"]}, steady[during[PropsSI["D,H", "T", {310, 315}, "P", 101325, "Water"], PropsSI["D,H", "T", {300, 305}, "P", 101325, "Water"]], r]]];
test["or a humid air result", With[{r = HAPropsSI["W", "T", 298.15, "P", 101325, "R", 0.5]}, steady[during[HAPropsSI["W", "T", 310, "P", 101325, "R", 0.9], HAPropsSI["W", "T", 298.15, "P", 101325, "R", 0.5]], r]]];
(* The text in the message for PropsSI.  The task calls another function, whose messages are not looked at. *)
given = None;
test["or the text of an error", Block[{CoolProp`Private`issue = If[#1 === PropsSI, given = Last[{##}]] &},
  steady[during[Props1SI["NotAFluid", "Tcrit"], given = None; PropsSI["D", "T", -5, "P", 101325, "Water"]; given], cold]]];
(* A failed look at a name leaves its text in the library *)
libraryText[] := CoolProp`CoolPropFFI`cpCall[lib, "get_global_param_string", "errstring", {"", 10000}, 10000][[2, 2]];
test["an error from an earlier call is dropped", CoolProp`CoolPropFFI`cpCall[lib, "Props1SI", "NotAFluid", "Tcrit"]; PropsSI["D", "T", 300, "P", 101325, "Water"]; libraryText[] === ""];
(* An error that comes while an older one is being read stays for the next reading.  Clearing is made slow here, and the
   task is already running, so it fails once in that time if it can, and right after it if not. *)
test["reading the last error doesn't lose a newer one", Module[{armed = False, slow = False, ran = 0, started, before = DownValues[CoolProp`Private`save], task, r},
  CoolProp`Private`save["errstring", ""] /; slow := (slow = False; armed = True; With[{end = AbsoluteTime[] + 0.5}, While[AbsoluteTime[] < end, Null]]; CoolProp`Private`save["errstring", ""]);
  Quiet[bad];
  task = SessionSubmit[ScheduledTask[ran++; If[armed, armed = False; Quiet[Props1SI["NotAFluid", "Tcrit"]]], Quantity[0.01, "Seconds"]]];
  With[{end = AbsoluteTime[] + 5}, While[ran === 0 && AbsoluteTime[] < end, Pause[0.05]]];
  started = ran; slow = True; r = {GetGlobalParamString["errstring"]};
  With[{end = AbsoluteTime[] + 5}, While[armed && AbsoluteTime[] < end, Pause[0.05]]];
  TaskRemove[task]; AppendTo[r, GetGlobalParamString["errstring"]]; DownValues[CoolProp`Private`save] = before;
  If[started > 0 && ! armed && ! slow && First[r] === cold && StringContainsQ[Last[r], "NotAFluid"], True, {started, armed, slow, r}]]];

(* Information *)
lists = {"fluids_list", "FluidsList", "fluidslist", "incompressible_list_pure", "incompressible_list_solution", "mixture_binary_pairs_list", "parameter_list", "predefined_mixtures", "cubic_fluids_list"};
test["a list of names is a list", With[{b = Select[lists, ! MatchQ[watch[GetGlobalParamString[#]], {l : {__String}, {}, "", ""} /; Length[l] > 40 && FreeQ[StringFreeQ[l, "," | " "], False] && FreeQ[l, ""]] &]}, If[b === {}, True, b]]];
test["the names in it work", MemberQ[GetGlobalParamString["fluids_list"], "Water"] && MemberQ[GetGlobalParamString["parameter_list"], "Dmass"] && MemberQ[GetGlobalParamString["predefined_mixtures"], "R410A.mix"]];
test["other texts stay as they are, also with commas", StringQ[GetGlobalParamString["version"]] && StringQ[GetGlobalParamString["cubic_fluids_schema"]] && StringContainsQ[GetFluidParamString["Water", "aliases"], ","]];
test["GetParameterInformation gives all four kinds", GetParameterInformation["Dmass"] === <|"Units" -> "kg/m^3", "LongName" -> GetParameterInformation["Dmass", "LongName"], "ShortName" -> "Dmass", "IO" -> "IO"|>];
test["GetParameterInformation refuses an unknown kind", watch[GetParameterInformation["Dmass", "Color"]][[1 ;; 2]] === {$Failed, {"GetParameterInformation::cparg"}}];
test["a very long fluid text is returned whole", With[{r = watch[GetFluidParamString["Water", "JSON"]]}, r[[2]] === {} && StringLength[r[[1]]] > 10000 && ListQ[ImportString[r[[1]], "RawJSON"]]]];

(* Reference states *)
h[] := PropsSI["Hmass", "T", 300, "Q", 0, "R134a"]; h0 = h[];
test["SetReferenceState changes the enthalpy", watch[SetReferenceState["R134a", "NBP"]][[1 ;; 2]] === {Null, {}} && Abs[h[] - h0] > 1000];
test["SetReferenceState with numbers works", watch[SetReferenceState["R134a", 300, 5000, 1000, 1]][[1 ;; 2]] === {Null, {}} && NumberQ[h[]]];
test["SetReferenceState can go back", SetReferenceState["R134a", "DEF"]; Abs[h[] - h0] < 1.*^-6 Abs[h0]];
test["SetReferenceState gives CoolProp's error", watch[SetReferenceState["R134a", "NotAState"]][[1 ;; 2]] === {$Failed, {"SetReferenceState::cplib"}}];

(* The text block that Needs shows in a notebook.  $Notebooks is False in a script, so it is changed here.  This is last,
   because it reads the paclet's files again. *)
Unprotect[$Notebooks];
again[notebook_, folders_] := Block[{$Notebooks = notebook, CoolProp`CoolPropPaths`$cpFolders = folders}, With[{w = watch[Get["CoolProp`"]]}, {w[[2]], w[[4]], CoolProp`Private`$library}]];
SetEnvironment["COOLPROP_LIBRARY" -> lib]; SetLibrary[Automatic];
version = GetGlobalParamString["version"];
test["in a notebook, loading shows the library's version and file", With[{r = again[True, {}]}, If[r[[1]] === {} && StringContainsQ[r[[2]], version] && StringContainsQ[StringDelete[r[[2]], WhitespaceCharacter | "\\"], StringDelete[lib, WhitespaceCharacter | "\\"]] && r[[3]] === lib, True, r]]];
test["in a script, loading shows nothing, and doesn't look for the library", again[False, {}] === {{}, "", None}];
SetEnvironment["COOLPROP_LIBRARY" -> None];
test["in a notebook with no library, loading says how to get one", again[True, {}] === {{"SetLibrary::cpnolib"}, "", None}];
finish[];
