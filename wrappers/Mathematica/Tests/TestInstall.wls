#!/usr/bin/env wolframscript
(* Tests CheckComputer.wls, which Installation.nb runs first, and the page check in BuildPaclet.wls.  Nothing is installed.
   Usage: wolframscript -file TestInstall.wls <library> *)

args = Rest[$ScriptCommandLine];
If[Length[args] =!= 1, Print["Usage: TestInstall.wls <library>"]; Exit[2]];
lib = ExpandFileName[First[args]];
paclet = ExpandFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "CoolProp"}]];
expected = 28;
Unprotect[$ScriptCommandLine]; $ScriptCommandLine = Take[$ScriptCommandLine, 1];  (* BuildPaclet.wls would read the argument *)

passed = 0; run = 0;
SetAttributes[test, HoldRest];
test[name_, cond_] := Module[{r}, run++; WriteString["stdout", "  ", name, " ... "]; r = cond;
  If[r === True, passed++; WriteString["stdout", "ok\n"], WriteString["stdout", "FAILED: ", StringTake[ToString[r, InputForm], UpTo[900]], "\n"]]];
finish[] := (If[passed === run === expected, Print["PASSED: ", passed, " of ", expected]; Exit[0],
  Print["FAILED: ", passed, " passed, ", run, " run, ", expected, " expected"]; Exit[1]]);

Off[General::stop];
temp = CreateDirectory[];
(* {result, text of the messages, text printed} *)
SetAttributes[watch, HoldFirst];
watch[expr_] := Module[{r, shown = OpenWrite[FileNameJoin[{temp, "messages.txt"}], PageWidth -> Infinity], printed = OpenWrite[FileNameJoin[{temp, "printed.txt"}], FormatType -> OutputForm, PageWidth -> Infinity]},
  r = Block[{$Messages = {shown}, $Output = {printed}}, CheckAbort[expr, "aborted"]];
  {r, Import[Close[shown], "Text"], Import[Close[printed], "Text"]}];

(* CheckComputer.wls.  It reads the paclet's files again each time, so the places to look are set by the environment and
   by a changed copy, whose settings are in a temporary folder. *)
copy = FileNameJoin[{temp, "paclet"}]; CreateDirectory[FileNameJoin[{copy, "Kernel"}], CreateIntermediateDirectories -> True];
CopyFile[FileNameJoin[{paclet, "CheckComputer.wls"}], FileNameJoin[{copy, "CheckComputer.wls"}]];
kernelFiles = FileNameTake /@ FileNames["*.wl", FileNameJoin[{paclet, "Kernel"}]];
CopyFile[FileNameJoin[{paclet, "Kernel", #}], FileNameJoin[{copy, "Kernel", #}]] & /@ DeleteCases[kernelFiles, "CoolPropPaths.wl"];
settings = FileNameJoin[{temp, "Settings.json"}]; folders = {DirectoryName[lib]}; oldest = {8, 1, 0};
pathsFile = FileNameJoin[{copy, "Kernel", "CoolPropPaths.wl"}];
Export[pathsFile, Import[FileNameJoin[{paclet, "Kernel", "CoolPropPaths.wl"}], "Text", CharacterEncoding -> "UTF-8"] <>
  "\nCoolProp`CoolPropPaths`$cpSettings = Global`settings; CoolProp`CoolPropPaths`$cpFolders = Global`folders; CoolProp`CoolPropPaths`Private`$oldest = Global`oldest;\nIf[ListQ[Global`blocked], CoolProp`CoolPropFFI`cpBlocked[path_] := MemberQ[Global`blocked, path]];\n", "Text", CharacterEncoding -> "UTF-8"];
SetEnvironment["COOLPROP_LIBRARY" -> None];
SetAttributes[check, HoldFirst];
check[l_] := (library = l; watch[Get[FileNameJoin[{copy, "CheckComputer.wls"}]]]);
stops[w_, text_] := If[w[[1]] === False && StringCount[w[[2]], "Installation::stop"] === 1 && StringContainsQ[w[[2]], text] && w[[3]] === "", True, w];
saved[] := Quiet[Import[settings, "RawJSON"]];

test["a library in the usual folder is found", With[{w = check[Automatic]}, If[First[w] === True && w[[2]] === "" && StringContainsQ[w[[3]], lib] && ! FileExistsQ[settings], True, w]]];
test["a path is used, and saved", folders = {}; With[{w = check[lib]}, If[First[w] === True && w[[2]] === "" && StringContainsQ[w[[3]], lib] && saved[]["Library"] === lib, True, w]]];
DeleteFile[settings];
test["a bad path stops, and isn't saved", stops[check["/no/such/CoolProp.dll"], "/no/such/CoolProp.dll"] === True && ! FileExistsQ[settings]];
test["no library stops, and names the folders", folders = {FileNameJoin[{temp, "nowhere"}]}; stops[check[Automatic], "nowhere"]];
folders = {DirectoryName[lib]};
test["a path that isn't text stops", stops[check[File["/no/such/CoolProp.dll"]], "quotation marks"]];
test["a cell that wasn't evaluated stops", Clear[library]; stops[watch[Get[FileNameJoin[{copy, "CheckComputer.wls"}]]], "cell above"]];
test["a choice that can't be saved stops", Block[{settings = FileNameJoin[{lib, "Settings.json"}]}, stops[check[lib], "saved"]]];
test["a saved library that is gone is named, and another one is used", Export[settings, <|"Library" -> "/gone/CoolProp.dll"|>, "RawJSON"];
  With[{w = check[Automatic]}, If[First[w] === True && w[[2]] === "" && StringContainsQ[w[[3]], lib] && StringContainsQ[w[[3]], "can't be used: " <> ExpandFileName["/gone/CoolProp.dll"]], True, w]]];
DeleteFile[settings];
(* {file, result} for each file of the code, while it is missing *)
without[folder_, code_] := Function[name, With[{file = FileNameJoin[{folder, "Kernel", name}]}, RenameFile[file, file <> ".away"]; With[{r = code[name]}, RenameFile[file <> ".away", file]; {name, r}]]] /@ kernelFiles;
test["each missing file of the code stops", With[{r = without[copy, stops[check[Automatic], #] &]}, If[Length[r] === 5 && r[[All, 2]] === Table[True, 5], True, r]]];
(* A second library is refused on Linux and macOS only, so here it is refused by the changed copy *)
restart[w_] := If[stops[w, "Another CoolProp library is already open in this kernel, so " <> lib <> " can't be used yet"] === True && StringContainsQ[w[[2]], "Evaluate Quit[], and try again."] && StringFreeQ[w[[2]], "not found" | "was found"] && ! FileExistsQ[settings], True, w];
test["the path of a second library asks for a restart, and isn't saved", Block[{blocked = {lib}}, restart[check[lib]]]];
test["finding only a second library asks for a restart", Block[{blocked = {lib}}, restart[check[Automatic]]]];
test["a library that is too old is named", Block[{oldest = {99, 0, 0}}, stops[check[Automatic], lib]]];

(* The page check of BuildPaclet.wls.  The builder is replaced by one that copies the files, because a real build needs a
   front end and most of a minute. *)
Needs["PacletTools`"];
source = FileNameJoin[{temp, "source"}]; CopyDirectory[paclet, source];
If[DirectoryQ[FileNameJoin[{source, "build"}]], DeleteDirectory[FileNameJoin[{source, "build"}], DeleteContents -> True]];
(* A failure stops the script or aborts the evaluation, so here it throws instead *)
script = Import[FileNameJoin[{source, "BuildPaclet.wls"}], "Text"];
Export[FileNameJoin[{source, "BuildPaclet.wls"}], StringReplace[script, "If[$Notebooks, Abort[], Exit[1]]" | "Abort[]" -> "Throw[\"stopped\", Global`stopped]"], "Text"];
lost = {}; built = FileNameJoin[{source, "build", "CoolProp"}];
pages = FileNames["*.nb", FileNameJoin[{source, "Documentation"}], Infinity];
Unprotect[PacletBuild, UsingFrontEnd, Kernels];
ClearAll[PacletBuild, UsingFrontEnd, Kernels];  (* their own definitions would come first *)
 UsingFrontEnd[x_] := x;
Kernels[___] := {1};
(* Like the real builder, it leaves the pages of an earlier build where they are, and goes by a record of what the source was,
   and not by dates or by what is in the built page *)
extra = {}; interrupted = False;
PacletBuild[_] := Module[{record = FileNameJoin[{source, "build", "incremental", "record.wl"}], known, all = FileNames["*.nb", FileNameJoin[{source, "Documentation"}], Infinity]},
  Quiet[CreateDirectory[#, CreateIntermediateDirectories -> True]] & /@ {built, DirectoryName[record]};
  known = If[FileExistsQ[record], Get[record], <||>];
  made = Select[all, ! MemberQ[lost, #] && known[#] =!= FileHash[#] &];
  Scan[With[{to = StringReplace[#, source -> built]},
      Quiet[CreateDirectory[DirectoryName[to], CreateIntermediateDirectories -> True]]; CopyFile[#, to, OverwriteTarget -> True];
      (* The real builder adds a comment that names the version *)
      With[{s = OpenAppend[to]}, WriteString[s, "\n(* CreatedBy='Wolfram 15.0' *)\n"]; Close[s]]] &, made];
  Put[AssociationMap[FileHash, all], record];
  Scan[(Quiet[CreateDirectory[FileNameJoin[{built, "Documentation"}]]]; CopyFile[First[pages], FileNameJoin[{built, "Documentation", #}], OverwriteTarget -> True]) &, extra];
  CopyFile[FileNameJoin[{source, "PacletInfo.wl"}], FileNameJoin[{built, "PacletInfo.wl"}], OverwriteTarget -> True];
  Put[<|"Files" -> {<|"File" -> File["PacletInfo.wl"]|>}|>, FileNameJoin[{built, "PacletManifest.wl"}]];
  With[{archive = CreatePacletArchive[built]}, If[interrupted, Abort[]]; Success["PacletBuild", <|"BuildPacletDirectory" -> File[built], "PacletArchive" -> archive|>]]];
build[] := watch[Catch[Get[FileNameJoin[{source, "BuildPaclet.wls"}]], stopped]];
left[] := FileNames["*.paclet", FileNameJoin[{source, "build"}]];
packs[n_] := With[{w = build[]}, If[StringQ[w[[1]]] && FileExistsQ[w[[1]]] && StringContainsQ[w[[3]], "of " <> ToString[n] <> " notebooks"], True, w]];
refuses[text_] := With[{w = build[]}, If[w[[1]] === "stopped" && StringContainsQ[w[[3]], "FAILED: " ~~ ___ ~~ text] && left[] === {}, True, {w, left[]}]];
test["the source has pages to lose", Length[pages] === 11];
test["a build with every page gives a paclet", packs[11]];
test["the next build makes every page again", packs[11] === True && made === pages];
(* As left by a build that was stopped before its record was written, after which the source was put back with its old date *)
wrong = StringReplace[Last[pages], source -> built];
test["a wrong page of an earlier build isn't packed", Export[wrong, "(* wrong *)\n(* CreatedBy='Wolfram 13.3' *)\n", "Text"];
  packs[11] === True && StringFreeQ[ReadString[wrong], "(* wrong *)"]];
aside = FileNameJoin[{temp, "aside.nb"}];
test["a page that was removed from the source isn't packed", RenameFile[Last[pages], aside]; With[{r = packs[10]}, RenameFile[aside, Last[pages]]; r]];
test["a build that lost one page fails, names it, and leaves no paclet", lost = {Last[pages]}; refuses["1 help pages were not built, such as " <> FileNameTake[Last[pages]]]];
test["a build that lost every page fails too", lost = pages; refuses["11 help pages were not built"]];
test["a build with a page that the source doesn't have fails", lost = {}; extra = {"Extra.nb"}; With[{r = refuses["the source doesn't, such as Extra.nb"]}, extra = {}; r]];
test["a source without help pages fails", With[{d = FileNameJoin[{source, "Documentation"}]}, RenameDirectory[d, d <> "-away"]; With[{r = refuses["no help pages"]}, RenameDirectory[d <> "-away", d]; r]]];
test["a build that is stopped leaves no paclet", interrupted = True; With[{r = refuses["the build was stopped before it finished"]}, interrupted = False; r]];
(* An open file blocks this on Windows only, and a file in place of the folder on every system *)
test["a build stops if the earlier one can't be deleted", With[{b = FileNameJoin[{source, "build"}]}, DeleteDirectory[b, DeleteContents -> True]; Export[b, "x", "Text"];
  With[{r = refuses["could not be deleted"]}, DeleteFile[b]; r]]];
test["a source without one of the files of the code fails", With[{r = without[source, refuses]}, If[Length[r] === 5 && r[[All, 2]] === Table[True, 5], True, r]]];

(* The cells of Installation.nb that check and build, and the lines in README.md, with imitations of what they call.  A build that is
   stopped must not leave an earlier paclet for the next step, or remove an installed one. *)
lines[text_] := With[{s = StringToStream[text]}, With[{r = Reap[Module[{e}, While[(e = Read[s, HoldComplete[Expression]]) =!= EndOfFile, Sow[e]]]][[2]]}, Close[s]; First[r, {}]]];
cells = Cases[Import[FileNameJoin[{paclet, "Installation.nb"}], "Notebook"], Cell[BoxData[b_], "Input", ___] :> ToExpression[b, StandardForm, HoldComplete], Infinity];
buildCell = Select[cells, ! FreeQ[#, "BuildPaclet.wls"] &];
readme = lines[First[Select[StringCases[Import[FileNameJoin[{paclet, "..", "README.md"}], "Text"], "```wolfram\n" ~~ Shortest[c__] ~~ "```" :> c], StringContainsQ["BuildPaclet.wls"]]]];
follow[code_, get_] := Block[{ready = True, Global`paclet = lib, done = {}},
  CheckAbort[ReleaseHold[#], Null] & /@ (code /. {Get -> get, NotebookDirectory -> (source &), PacletFind -> ({"old"} &), PacletUninstall -> (AppendTo[done, "removed"] &), PacletInstall -> (AppendTo[done, {"installed", #}] &)});
  {Global`paclet, done}];
aborted = Abort[] &; works = lib &;
test["a stopped build in the notebook doesn't leave the earlier paclet", With[{r = follow[buildCell, #] & /@ {aborted, works}}, If[Length[buildCell] === 1 && ! StringQ[r[[1, 1]]] && r[[2, 1]] === lib, True, r]]];
checkCell = Select[cells, ! FreeQ[#, "CheckComputer.wls"] &];
test["a stopped check in the notebook doesn't leave an earlier True", Module[{r = Table[ready = True; CheckAbort[ReleaseHold[checkCell /. {Get -> get, NotebookDirectory -> (source &)}], Null]; ready, {get, {aborted, True &}}]},
  If[Length[checkCell] === 1 && r === {False, True}, True, r]]];
test["a stopped build with the lines in the README removes and installs nothing", With[{r = follow[readme, aborted]}, If[r[[2]] === {}, True, r]]];
test["a good build with the lines in the README removes, then installs", With[{r = follow[readme, works]}, If[r[[2]] === {"removed", {"installed", lib}}, True, r]]];
DeleteDirectory[temp, DeleteContents -> True];
finish[];
