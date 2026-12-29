#!/usr/bin/env wolframscript
(* Tests CheckComputer.wls, which Installation.nb runs first, and the page check in BuildPaclet.wls.  Nothing is installed.
   Usage: wolframscript -file TestInstall.wls <library> *)

args = Rest[$ScriptCommandLine];
If[Length[args] =!= 1, Print["Usage: TestInstall.wls <library>"]; Exit[2]];
lib = ExpandFileName[First[args]];
paclet = ExpandFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "CoolProp"}]];
expected = 13;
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
CopyFile[FileNameJoin[{paclet, "Kernel", "CoolPropFFI.wl"}], FileNameJoin[{copy, "Kernel", "CoolPropFFI.wl"}]];
settings = FileNameJoin[{temp, "Settings.json"}]; folders = {DirectoryName[lib]}; oldest = {8, 1, 0};
pathsFile = FileNameJoin[{copy, "Kernel", "CoolPropPaths.wl"}];
Export[pathsFile, Import[FileNameJoin[{paclet, "Kernel", "CoolPropPaths.wl"}], "Text", CharacterEncoding -> "UTF-8"] <>
  "\nCoolProp`CoolPropPaths`$cpSettings = Global`settings; CoolProp`CoolPropPaths`$cpFolders = Global`folders; CoolProp`CoolPropPaths`Private`$oldest = Global`oldest;\n", "Text", CharacterEncoding -> "UTF-8"];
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
PacletBuild[_] := (
  If[DirectoryQ[built], DeleteDirectory[built, DeleteContents -> True]];
  CreateDirectory[built, CreateIntermediateDirectories -> True];
  CopyFile[FileNameJoin[{source, "PacletInfo.wl"}], FileNameJoin[{built, "PacletInfo.wl"}]];
  CopyDirectory[FileNameJoin[{source, #}], FileNameJoin[{built, #}]] & /@ {"Kernel", "Documentation"};
  Scan[DeleteFile[StringReplace[#, source -> built]] &, lost];
  (* The real builder adds a comment that names the version *)
  Scan[With[{s = OpenAppend[#]}, WriteString[s, "\n(* CreatedBy='Wolfram 15.0' *)\n"]; Close[s]] &, FileNames["*.nb", built, Infinity]];
  Put[<|"Files" -> {<|"File" -> File["PacletInfo.wl"]|>}|>, FileNameJoin[{built, "PacletManifest.wl"}]];
  Success["PacletBuild", <|"BuildPacletDirectory" -> File[built], "PacletArchive" -> CreatePacletArchive[built]|>]);
build[] := watch[Catch[Get[FileNameJoin[{source, "BuildPaclet.wls"}]], stopped]];
left[] := FileNames["*.paclet", FileNameJoin[{source, "build"}]];
test["a build with every page gives a paclet", With[{w = build[]}, If[StringQ[w[[1]]] && FileExistsQ[w[[1]]] && StringContainsQ[w[[3]], "of 11 notebooks"], True, w]]];
refusesBuild[] := With[{w = build[]}, If[w[[1]] === "stopped" && StringContainsQ[w[[3]], "FAILED"] && StringContainsQ[w[[3]], "pages"] && left[] === {}, True, {w, left[]}]];
test["the source has pages to lose", Length[pages] === 11];
test["a build that lost one page fails, and leaves no paclet", lost = {Last[pages]}; refusesBuild[]];
test["a build that lost every page fails too", lost = pages; refusesBuild[]];
test["the message names the lost page", lost = {Last[pages]}; StringContainsQ[Last[build[]], "1 help pages were not built, such as " <> FileNameTake[Last[pages]]]];
DeleteDirectory[temp, DeleteContents -> True];
finish[];
