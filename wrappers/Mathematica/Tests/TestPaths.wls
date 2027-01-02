#!/usr/bin/env wolframscript
(* Tests how the paclet finds the CoolProp library.  Uses temporary settings and folders only.
   Usage: wolframscript -file TestPaths.wls <library> *)

args = Rest[$ScriptCommandLine];
If[Length[args] =!= 1, Print["Usage: TestPaths.wls <library>"]; Exit[2]];
lib = ExpandFileName[First[args]];
kernel = FileNameJoin[{DirectoryName[$InputFileName], "..", "CoolProp", "Kernel"}];
expected = 31;

passed = 0; run = 0;
SetAttributes[test, HoldRest];
test[name_, cond_] := Module[{r}, run++; WriteString["stdout", "  ", name, " ... "]; r = cond;
  If[r === True, passed++; WriteString["stdout", "ok\n"], WriteString["stdout", "FAILED: ", StringTake[ToString[r, InputForm], UpTo[600]], "\n"]]];

temp = CreateDirectory[];
finish[] := (Quiet[DeleteDirectory[temp, DeleteContents -> True]];  (* a loaded DLL can't be deleted on Windows *)
  If[passed === run === expected, Print["PASSED: ", passed, " of ", expected]; Exit[0],
    Print["FAILED: ", passed, " passed, ", run, " run, ", expected, " expected"]; Exit[1]]);

CoolProp`CoolPropPaths`$cpSettings = FileNameJoin[{temp, "settings folder", "Settings.json"}];
files = FileNameJoin[{kernel, #}] & /@ {"CoolPropFFI.wl", "CoolPropPaths.wl"};
If[! AllTrue[files, FileExistsQ] || Check[Scan[Get, files], $Failed] === $Failed, Print["FAILED: the paclet's files did not load"]; Exit[1]];
Needs["CoolProp`CoolPropPaths`"]; Needs["CoolProp`CoolPropFFI`"];
settings = $cpSettings;
test["the test's settings file is in use, not the user's", StringStartsQ[$cpSettings, temp]];
test["the default folders are full paths", $cpFolders =!= {} && AllTrue[$cpFolders, ExpandFileName[#] === # &]];

name = FileNameTake[lib];
(* Only Windows can open several copies in one kernel, so the others get links to one file.  Each link is made in
   a folder with a plain name, which is then renamed. *)
windowsQ = $OperatingSystem === "Windows";
realCopy[folder_] := With[{d = CreateDirectory[FileNameJoin[{temp, folder}]]}, CopyFile[lib, FileNameJoin[{d, First[$cpFileNames]}]]];
copy[folder_] := If[windowsQ, realCopy[folder], With[{d = CreateDirectory[FileNameJoin[{temp, "new link"}]], final = FileNameJoin[{temp, folder}]},
  RunProcess[{"ln", "-s", lib, FileNameJoin[{d, First[$cpFileNames]}]}]; RenameDirectory[d, final]; FileNameJoin[{final, First[$cpFileNames]}]]];
saved = copy["saved"]; variable = copy["variable"]; default = copy["default"]; accented = copy["M\[UDoubleDot]ller test"]; other = copy["\:03b1\:6c34"];
empty = CreateDirectory[FileNameJoin[{temp, "empty"}]];
missing = FileNameJoin[{temp, "no", "such.dll"}];
setVariable[x_] := SetEnvironment["COOLPROP_LIBRARY" -> x];
$cpFolders = {empty, DirectoryName[default]};
setVariable[None];

(* Versions *)
version = cpCheckLibrary[lib];
test["the library gives its version", MatchQ[version, <|"Version" -> {_Integer, _Integer, _Integer}, "Text" -> _String|>] && StringStartsQ[version["Text"], StringRiffle[version["Version"], "."]]];
parse = CoolProp`CoolPropPaths`Private`checkVersion;
test["only versions before 8.1.0 are too old", (First[parse["x", #]] === "cpold") & /@ {"7.2.1dev", "8.0.0", "8.1.0", "8.2.0dev", "10.0.0"} === {True, True, False, False, False}];
test["an old version is named in the problem", parse["x", "7.2.1dev"] === {"cpold", "x", "7.2.1dev"}];
test["text that is not a version is not CoolProp", First[parse["x", "hello"]] === "cpnotlib"];
test["a missing file is not a library", cpCheckLibrary[missing] === {"cpnotlib", missing}];
notLibrary = If[$OperatingSystem === "Windows", "C:\\Windows\\System32\\version.dll", $InputFileName];
test["another library is not CoolProp, with no other message", Check[cpCheckLibrary[notLibrary], "message"] === {"cpnotlib", notLibrary}];
test["a folder with a space and an accented letter works", cpCheckLibrary[accented] === version];
test["a folder in other alphabets works", cpCheckLibrary[other] === version];
test["a function missing from an accented library is refused", Head[cpSafe[cpFunction[accented, "PropsSI"]]] === ForeignFunction &&
  Quiet[cpSafe[Block[{$cpSignatures = <|"NoSuch" -> {"d"}|>}, cpFunction[accented, "NoSuch"]]]] === $Failed];

(* Search order *)
found[path_, problems_ : {}] := cpLocate[] === <|"Library" -> path, "Problems" -> problems|>;
test["the default folder is used when nothing is chosen", found[default]];
setVariable[variable];
test["the variable beats the default folder", found[variable]];
test["saving a choice works", cpSave[saved]];
test["the saved choice beats the variable", found[saved]];
test["an accented path can be saved", cpSave[accented] && found[accented]];
cpSave[missing];
test["a bad saved choice is reported, and the search goes on", found[variable, {{"cpnotlib", missing}}]];
setVariable[missing];
test["a bad variable is reported too", found[default, {{"cpnotlib", missing}, {"cpnotlib", missing}}]];
test["forgetting the choice works", cpSave[None] && found[default, {{"cpnotlib", missing}}]];
setVariable[DirectoryName[variable]];
test["the variable can name a folder", found[variable]];
setVariable[None]; $cpFolders = {empty};
test["nothing found gives None", found[None]];
$cpFolders = {empty, DirectoryName[notLibrary = CopyFile[If[$OperatingSystem === "Windows", notLibrary, $InputFileName], FileNameJoin[{CreateDirectory[], First[$cpFileNames]}]]], DirectoryName[default]};
test["a file of the right name that is not CoolProp is reported", found[default, {{"cpnotlib", notLibrary}}]];

(* Settings that can't be used *)
$cpFolders = {DirectoryName[default]};
broken = "{\"Library\": \"C:/un"; Export[settings, broken, "Text"];
test["broken settings are reported", found[default, {{"cpsettings", settings}}]];
test["broken settings are not overwritten by reading", Import[settings, "Text"] === broken];
test["the next save repairs them", cpSave[saved] && found[saved]];
$cpSettings = FileNameJoin[{saved, "Settings.json"}];  (* a file where the folder should be *)
test["a save that fails returns False, with no message", Check[cpSave[saved], "message"] === False];

(* A second library.  On Windows it is separate from the first.  Elsewhere they would share data, so it is refused. *)
$cpSettings = FileNameJoin[{temp, "last", "Settings.json"}]; setVariable[None];
enthalpy[path_] := cpSafe[First[cpCall[path, "PropsSI", "Hmass", "T", 300, "Q", 0, "R134a"]]];
second = realCopy["second"];
If[windowsQ,
  before = enthalpy /@ {second, default};
  test["two libraries give the same result", MatchQ[before, {_Real, _Real}] && Equal @@ before];
  test["a reference state set in one library doesn't change the other", cpSafe[First[cpCall[second, "set_reference_stateS", "R134a", "NBP"]]] === 1 &&
    With[{after = enthalpy /@ {second, default}}, MatchQ[after, {_Real, _Real}] && Abs[First[after] - First[before]] > 1000 && Last[after] === Last[before]]],
  test["a second library needs a restart", cpCheckLibrary[second] === {"cprestart", second} && Quiet[enthalpy[second]] === $Failed];
  test["the first library still works, also through a link", MatchQ[enthalpy /@ {lib, default}, {x_Real, x_Real}]]];
Block[{cpBlocked = (# === second &)},
  test["a library that must wait for a restart is recognized without opening it", cpCheckLibrary[second] === {"cprestart", second}];
  $cpFolders = DirectoryName /@ {second, default};
  test["the search stops at a library that needs a restart", found[None, {{"cprestart", second}}]];
  $cpFolders = DirectoryName /@ {default, second};
  test["after a library that is too old, only that is reported", Block[{CoolProp`CoolPropPaths`Private`$oldest = {99, 0, 0}},
    With[{r = cpLocate[]}, r["Library"] === None && r["Problems"][[All, 1 ;; 2]] === {{"cpold", default}}]]]];
finish[];
