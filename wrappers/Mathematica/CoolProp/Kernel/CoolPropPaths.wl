(* ::Package:: *)

(* Finds the CoolProp shared library, and keeps the user's choice of one.
   The paclet never contains a library.  The file is always loaded by its full path, and confirmed by
   asking for its version, because CoolProp's old compiled wrapper is also called CoolProp.dll. *)

BeginPackage["CoolProp`CoolPropPaths`", {"CoolProp`CoolPropFFI`"}];
cpLocate::usage = "cpLocate[] returns <|\"Library\" -> path or None, \"Problems\" -> {{message name, arguments...}...}|>.";
cpCheckLibrary::usage = "cpCheckLibrary[path] returns <|\"Version\" -> {major, minor, patch}, \"Text\" -> version|>, or {message name, arguments...} if the library can't be used.";
cpSave::usage = "cpSave[path] saves the choice of a library, and cpSave[None] forgets it. It returns True or False.";
cpResolve::usage = "cpResolve[path] returns the full path of a library, given the file or its folder.";
$cpSettings::usage = "$cpSettings is the file that holds the saved choice. A test can set it before this file loads.";
$cpFolders::usage = "$cpFolders is the list of folders where the library is usually installed.";
$cpFileNames::usage = "$cpFileNames is the list of names that the library can have on this system.";
Begin["`Private`"];

$oldest = {8, 1, 0};

If[! StringQ[$cpSettings], $cpSettings = FileNameJoin[{$UserBaseDirectory, "ApplicationData", "CoolProp", "Settings.json"}]];

(* Linux packages install libCoolProp.so only with their development files, and libCoolProp.so.8 always *)
$cpFileNames = Switch[$OperatingSystem,
  "Windows", {"CoolProp.dll"}, "MacOSX", {"libCoolProp.dylib"}, _, {"libCoolProp.so", "libCoolProp.so.8"}];
$cpFolders = If[$OperatingSystem === "Windows",
  With[{a = Environment["APPDATA"]}, If[StringQ[a], {FileNameJoin[{a, "CoolProp"}]}, {}]],
  {"/usr/local/lib", "/usr/local/lib64", "/usr/lib64", "/usr/lib", "/usr/lib/x86_64-linux-gnu", "/usr/lib/aarch64-linux-gnu"}];

cpCheckLibrary[path_String] := Module[{r = $Failed},
  If[FileExistsQ[path] && ! DirectoryQ[path] && cpBlocked[path], Return[{If[looksRight[path], "cprestart", "cpnotlib"], path}, Module]];
  If[FileExistsQ[path] && ! DirectoryQ[path],
    r = Quiet[cpSafe[cpCall[path, "get_global_param_string", "version", {"", 200}, 200]]]];
  If[MatchQ[r, {1, _List}], checkVersion[path, r[[2, 2]]], {"cpnotlib", path}]];

(* For a library that can't be opened until the kernel restarts *)
looksRight[path_] := With[{bytes = Quiet[ReadByteArray[path]]},
  ByteArrayQ[bytes] && StringContainsQ[ByteArrayToString[bytes, "ISO8859-1"], "get_global_param_string"]];

checkVersion[path_, text_] := Module[{v = StringCases[text, StartOfString ~~ a : DigitCharacter .. ~~ "." ~~ b : DigitCharacter .. ~~ "." ~~ c : DigitCharacter .. :> ToExpression[{a, b, c}]]},
  Which[
    v === {}, {"cpnotlib", path},
    OrderedQ[{$oldest, First[v]}], <|"Version" -> First[v], "Text" -> text|>,
    True, {"cpold", path, text}]];

(* The choice may be the file, or the folder that holds it *)
cpResolve[path_String] := With[{full = ExpandFileName[path]}, If[DirectoryQ[full], First[inFolder[full], full], full]];
inFolder[folder_] := Select[FileNameJoin[{folder, #}] & /@ $cpFileNames, FileExistsQ];

cpLocate[] := Module[{problems = {}, usable = None, choice = readChoice[], variable = Environment["COOLPROP_LIBRARY"], candidates},
  If[choice === $Failed, AppendTo[problems, {"cpsettings", $cpSettings}]];
  candidates = Join[
    If[StringQ[choice], {cpResolve[choice]}, {}],
    If[StringQ[variable] && variable =!= "", {cpResolve[variable]}, {}],
    Flatten[inFolder /@ $cpFolders]];
  Do[With[{r = cpCheckLibrary[path]}, Which[
      AssociationQ[r], usable = path; Break[],
      (* The next libraries would need a restart too.  After one that is too old, a restart alone wouldn't help. *)
      First[r] === "cprestart", If[FreeQ[problems[[All, 1]], "cpold"], AppendTo[problems, r]]; Break[],
      True, AppendTo[problems, r]]], {path, candidates}];
  <|"Library" -> usable, "Problems" -> problems|>];

(* The saved path, None if there isn't one, or $Failed if the file can't be read *)
readChoice[] := If[! FileExistsQ[$cpSettings], None,
  With[{s = Quiet[Import[$cpSettings, "RawJSON"]]}, If[AssociationQ[s], Lookup[s, "Library", None], $Failed]]];

cpSave[path : (_String | None)] := Quiet[Module[{folder = DirectoryName[$cpSettings]},
  If[! DirectoryQ[folder], CreateDirectory[folder, CreateIntermediateDirectories -> True]];
  StringQ[Export[$cpSettings, If[path === None, <||>, <|"Library" -> path|>], "RawJSON"]] && readChoice[] === path]];

End[];
EndPackage[];
