#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Compares two results files made by Record.wls.  Exit code 0 means that they match, apart
   from the differences listed in Approved.wl.

     wolframscript -file Compare.wls <old results> <new results>  *)

here = DirectoryName[ExpandFileName[First[$ScriptCommandLine]]];
args = Rest[$ScriptCommandLine];
If[Length[args] != 2, Print["usage: wolframscript -file Compare.wls <old results> <new results>"]; Exit[2]];
Do[If[! FileExistsQ[f], Print["FAILED: file not found: ", f]; Exit[2]], {f, args}];
Do[Check[Get[FileNameJoin[{here, f}]], Print["FAILED: ", f, " did not load"]; Exit[2]], {f, {"Compare.wl", "Approved.wl"}}];
If[! ListQ[$approved], Print["FAILED: Approved.wl does not set $approved"]; Exit[2]];
{old, new} = Get /@ ExpandFileName /@ args;
problems = compareResults[old, new, $approved];
If[problems === {},
  Print["PASSED: ", Length[old["Cases"]], " cases match, with ", Length[$approved], " kinds of approved difference.  New cases: ",
    Length[Complement[Keys[new["Cases"]], Keys[old["Cases"]]]]];
  Exit[0]];
If[! ListQ[problems], Print["FAILED: the comparison did not run"]; Exit[2]];
Scan[Print, problems];
Print["FAILED: ", Length[problems], " problems"];
Exit[1];
