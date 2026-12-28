#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Checks that the comparison fails when it should.

     wolframscript -file CompareTest.wls <results file>

   Each test changes one thing in a real results file and expects a problem that names it.
   The cases to change are picked from the file.  It needs a case with a real number in its
   value, one with a message, and one with a list.  The Quantity test is left out, and said
   to be left out, if no case has a unit. *)

here = DirectoryName[ExpandFileName[First[$ScriptCommandLine]]];
stop[why__] := (Print["FAILED: ", why]; Exit[2]);
If[Length[$ScriptCommandLine] != 2 || ! FileExistsQ[$ScriptCommandLine[[2]]], stop["usage: wolframscript -file CompareTest.wls <results file>"]];
Check[Get[FileNameJoin[{here, "Compare.wl"}]], stop["Compare.wl did not load"]];
good = Get[ExpandFileName[$ScriptCommandLine[[2]]]];
If[! AssociationQ[good] || ! AssociationQ[good["Cases"]], stop["not a results file"]];

(* Position of the first match in any case's value, or stop.  Real[] skips units and exponents. *)
values = #["Value"] & /@ good["Cases"];
first[patt_, what_] := With[{p = Position[values, patt, {1, Infinity}, 1, Heads -> False]},
  If[p === {}, If[what === None, None, stop["no case has ", what]], Replace[p[[1]], Key[k_] :> k, {1}]]];
real = first[x_Real /; Abs[x] > 1.*^-6 && x != Round[x], "a real number with decimals"];
list = first[{_, __}, "a list of two or more"];
unit = first[_Quantity, None];
msg = SelectFirst[Keys[good["Cases"]], good["Cases", #, "Messages"] =!= {} &, stop["no case has a message"]];
at[p_] := Join[{"Cases", First[p], "Value"}, Rest[p]];
change[path_, f_] := Module[{x = good}, With[{p = Sequence @@ path}, x[[p]] = f[x[[p]]]]; x];
drop[path_, key_] := change[path, KeyDrop[key]];
id = First[real]; r = Extract[good, at[real] /. s_String :> Key[s]];
other = SelectFirst[Keys[good["Cases"]], # =!= id &];
newValue[v_] := Function[{o, n}, ! FreeQ[n["Value"], v]];
rule[c_, f_] := <|"Case" -> c, "Reason" -> "test rule", "Check" -> f|>;
v5 = r + 5.; v6 = r + 6.;

tests = {
  {"unchanged", good, {}, None},
  {"number off by 1e-9", change[at[real], # (1 + 1.*^-9) &], {}, id},
  {"real became integer", change[at[real], Round], {}, id},
  {"not a number", change[at[real], Indeterminate &], {}, id},
  {"missing value", change[at[list], Most], {}, First[list]},
  {"message lost", change[{"Cases", msg, "Messages"}, {} &], {}, msg},
  {"different message", change[{"Cases", msg, "Messages", 1, 1}, "other::tag" &], {}, msg},
  {"case missing", drop[{"Cases"}, id], {}, "cases missing"},
  {"new case without a rule", change[{"Cases"}, Append["added-case" -> good["Cases", id]]], {}, "added-case"},
  {"new case with a rule", change[{"Cases"}, Append["added-case" -> good["Cases", id]]],
    {rule["added-case", Function[{o, n}, MissingQ[o] && AssociationQ[n]]]}, None},
  {"public name removed", change[{"Public names"}, Rest], {}, "public names removed"},
  {"load message", change[{"Load", "Messages"}, {{"Test::message", {}}} &], {}, "did not load cleanly"},
  {"failed load", change[{"Load", "Value"}, $Failed &], {}, "did not load cleanly"},
  {"other library version", change[{"Library", 1}, "other" &], {}, "Library differs"},
  {"other system", change[{"System"}, "other" &], {}, "System differs"},
  {"not a results file", $Failed, {}, "not a results file"},
  {"approved change", change[at[real], v5 &], {rule[id, newValue[v5]]}, None},
  {"approved case, other value", change[at[real], v6 &], {rule[id, newValue[v5]]}, "case " <> id},
  {"approved fix lost", good, {rule[id, newValue[v5]]}, "case " <> id},
  {"approved rule not needed", good, {rule[other, True &]}, "never seen"}};
If[unit =!= None, AppendTo[tests,
  {"wrong unit", change[at[unit], Quantity[QuantityMagnitude[#], If[QuantityUnit[#] === "Seconds", "Meters", "Seconds"]] &], {}, First[unit]}]];
count = If[unit === None, 20, 21];

ok = Map[Function[t, Module[{p = compareResults[good, t[[2]], t[[3]]], pass},
    pass = If[t[[4]] === None, p === {}, ListQ[p] && Length[p] > 0 && AnyTrue[p, StringContainsQ[t[[4]]]]];
    Print[If[TrueQ[pass], "ok      ", "FAILED  "], t[[1]]];
    TrueQ[pass]]], tests];
If[unit === None, Print["left out: wrong unit, because no case has a Quantity"]];
If[And @@ ok && Length[ok] == count, Print["PASSED: ", Length[ok], " tests"]; Exit[0], Print["FAILED"]; Exit[1]];
