#!/usr/bin/env wolframscript
(* Tests the calling layer against the Python reference.
   Usage: wolframscript -file TestFFI.wls <library> <reference.json> *)

args = Rest[$ScriptCommandLine];
If[Length[args] =!= 2, Print["Usage: TestFFI.wls <library> <reference.json>"]; Exit[2]];
{lib, refFile} = args;
here = DirectoryName[$InputFileName];
source = FileNameJoin[{here, "..", "CoolProp", "Kernel", "CoolPropFFI.wl"}];
expected = 43;  (* the exact number of tests, so that a run that stops early can't pass *)

passed = 0; run = 0;
SetAttributes[test, HoldRest];
test[name_, cond_] := Module[{r}, run++; WriteString["stdout", "  ", name, " ... "]; r = cond; If[r === True, passed++; WriteString["stdout", "ok\n"], WriteString["stdout", "FAILED: ", StringTake[ToString[r, InputForm], UpTo[600]], "\n"]]];
finish[] := (If[passed === run === expected, Print["PASSED: ", passed, " of ", expected]; Exit[0],
  Print["FAILED: ", passed, " passed, ", run, " run, ", expected, " expected"]; Exit[1]]);

If[! FileExistsQ[source] || Check[Get[source], $Failed] === $Failed, Print["FAILED: CoolPropFFI.wl did not load"]; Exit[1]];
Needs["CoolProp`CoolPropFFI`"];
private = "CoolProp`CoolPropFFI`Private`";
{finite, number, put, get} = Symbol[private <> #] & /@ {"finite", "number", "put", "get"};

ref = Import[refFile, "RawJSON"];
close[a_, b_] := NumberQ[a] && NumberQ[b] && Abs[a - b] <= 1.*^-12 Abs[b];
tail = Sequence[{0}, {"", 1000}, 1000];

(* One reference case through cpCall: a number, text, or Indeterminate for a failed number *)
text[r_] := r[[2, -2]];
ask["get_parameter_information_string", {p_, kind_}] := text[cpCall[lib, "get_parameter_information_string", p, {kind, 2000}, 2000]];
ask["get_global_param_string", {p_}] := With[{r = cpCall[lib, "get_global_param_string", p, {"", 200000}, 200000]}, If[r[[1]] === 1, text[r], Indeterminate]];
ask["get_fluid_param_string", {a__}] := With[{r = cpCall[lib, "get_fluid_param_string", a, {"", 20000}, 20000]}, If[r[[1]] === 1, text[r], Indeterminate]];
ask["PhaseSI", {a__}] := With[{t = text[cpCall[lib, "PhaseSI", a, {"", 2000}, 2000]]}, If[StringStartsQ[t, "unknown"], Indeterminate, t]];
ask["AbstractState", {backend_, fluid_, pair_, a_, b_, out_}] := Module[{h = First[cpCall[lib, "AbstractState_factory", backend, fluid, tail]], v},
  cpCall[lib, "AbstractState_update", h, First[cpCall[lib, "get_input_pair_index", pair]], a, b, tail];
  v = First[cpCall[lib, "AbstractState_keyed_output", h, First[cpCall[lib, "get_param_index", out]], tail]];
  cpCall[lib, "AbstractState_free", h, tail]; v];
ask[f_, a_] := First[cpCall[lib, f, Sequence @@ a]];
same[c_] := With[{v = ask[c["function"], c["args"]]}, Which[KeyExistsQ[c, "error"], v === Indeterminate, StringQ[c["value"]], v === c["value"], True, close[v, c["value"]]]];

Print["CoolProp ", ask["get_global_param_string", {"version"}], ", Wolfram ", $Version];
test["library is the one used for the reference", ask["get_global_param_string", {"version"}] === ref["version"]];
Do[test["reference: " <> f, With[{cases = Select[ref["cases"], #["function"] === f &]}, If[cases === {}, "no cases", With[{b = Select[cases, ! same[#] &]}, If[b === {}, True, Lookup[b, "id"]]]]]],
  {f, {"PropsSI", "Props1SI", "HAPropsSI", "PhaseSI", "get_global_param_string", "get_fluid_param_string", "get_parameter_information_string", "AbstractState"}}];

(* The table against the C header *)
header = SelectFirst[{FileNameJoin[{DirectoryName[lib], "CoolPropLib.h"}], FileNameJoin[{here, "..", "..", "..", "include", "CoolProp", "CoolPropLib.h"}]}, FileExistsQ];
code = StringReplace[Import[header, "Text", CharacterEncoding -> "UTF-8"], {"/*" ~~ Shortest[___] ~~ "*/" -> " ", "//" ~~ Except["\n"] ... -> " "}];
ctype[t_] := With[{w = StringTrim[StringReplace[t, {"const " -> "", Whitespace -> " "}]]}, Which[
  StringStartsQ[w, "char*"], If[StringContainsQ[t, "const "], "s", "s|c"], StringStartsQ[w, "double*"], "d*", StringStartsQ[w, "long*"], "l*",
  StringStartsQ[w, "double"], "d", StringStartsQ[w, "long"], "l", StringStartsQ[w, "int"], "i", StringStartsQ[w, "void"], "v", True, "?" <> w]];
declared = Association[StringCases[code, "EXPORT_CODE" ~~ Whitespace ~~ r : (WordCharacter ..) ~~ Whitespace ~~ "CONVENTION" ~~ Whitespace ~~ n : ((WordCharacter | "_") ..) ~~ "(" ~~ a : Shortest[___] ~~ ")" ~~ Whitespace ... ~~ ";" :> (n -> Prepend[ctype /@ StringSplit[a, ","], ctype[r]])]];
agrees[name_] := With[{d = Lookup[declared, name, {}], s = $cpSignatures[name]}, Length[d] === Length[s] && AllTrue[Transpose[{s, d}], MemberQ[StringSplit[#[[2]], "|"], #[[1]]] &]];
test["every function is in the header with the same types", With[{b = Select[Keys[$cpSignatures], ! agrees[#] &]}, If[b === {}, True, {header, b}]]];
test["every function loads", With[{b = Select[Keys[$cpSignatures], cpSafe[Head[cpFunction[lib, #]]] =!= ForeignFunction &]}, If[b === {}, True, b]]];

(* Refused before any call: exactly one message, and $Failed *)
SetAttributes[refused, HoldFirst];
refused[e_] := Module[{messages = {}, r}, r = Quiet[Internal`HandlerBlock[{"Message", If[! FreeQ[#, cpCall], AppendTo[messages, #]] &}, cpSafe[e]]]; If[r === $Failed && Length[messages] === 1, True, {r, messages}]];
props[t_] := cpCall[lib, "PropsSI", "D", "T", t, "P", 101325., "Water"];
test["refuses a symbol", refused[props[x]]];
test["refuses a complex number", refused[props[1. + I]]];
test["refuses Indeterminate", refused[props[Indeterminate]]];
test["refuses infinity", refused[props[Infinity]]];
test["refuses text for a number", refused[props["300"]]];
test["refuses a number for text", refused[cpCall[lib, "get_param_index", 5]]];
test["refuses text with a zero character", refused[cpCall[lib, "get_param_index", "T" <> FromCharacterCode[0]]]];
test["refuses an integer too large for a C long", refused[cpCall[lib, "AbstractState_free", If[$OperatingSystem === "Windows", 2^40, 2^70], tail]]];
test["refuses too few arguments", refused[cpCall[lib, "PropsSI", "D", "T", 300.]]];
test["refuses an unknown function", refused[cpCall[lib, "NotAFunction", 1.]]];
test["refuses a missing library", refused[cpCall["C:/no/such/file.dll", "get_param_index", "T"]]];

(* Lists *)
pt = First[cpCall[lib, "get_input_pair_index", "PT_INPUTS"]]; dmass = First[cpCall[lib, "get_param_index", "Dmass"]];
h = First[cpCall[lib, "AbstractState_factory", "HEOS", "Water", tail]];
batch[t_] := cpCall[lib, "AbstractState_update_and_1_out", h, pt, ConstantArray[101325., Length[t]], t, Length[t], dmass, ConstantArray[0., Length[t]], tail];
test["a list with a bad value in any position is refused", With[{r = Flatten[Table[refused[batch[ReplacePart[{300., 301., 302., 303.}, i -> b]]], {b, {Infinity, Indeterminate, "300", x, 1. + I}}, {i, 4}]]}, If[AllTrue[r, TrueQ], True, r]]];
test["an integer list works like a list of reals", batch[{300, 301}][[2, 7]] === batch[{300., 301.}][[2, 7]]];
multi[t_] := With[{n = Length[t]}, cpCall[lib, "PropsSImulti", "D", "T", t, n, "P", ConstantArray[101325., n], n, "?", "Water", {1.}, 1, ConstantArray[0., n], {n}, {1}][[2, 12]]];
test["infinity from C becomes Indeterminate at each position", Flatten[Position[multi[#], Indeterminate]] & /@ {{-5., 300., 310.}, {300., -5., 310.}, {300., 310., -5.}} === {{1}, {2}, {3}}];
asDoubles[bytes_] := With[{p = RawMemoryExport[ByteArray[Flatten[bytes]]]}, {p, RawPointer[p, "CDouble"]}];
nan = {0, 0, 0, 0, 0, 0, 248, 127}; inf = {0, 0, 0, 0, 0, 0, 240, 127}; one = {0, 0, 0, 0, 0, 0, 240, 63}; ninf = {0, 0, 0, 0, 0, 0, 240, 255};
test["NaN and infinity bytes become Indeterminate at each position", With[{r = Table[With[{q = asDoubles[ReplacePart[{one, one, one}, i -> b]]}, get["d*", {0., 0., 0.}, Last[q]] === ReplacePart[{1., 1., 1.}, i -> Indeterminate]], {b, {nan, inf, ninf}}, {i, 3}]}, If[AllTrue[Flatten[r], TrueQ], True, r]]];
test["the same in lists of 999, 1000, and 3000 values", With[{r = Table[With[{q = asDoubles[ReplacePart[ConstantArray[one, n], i -> b]]}, get["d*", ConstantArray[0., n], Last[q]] === ReplacePart[ConstantArray[1., n], i -> Indeterminate]], {b, {nan, inf, ninf}}, {n, {999, 1000, 3000}}, {i, {1, n}}]}, If[AllTrue[Flatten[r], TrueQ], True, r]]];
big = N[Subdivide[280., 360., 99999]];
slow = First[AbsoluteTiming[p = RawMemoryExport[NumericArray[number[#, {1, "x"}] & /@ big, "Real64"], "CDouble"]; finite /@ Normal[RawMemoryImport[p, {"NumericArray", Length[big]}]]]];
{fast, back} = AbsoluteTiming[get["d*", big, put["d*", big, {1, "x"}]]];
test["a long list goes out and back unchanged", back === big];
test["a long list is at least twice as fast as one number at a time", If[fast < slow/2, True, {fast, slow}]];

(* cpState, which reuses its buffers *)
good[] := cpState[lib, "AbstractState_update", h, pt, 101325., 300.];
read[] := First[cpState[lib, "AbstractState_keyed_output", h, dmass]];
good[];
test["cpState gives the same value as cpCall", read[] === First[cpCall[lib, "AbstractState_keyed_output", h, dmass, tail]]];
bad = cpSafe[cpState[lib, "AbstractState_update", h, pt, 1.*^12, 400.]];
plain = cpCall[lib, "AbstractState_update", h, pt, 1.*^12, 400., tail][[2, -3 ;; -2]];
test["cpState throws the same code and text as cpCall", bad === cpError[plain[[1, 1]], plain[[2]]] && plain[[1, 1]] =!= 0 && StringLength[plain[[2]]] > 10];
test["a good call after a failed one reports no error", {cpSafe[good[]; read[]]} === {ref["cases"][[-3, "value"]]} || close[read[], ref["cases"][[-3, "value"]]]];
test["cpState refuses a bad argument", refused[cpState[lib, "AbstractState_update", h, pt, x, 300.]]];
test["cpState refuses too few arguments", refused[cpState[lib, "AbstractState_update", h, pt, 300.]]];
test["cpState refuses a function without an error code", refused[cpState[lib, "PropsSI", "D", "T", 300., "P", 101325., "Water"]]];
test["cpState throws for a handle that does not exist", MatchQ[cpSafe[cpState[lib, "AbstractState_keyed_output", 99999, dmass]], cpError[_Integer?(# =!= 0 &), _String?(StringLength[#] > 0 &)]]];
tNew = First[AbsoluteTiming[Do[cpCall[lib, "AbstractState_keyed_output", h, dmass, tail], 5000]]];
tKept = First[AbsoluteTiming[Do[read[], 5000]]];
test["cpState takes less than half the time of cpCall", If[tKept < tNew/2, True, {tKept, tNew}]];

(* Warnings *)
cpWarning[lib];
mixture := cpCall[lib, "PropsSI", "V", "T", 300., "P", 101325., "HEOS::R32[0.697615]&R125[0.302385]"];
warned = SelectFirst[ref["cases"], #["id"] === "PropsSI:mixture-viscosity" &]["warning"];
test["cpWarning gives the text once", mixture; {cpWarning[lib], cpWarning[lib]} === {warned, ""}];

(* A task that makes failing calls while good ones run *)
ran = 0; during = 0; wrong = 0; right = read[];
task = SessionSubmit[ScheduledTask[ran++; cpSafe[cpState[lib, "AbstractState_keyed_output", 99999, dmass]], Quantity[0.01, "Seconds"]]];
before = ran; Do[If[cpSafe[read[]] =!= right, wrong++], 20000]; during = ran - before; TaskRemove[task];
test["a task with failing calls doesn't disturb good ones", If[wrong === 0 && during > 0, True, {"wrong" -> wrong, "task runs" -> during}]];
water[t_] := First[cpCall[lib, "PropsSI", "D", "T", t, "P", 101325., "Water"]];
ran = 0; wrong = 0; right = water[300.];
task = SessionSubmit[ScheduledTask[ran++; water[310.], Quantity[0.01, "Seconds"]]];
end = AbsoluteTime[] + 4; before = ran; While[AbsoluteTime[] < end, If[cpSafe[water[300.]] =!= right, wrong++]]; during = ran - before; TaskRemove[task];
test["nor does one with other calls through cpCall", If[wrong === 0 && during > 20, True, {"wrong" -> wrong, "task runs" -> during}]];
right = read[];

(* An abort during calls *)
test["calls work after an abort", CheckAbort[TimeConstrained[While[True, read[]], 0.3, Abort[]], Null]; cpSafe[read[]] === right];

(* CheckComputer.wls reads the file again.  Forgetting the open library would let a second one be opened, except on Windows. *)
opened[] := Symbol[private <> "$opened"];
test["the open library is still known after the file is read again", With[{was = opened[]}, Get[source]; StringQ[was] && opened[] === was]];

(* Memory *)
fill[n_] := Do[cpCall[lib, "get_global_param_string", "version", {"", 50000}, 50000], n];
fill[10000]; m1 = MemoryInUse[]; fill[10000]; m2 = MemoryInUse[];
test["memory levels off over 20,000 calls", If[m2 - m1 < 5*^6, True, m2 - m1]];
finish[];
