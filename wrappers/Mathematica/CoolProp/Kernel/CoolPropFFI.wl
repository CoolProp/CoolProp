(* ::Package:: *)

(* The only file that calls the CoolProp library or touches its memory.
   Every C function is one row in a table, taken from include/CoolProp/CoolPropLib.h.
   A wrong type can crash the kernel, or give a wrong number with no message, so
   Tests/TestFFI.wls compares every row with that header.

   Argument types, in C order:
     d   double by value            d*  array of doubles, in or out
     l   C long by value            l*  C long or array of them, in or out
     i   C int by value             s   text in
     c   text buffer, given as {starting text, size}
   The first item is the return type; v is void.
   Never write a C pointer type followed by a closing parenthesis in a comment: it ends the comment. *)

BeginPackage["CoolProp`CoolPropFFI`"];
cpCall::usage = "cpCall[library, name, args...] returns {return value, list of all arguments after the call}.";
cpState::usage = "cpState[library, name, args...] calls a function whose last three arguments report an error, without giving those three. It returns {return value, list of arguments after the call}, or throws cpError[code, text] with the tag cpTag.";
cpWarning::usage = "cpWarning[library] returns CoolProp's latest warning text and clears it, or returns \"\".";
cpForget::usage = "cpForget[library] drops the texts of an earlier warning and error.";
cpSafe::usage = "cpSafe[expr] evaluates expr. It returns $Failed if a call in it could not be made, or cpError[code, text] if cpState reported an error.";
cpError::usage = "cpError[code, text] is an error reported by CoolProp.";
cpTag::usage = "cpTag is the tag that calls throw with when they fail.";
cpFunction::usage = "cpFunction[library, name] loads a function, or returns the one already loaded.";
cpBlocked::usage = "cpBlocked[library] is True if the library can't be opened, because this kernel already has a different CoolProp library open. It is always False on Windows.";
$cpSignatures::usage = "$cpSignatures gives the return and argument types of each CoolProp function.";
Begin["`Private`"];

(* Low-level functions end with an error code, a text buffer, and its size: l* c l *)
$cpSignatures = Map[StringSplit, <|
  "PropsSI"                          -> "d  s s d s d s",
  "Props1SI"                         -> "d  s s",
  "HAPropsSI"                        -> "d  s s d s d s d",
  "PhaseSI"                          -> "l  s d s d s c i",
  "PropsSImulti"                     -> "v  s s d* l s d* l s s d* l d* l* l*",
  "get_global_param_string"          -> "l  s c i",
  "get_parameter_information_string" -> "l  s c i",
  "get_fluid_param_string"           -> "l  s s c i",
  "get_param_index"                  -> "l  s",
  "get_input_pair_index"             -> "l  s",
  "set_reference_stateS"             -> "i  s s",
  "set_reference_stateD"             -> "i  s d d d d",
  "AbstractState_factory"            -> "l  s s l* c l",
  "AbstractState_free"               -> "v  l l* c l",
  "AbstractState_set_fractions"      -> "v  l d* l l* c l",
  "AbstractState_update"             -> "v  l l d d l* c l",
  "AbstractState_specify_phase"      -> "v  l s l* c l",
  "AbstractState_unspecify_phase"    -> "v  l l* c l",
  "AbstractState_phase"              -> "i  l l* c l",
  "AbstractState_keyed_output"       -> "d  l l l* c l",
  "AbstractState_update_and_1_out"   -> "v  l l d* d* l l d* l* c l",
  "AbstractState_update_and_5_out"   -> "v  l l d* d* l l* d* d* d* d* d* l* c l"
|>];

cpCall::nolib  = "The CoolProp library was not found: `1`";
cpCall::nofun  = "The function `1` could not be loaded from `2`";
cpCall::nargs  = "`1` takes `2` arguments, not `3`";
cpCall::badarg = "Argument `1` of `2` is not valid: `3`";
cpCall::failed = "The call to `1` could not be made.";

SetAttributes[cpSafe, HoldAllComplete];
cpSafe[expr_] := Catch[expr, cpTag];
stop[] := Throw[$Failed, cpTag];

(* CLong is 4 bytes on Windows and 8 on Linux and macOS, as C long is.  Never replace it with a fixed size. *)
$types = <|"d" -> "CDouble", "l" -> "CLong", "i" -> "CInt", "v" -> "Void",
  "s" -> "RawPointer"::["UnsignedInteger8"], "c" -> "RawPointer"::["UnsignedInteger8"],
  "d*" -> "RawPointer"::["CDouble"], "l*" -> "RawPointer"::["CLong"]|>;
$longBytes = If[$OperatingSystem === "Windows", 4, 8];

cpFunction[library_, name_] := Module[{sig, f},
  sig = Lookup[$cpSignatures, name, Message[cpCall::nofun, name, library]; stop[]];
  If[! StringQ[library] || ! FileExistsQ[library], Message[cpCall::nolib, library]; stop[]];
  If[cpBlocked[library], Message[cpCall::nofun, name, library]; stop[]];
  f = Quiet[load[library, name, Lookup[$types, Rest[sig]] -> $types[First[sig]]]];
  If[Head[f] =!= ForeignFunction, Message[cpCall::nofun, name, library]; stop[]];
  If[$opened === None, $opened = library];
  cpFunction[library, name] = f];

(* Only one CoolProp library in a kernel, except on Windows.  Linux merges some C++ data of all the open copies,
   whatever way they are opened, so the copy opened last does the calculations for all of them (seen on RHEL 9 with
   CoolProp 8.2.0).  macOS is not tested, and is treated the same way.  Links to one file count as one library.
   CheckComputer.wls reads this file again, and a library that is open then stays the only one. *)
If[! StringQ[$opened], $opened = None];
cpBlocked[library_] := $OperatingSystem =!= "Windows" && StringQ[$opened] && library =!= $opened && ! sameFile[library, $opened];
sameFile[a_, b_] := With[{ids = fileId /@ {a, b}}, FreeQ[ids, $Failed] && SameQ @@ ids];
fileId[path_] := If[$OperatingSystem === "Unix",
  With[{module = open[path, 6]}, If[validAddress[module], module, $Failed]],  (* 6 is RTLD_NOW with RTLD_NOLOAD: only if it is already open *)
  With[{r = Quiet[RunProcess[{"/usr/bin/stat", "-L", "-f", "%d:%i", path}]]}, If[AssociationQ[r] && r["ExitCode"] === 0, StringTrim[r["StandardOutput"]], $Failed]]];
open[path_, flags_] := linux["dlopen", {$types["s"], "CInt"}][put["s", path, {1, "dlopen"}], flags];

(* ForeignFunctionLoad opens a library badly in two cases, so the system's own loader opens it instead,
   and ForeignFunctionLoad gets the address of the function:
     Windows  a path with a letter outside ASCII, as in a user name, can't be opened (tested on Wolfram 15).
     Linux    every path.  Wolfram shares each library's symbols with the next ones, so a second CoolProp
              would run the first one's code, and crash the kernel when it closes.  It also can't
              open a path with a letter outside ASCII.  (Both seen on Wolfram 14.2.) *)
load[library_, name_, type_] := Switch[$OperatingSystem,
  "Windows" /; Max[ToCharacterCode[library]] > 127, loadAt[
    windows["LoadLibraryW", {"RawPointer"::["UnsignedInteger16"]}][utf16[library]], windows["GetProcAddress", {"OpaqueRawPointer", $types["s"]}], name, type],
  "Unix", loadAt[  (* 2 is RTLD_NOW, without RTLD_GLOBAL *)
    open[library, 2], linux["dlsym", {"OpaqueRawPointer", $types["s"]}], name, type],
  _, ForeignFunctionLoad[library, name, type]];
loadAt[module_, find_, name_, type_] := If[! validAddress[module], $Failed,
  With[{address = find[module, put["s", name, {1, name}]]}, If[validAddress[address], ForeignFunctionLoad[address, type], $Failed]]];
validAddress[p_] := Head[p] === OpaqueRawPointer && First[p] > 0;
windows[name_, types_] := windows[name, types] = ForeignFunctionLoad[
  FileNameJoin[{Environment["SystemRoot"], "System32", "kernel32.dll"}], name, types -> "OpaqueRawPointer"];
(* dlopen is in libc.so.6 from glibc 2.34, and in libdl.so.2 before that.  They need a full path here. *)
$linuxLoaders = Flatten[Outer[StringJoin, {"/lib64/", "/lib/x86_64-linux-gnu/", "/lib/aarch64-linux-gnu/"}, {"libc.so.6", "libdl.so.2"}]];
linux[name_, types_] := linux[name, types] = Module[{f = $Failed},
  Do[If[FileExistsQ[file], f = ForeignFunctionLoad[file, name, types -> "OpaqueRawPointer"]]; If[Head[f] === ForeignFunction, Break[]], {file, $linuxLoaders}]; f];
utf16[text_] := RawMemoryExport[NumericArray[Append[Flatten[
  If[# > 65535, {55296 + Quotient[# - 65536, 1024], 56320 + Mod[#, 1024]}, #] & /@ ToCharacterCode[text]], 0], "UnsignedInteger16"], "UnsignedInteger16"];

cpCall[library_, name_, args___] := Module[{f = cpFunction[library, name], types = Rest[$cpSignatures[name]], values = {args}, given, r},
  (* Without PreemptProtect, a call from a scheduled task or a Dynamic can start in the middle of this one, and this one
     then returns the other's result, with no message. *)
  PreemptProtect[
    given = prepare[name, types, values];
    r = f @@ given;
    {checked[name, r], MapThread[get, {types, values, given}]}]];

prepare[name_, types_, values_] := (
  If[Length[values] =!= Length[types], Message[cpCall::nargs, name, Length[types], Length[values]]; stop[]];
  MapThread[put[#1, #2, {#3, name}] &, {types, values, Range[Length[types]]}]);

(* Wolfram returns something else if it refuses a call.  That must never look like a result. *)
checked[name_, r_] := Switch[First[$cpSignatures[name]],
  "v", If[r === Null, r, refused[name]],
  "d", If[Head[r] === Real, finite[r], refused[name]],
  _, If[IntegerQ[r], r, refused[name]]];
refused[name_] := (Message[cpCall::failed, name]; stop[]);

(* cpState and cpWarning keep their buffers for the whole session, because making new ones takes
   most of the time of a short call.  Writing, calling, and reading are never interrupted, so a
   Dynamic or a scheduled task can't leave its error in another call's buffers. *)
$textSize = $warningSize = 1000000;  (* CoolProp drops a text that doesn't fit *)
buffers[] := buffers[] = {RawMemoryAllocate["CLong", 1], RawMemoryAllocate["UnsignedInteger8", $textSize]};
warningBuffers[] := warningBuffers[] = {put["s", "warnstring", {1, "get_global_param_string"}], RawMemoryAllocate["UnsignedInteger8", $warningSize]};
SetAttributes[undisturbed, HoldAll];
undisturbed[expr_] := AbortProtect[PreemptProtect[expr]];

cpState[library_, name_, args___] := Module[{f = cpFunction[library, name], types = Rest[$cpSignatures[name]], values = {args}, given, code, text, r, error = 0},
  If[Take[types, -3] =!= {"l*", "c", "l"}, Message[cpCall::failed, name]; stop[]];
  types = Drop[types, -3];
  given = prepare[name, types, values];
  undisturbed[
    {code, text} = buffers[];
    RawMemoryWrite[code, 0]; RawMemoryWrite[text, 0];
    r = f @@ Join[given, {code, text, $textSize}];
    If[RawMemoryRead[code] =!= 0, error = cpError[RawMemoryRead[code], get["c", {"", $textSize}, text]]]];
  If[error =!= 0, Throw[error, cpTag]];
  {checked[name, r], MapThread[get, {types, values, given}]}];

(* Both texts stay in the library until they are read.  Asking for one with little room drops it, but if it was longer,
   CoolProp saves an error about that, so the errors come last and may need a second try. *)
cpForget[library_] := Module[{f = cpFunction[library, "get_global_param_string"]},
  undisturbed[
    f[First[warningBuffers[]], Last[forgetBuffers[]], $forgetSize];
    If[f[First[forgetBuffers[]], Last[forgetBuffers[]], $forgetSize] =!= 1, f[First[forgetBuffers[]], Last[forgetBuffers[]], $forgetSize]]];];
$forgetSize = 2000;
forgetBuffers[] := forgetBuffers[] = {put["s", "errstring", {1, "get_global_param_string"}], RawMemoryAllocate["UnsignedInteger8", $forgetSize]};

cpWarning[library_] := Module[{f = cpFunction[library, "get_global_param_string"], name, text, ok, result = ""},
  undisturbed[
    {name, text} = warningBuffers[];
    RawMemoryWrite[text, 0];
    ok = f[name, text, $warningSize];
    If[RawMemoryRead[text] =!= 0, result = get["c", {"", $warningSize}, text]]];
  (* CoolProp drops a text that doesn't fit, so it can't be read again.  Say that there was one.  A shorter text that is
     too long for a message is cut in CoolProp.wl, which says how to get all of it. *)
  If[ok === 1, result, "The text of the warning was too long to read."]];

(* Infinity and NaN from C are Real and MachineNumberQ, and Inf + 1 gives 1.5.  Look at the exponent bits instead. *)
finite[x_Real] := With[{b = BinarySerialize[x]}, If[BitAnd[256 b[[-1]] + b[[-2]], 32752] === 32752, Indeterminate, x]];
(* The check of a whole list has a fixed cost, about that of 1000 single checks.  Wolfram may take an
   infinite number out of a list as the symbol Infinity, so only a Real passes. *)
allFinite[list_] /; Length[list] < 1000 := AllTrue[list, MatchQ[finite[#], _Real] &];
allFinite[list_] := Max[BitAnd[Normal[ImportByteArray[ExportByteArray[list, "Real64"], "UnsignedInteger16"]][[4 ;; ;; 4]], 32752]] =!= 32752;

bad[{n_, name_}, x_] := (Message[cpCall::badarg, n, name, x]; stop[]);
number[x_, where_] := With[{v = If[NumericQ[x], N[x], x]}, If[Head[v] === Real && MachineNumberQ[v] && finite[v] =!= Indeterminate, v, bad[where, x]]];
integer[x_, bits_, where_] := If[IntegerQ[x] && -2^(bits - 1) <= x < 2^(bits - 1), x, bad[where, x]];
bytes[x_, where_] := If[StringQ[x] && StringFreeQ[x, FromCharacterCode[0]], ToCharacterCode[x, "UTF-8"], bad[where, x]];

(* Check a whole list at once.  Look at each number only to find the one that is wrong. *)
numbers[x_, where_] := With[{v = Developer`ToPackedArray[N[x]]},
  If[Developer`PackedArrayQ[v, Real, 1] && allFinite[v], v, number[#, where] & /@ x]];

put["d", x_, w_] := number[x, w];
put["l", x_, w_] := integer[x, 8 $longBytes, w];
put["i", x_, w_] := integer[x, 32, w];
put["s", x_, w_] := RawMemoryExport[ByteArray[Append[bytes[x, w], 0]]];
put["c", {x_, size_Integer?Positive}, w_] := With[{b = bytes[x, w]},
  If[Length[b] >= size, bad[w, x]];
  With[{p = RawMemoryAllocate["UnsignedInteger8", size + 1]}, MapIndexed[RawMemoryWrite[p, #1, First[#2] - 1] &, Append[b, 0]]; p]];
put["d*", x_List, w_] := RawMemoryExport[NumericArray[numbers[x, w], "Real64"], "CDouble"] /; x =!= {};
put["l*", x_List, w_] := RawMemoryExport[NumericArray[integer[#, 8 $longBytes, w] & /@ x, If[$longBytes === 4, "Integer32", "Integer64"]], "CLong"] /; x =!= {};
put[_, x_, w_] := bad[w, x];

(* Most texts are short, and there may be room for a very long one.  So read a little first, and more only if the end isn't there. *)
get["c", {_, size_}, p_] := Module[{n = Min[size, 1024], b},
  While[b = Normal[RawMemoryImport[p, {"ByteArray", n}]]; FreeQ[b, 0] && n < size, n = Min[size, 32 n]];
  Quiet[FromCharacterCode[TakeWhile[b, # != 0 &], "UTF-8"], $CharacterEncoding::utf8]];
get["d*", x_, p_] := With[{v = Normal[RawMemoryImport[p, {"NumericArray", Length[x]}]]},
  If[Developer`PackedArrayQ[v, Real, 1] && allFinite[v], v, If[Head[#] === Real, finite[#], Indeterminate] & /@ v]];
get["l*", x_, p_] := Normal[RawMemoryImport[p, {"NumericArray", Length[x]}]];
get[_, x_, _] := x;

End[];
EndPackage[];
