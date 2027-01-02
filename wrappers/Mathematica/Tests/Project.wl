(* ::Package:: *)

(* What Record.wls must know before the paclet is loaded.  Don't use the paclet's own functions
   here: naming one before it is loaded makes a different symbol that hides the real one. *)

$paclet = "CoolProp";
$context = "CoolProp`";

(* Public names that need no test case.  There are none, because an option also needs a case. *)
$notFunctions = {};

(* Symbols that must never appear in a result, because they mean that a failure was not reported *)
$unevaluated = CoolProp`Private`failure | CoolProp`CoolPropFFI`cpError;

(* Runs just before the paclet is loaded.  The saved choice of a library goes to the temporary
   folder, so that a test never reads or changes the user's own.  The library is the one in
   COOLPROP_LIBRARY, or else the one in the usual folder. *)
beforeLoad[temporaryFolder_] := CoolProp`CoolPropPaths`$cpSettings = FileNameJoin[{temporaryFolder, "Settings.json"}];
