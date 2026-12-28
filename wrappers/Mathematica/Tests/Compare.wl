(* ::Package:: *)

(* compareResults[old, new, approved] returns a list of problems, each a string.
   An empty list means that the results match, apart from the approved differences.

   approved is a list of rules, each <|"Case" -> string pattern, "Reason" -> text, "Check" -> f|>.
   f[old, new] gets the two records of every case that matches, and must return True only for the
   exact change that was agreed.  A case that is only in the new file needs a rule too, and its
   f gets Missing[] as the old record.  A rule that is never needed is reported as a problem. *)

$tolerance = 1.*^-12;   (* relative.  Right when both versions call the same library with the same numbers. *)

same[x_Real, y_Real] := x == y || Abs[x - y] <= $tolerance Max[Abs[x], Abs[y]];
same[x_String, y_String] := tidy[x] === tidy[y];
same[x_Association, y_Association] := Keys[x] === Keys[y] && same[Values[x], Values[y]];
same[x_, y_] := x === y /; AtomQ[x] || AtomQ[y];
same[x_, y_] := Head[x] === Head[y] && Length[x] === Length[y] && And @@ MapThread[same, {List @@ x, List @@ y}];

(* Fortran libraries pad their text with blanks. *)
tidy[x_String] := StringDelete[x, WhitespaceCharacter .. ~~ EndOfString];

show[x_] := StringTake[ToString[x, InputForm], UpTo[700]];

compareResults[old_, new_, approved_List] := Module[{problems = {}, a, b, rules, differs, hit, used = {}},
  If[! AssociationQ[old] || ! AssociationQ[new] || ! AssociationQ[old["Cases"]] || ! AssociationQ[new["Cases"]],
    Return[{"one of the files is not a results file"}]];
  a = old["Cases"]; b = new["Cases"];
  If[Length[a] === 0, AppendTo[problems, "the old file has no cases"]];
  (* The same library, version, and system, or the numbers can't be compared *)
  Do[If[! MatchQ[old[k], _String | _Association?(Length[#] > 0 &)] || old[k] =!= new[k],
      AppendTo[problems, k <> " differs: " <> show[old[k]] <> " and " <> show[new[k]]]],
    {k, {"Library", "System"}}];
  (* Added public names need no check here: Record.wls stops if one has no case, and a new case needs a rule. *)
  If[! MatchQ[new["Load"], KeyValuePattern[{"Value" -> Null, "Messages" -> {}}]],
    AppendTo[problems, "the new version did not load cleanly: " <> show[new["Load"]]]];
  If[Complement[old["Public names"], new["Public names"]] =!= {},
    AppendTo[problems, "public names removed: " <> show[Complement[old["Public names"], new["Public names"]]]]];
  If[Complement[Keys[a], Keys[b]] =!= {},
    AppendTo[problems, "cases missing from the new file: " <> show[Complement[Keys[a], Keys[b]]]]];
  Do[
    rules = Select[Range[Length[approved]], StringMatchQ[id, approved[[#, "Case"]]] &];
    differs = ! KeyExistsQ[a, id] || ! TrueQ[same[a[id], b[id]]];
    (* A case with a rule is always checked, so that going back to the old result is a problem too. *)
    If[differs || rules =!= {},
      hit = Select[rules, TrueQ[approved[[#, "Check"]][Lookup[a, id, Missing[]], b[id]]] &];
      If[hit === {},
        AppendTo[problems, "case " <> id <> "\n    old: " <> show[Lookup[a, id, "none, this case is new"]] <> "\n    new: " <> show[b[id]]],
        If[differs, used = Union[used, hit]]]],
    {id, Keys[b]}];
  Do[AppendTo[problems, "approved difference never seen: " <> approved[[i, "Reason"]]],
    {i, Complement[Range[Length[approved]], used]}];
  problems];
