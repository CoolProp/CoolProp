#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Runs every case in Cases.wl against one copy of the paclet and saves the results.

     wolframscript -file Record.wls <paclet folder> <results file>

   The paclet is copied to a temporary folder first, so the source and any installed copy
   are never changed.  Nothing is saved unless every check passes.  The parts that depend on
   the paclet are in Project.wl and Cases.wl. *)

(* Every variable here starts with rec$, because the paclet's own public names, such as "name",
   would otherwise replace them once it is loaded. *)
$HistoryLength = 0;
Off[General::stop];   (* record every message, not only the first few *)
rec$work = None;
rec$fail[why__] := (Print["FAILED: ", why]; If[StringQ[rec$work], Quiet[DeleteDirectory[rec$work, DeleteContents -> True]]]; Exit[1]);

rec$args = Rest[$ScriptCommandLine];
If[Length[rec$args] != 2, rec$fail["usage: wolframscript -file Record.wls <paclet folder> <results file>"]];
{rec$source, rec$outFile} = ExpandFileName /@ rec$args;
rec$here = DirectoryName[ExpandFileName[First[$ScriptCommandLine]]];
If[! FileExistsQ[FileNameJoin[{rec$source, "PacletInfo.wl"}]], rec$fail["no PacletInfo.wl in ", rec$source]];
If[FileExistsQ[rec$outFile], rec$fail[rec$outFile, " already exists.  Delete it first."]];

Check[Get[FileNameJoin[{rec$here, "Project.wl"}]], rec$fail["Project.wl did not load"]];
{rec$name, rec$context} = {$paclet, $context};
If[! StringQ[rec$name] || ! StringQ[rec$context] || ! StringEndsQ[rec$context, "`"] || ! ListQ[$notFunctions],
  rec$fail["Project.wl must set $paclet, $context, and $notFunctions"]];
If[Get[FileNameJoin[{rec$source, "PacletInfo.wl"}]]["Name"] =!= rec$name, rec$fail["the paclet in ", rec$source, " is not ", rec$name]];

(* ------------------------------------------------------------ load a temporary copy *)
rec$work = CreateDirectory[];
rec$copy = FileNameJoin[{rec$work, rec$name}];
CreateDirectory[rec$copy];
Scan[
  With[{from = FileNameJoin[{rec$source, #}], to = FileNameJoin[{rec$copy, #}]},
    Which[DirectoryQ[from], CopyDirectory[from, to], FileExistsQ[from], CopyFile[from, to]]] &,
  {"PacletInfo.wl", "Kernel", "TextResources", "Assets", "LibraryResources", "Resources"}];
rec$hashes = Association[
  FileNameTake[#] -> Hash[StringReplace[Import[#, "Text"], "\r\n" -> "\n"], "SHA256", "HexString"] & /@
    Sort[FileNames["*.wl" | "*.m", FileNameJoin[{rec$copy, "Kernel"}], Infinity]]];

(* Wolfram loads the highest version it can find, so an installed copy could win.  Give the
   temporary copy a version that always wins; the checks below confirm that it did. *)
rec$infoFile = FileNameJoin[{rec$copy, "PacletInfo.wl"}];
rec$infoText = Import[rec$infoFile, "Text"];
rec$version = StringCases[rec$infoText, "\"Version\"" ~~ Whitespace ~~ "->" ~~ Whitespace ~~ "\"" ~~ v : Except["\""] .. ~~ "\"" :> v];
If[Length[rec$version] != 1, rec$fail["could not read the version in PacletInfo.wl"]];
rec$version = First[rec$version];
Export[rec$infoFile, StringReplace[rec$infoText,
  a : ("\"Version\"" ~~ Whitespace ~~ "->" ~~ Whitespace ~~ "\"") ~~ rec$version :> a <> "9999." <> rec$version], "Text"];

(* ---------------------------------------------- run something and keep what it printed *)
rec$hide = {};   (* paths to replace, so that results are the same on every computer *)
(* With and Condition make the replacement happen inside Association and Quantity, which hold. *)
rec$clean[x_] := x /. str_String :> With[{new = StringReplace[str, rec$hide, IgnoreCase -> True]}, new /; True];
rec$text[x_] := If[StringQ[x], x, ToString[x, InputForm]];

rec$record[Hold[e_]] := Module[{messages = {}, prints = {}, value, onMessage},
  onMessage[Hold[Message[tag_, a___], shown_]] := If[shown, AppendTo[messages,
    {ToString[Unevaluated[tag], InputForm], rec$text /@ ReleaseHold /@ List @@ (Hold /@ Hold[a])}]];
  value = Internal`HandlerBlock[{"Message", onMessage},
    Block[{Print = AppendTo[prints, StringJoin[rec$text /@ {##}]] &}, e]];
  rec$clean[<|"Value" -> value, "Messages" -> messages, "Prints" -> prints|>]];

(* Project.wl can move the paclet's saved settings to the temporary folder here. *)
Check[beforeLoad[rec$work], rec$fail["beforeLoad in Project.wl gave a message"]];

PacletDirectoryLoad[rec$copy];
rec$load = With[{ctx = rec$context}, rec$record[Hold[Needs[ctx]]]];
rec$paclet = First[PacletFind[rec$name]];
If[ExpandFileName[rec$paclet["Location"]] =!= ExpandFileName[rec$copy],
  rec$fail["the wrong paclet was loaded: ", rec$paclet["Location"]]];
If[! StringStartsQ[ExpandFileName[FindFile[rec$context]], ExpandFileName[rec$copy]],
  rec$fail["the wrong package file was loaded: ", FindFile[rec$context]]];

(* --------------------------------------------------------------------- check the cases *)
Check[Get[FileNameJoin[{rec$here, "Cases.wl"}]], rec$fail["Cases.wl did not load"]];
If[! MatchQ[$cases, {{_String, _Hold, _Hold} ..}], rec$fail["Cases.wl must define $cases, with at least one case"]];
rec$folders = libraryFolders[];
If[! MatchQ[rec$folders, {___Rule}] || ! AllTrue[rec$folders[[All, 1]], StringQ[#] && DirectoryQ[#] &],
  rec$fail["libraryFolders[] in Cases.wl must give {folder -> label, ...} with folders that exist: ", rec$folders]];
rec$hide = Flatten[{#[[1]] -> #[[2]], StringReplace[#[[1]], "\\" -> "/"] -> #[[2]]} & /@ Append[rec$folders, rec$copy -> "<PACLET>"]];
rec$load = rec$clean[rec$load];
rec$ids = $cases[[All, 1]];
If[! DuplicateFreeQ[rec$ids], rec$fail["duplicate case names: ", Select[Tally[rec$ids], Last[#] > 1 &]]];

rec$publicNames = StringDelete[Names[rec$context <> "*"], StartOfString ~~ rec$context];
rec$public = Complement[rec$publicNames, $notFunctions];
If[rec$public === {}, rec$fail["the paclet has no public functions in ", rec$context]];
(* Symbol["km"] in a case also matches _Symbol, but it has no name until it is evaluated. *)
rec$used = Quiet[Union[Cases[$cases[[All, 3]], sym_Symbol :> SymbolName[Unevaluated[sym]], Infinity, Heads -> True]], SymbolName::sym];
rec$missing = Complement[rec$public, rec$used];
If[rec$missing =!= {}, rec$fail["no test case for: ", rec$missing]];

(* ------------------------------------------------------------------------------- run *)
rec$publicSymbols = Symbol[rec$context <> #] & /@ rec$public;
rec$started = AbsoluteTime[];
rec$results = Association[Map[
  Function[c, Module[{prep, r},
    WriteString["stdout", c[[1]], "\n"];   (* the last name shown is the one that crashed *)
    prep = Quiet[ReleaseHold[c[[2]]]];
    If[prep =!= True, rec$fail["could not set up case ", c[[1]]]];
    r = rec$record[c[[3]]];
    If[! FreeQ[r["Value"], Alternatives @@ rec$publicSymbols | $unevaluated],
      rec$fail["case ", c[[1]], " was not evaluated: ", rec$text[r["Value"]]]];
    c[[1]] -> r]],
  $cases]];

rec$out = <|
  "Paclet" -> rec$version, "Kernel files" -> rec$hashes, "Library" -> libraryVersion[], "Wolfram" -> $VersionNumber, "System" -> $SystemID,
  "Public names" -> Sort[rec$publicNames], "Load" -> rec$load, "Cases" -> rec$results|>;
If[! MatchQ[rec$out["Library"], _Association?(Length[#] > 0 && AllTrue[#, StringQ[#] && # =!= "" &] &)],
  rec$fail["libraryVersion[] in Cases.wl must give texts that identify the library: ", rec$text[rec$out["Library"]]]];

(* ------------------------------------------- save, one case per line, and read it back *)
rec$line[k_ -> v_] := ToString[k -> v, InputForm, CharacterEncoding -> "ASCII", PageWidth -> Infinity];
rec$block[a_] := "<|\n" <> StringRiffle[rec$line /@ Normal[a], ",\n"] <> "\n|>";
rec$body = StringRiffle[Append[rec$line /@ Normal[KeyDrop[rec$out, "Cases"]], "\"Cases\" -> " <> rec$block[rec$results]], ",\n"];
rec$stream = OpenWrite[rec$outFile, BinaryFormat -> True];
BinaryWrite[rec$stream, "<|\n" <> rec$body <> "\n|>\n"];
Close[rec$stream];
rec$back = Get[rec$outFile];
rec$differ = Select[rec$ids, ToString[rec$back["Cases", #], InputForm] =!= ToString[rec$results[#], InputForm] &];
If[! AssociationQ[rec$back] || rec$differ =!= {}, RenameFile[rec$outFile, rec$outFile <> ".bad", OverwriteTarget -> True];
  rec$fail["results did not read back, saved as .bad: ", Length[rec$differ], " cases, such as ", Take[rec$differ, UpTo[5]]]];

Print["Saved ", Length[rec$results], " cases in ", Round[AbsoluteTime[] - rec$started], " s.  ", rec$name, " ", rec$out["Paclet"],
  ", library ", rec$text[rec$out["Library"]], ", Wolfram ", rec$out["Wolfram"], ", ", rec$out["System"]];
Quiet[DeleteDirectory[rec$work, DeleteContents -> True]];
Exit[0];
