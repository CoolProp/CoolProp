(* ::Package:: *)

(* Builds the CoolProp paclet in the build folder beside its PacletInfo.wl.  Run it
   from the paclet folder, or give a copy of that folder as an argument.

   Use this instead of PacletBuild.  PacletBuild marks every notebook with the
   version of Wolfram that built it, so an older version beeps and warns that
   the help pages and palette were "created in a more recent version".  This
   script then marks them with the oldest version the paclet supports, which it
   reads from "WolframVersion" in PacletInfo.wl (such as "14.1+"), updates
   the checksums in PacletManifest.wl, packs the paclet again, and checks the
   result.  If anything fails, or the evaluation is aborted in a notebook, no
   .paclet file is left in the build folder.  (Stopping wolframscript or the
   kernel itself can't be caught; build again.)

   The build folder is deleted first, so don't keep anything of your own in it.
   PacletBuild would use pages of an earlier build again, also if they were
   removed from the source, or are left from a build that was stopped.

   In a notebook:     Get[FileNameJoin[{NotebookDirectory[], "BuildPaclet.wls"}]]
   From a terminal:   wolframscript -file BuildPaclet.wls [paclet folder]

   The documentation build needs a front end, so on Linux run it from a desktop
   session, not over a plain SSH connection.
*)

Needs["PacletTools`"];

Module[{oldest, number, dir, out, result, built, archive = None, newer, marks, mark, changed = 0,
    nbs, manifestFile, manifest, hash, unpacked, tmp = None, failed = False, started = False, removePaclets, fail,
    pages, missing},
  (* No .paclet may be left for the install step after a build that failed or was stopped *)
  removePaclets[] := (
    If[StringQ[out] && DirectoryQ[out], Quiet[DeleteFile /@ FileNames["*.paclet", out]]];
    If[StringQ[archive] && FileExistsQ[archive], Quiet[DeleteFile[archive]]];
    (* A file that another program has open may not be deleted *)
    Join[If[StringQ[out] && DirectoryQ[out], FileNames["*.paclet", out], {}],
      If[StringQ[archive] && FileExistsQ[archive], {archive}, {}]] // DeleteDuplicates);
  fail[x__] := (
    failed = True;
    If[started, Quiet[CloseKernels[]]];
    With[{left = removePaclets[]},
      If[left =!= {}, Print["WARNING: delete these files by hand before installing: ", left]]];
    If[StringQ[tmp] && DirectoryQ[tmp], DeleteDirectory[tmp, DeleteContents -> True]];
    Print["FAILED: ", x]; If[$Notebooks, Abort[], Exit[1]]);

  dir = Which[
    ! $Notebooks && Length[$ScriptCommandLine] > 1, FileNameJoin[{ExpandFileName[$ScriptCommandLine[[2]]], ""}],
    StringQ[$InputFileName] && $InputFileName =!= "", DirectoryName[ExpandFileName[$InputFileName]],
    True, ""];
  If[dir === "" || ! FileExistsQ[FileNameJoin[{dir, "PacletInfo.wl"}]],
    fail["no PacletInfo.wl found.  Run this file with Get or wolframscript from the paclet folder, or give the folder as an argument"]];
  out = FileNameJoin[{dir, "build"}];
  With[{left = removePaclets[]}, If[left =!= {}, fail["could not delete old .paclet files, which may be open in another program: ", left]]];
  (* The oldest supported version, as "major.minor" *)
  oldest = With[{p = Quiet[Get[FileNameJoin[{dir, "PacletInfo.wl"}]]]},
    If[Head[p] === PacletObject, Quiet[p["WolframVersion"]], $Failed]];
  oldest = If[StringQ[oldest], StringCases[oldest, RegularExpression["^\\s*(\\d+)(?:\\.(\\d+))?(?:\\.\\d+)*\\+\\s*$"] :>
    "$1" <> "." <> If["$2" === "", "0", "$2"]], {}];
  If[Length[oldest] =!= 1, fail["PacletInfo.wl needs a \"WolframVersion\" such as \"14.1+\", which sets the oldest supported version"]];
  oldest = First[oldest];
  number[v_String] := ToExpression /@ StringSplit[v, "."];   (* so that 14.10 is newer than 14.2 *)

  (* The help pages in a paclet folder, as paths inside its Documentation folder *)
  pages[folder_] := With[{d = FileNameJoin[{folder, "Documentation"}]}, StringDrop[#, StringLength[d]] & /@ FileNames["*.nb", d, Infinity]];
  If[pages[dir] === {}, fail["the source has no help pages, in ", FileNameJoin[{dir, "Documentation"}]]];
  (* PacletBuild doesn't notice a missing file.  CheckComputer.wls has the same list. *)
  missing = Select[{"CoolProp.wl", "CoolPropFFI.wl", "CoolPropPaths.wl", "CoolPropUnits.wl", "CoolPropUnitNames.wl"}, ! FileExistsQ[FileNameJoin[{dir, "Kernel", #}]] &];
  If[missing =!= {}, fail["these files are missing in ", FileNameJoin[{dir, "Kernel"}], ": ", StringRiffle[missing, ", "]]];

  (* Aborting the evaluation in a notebook comes here, and so does the abort
     that fail itself makes in a notebook; failed shows it has already cleaned up. *)
  CheckAbort[
  Print["Building ", dir, " for Wolfram ", oldest, " and later"];
  Quiet[If[DirectoryQ[out], DeleteDirectory[out, DeleteContents -> True]]];
  If[FileExistsQ[out], fail["the earlier build could not be deleted, because one of its files may be open in another program.  Delete this folder, and build again: ", out]];
  (* The docs build starts one parallel kernel per processor core unless some
     are running, which can be more than the license allows.  It uses one at a
     time, so start one here and close it afterward. *)
  If[Kernels[] === {}, LaunchKernels[1]; started = True];
  result = UsingFrontEnd[PacletBuild[dir]];
  If[started, CloseKernels[]; started = False];
  If[FailureQ[result], fail[result]];
  built = First[result["BuildPacletDirectory"]];
  archive = result["PacletArchive"];
  If[! StringQ[built] || ! DirectoryQ[built] || ! StringQ[archive] || ! FileExistsQ[archive], fail["PacletBuild gave no paclet: ", result]];

  (* The builder can leave out a page and still report success *)
  With[{lost = Complement[pages[dir], pages[built]], extra = Complement[pages[built], pages[dir]]},
    If[extra =!= {}, fail["the build has help pages that the source doesn't, such as ", FileNameTake[First[extra]]]];
    If[lost =!= {}, fail[Length[lost], " help pages were not built, such as ", FileNameTake[First[lost]]]]];

  (* Lowers a version mark that is newer than the oldest supported version.  The
     file is read and written as bytes, so nothing else in it changes. *)
  newer[v_String] := Order[number[oldest], number[v]] === 1;
  marks[text_String] := Join[
    StringCases[text, RegularExpression["FrontEndVersion->\"(\\d+\\.\\d+)"] -> "$1"],
    StringCases[text, RegularExpression["CreatedBy='(?:Wolfram|Mathematica) (\\d+\\.\\d+)'"] -> "$1"]];
  mark[file_] := Module[{bytes = ReadByteArray[file], text, new},
    If[! ByteArrayQ[bytes], fail["could not read ", file]];
    text = ByteArrayToString[bytes, "ISO8859-1"];
    new = StringReplace[text, {
      RegularExpression["FrontEndVersion->\"(\\d+\\.\\d+)"] :>
        If[newer["$1"], "FrontEndVersion->\"" <> oldest, "FrontEndVersion->\"$1"],
      RegularExpression["CreatedBy='(Wolfram|Mathematica) (\\d+\\.\\d+)'"] :>
        If[newer["$2"], "CreatedBy='Wolfram " <> oldest <> "'", "CreatedBy='$1 $2'"]}];
    If[new =!= text,
      BinaryWrite[file, StringToByteArray[new, "ISO8859-1"]]; Close[file]; changed++]];
  nbs = FileNames["*.nb", built, Infinity];
  Scan[mark, nbs];

  (* The manifest lists a SHA-256 checksum for every file. *)
  hash[file_] := With[{bytes = ReadByteArray[file]},
    If[ByteArrayQ[bytes], Hash[bytes, "SHA256", "HexString"], fail["could not read ", file]]];
  manifestFile = FileNameJoin[{built, "PacletManifest.wl"}];
  manifest = Get[manifestFile];
  If[! AssociationQ[manifest] || ! ListQ[manifest["Files"]], fail["could not read ", manifestFile]];
  manifest["Files"] = Map[Append[#, "Hash" -> hash[FileNameJoin[{built, First[#["File"]]}]]] &, manifest["Files"]];
  Put[manifest, manifestFile];

  DeleteFile[archive];
  archive = CreatePacletArchive[built, DirectoryName[archive]];
  If[! StringQ[archive] || ! FileExistsQ[archive], archive = None; fail["the paclet was not packed"]];

  (* Checks, on the files inside the new .paclet *)
  tmp = CreateDirectory[];
  If[FailureQ[ExtractPacletArchive[archive, tmp]], fail["the paclet could not be unpacked"]];
  unpacked = First[FileNames["*", tmp]];
  With[{m = Get[FileNameJoin[{unpacked, "PacletManifest.wl"}]]},
    If[! AssociationQ[m] || Length[m["Files"]] =!= Length[manifest["Files"]] ||
        ! AllTrue[m["Files"], hash[FileNameJoin[{unpacked, First[#["File"]]}]] === #["Hash"] &],
      fail["the checksums in the packed PacletManifest.wl do not match its files"]]];
  With[{packed = FileNames["*.nb", unpacked, Infinity]},
    If[Length[packed] =!= Length[nbs], fail["the paclet has ", Length[packed], " notebooks, not ", Length[nbs]]];
    With[{bad = Select[packed, With[{v = marks[ReadString[#]]}, v === {} || AnyTrue[v, newer]] &]},
      If[bad =!= {}, fail["not marked as Wolfram ", oldest, ": ", bad]]]];
  DeleteDirectory[tmp, DeleteContents -> True];

  Print["Marked ", changed, " of ", Length[nbs], " notebooks as Wolfram ", oldest, ", and checked the packed files."];
  Print["Paclet: ", archive];
  archive,
  If[! failed, fail["the build was stopped before it finished"]]; Abort[]]]
