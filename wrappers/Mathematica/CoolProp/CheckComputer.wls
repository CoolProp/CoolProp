(* ::Package:: *)

(* Checks that the CoolProp paclet can be built, installed, and used on this
   computer.  Installation.nb runs it before anything is installed or removed:

     library = Automatic   (or the path of the CoolProp library)
     ready = Get[FileNameJoin[{NotebookDirectory[], "CheckComputer.wls"}]]

   The result is True, or False after a message that tells what to do.  A path in
   library that works is saved, so that the installed paclet uses it too.
*)

Installation::stop = "`1`";

Module[{stop, folder = DirectoryName[$InputFileName], library = Global`library, path, result, found, missing, unusable, restart, checked},
  (* Without Identity, a long text is shortened in the message *)
  stop[reason_] := Block[{$MessagePrePrint = Identity}, Message[Installation::stop, reason]; False];
  restart[file_] := stop["Another CoolProp library is already open in this kernel, so " <> file <> " can't be used yet. Only one can be used at a time on this system. Evaluate Quit[], and try again."];

  Which[
    $VersionNumber < 13.3,
    stop["CoolProp needs Wolfram 13.3 or later. This is " <> ToString[$VersionNumber] <> "."],

    MemberQ[$Packages, "RefpropLink`"],
    stop["RefpropLink is loaded in this kernel, and can't be used together with CoolProp. Evaluate Quit[], and don't load RefpropLink again."],

    library =!= Automatic && ! StringQ[library],
    stop["The CoolProp library must be Automatic, or a path in quotation marks. Correct the cell above, and evaluate it first."],

    (* BuildPaclet.wls has the same list *)
    missing = Select[{"CoolProp.wl", "CoolPropFFI.wl", "CoolPropPaths.wl", "CoolPropUnits.wl", "CoolPropUnitNames.wl"}, ! FileExistsQ[FileNameJoin[{folder, "Kernel", #}]] &];
    missing =!= {},
    stop["These files of the paclet are missing in " <> FileNameJoin[{folder, "Kernel"}] <> ": " <> StringRiffle[missing, ", "] <> ". Copy the whole CoolProp folder again."],

    True,
    (* The paclet's own search for the library, without loading the paclet *)
    Scan[Get[FileNameJoin[{folder, "Kernel", #}]] &, {"CoolPropFFI.wl", "CoolPropPaths.wl"}];
    path = If[StringQ[library], CoolProp`CoolPropPaths`cpResolve[library]];
    checked = If[StringQ[library], CoolProp`CoolPropPaths`cpCheckLibrary[path]];
    Which[
      MatchQ[checked, {"cprestart", _}],
      restart[path],

      StringQ[library] && ! AssociationQ[checked],
      stop[library <> " was not found, or is not a CoolProp library, version 8.1.0 or later, that this computer can use."],

      StringQ[library] && ! CoolProp`CoolPropPaths`cpSave[path],
      stop["The choice of the library could not be saved in " <> CoolProp`CoolPropPaths`$cpSettings <> ", so the paclet would not use it."],

      True,
      result = CoolProp`CoolPropPaths`cpLocate[]; found = result["Library"];
      unusable = If[result["Problems"] === {}, "", "This can't be used: " <> StringRiffle[StringRiffle[Rest[#], ", version "] & /@ result["Problems"], "; "]];
      Which[
        StringQ[library] && found =!= path,
        stop["The paclet would use " <> ToString[found] <> " and not " <> path <> "."],

        StringQ[found],
        Print["Ready to install, with CoolProp ", CoolProp`CoolPropPaths`cpCheckLibrary[found]["Text"], " in ", found];
        (* Such as a saved library that is gone, so that the use of another one is no surprise *)
        If[unusable =!= "", Print[unusable]]; True,

        MemberQ[result["Problems"], {"cprestart", _}],
        restart[Last[FirstCase[result["Problems"], {"cprestart", _}]]],

        True,
        stop["No CoolProp library, version 8.1.0 or later, was found. Put it in one of these folders, or give its path in the cell above: " <>
          StringRiffle[CoolProp`CoolPropPaths`$cpFolders, ", "] <>
          If[unusable === "", "", ". " <> unusable]]]]]]
