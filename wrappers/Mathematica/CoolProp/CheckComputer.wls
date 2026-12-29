(* ::Package:: *)

(* Checks that the CoolProp paclet can be built, installed, and used on this
   computer.  Installation.nb runs it before anything is installed or removed:

     library = Automatic   (or the path of the CoolProp library)
     ready = Get[FileNameJoin[{NotebookDirectory[], "CheckComputer.wls"}]]

   The result is True, or False after a message that tells what to do.  A path in
   library that works is saved, so that the installed paclet uses it too.
*)

Installation::stop = "`1`";

Module[{stop, folder = DirectoryName[$InputFileName], library = Global`library, path, found},
  (* Without Identity, a long text is shortened in the message *)
  stop[reason_] := Block[{$MessagePrePrint = Identity}, Message[Installation::stop, reason]; False];

  Which[
    $VersionNumber < 13.3,
    stop["CoolProp needs Wolfram 13.3 or later. This is " <> ToString[$VersionNumber] <> "."],

    MemberQ[$Packages, "RefpropLink`"],
    stop["RefpropLink is loaded in this kernel, and can't be used together with CoolProp. Evaluate Quit[], and don't load RefpropLink again."],

    True,
    (* The paclet's own search for the library, without loading the paclet *)
    Scan[Get[FileNameJoin[{folder, "Kernel", #}]] &, {"CoolPropFFI.wl", "CoolPropPaths.wl"}];
    path = If[StringQ[library], CoolProp`CoolPropPaths`cpResolve[library]];
    If[StringQ[library] && ! AssociationQ[CoolProp`CoolPropPaths`cpCheckLibrary[path]],
      stop[library <> " was not found, or is not a CoolProp library, version 8.1.0 or later, that this computer can use."],

      If[StringQ[library], CoolProp`CoolPropPaths`cpSave[path]];
      found = CoolProp`CoolPropPaths`cpLocate[]["Library"];
      If[StringQ[found],
        Print["Ready to install, with CoolProp ", CoolProp`CoolPropPaths`cpCheckLibrary[found]["Text"], " in ", found]; True,
        stop["No CoolProp library, version 8.1.0 or later, was found. Put it in one of these folders, or give its path in the cell above: " <>
          StringRiffle[CoolProp`CoolPropPaths`$cpFolders, ", "]]]]]]
