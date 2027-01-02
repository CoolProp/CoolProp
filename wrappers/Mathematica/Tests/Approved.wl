(* ::Package:: *)

(* Agreed differences between the reference results and the version being tested.
   See Compare.wl for the format.  Each Check must accept only the corrected result, so
   test the new value itself, not only that something changed. *)

$approved = {
  (* <|"Case" -> "density-units", "Reason" -> "the unit was wrong",
       "Check" -> Function[{old, new}, new["Value"] === Quantity[QuantityMagnitude[old["Value"]], "Kilograms"/"Meters"^3]]|> *)
};
