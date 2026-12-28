(* ::Package:: *)

(* Short names for units, so that a value can be written as 300 K or 101.325 kPa.  The names are RefpropLink's.
   They have their own context, are always loaded with the paclet, and are not protected, so a name such as m can
   be used for something else.  None of the paclet's own code uses them. *)

BeginPackage["CoolProp`CoolPropUnitNames`"];
Begin["`Private`"];

$names = <|
  (* Length *)
  "km" -> "Kilometers", "m" -> "Meters", "cm" -> "Centimeters", "mm" -> "Millimeters", "\[Mu]m" -> "Micrometers", "micron" -> "Micrometers", "nm" -> "Nanometers",
  "in" -> "Inches", "ft" -> "Feet", "mi" -> "Miles", "mil" -> {0.001, "Inches"},
  (* Volume *)
  "L" -> "Liters", "cc" -> "Centimeters"^3, "gal" -> "Gallons",
  (* Time *)
  "s" -> "Seconds", "min" -> "Minutes", "hr" -> "Hours", "ms" -> "Milliseconds", "\[Mu]s" -> "Microseconds", "ns" -> "Nanoseconds",
  (* Velocity *)
  "mph" -> "Miles"/"Hours", "kph" -> "Kilometers"/"Hours",
  (* Mass *)
  "gm" -> "Grams", "kg" -> "Kilograms", "lb" -> "Pounds",
  (* Force *)
  "Newton" -> "Newtons", "mN" -> "Millinewtons", "lbf" -> "PoundsForce",
  (* Pressure *)
  "psi" -> "PoundsForce"/"Inches"^2, "ksi" -> {1000., "PoundsForce"/"Inches"^2}, "psf" -> "PoundsForce"/"Feet"^2, "atm" -> "Atmospheres",
  "Pa" -> "Pascals", "\[Mu]Pa" -> "Micropascals", "kPa" -> "Kilopascals", "MPa" -> "Megapascals", "bar" -> "Bars", "torr" -> "Torr",
  "mmHg" -> "MillimetersOfMercury", "inHg" -> "InchesOfMercury", "inH2O" -> "InchesOfWaterColumn",
  (* Temperature *)
  "K" -> "Kelvins", "\[Degree]K" -> "Kelvins", "R" -> "DegreesRankine", "\[Degree]R" -> "DegreesRankine",
  (* Amount *)
  "mol" -> "Moles", "kmol" -> "Kilomoles",
  (* Energy *)
  "J" -> "Joules", "kJ" -> "Kilojoules", "MJ" -> "Megajoules", "ergs" -> "Ergs",
  "BTU" -> "BritishThermalUnitsIT", "kBTU" -> {1000., "BritishThermalUnitsIT"}, "MBTU" -> {1.*^6, "BritishThermalUnitsIT"},
  (* Power *)
  "W" -> "Watts", "mW" -> "Milliwatts", "kW" -> "Kilowatts", "MW" -> "Megawatts",
  (* Viscosity *)
  "poise" -> "Poise", "cP" -> "Centipoise", "\[Mu]P" -> "Micropoise",
  (* Dipole moment *)
  "debye" -> "Debyes"
|>;

(* define[name, f] applies f to the symbol without evaluating it.  Wolfram has a K of its own, which it uses in the
   results of DSolve, so that one must not get a value.  The K here comes before it, and Wolfram's message about
   two symbols with the same name is turned off while they are made. *)
define[name_, f_] := Quiet[ToExpression["CoolProp`CoolPropUnitNames`" <> name, InputForm, f], General::shdw];
KeyValueMap[Function[{name, unit}, With[{q = If[ListQ[unit], Quantity @@ unit, Quantity[1., unit]], usage = name <> " is a unit: " <> ToString[If[ListQ[unit], unit[[1]] unit[[2]], unit], InputForm] <> "."},
  define[name, Function[symbol, symbol = q; symbol::usage = usage, HoldFirst]]]], $names];

(* A number times a unit such as "DegreesCelsius" is a wrong temperature: 25 times 1 degree is taken as 25 times
   274.15 K.  So these have no value, and only explain what to do. *)
Scan[define[First[#], Function[symbol, symbol::usage = Last[#], HoldFirst]] &, {
  {"\[Degree]C", "\[Degree]C can't be used as a unit. Write a temperature as Quantity[25, \"DegreesCelsius\"]."},
  {"\[Degree]F", "\[Degree]F can't be used as a unit. Write a temperature as Quantity[77, \"DegreesFahrenheit\"]."}}];

End[];
EndPackage[];
