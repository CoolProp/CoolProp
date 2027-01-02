(* ::Package:: *)

(* Short names for units, so that a value can be written as 300 K or 101.325 kPa.  The names belong to the CoolProp paclet.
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
  "\[Degree]K" -> "Kelvins", "R" -> "DegreesRankine", "\[Degree]R" -> "DegreesRankine",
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

(* ToExpression gives the symbol without evaluating it, in case the file is read twice *)
KeyValueMap[Function[{name, unit}, With[{q = If[ListQ[unit], Quantity @@ unit, Quantity[1., unit]], usage = name <> " is a unit: " <> ToString[If[ListQ[unit], unit[[1]] unit[[2]], unit], InputForm] <> "."},
  ToExpression["CoolProp`CoolPropUnitNames`" <> name, InputForm, Function[symbol, symbol = q; symbol::usage = usage, HoldFirst]]]], $names];

(* K is Wolfram's own symbol.  DSolve and others use K[1] in their results, so K can't have a value, and a second K
   in this context would be shown in red in a notebook.  So it has rules for when it is used as a unit.
   Wolfram shortens 1 K to K before any rule is tried, so CoolProp.wl takes K alone as 1 kelvin.
   Units need only negative powers, as in W/(m^2 K^4).  A positive one, as in K^2, is more likely a variable. *)
With[{kelvin = Quantity[1., "Kelvins"]},
  K /: Times[K, x_?NumericQ] := x kelvin;
  K /: Times[K, x_Quantity] := x kelvin;
  K /: Power[K, n_?Negative] := kelvin^n;
  K /: UnitConvert[K, to___] := UnitConvert[kelvin, to];
  K /: UnitConvert[from_, K] := UnitConvert[from, "Kelvins"]];

(* There is no \[Degree]C or \[Degree]F.  A number times "DegreesCelsius" is a wrong temperature: 25 times 1 degree is taken as
   25 times 274.15 K.  Write Quantity[25, "DegreesCelsius"]. *)

End[];
EndPackage[];
