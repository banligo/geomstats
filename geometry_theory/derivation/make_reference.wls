(* ::Package:: *)

(* Write ../tests/reference_values.csv: the means of the lognormal example fields,
   order by order, calculated with 40 digits by the Wolfram Language reader.

   Usage:   wolframscript -file make_reference.wls                             *)

root = ParentDirectory[DirectoryName[$InputFileName]];
Get[FileNameJoin[{root, "GeomStatO4.wl"}]];
parameters[d_] := GeomStatParameters[FileNameJoin[{root, "examples", "lognormal_" <> ToString[d] <> "d.csv"}]];
thresholds = Range[-2, 3];
scientific[0 | 0.] = "0";
scientific[v_] := With[{e = Floor[Log10[Abs[v]]]},
   ToString[NumberForm[N[v/10^e, 13], {13, 12}, ExponentFunction -> (Null &)]] <> "e" <> ToString[e]];
rows = Flatten[Table[With[{means = GeomStatMean[o, d, thresholds, parameters[d], WorkingPrecision -> 40]},
     MapThread[Join[{o, ToString[d], ToString[#1]}, scientific[If[# == 0, 0, #]] & /@ #2] &, {thresholds, means}]],
    {d, 2, 3}, {o, GeomStatObservables[d]}], 2];
header = Join[{"observable", "d", "nu"}, Table["order" <> ToString[r], {r, 0, 4}]];
Export[FileNameJoin[{root, "tests", "reference_values.csv"}], StringRiffle[StringRiffle[#, ","] & /@ Prepend[rows, header], "\n"] <> "\n", "Text"];
Print["reference_values.csv: ", Length[rows], " rows"];
