(* ::Package:: *)

(* Checks of the Wolfram Language data and reader.

   1. The coefficients, V0 series, angular polynomials, radial factors, and shape
      kernels printed in the paper.
   2. Exact agreement of the .wl and .csv files.
   3. The Morse relation between the critical points and V3 at every order.
   4. The reference values in reference_values.csv.

   Usage:  wolframscript -file test_data.wls                                   *)

root = ParentDirectory[DirectoryName[$InputFileName]];
Get[FileNameJoin[{root, "GeomStatO4.wl"}]];
failed = 0;
check[label_, result_] := (If[! TrueQ[result], failed++]; Print[If[TrueQ[result], "passed  ", "FAILED  "], label]);
load[name_] := Get[FileNameJoin[{root, "data", name <> ".wl"}]];
table[name_] := With[{rows = Import[FileNameJoin[{root, "data", name <> ".csv"}], {"CSV", "RawData"}]},
   AssociationThread[First[rows], #] & /@ Rest[rows]];
number[s_String] := ToExpression[s];
number[s_] := s;
symbol[name_] := With[{parts = StringSplit[name, "_"]}, Symbol[parts[[1]]][ToExpression[parts[[2]]], ToExpression[parts[[3]]]]];

(* 1. Equations of the paper *)
G /: G[n_Integer] := G @@ IntegerDigits[n, 10, 7];
order1 = S[0, 1] G[3000000] - 3 gamma S[1, 1] G[2100000] + 3 gamma^2 S[2, 1] G[1200000] - 3 S[1, 1] G[1010000] +
   3 gamma^2/2 (4 S[2, 1] + 9 S[2, 3]) G[1001000] - gamma^3 S[3, 1] G[300000] - 6 gamma S[2, 3] G[110000] +
   3 gamma^3 (S[3, 1] - 3 S[3, 2]) G[101000] - 25 gamma^3/14 (5 S[3, 1] - 9 S[3, 2]) G[100] - 135 gamma/4 S[2, 3] G[10];
order2 = K[0, 1] G[4000000] - 4 gamma K[1, 1] G[3100000] + 6 gamma^2 K[2, 1] G[2200000] - 4 K[1, 1] G[2010000] +
   6 gamma^2 (2 K[2, 1] + 9 K[2, 3] + 3 K[2, 5]) G[2001000] - 4 gamma^3 K[3, 1] G[1300000] - 24 gamma K[2, 3] G[1110000] +
   12 gamma^3 (K[3, 1] - 3 K[3, 2]) G[1101000] - 50 gamma^3/7 (5 K[3, 1] - 9 K[3, 2] + 18 K[3, 4] - 18 K[3, 7]) G[1000100] -
   27 gamma (5 K[2, 3] + 3 K[2, 5]) G[1000010] + gamma^4 K[4, 1] G[400000] + 12 gamma^2 K[3, 4] G[210000] -
   6 gamma^4 (K[4, 1] - 3 K[4, 2]) G[201000] - 100 gamma^4/7 (2 K[4, 1] - 9 K[4, 2] + 9 K[4, 3]) G[100100] +
   54 gamma^2 (K[3, 4] - 3 K[3, 5]) G[100010] + 72/5 K[2, 5] G[20000] - 12 gamma^2 (K[3, 4] - 3 K[3, 7]) G[11000] +
   30 gamma^4/7 (K[4, 1] - 6 K[4, 2] + 9 K[4, 4]) G[2000] + 405 gamma^2/7 (13 K[3, 4] + 6 K[3, 5] - 15 K[3, 7]) G[1];
series[c_] := Total[KeyValueMap[#2 G @@ #1 &, c]];
rank[index_] := index . {1, 1, 2, 2, 3, 3, 4};
check["unified formula in three dimensions, order 1 (10 terms)",
  Expand[series[GeomStatCoefficients[3, 1]] - order1/3!] === 0];
check["unified formula in three dimensions, order 2, n = 4 (19 terms)",
  Expand[series[KeySelect[GeomStatCoefficients[3, 2], rank[#] == 4 &]] - order2/4!] === 0];
{s, k, l, m} = {S[0, 1], K[0, 1], L[0, 1], M[0, 1]};
g[i_] := G[i, 0, 0, 0, 0, 0, 0];
volume = {g[0], s g[3]/3!, k g[4]/4! + s^2 g[6]/(2 3!^2), l g[5]/5! + s k g[7]/(3! 4!) + s^3 g[9]/(3! 3!^3),
   m g[6]/6! + (s l/(3! 5!) + k^2/(2 4!^2)) g[8] + s^2 k g[10]/(2 3!^2 4!) + s^4 g[12]/(4! 3!^4)};
check["V0 through fourth order, two and three dimensions",
  And @@ Flatten[Table[Expand[GeomStatFormula["V0", d, r] - sigma0^r volume[[r + 1]]] === 0, {d, 2, 3}, {r, 0, 4}]]];
polynomials = load["angular_polynomials"];
check["angular polynomials: Chebyshev form in two dimensions, Legendre form and A_020 in three",
  And @@ Table[Expand[polynomials[{2, {0, n, 0}}][[1]] - PowerExpand[Expand[u^n J2^(n/2) ChebyshevT[n, 2 q1/(u Sqrt[J2])]]]] === 0, {n, 0, 4}] &&
   And @@ Table[Expand[polynomials[{3, {n, 0, 0}}][[1]] - PowerExpand[Expand[J2^(3 n/2) LegendreP[n, J3/J2^(3/2)]]]] === 0, {n, 0, 4}] &&
   Expand[polynomials[{3, {0, 2, 0}}][[1]] - (q1^2 - 4/7 u Q2 - 4/45 u^2 J2)] === 0];
(* c and b of the Minkowski functionals *)
operator = <|{"V0", 2} -> {1, 0}, {"V1", 2} -> {sigma1/(4 sigma0), 1/2}, {"V3", 2} -> {sigma2/(2 Pi sigma0), 0},
   {"V0", 3} -> {1, 0}, {"V1", 3} -> {sigma1/(6 sigma0), 1/2}, {"V2", 3} -> {sigma2/(6 Pi sigma0), 0},
   {"V3", 3} -> {sigma2^2/(4 Pi sigma0 sigma1), -1/2}|>;
closed[o_, d_, n_, ell_] := (-1)^n/n! Switch[StringTake[o, 1],
    "r", (sigma2/sigma1)^d (d/(2 Pi))^(d/2) Pochhammer[d/2, n],
    "V", With[{c = operator[{o, d}][[1]], b = operator[{o, d}][[2]]},
     c (2/d)^(b + ell/2) Gamma[d/2 + b + ell/2]/Gamma[d/2] Pochhammer[ell/2 - b, n]],
    "L", (sigma2/sigma1)^(d - 1) (d/(2 Pi))^((d - 1)/2) (2/d)^(ell/2) Gamma[(ell + 1)/2]/Sqrt[Pi] Pochhammer[(d + ell - 1)/2, n]];
check["closed forms of the radial factors", And @@ KeyValueMap[Simplify[#2 - closed @@ #1] === 0 &, load["radial_factors"]]];
printed = <|{"V0", 2, {0, 0, 0, 0}} -> 1, {"V1", 2, {0, 0, 0, 0}} -> 1, {"V0", 3, {0, 0, 0, 0}} -> 1, {"V1", 3, {0, 0, 0, 0}} -> 1,
   {"V2", 3, {0, 0, 0, 0}} -> 2 x/3, {"V2", 3, {0, 0, 1, 0}} -> 4/45, {"V3", 2, {0, 0, 0, 0}} -> x/2, {"V3", 2, {0, 0, 1, 0}} -> 1/4,
   {"V3", 3, {0, 0, 0, 0}} -> (x^2 - 1)/9, {"V3", 3, {1, 0, 0, 0}} -> -1/9, {"V3", 3, {0, 0, 1, 0}} -> 4 x/135, {"V3", 3, {0, 0, 0, 1}} -> 28/2025|>;
check["shape kernels of the Minkowski functionals",
  Sort[Keys[printed]] === Sort[Select[Keys[load["shape_kernels"]], StringStartsQ[First[#], "V"] &]] &&
   And @@ KeyValueMap[Expand[#2 - GeomStatShapeKernel @@ #1] === 0 &, printed]];
ridge2 = Piecewise[{{x/2 + Sqrt[Pi]/4, x >= 0}}, Sqrt[Pi]/4 Erfc[-x]];
ridge3 = (10 x^2 - 1)/180 Erfc[-Sqrt[5/2] x] + 3/20 Erfc[Sqrt[5/2] Abs[x]] - Exp[-5 x^2/8]/(5 Sqrt[3]) Erfc[Sqrt[15/8] Abs[x]] +
   x/Sqrt[10 Pi] (HeavisideTheta[x] + Exp[-5 x^2/2]/9);
check["Gaussian ridge kernels in two and three dimensions",
  Max[Table[Abs[N[{ridge2, ridge3} /. x -> z, 40] - N[(GeomStatShapeKernel["L1", #, {0, 0, 0, 0}] & /@ {2, 3}) /. x -> z, 40]],
     {z, {-23/10, -7/10, 1/3, 9/5}}]] < 10^-35];

(* 2. The two formats *)
indices = {"i", "j", "k", "l", "m", "g", "h"};
monomial["1"] = 1;
monomial[text_] := Times @@ (With[{parts = StringSplit[#, "^"]}, symbol[First[parts]]^If[Length[parts] > 1, ToExpression[Last[parts]], 1]] & /@ StringSplit[text, "*"]);
Do[With[{csv = GroupBy[table["coefficients_" <> ToString[d] <> "d"], {number[#["order"]] &, (number /@ Lookup[#, indices]) &},
      Total[number[#["coefficient"]] gamma^number[#["gamma_power"]] monomial[ToString[#["cumulants"]]] & /@ #] &]},
   check["coefficients_" <> ToString[d] <> "d: .wl and .csv agree (" <> ToString[Total[Length /@ Values[csv]]] <> " indices)",
    And @@ Table[Sort[Keys[csv[r]]] === Sort[Keys[GeomStatCoefficients[d, r]]] &&
       And @@ KeyValueMap[Expand[#2 - csv[r][#1]] === 0 &, GeomStatCoefficients[d, r]], {r, 0, 4}]]], {d, 2, 3}];
functions[a_] := <|"1" -> 1, "sqrt(pi)" -> Sqrt[Pi], "exp(-x^2)" -> Exp[-x^2], "sqrt(pi)*erfc(|x|)" -> Sqrt[Pi] Erfc[a],
   "1/sqrt(10*pi)" -> 1/Sqrt[10 Pi], "exp(-5*x^2/2)/sqrt(10*pi)" -> Exp[-5 x^2/2]/Sqrt[10 Pi],
   "exp(-5*x^2/8)/sqrt(10*pi)" -> Exp[-5 x^2/8]/Sqrt[10 Pi], "erfc(sqrt(5/2)*|x|)" -> Erfc[Sqrt[5/2] a],
   "erfc(sqrt(5/8)*|x|)" -> Erfc[Sqrt[5/8] a], "exp(-5*x^2/8)*erfc(sqrt(15/8)*|x|)/sqrt(3)" -> Exp[-5 x^2/8] Erfc[Sqrt[15/8] a]/Sqrt[3]|>;
csv = GroupBy[table["shape_kernels"], {({#["observable"], number[#["d"]], number /@ Lookup[#, indices[[4 ;;]]]} &), (#["x_sign"] &)},
   Total[number[#["coefficient"]] x^number[#["x_power"]] functions[If[#["x_sign"] === "+", x, -x]][ToString[#["function"]]] & /@ #] &];
branches[e_Piecewise] := {e[[1, 1, 1]], e[[2]]};
branches[e_] := {e, e};
check["shape_kernels: .wl and .csv agree (" <> ToString[Length[csv]] <> " kernels)", Sort[Keys[csv]] === Sort[Keys[load["shape_kernels"]]] &&
   And @@ KeyValueMap[Expand[#2] === {0, 0} &, Association[KeyValueMap[#1 -> branches[#2] - Lookup[csv[#1], {"+", "-"}, 0] &, load["shape_kernels"]]]]];
csv = Association[({#["observable"], number[#["d"]], number[#["k"]], number[#["ell"]]} -> number[#["coefficient"]] Sqrt[number[#["sqrt"]]]*
       Pi^Rationalize[number[#["pi_power"]]] sigma0^number[#["sigma0_power"]] sigma1^number[#["sigma1_power"]] sigma2^number[#["sigma2_power"]]) & /@ table["radial_factors"]];
check["radial_factors: .wl and .csv agree (" <> ToString[Length[csv]] <> " factors)",
  Sort[Keys[csv]] === Sort[Keys[load["radial_factors"]]] && And @@ KeyValueMap[Simplify[#2 - csv[#1]] === 0 &, load["radial_factors"]]];
csv = GroupBy[table["angular_polynomials"], ({number[#["d"]], number /@ Lookup[#, {"m", "g", "h"}]} &),
   {Total[number[#["coefficient"]] u^number[#["u"]] J2^number[#["J2"]] J3^number[#["J3"]] q1^number[#["q1"]] Q2^number[#["Q2"]] & /@ #], number[First[#]["norm"]]} &];
check["angular_polynomials: .wl and .csv agree (" <> ToString[Length[csv]] <> " polynomials)",
  Sort[Keys[csv]] === Sort[Keys[load["angular_polynomials"]]] && And @@ KeyValueMap[Expand[#2 - csv[#1]] === {0, 0} &, load["angular_polynomials"]]];
cumulants = load["cumulants"];
csv = table["cumulants"];
check["cumulants: .wl and .csv agree (" <> ToString[Length[csv]] <> " monomials)",
  cumulants["Monomials"] === Association[(symbol[#["name"]] -> f^number[#["f"]] tau1^number[#["tau1"]] tau2^number[#["tau2"]] tau3^number[#["tau3"]]*
          omega0^number[#["omega0"]] omega1^number[#["omega1"]] omega2^number[#["omega2"]]) & /@ csv] &&
   And @@ Table[cumulants["Independent"][d] === (symbol[#["name"]] & /@ Select[csv, number[#["independent_" <> ToString[d] <> "d"]] == 1 &]), {d, 2, 3}] &&
   And @@ Table[Expand[cumulants["Reductions"][d] - GroupBy[Select[table["cumulant_reductions"], number[#["d"]] == d &], (symbol[#["dependent"]] &),
         Total[number[#["coefficient"]] symbol[#["independent"]] & /@ #] &]] === AssociationMap[0 &, Keys[cumulants["Reductions"][d]]], {d, 2, 3}]];

(* 3 and 4. Numerical means of the lognormal example fields *)
digits = 40;
field[d_] := field[d] = GeomStatParameters[FileNameJoin[{root, "examples", "lognormal_" <> ToString[d] <> "d.csv"}]];
Do[With[{all = Append[field[d], gamma -> sigma1^2/(sigma0 sigma2) /. field[d]], points = {-3/2, 2/5, 2}},
   check["Morse relation in " <> ToString[d] <> " dimensions at every order",
    Max[Table[With[{density = Table[(-1)^n GeomStatMean["rho" <> ToString[n], d, nu0, field[d], WorkingPrecision -> digits], {n, 0, d}]},
        Abs[(Total[density] + Table[D[GeomStatFormula["V3", d, r] /. G[index__] :> GeomStatResponse["V3", d, {index}, nu], nu] /. nu -> nu0 /. all, {r, 0, 4}])]/
         Max[Abs[density]]], {nu0, points}]] < 10^-25]], {d, 2, 3}];
reference = Import[FileNameJoin[{root, "tests", "reference_values.csv"}], {"CSV", "RawData"}];
errors = Table[With[{values = GeomStatMean[row[[1]], number[row[[2]]], number[row[[3]]], N[field[number[row[[2]]]]]], stored = ToExpression[StringReplace[ToString[#], "e" -> "*^"]] & /@ row[[4 ;;]]},
    Max[Abs[values - stored]]/Max[Abs[stored]]], {row, Rest[reference]}];
check["reference values (" <> ToString[Length[errors]] <> "), largest relative difference 10^" <> ToString[Round[Log10[Max[errors]], 0.1]], Max[errors] < 10^-10];

Print[If[failed == 0, "PASSED", "FAILED"]];
Exit[If[failed == 0, 0, 1]];
