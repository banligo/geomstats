(* ::Package:: *)

(* Reader for the analytic data in data/*.wl.

   Y. He and T. Matsubara, "Higher-order one-point geometric statistics of
   non-Gaussian cosmological fields: Critical points, Minkowski functionals,
   stiff ridge and valley".

   The formulas use the plain symbols S[s,a], K[s,a], L[s,a], M[s,a], gamma,
   sigma0, sigma1, sigma2 and x. A basis index is {i,j,k,l,m,g,h} in both
   dimensions, with m = h = 0 in two dimensions. TraditionalForm and TeXForm
   show the notation of the paper.                                            *)

BeginPackage["GeomStatO4`"];

GeomStatObservables::usage = "GeomStatObservables[d] lists the observables in d = 2 or 3 dimensions: V0, V1, V2 (3D), V3, rho0, ..., L1 (ridge) and L2 (valley).";
GeomStatCoefficients::usage = "GeomStatCoefficients[d, r] gives <|{i,j,k,l,m,g,h} -> c|>, the coefficients of the unified formula at order r. They are common to all observables.";
GeomStatRadialFactor::usage = "GeomStatRadialFactor[obs, d, k, ell] gives the gradient radial factor U_{k,ell}.";
GeomStatShapeKernel::usage = "GeomStatShapeKernel[obs, d, {l,m,g,h}] gives the shape kernel f_lmgh as a function of x.";
GeomStatResponse::usage = "GeomStatResponse[obs, d, {i,j,k,l,m,g,h}, nu] gives the Gaussian geometric response G(nu). It is a closed form for the Minkowski functionals and an inactive integral over x for the other observables.";
GeomStatFormula::usage = "GeomStatFormula[obs, d, r] gives the order-r contribution to the mean, sigma0^r times the sum of c G[i,j,k,l,m,g,h], with the nonvanishing responses only.";
GeomStatMean::usage = "GeomStatMean[obs, d, nu, <|sigma0 -> ..., sigma1 -> ..., sigma2 -> ..., S[0,1] -> ..., ...|>] gives the numerical contributions of orders 0 to 4 to the mean at the threshold nu, including sigma0^r. A list of thresholds gives a list of results. Options: \"MaximumOrder\" and WorkingPrecision.";
GeomStatParameters::usage = "GeomStatParameters[file] reads the parameters of GeomStatMean from a table with the columns name and value, such as examples/lognormal_2d.csv.";
GeomStatShapeFactor::usage = "GeomStatShapeFactor[d, {l,m,g,h}] gives the shape factor F_lmgh in terms of J2, J3, q1 and Q2 at unit gradient (u = 1).";
GeomStatDualPolynomial::usage = "GeomStatDualPolynomial[d, {i,j,k,l,m,g,h}] gives the highest-degree part of the dual polynomial in terms of alpha, x, u, J2, J3, q1 and Q2.";
GeomStatFourierCoefficient::usage = "GeomStatFourierCoefficient[d, {i,j,k,l,m,g,h}, {k1, ..., kn}] gives the Fourier projection coefficient for n wavevectors with d components, where n is the rank of the index.";

GeomStatMean::missing = "The parameters `1` are required.";
GeomStatFourierCoefficient::rank = "The index `1` requires `2` wavevectors with `3` components.";

Begin["`Private`"];

directory = DirectoryName[$InputFileName];
order4 = {1, 1, 2, 2, 3, 3, 4};

(* The data symbols live in Global` and are read without their current values. *)
SetAttributes[protected, HoldFirst];
protected[body_] := Block[{Global`S, System`K, Global`L, Global`M, Global`gamma, Global`sigma0, Global`sigma1, Global`sigma2,
    Global`x, Global`f, Global`tau1, Global`tau2, Global`tau3, Global`omega0, Global`omega1, Global`omega2,
    Global`alpha, Global`u, Global`J2, Global`J3, Global`q1, Global`Q2, Global`G}, body];
data[name_] := (If[! KeyExistsQ[loaded, name], protected[AssociateTo[loaded, name ->
       Block[{$Context = "Global`", $ContextPath = {"Global`", "System`"}}, Get[FileNameJoin[{directory, "data", name <> ".wl"}]]]]]];
   loaded[name]);
loaded = <||>;

GeomStatObservables[2] = {"V0", "V1", "V3", "rho0", "rho1", "rho2", "L1", "L2"};
GeomStatObservables[3] = {"V0", "V1", "V2", "V3", "rho0", "rho1", "rho2", "rho3", "L1", "L2"};
valid[obs_, d_] := MemberQ[{2, 3}, d] && MemberQ[GeomStatObservables[d], obs];
degree[index_] := 2 (index[[-2]] + index[[-1]]);     (* ell = 2(g+h) *)

GeomStatCoefficients[d : (2 | 3), r : (0 | 1 | 2 | 3 | 4)] := data["coefficients_" <> ToString[d] <> "d"][r];
GeomStatRadialFactor[obs_, d_, k_, ell_] /; valid[obs, d] := Lookup[data["radial_factors"], Key[{obs, d, k, ell}], 0];
GeomStatShapeKernel[obs_, d_, sector : {_, _, _, _}] /; valid[obs, d] := Lookup[data["shape_kernels"], Key[{obs, d, sector}], 0];

contributes[obs_, d_][index_] := KeyExistsQ[data["shape_kernels"], {obs, d, index[[4 ;; 7]]}] &&
   KeyExistsQ[data["radial_factors"], {obs, d, index[[3]], degree[index]}] &&
   (! StringStartsQ[obs, "V"] || index[[2]] <= If[obs === "V0", 0, Exponent[GeomStatShapeKernel[obs, d, index[[4 ;; 7]]], Global`x]]);
GeomStatFormula[obs_, d_, r : (0 | 1 | 2 | 3 | 4)] /; valid[obs, d] := Global`sigma0^r Total[
    KeyValueMap[#2 Global`G @@ #1 &, KeySelect[GeomStatCoefficients[d, r], contributes[obs, d]]]];

hermite[n_, z_] := 2^(-n/2) HermiteH[n, z/Sqrt[2]] /; NumericQ[z] || ListQ[z];
hermite[n_, z_] := Module[{t}, Expand[2^(-n/2) HermiteH[n, t/Sqrt[2]]] /. t -> z];
normal[z_] := Exp[-z^2/2]/Sqrt[2 Pi];
joint[i_, j_, nu_, z_] := With[{s = Sqrt[1 - Global`gamma^2]}, Sum[
    Binomial[i, a] (-Global`gamma)^a/s^(j + a) hermite[i - a, nu] hermite[j + a, (z - Global`gamma nu)/s], {a, 0, i}]];
GeomStatResponse["V0", d : (2 | 3), index : {i_, _, _, _, _, _, _}, nu_] := Which[
   Rest[index] =!= {0, 0, 0, 0, 0, 0}, 0, i == 0, Erfc[nu/Sqrt[2]]/2, True, normal[nu] hermite[i - 1, nu]];
GeomStatResponse[obs_, d_, index : {i_, j_, k_, _, _, _, _}, nu_] /; valid[obs, d] := Module[
   {radial = GeomStatRadialFactor[obs, d, k, degree[index]], kernel = GeomStatShapeKernel[obs, d, index[[4 ;; 7]]], rest, sum = 0, c},
   Which[
    radial === 0 || kernel === 0, 0,
    StringStartsQ[obs, "V"],
     (* Integral[N H_ij He_n(x)] = phi(nu) n!/(n-j)! gamma^(n-j) He_{i+n-j}(nu) *)
     rest = kernel;
     Do[c = Coefficient[rest, Global`x, n]; rest = Expand[rest - c hermite[n, Global`x]];
      If[n >= j, sum += c n!/(n - j)! Global`gamma^(n - j) hermite[i + n - j, nu]], {n, Exponent[kernel, Global`x], 0, -1}];
     radial normal[nu] sum,
    True, With[{s = Sqrt[1 - Global`gamma^2], h = joint[i, j, nu, Global`x], fx = kernel, z = Global`x},
     radial normal[nu] Inactive[Integrate][Exp[-(z - Global`gamma nu)^2/(2 s^2)]/(Sqrt[2 Pi] s) h fx, {z, -Infinity, Infinity}]]]];

(* Numerical mean. The integral over x = gamma nu + s y uses Gauss-Legendre
   nodes on both sides of x = 0, where the kernels change their form.         *)
Options[GeomStatMean] = {"MaximumOrder" -> 4, WorkingPrecision -> MachinePrecision};
GeomStatMean[obs_, d_, nu_?NumericQ, parameters_Association, options : OptionsPattern[]] := Replace[
   GeomStatMean[obs, d, {nu}, parameters, options], {result_} :> result];
GeomStatMean[obs_, d_, thresholds : {__?NumericQ}, parameters_Association, OptionsPattern[]] /; valid[obs, d] := protected[Module[
    {max = OptionValue["MaximumOrder"], digits = OptionValue[WorkingPrecision], values, needed, missing, tables, mean},
    tables = Table[KeySelect[GeomStatCoefficients[d, r], contributes[obs, d]], {r, 0, max}];
    needed = Join[{Global`sigma0, Global`sigma1, Global`sigma2},
      DeleteDuplicates[Cases[tables, (Global`S | System`K | Global`L | Global`M)[_, _], Infinity]]];
    missing = Complement[needed, Keys[parameters]];
    If[missing =!= {}, Message[GeomStatMean::missing, missing]; Return[$Failed, Module]];
    values = SetPrecision[Append[parameters, Global`gamma -> Global`sigma1^2/(Global`sigma0 Global`sigma2) /. parameters], digits];
    tables = Table[Association[KeyValueMap[#1 -> (#2 GeomStatRadialFactor[obs, d, #1[[3]], degree[#1]] /. values) &, tables[[r + 1]]]], {r, 0, max}];
    mean = If[StringStartsQ[obs, "V"],
      Function[nu, Map[Total[KeyValueMap[#2 (GeomStatResponse[obs, d, #1, nu]/GeomStatRadialFactor[obs, d, #1[[3]], degree[#1]] /. values) &, #]] &, tables]],
      Function[nu, integrated[obs, d, nu, values[Global`gamma], tables, digits]]];
    Table[mean[nu] values[Global`sigma0]^Range[0, max], {nu, SetPrecision[thresholds, digits]}]]];

GeomStatParameters[file_String] := Association[Function[row, With[{name = StringSplit[row[[1]], "_"], value = StringSplit[ToLowerCase[row[[2]]], "e"]},
      If[Length[name] == 1, Symbol["Global`" <> row[[1]]], Symbol[If[First[name] === "K", "System`", "Global`"] <> First[name]] @@ ToExpression[Rest[name]]] ->
       SetPrecision[ToExpression[First[value] <> "`60"], 60] 10^If[Length[value] > 1, ToExpression[Last[value]], 0]]] /@
    Rest[StringTrim[StringSplit[#, ","]] & /@ StringSplit[StringTrim[Import[file, "Text"]], "\n"]]];

integrated[obs_, d_, nu_, g_, tables_, digits_] := Module[
   {s = Sqrt[1 - g^2], edge = 12, middle, rule, y, w, he, heNu, sectors, moments},
   If[digits =!= MachinePrecision, edge = 8 + Ceiling[Sqrt[5 digits]]];
   middle = Clip[-g nu/s, {-edge, edge}];
   rule = gaussRule[digits];
   {y, w} = N[Transpose[Flatten[Map[Function[ab, Transpose[{ab[[1]] + (ab[[2]] - ab[[1]]) rule[[1]], (ab[[2]] - ab[[1]]) rule[[2]]}]],
        Select[{{-edge, middle}, {middle, edge}}, #[[2]] > #[[1]] &]], 1]], digits];
   he = Table[N[hermite[n, y], digits], {n, 0, 3 Length[tables] - 3}];
   heNu = Table[N[hermite[n, nu], digits], {n, 0, 3 Length[tables] - 3}];
   sectors = Union[Flatten[Keys[#][[All, 4 ;; 7]] & /@ tables, 1]];
   moments = AssociationThread[sectors,
     (w normal[y] #) . Transpose[he] & /@ kernelValues[data["shape_kernels"][{obs, d, #}] & /@ sectors, g nu + s y, digits]];
   normal[nu] Map[Function[table, Total[KeyValueMap[Function[{index, c}, With[{i = index[[1]], j = index[[2]]},
          c Sum[Binomial[i, a] (-g)^a/s^(j + a) heNu[[i - a + 1]] moments[index[[4 ;; 7]]][[j + a + 1]], {a, 0, i}]]], table]]], tables]];
gaussRule[digits_] := gaussRule[digits] = NIntegrate`GaussRuleData @@ If[digits === MachinePrecision, {96, 20}, {4 Ceiling[digits] + 64, digits}];
(* Kernels at the increasing points xs. Each kernel is evaluated on its own side of
   x = 0, and each exponential and error function only once.                   *)
kernelValues[kernels_, xs_, digits_] := With[
   {branches = Transpose[If[Head[#] === Piecewise, {#[[2]], #[[1, 1, 1]]}, {#, #}] & /@ kernels]},
   Join[branchValues[branches[[1]], Select[xs, # < 0 &], digits], branchValues[branches[[2]], Select[xs, # >= 0 &], digits], 2]];
branchValues[branch_, z_, digits_] := Module[{functions = DeleteDuplicates[Cases[branch, _Erfc | Power[E, _], {0, Infinity}]], names},
   names = Table[Unique["f"], {Length[functions]}];
   N[# + 0 z, digits] & /@ (branch /. Thread[functions -> names] /.
      Prepend[Thread[names -> N[functions /. Global`x -> z, digits]], Global`x -> z])];

(* Polynomial basis *)
components[d_] := (d - 1) (d + 2)/2;
vee[{m_, g_, h_}] := 3 m + g + 2 h;
GeomStatShapeFactor[d : (2 | 3), {l_, m_, g_, h_}] := Expand[(-1)^l*
    LaguerreL[l, components[d]/2 + vee[{m, g, h}] - 1, components[d] Global`J2/2]*
    (data["angular_polynomials"][{d, {m, g, h}}][[1]] /. Global`u -> 1)];
GeomStatDualPolynomial[d : (2 | 3), {i_, j_, k_, l_, m_, g_, h_}] := Module[{angular = data["angular_polynomials"][{d, {m, g, h}}]},
   Global`alpha^i Global`x^j/(i! j!) (d Global`u/2)^k/Pochhammer[d/2 + 2 (g + h), k]*
    (components[d] Global`J2/2)^l/Pochhammer[components[d]/2 + vee[{m, g, h}], l] angular[[1]]/angular[[2]]];
GeomStatFourierCoefficient[d : (2 | 3), index : {_, _, _, _, _, _, _}, waves_List] := Module[
   {n = index . order4, t, eta, zeta, T, shift},
   If[If[n == 0, waves =!= {}, Dimensions[waves] =!= {n, d}],
    Message[GeomStatFourierCoefficient::rank, index, n, d]; Return[$Failed, Module]];
   If[n == 0, Return[1, Module]];
   t = Array[Unique["t"] &, n];
   eta = I t . waves/Global`sigma1;
   zeta = -Transpose[waves] . (t waves)/Global`sigma2;
   T = zeta - Tr[zeta] IdentityMatrix[d]/d;
   shift = {Global`alpha -> Total[t]/Global`sigma0, Global`x -> -Tr[zeta], Global`u -> eta . eta, Global`J2 -> d/(d - 1) Tr[T . T],
     Global`J3 -> 9/2 Tr[T . T . T], Global`q1 -> eta . T . eta, Global`Q2 -> eta . T . T . eta - eta . eta Tr[T . T]/3};
   shift = Map[First[#] -> truncate[Last[#], t] &, shift];
   Together[truncate[GeomStatDualPolynomial[d, index] /. shift, t, True]]];
(* Keep the terms that are at most linear in every t; optionally only t1...tn. *)
truncate[e_, t_, full_ : False] := Total[Function[rule,
      If[If[full, AllTrue[First[rule], # == 1 &], Max[First[rule]] <= 1], Last[rule] If[full, 1, Times @@ (t^First[rule])], 0]] /@
     CoefficientRules[Expand[e], t]];

(* Notation of the paper in TraditionalForm and TeXForm *)
cumulantBox[name_, 0, _] := SuperscriptBox[name, RowBox[{"(", "0", ")"}]];
cumulantBox[name_, s_, a_] := SubsuperscriptBox[name, ToString[a], RowBox[{"(", ToString[s], ")"}]];
protected[Do[With[{head = h, name = SymbolName[h]},
    MakeBoxes[head[s_Integer, a_Integer], TraditionalForm] := cumulantBox[name, s, a];
    MakeBoxes[head[s_Integer, a_Integer]^n_Integer?Positive, TraditionalForm] :=
     SuperscriptBox[RowBox[{"(", cumulantBox[name, s, a], ")"}], ToString[n]]],
   {h, {Global`S, System`K, Global`L, Global`M}}]];
MakeBoxes[Global`G[index__Integer], TraditionalForm] := SubscriptBox["G",
   RowBox[Riffle[ToString /@ {index}, If[Max[index] > 9, ",", "\[InvisibleComma]"]]]];
MakeBoxes[Global`gamma, TraditionalForm] := "\[Gamma]";
protected[MapIndexed[With[{symbol = #1, n = ToString[First[#2] - 1]},
     MakeBoxes[symbol, TraditionalForm] := SubscriptBox["\[Sigma]", n];
     MakeBoxes[symbol^p_Integer?Positive, TraditionalForm] := SubsuperscriptBox["\[Sigma]", n, ToString[p]]] &,
   {Global`sigma0, Global`sigma1, Global`sigma2}]];

End[];
EndPackage[];
