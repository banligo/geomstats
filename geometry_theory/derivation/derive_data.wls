(* ::Package:: *)

(* Calculation of the analytic data in ../data.

   Y. He and T. Matsubara, "Higher-order one-point geometric statistics of
   non-Gaussian cosmological fields: Critical points, Minkowski functionals,
   stiff ridge and valley".

   Usage:   wolframscript -file derive_data.wls [output folder]
   The default output folder is ../data.

   Section 1 holds the input, which is the definitions and conventions of the
   paper. The other sections calculate everything from it.

   A basis index is mu = {i,j,k,l,m,g,h} in both dimensions, with m = h = 0 in
   two dimensions.                                                            *)

here = DirectoryName[$InputFileName];
arguments = With[{line = If[$ScriptCommandLine === {}, $CommandLine, $ScriptCommandLine]},
   Drop[line, LengthWhile[line, FileNameTake[#] =!= FileNameTake[$InputFileName] &] + 1]];
output = If[arguments === {}, FileNameJoin[{ParentDirectory[here], "data"}], First[arguments]];
If[! DirectoryQ[output], CreateDirectory[output]];
started = AbsoluteTime[];
report[text__] := Print[Round[AbsoluteTime[] - started], " s  ", text];
stop[text__] := (Print["Stopped: ", text]; Exit[1]);


(* 1. Definitions and conventions of the paper --------------------------------- *)

maxOrder = 4;                             (* highest power of sigma0 *)
rank = {1, 1, 2, 2, 3, 3, 4};             (* n = rank . {i,j,k,l,m,g,h} *)
components[d_] := (d - 1) (d + 2)/2;      (* D_d, number of components of the traceless Hessian *)
ell[{m_, g_, h_}] := 2 (g + h);           (* harmonic degree in the gradient *)
vee[{m_, g_, h_}] := 3 m + g + 2 h;       (* harmonic degree in the traceless Hessian *)

(* Rotational invariants, with trace[k] = tr T^k and form[k] = n.T^k.n for the
   gradient n and the traceless Hessian T                                      *)
invariants[d_, trace_, form_] := {u -> form[0], J2 -> d/(d - 1) trace[2], J3 -> 9/2 trace[3],
   q1 -> form[1], Q2 -> form[2] - form[0] trace[2]/3};

(* Gaussian variance of a component of the normalized gradient, and of a component
   of the traceless Hessian along a matrix of unit length                      *)
gradientVariance[d_] := 1/d;
hessianVariance[d_] := 2/(d (d + 2));

(* Radial polynomials of the basis in u and J2, as {n, A, z} for (-1)^n L_n^(A)(z) *)
gradientRadial[d_, k_, mode_] := {k, d/2 + ell[mode] - 1, d u/2};
hessianRadial[d_, l_, mode_] := {l, components[d]/2 + vee[mode] - 1, components[d] J2/2};
laguerre[{n_, a_, z_}] := (-1)^n LaguerreL[n, a, z];

(* Angular polynomials: the projection of J3^m q1^g Q2^h times a scale. The modes
   130 and 003 have equal degrees, and 003 is made orthogonal to 130.          *)
angularScale[2, {0, g_, 0}] := If[g == 0, 1, 2^(2 g - 1)];
angularScale[3, {m_, 0, 0}] := Binomial[2 m, m]/2^m;
angularScale[3, _] := 1;
precedes[3, {0, 0, 3}] = {{1, 3, 0}};
precedes[_, _] = {};

(* Observables. The local weight is c delta(alpha - nu) u^b delta(eta_perp) W, with
   a free gradient components: gradientPart = {a, b, c}. For V0 the step function
   replaces the delta function of the height.
   Minkowski functionals: norm/A times the integral over the boundary of the
   elementary symmetric polynomial of degree `curvatures` of the principal
   curvatures. V0 is the volume (area) fraction.                               *)
observables[2] = {"V0", "V1", "V3", "rho0", "rho1", "rho2", "L1", "L2"};
observables[3] = {"V0", "V1", "V2", "V3", "rho0", "rho1", "rho2", "rho3", "L1", "L2"};
curvatures["V1", d_] = 0; curvatures["V2", 3] = 1; curvatures["V3", d_] := d - 1;
norm["V1", d_] := 1/(2 d); norm["V2", 3] = 1/(6 Pi); norm["V3", d_] := Gamma[d/2]/(2 Pi^(d/2));
gradientPart["V0", d_] := {d, 0, 1};
gradientPart[o_, d_] := Which[
   StringStartsQ[o, "V"], {d, (1 - curvatures[o, d])/2, norm[o, d] sigma1/sigma0 (sigma2/sigma1)^curvatures[o, d]},
   StringStartsQ[o, "rho"], {0, 0, (sigma2/sigma1)^d},
   StringStartsQ[o, "L"], {1, 0, (sigma2/sigma1)^(d - 1)}];
(* Critical points and ridges: W as a function of the eigenvalues lambda_1 >= ... >=
   lambda_d of -zeta, and the allowed signs of lambda_d. The other eigenvalues are
   positive. On a ridge the gradient lies along the direction of lambda_d.
   The field -f gives rho_(d-m) from rho_m, and the valleys L2 from L1.        *)
eigenvalueWeight["rho0"] = {Times @@ # &, {1}};           (* |det zeta| *)
eigenvalueWeight["rho1"] = {-Times @@ # &, {-1}};         (* |det zeta| *)
eigenvalueWeight["L1"] = {Times @@ Most[#] &, {1, -1}};

(* Generalized cumulants. A monomial is stored by its powers {e1,...,e7} of
   {f, tau1, tau2, tau3, omega0, omega1, omega2}. The sorting reproduces the table of
   the paper, and the lists give the entries that the paper eliminates.        *)
fieldNumber = {1, 1, 2, 3, 2, 3, 4};
derivativePairs = {0, 1, 2, 3, 1, 2, 3};
family = <|3 -> S, 4 -> K, 5 -> L, 6 -> M|>;
masterTable[p_] := masterTable[p] = Association[Flatten[Map[
      MapIndexed[#1 -> family[p][#1 . derivativePairs, First[#2]] &, #] &,
      GatherBy[SortBy[FrobeniusSolve[fieldNumber, p],
        {# . derivativePairs, -#[[1]], -#[[2]], #[[5]], #[[3]], #[[4]], #[[6]], #[[7]]} &], # . derivativePairs &]], 1]];
eliminated[3] = {S[1, 2], S[2, 2], S[2, 4], S[3, 3], K[1, 2], K[2, 2], K[2, 4], K[3, 3], K[3, 6],
   L[1, 2], L[2, 2], L[2, 4], L[3, 6], L[3, 7], L[3, 9], L[4, 10],
   M[1, 2], M[2, 3], M[2, 4], M[3, 3], M[3, 6], M[3, 10], M[4, 10], M[4, 14]};
eliminated[2] = Join[eliminated[3], {K[3, 4], K[4, 3], L[3, 3], L[4, 3], L[4, 7], L[5, 3], L[5, 5],
    M[3, 7], M[4, 3], M[4, 7], M[4, 15], M[5, 3], M[5, 5], M[5, 8], M[5, 11], M[5, 12], M[5, 13], M[6, 3], M[6, 5], M[6, 6]}];


(* 2. Basis indices and polynomial products ------------------------------------- *)

basisIndices[2, n_] := basisIndices[2, n] = ReverseSort[
    {#1, #2, #3, #4, 0, #5, 0} & @@@ FrobeniusSolve[rank[[{1, 2, 3, 4, 6}]], n]];
basisIndices[3, n_] := basisIndices[3, n] = ReverseSort[FrobeniusSolve[rank, n]];
angularModes[d_] := Union[Flatten[Table[basisIndices[d, n][[All, 5 ;; 7]], {n, 0, 3 maxOrder}], 1]];
shapeSectors[d_] := Union[Flatten[Table[basisIndices[d, n][[All, 4 ;; 7]], {n, 0, 3 maxOrder}], 1]];

(* The Fischer product P(d/dz) Q(z) at z = 0. The weight of a coordinate is the
   squared length of its unit vector.                                          *)
monomials[p_, variables_] := Association[CoefficientRules[Expand[p], variables]];
fischer[a_, b_, weights_] := Total[KeyValueMap[
    If[KeyExistsQ[b, #1], #2 b[#1] Times @@ (#1!)/Times @@ (weights^#1), 0] &, a]];

gradient[d_] := {n1, n2, n3}[[;; d]];
traceless[2] = {{y1, y2}, {y2, -y1}};
traceless[3] = {{y1 + y2, y3, y4}, {y3, y2 - y1, y5}, {y4, y5, -2 y2}};
hessian[d_] := {{h11, h12, h13}, {h12, h22, h23}, {h13, h23, h33}}[[;; d, ;; d]];
matrixWeights[matrix_] := Table[Tr[power[D[matrix, v], 2]], {v, Variables[matrix]}];
power[T_, k_] := If[k == 0, IdentityMatrix[Length[T]], Dot @@ ConstantArray[T, k]];
invariantsOf[n_, T_] := Expand[invariants[Length[n], Tr[power[T, #]] &, n . power[T, #] . n &]];


(* 3. Angular polynomials A_mgh and their Gaussian norms ------------------------ *)

angularVariables[d_] := Join[gradient[d], Variables[traceless[d]]];
angularWeights[d_] := angularWeights[d] = Join[ConstantArray[1, d], matrixWeights[traceless[d]]];
angularInvariants[d_] := angularInvariants[d] = invariantsOf[gradient[d], traceless[d]];

(* Subtraction of the traces of J3^m q1^g Q2^h at fixed degrees (ell, v) *)
traceTerms[d_, mode_] := Select[Flatten[Table[
     If[vee[mode] >= vee[{m, g, h}] && EvenQ[vee[mode] - vee[{m, g, h}]],
      u^(ell[mode]/2 - g - h) J2^((vee[mode] - vee[{m, g, h}])/2) J3^m q1^g Q2^h, Nothing],
     {m, 0, If[d == 2, 0, vee[mode]/3]}, {g, 0, ell[mode]/2}, {h, 0, If[d == 2, 0, ell[mode]/2 - g]}]],
   ! FreeQ[#, u | J2] &];
projected[d_, mode : {m_, g_, h_}] := projected[d, mode] = Module[{top = J3^m q1^g Q2^h, lower, rows, target},
    lower = Join[traceTerms[d, mode], projected[d, #] & /@ precedes[d, mode]];
    If[lower === {}, Return[top, Module]];
    rows = monomials[# /. angularInvariants[d], angularVariables[d]] & /@ lower;
    target = monomials[top /. angularInvariants[d], angularVariables[d]];
    Expand[top - lower . LinearSolve[Outer[fischer[#1, #2, angularWeights[d]] &, rows, rows, 1],
        fischer[#, target, angularWeights[d]] & /@ rows]]];
angular[d_, mode_] := angular[d, mode] = Expand[angularScale[d, mode] projected[d, mode]];
angularNorm[d_, mode_] := angularNorm[d, mode] = Module[
    {row = monomials[angular[d, mode] /. angularInvariants[d], angularVariables[d]]},
    fischer[row, row, angularWeights[d]] gradientVariance[d]^ell[mode] hessianVariance[d]^vee[mode]];


(* 4. Shape factor F and highest-degree part of the dual basis ------------------ *)

shapeF[d_, {l_, mode__}] := shapeF[d, {l, mode}] =
   Expand[laguerre[hessianRadial[d, l, {mode}]] (angular[d, {mode}] /. u -> 1)];

(* The highest power of a radial polynomial divided by its mean square, which is
   taken with the weight z^A Exp[-z]                                           *)
dualRadial[{n_, a_, z_}] := With[{c = CoefficientList[laguerre[{n, a, y}], y]},
   Last[c] z^n/(CoefficientList[Expand[laguerre[{n, a, y}]^2], y] . Table[Pochhammer[a + 1, i], {i, 0, 2 n}])];
(* The dual of H_ij(alpha, x) is alpha^i x^j/(i! j!) from integration by parts. *)
dualTop[d_, {i_, j_, k_, l_, mode__}] := alpha^i x^j/(i! j!) dualRadial[gradientRadial[d, k, {mode}]]*
   dualRadial[hessianRadial[d, l, {mode}]] angular[d, {mode}]/angularNorm[d, {mode}];


(* 5. Gradient radial factors -----------------------------------------------------
   U = c Integral[d^d eta p_G(eta) delta(eta_perp) u^(b + ell/2) (-1)^k L_k^(d/2 + ell - 1)(d u/2)] *)

(* Integral of p_G(eta) u^s over a free components of the gradient *)
lengthMoment[s_] = Integrate[y^(s - 1) Exp[-y^2/2], {y, 0, Infinity}, Assumptions -> s > 0];
gradientMoment[d_, 0, s_] := If[s == 0, (2 Pi gradientVariance[d])^(-d/2), 0];
gradientMoment[d_, a_, s_] := (2 Pi gradientVariance[d])^(-d/2) 2 Pi^(a/2)/Gamma[a/2]*
   gradientVariance[d]^(a/2 + s) lengthMoment[a + 2 s];
radial[o_, d_, k_, l_] := radial[o, d, k, l] = Module[{a, b, c}, {a, b, c} = gradientPart[o, d];
    c Simplify[Total[MapIndexed[#1 gradientMoment[d, a, b + l/2 + First[#2] - 1] &,
        CoefficientList[laguerre[gradientRadial[d, k, {0, l/2, 0}]], u]]]]];


(* 6. Shape kernels ----------------------------------------------------------------
   A kernel is a pair {x >= 0, x < 0}. Each entry lists the polynomials in x
   that multiply the functions of |x| below. The script stops if an integral
   contains any other function.                                                *)

functionNames[2] = {"1", "sqrt(pi)", "exp(-x^2)", "sqrt(pi)*erfc(|x|)"};
functionNames[3] = {"1", "1/sqrt(10*pi)", "exp(-5*x^2/2)/sqrt(10*pi)", "exp(-5*x^2/8)/sqrt(10*pi)",
   "erfc(sqrt(5/2)*|x|)", "erfc(sqrt(5/8)*|x|)", "exp(-5*x^2/8)*erfc(sqrt(15/8)*|x|)/sqrt(3)"};
functionValues[2, sign_] := {1, Sqrt[Pi], Exp[-x^2], Sqrt[Pi] Erfc[sign x]};
functionValues[3, sign_] := {1, 1/Sqrt[10 Pi], Exp[-5 x^2/2]/Sqrt[10 Pi], Exp[-5 x^2/8]/Sqrt[10 Pi],
   Erfc[sign Sqrt[5/2] x], Erfc[sign Sqrt[5/8] x], Exp[-5 x^2/8] Erfc[sign Sqrt[15/8] x]/Sqrt[3]};
decompose[e_, d_, sign_] := Module[{values = functionValues[d, sign], result = 0 functionValues[d, sign], n},
   Do[n = SelectFirst[Range[Length[values]], With[{ratio = term/values[[#]]},
        PolynomialQ[ratio, x] && MatchQ[ratio /. x -> 1, _Integer | _Rational]] &];
    If[MissingQ[n], stop["a kernel contains the function ", InputForm[term]]];
    result[[n]] += term/values[[n]], {term, With[{sum = Expand[e]}, If[Head[sum] === Plus, List @@ sum, DeleteCases[{sum}, 0]]]}];
   result];

(* Minkowski functionals: average of W F over the unit vector n and the Gaussian
   traceless Hessian T. The shape operator of the boundary is -P.zeta.P for a unit
   gradient. W has degree 2 at most in T and in n, and F is orthogonal to all
   polynomials of lower degree, so the other sectors vanish.                   *)
minkowskiWeight["V0", d_] = 1;
minkowskiWeight[o_, d_] := Module[{n = gradient[d], K0},
   K0 = -# . (traceless[d] - x/d IdentityMatrix[d]) . # &[IdentityMatrix[d] - Outer[Times, n, n]];
   Expand[{1, Tr[K0], (Tr[K0]^2 - Tr[K0 . K0])/2}[[curvatures[o, d] + 1]]]];
none[d_] := 0 functionValues[d, 1];
average[p_, d_] := Total[KeyValueMap[Function[{e, c}, If[AllTrue[e, EvenQ],
      c Times @@ ((e - 1)!!)/Product[d + 2 i, {i, 0, Total[e[[;; d]]]/2 - 1}]*
       Times @@ ((hessianVariance[d]/angularWeights[d][[d + 1 ;;]])^(e[[d + 1 ;;]]/2)), 0]],
    monomials[p, angularVariables[d]]]];
minkowskiKernel[o_, d_, sector : {l_, mode__}] := If[2 l + vee[{mode}] > 2 || ell[{mode}] > 2, {none[d], none[d]},
   With[{f = average[minkowskiWeight[o, d] (shapeF[d, sector] /. angularInvariants[d]), d]}, {decompose[f, d, 1], decompose[f, d, -1]}]];

(* Critical points and ridges: integrals over the eigenvalues x/d + shifts of -zeta in
   decreasing order. Their Gaussian weight is the product of the differences times
   Exp[-D_d J2/2]. The gradient direction is the last axis.                    *)
shifts[2] = {r, -r}/2;                    domain[2] = {r > 0};
shifts[3] = {r/3 + q, r/3 - q, -2 r/3};   domain[3] = {0 < q < r};
integrationVariables[d_] := {r, q}[[;; d - 1]];
eigenvalues[d_] := x/d + shifts[d];
eigenInvariants[d_] := eigenInvariants[d] = invariantsOf[UnitVector[d, d], -DiagonalMatrix[shifts[d]]];
differences[d_] := Expand[Times @@ Subtract @@@ Subsets[shifts[d], {2}]];
exponent[d_] := exponent[d] = Expand[components[d] J2/2 /. eigenInvariants[d]];
normalization[2] = 1/Integrate[differences[2] Exp[-exponent[2]], {r, 0, Infinity}];
normalization[3] = 1/Integrate[differences[3] Exp[-exponent[3]], {r, 0, Infinity}, {q, 0, r}];

(* Limits of the variables where lambda_1, ..., lambda_(d-1) are positive and lambda_d
   has the sign `last`, for x > 0 (side = 1) and x < 0 (side = -1)             *)
region[d_, last_, side_] := region[d, last, side] = Module[{cell},
    cell = CylindricalDecomposition[Join[domain[d], Thread[Most[eigenvalues[d]] > 0],
       {last Last[eigenvalues[d]] > 0, side x > 0}], Prepend[integrationVariables[d], x]];
    If[cell === False, None, Function[v, First[Join[Cases[cell, Inequality[a_, Less, v, Less, b_] | Less[a_, v, b_] :> {a, b}],
          Cases[cell, Greater[v, a_] :> {a, Infinity}]]]] /@ integrationVariables[d]]];

(* Integral of p Exp[-e] over y > low, for a polynomial p and a quadratic polynomial e
   in y, as a Exp[-e(low)] + b Integral[Exp[-e]]. parts gives {a, b} by partial
   integration.                                                                *)
parts[p_, e_, y_, low_] := Module[{c = CoefficientList[p, y], slope = {Coefficient[e, y, 1], 2 Coefficient[e, y, 2]}, a = 0},
   Do[a += c[[n + 1]] y^(n - 1); c[[n]] = Expand[c[[n]] - c[[n + 1]] slope[[1]]/slope[[2]]];
    If[n > 1, c[[n - 1]] += (n - 1) c[[n + 1]]/slope[[2]]], {n, Length[c] - 1, 1, -1}];
   Expand[{a/slope[[2]] /. y -> low, If[c === {}, 0, First[c]]}]];
halfGaussian[a_] = Integrate[Exp[-a y^2], {y, 0, Infinity}, Assumptions -> a > 0];
above[p_, e_, y_, Infinity] = 0;
above[p_, e_, y_, low_] := Module[{a, b, square = Coefficient[e, y, 2], center},
   {a, b} = parts[p, e, y, low]; center = -Coefficient[e, y, 1]/(2 square);
   a Exp[-Expand[e /. y -> low]] + b halfGaussian[square] Exp[-Expand[e /. y -> center]] Erfc[Expand[Sqrt[square] (low - center)]]];
between[p_, e_, y_, {low_, high_}] := above[p, e, y, low] - above[p, e, y, high];
gaussianIntegral[2, {a_}, {limits_}] := between[r^a, exponent[2], r, limits];
gaussianIntegral[3, {a_, b_}, {limits_, {low_, high_}}] := Module[{term},
   (* Only odd powers of q occur, and their integral over q has no error function. *)
   term[edge_] := With[{c = parts[q^b, exponent[3], q, edge]}, If[Last[c] =!= 0, stop["an integral over q is not elementary"]];
     between[r^a First[c], Expand[exponent[3] /. q -> edge], r, limits]];
   term[low] - term[high]];
integral[d_, powers_, last_, side_] := integral[d, powers, last, side] = With[{limits = region[d, last, side]},
    If[limits === None, none[d], decompose[normalization[d] gaussianIntegral[d, powers, limits], d, side]]];
eigenvalueKernel[o_, d_, sector_] := Module[{weight, last, p}, {weight, last} = eigenvalueWeight[o];
   p = monomials[differences[d] weight[eigenvalues[d]] (shapeF[d, sector] /. eigenInvariants[d]), integrationVariables[d]];
   Table[Expand[Total[Flatten[KeyValueMap[Function[{powers, c}, c integral[d, powers, #, side] & /@ last], p], 1]]], {side, {1, -1}}]];

(* The reversal f -> -f changes the signs of x, J3, and q1. *)
reversed[f_, d_, sector_] := Expand[Reverse[f /. x -> -x] Cancel[(shapeF[d, sector] /. {J3 -> -J3, q1 -> -q1})/shapeF[d, sector]]];
kernel[o_, d_, sector : {l_, m_, g_, h_}] := kernel[o, d, sector] = Which[
    StringStartsQ[o, "V"], minkowskiKernel[o, d, sector],
    StringStartsQ[o, "rho"] && g + h > 0, {none[d], none[d]},
    MemberQ[{"rho0", "rho1", "L1"}, o], eigenvalueKernel[o, d, sector],
    o === "L2", reversed[kernel["L1", d, sector], d, sector],
    True, reversed[kernel["rho" <> ToString[d - ToExpression[StringTake[o, -1]]], d, sector], d, sector]];


(* 7. Relations among the generalized cumulants -----------------------------------
   For f = Sum_a t_a Exp[i k_a.x] the coefficient of t_1...t_p in a monomial is its
   symmetric Fourier kernel. A linear combination of cumulants with equal p and s
   vanishes for every homogeneous field when the combination of their kernels
   vanishes for all wavevectors with k_1 + ... + k_p = 0 in d dimensions. The
   kernels are evaluated exactly at random integer wavevectors, more than there are
   monomials. The null space contains the relations from homogeneity and, in two
   dimensions, from the Cayley-Hamilton identity.                              *)

jet[waves_] := With[{gradf = I Total[waves], H = -Transpose[waves] . waves},
   Join[{Length[waves]}, Table[Tr[power[H, n]], {n, 3}], Table[gradf . power[H, n] . gradf, {n, 0, 2}]]];
fourierKernels[exponents_, waves_] := Total[Function[subset, (-1)^(Length[waves] - Length[subset])*
       With[{values = jet[subset]}, Times @@ MapThread[If[#2 == 0, 1, #1^#2] &, {values, #}] & /@ exponents]] /@ Rest[Subsets[waves]]];
closedWaves[p_, d_] := With[{waves = RandomInteger[{-9, 9}, {p - 1, d}]}, Append[waves, -Total[waves]]];
SeedRandom[1];
relationsAt[p_, s_, d_] := Module[{group = Select[Keys[masterTable[p]], # . derivativePairs == s &], names, null, out, in},
   names = masterTable[p] /@ group;
   null = NullSpace[Table[fourierKernels[group, closedWaves[p, d]], {2 Length[group] + 3}]];
   out = Flatten[Position[names, Alternatives @@ eliminated[d], {1}, Heads -> False]];
   in = Complement[Range[Length[names]], out];
   If[Length[null] != Length[out], stop["the eliminated cumulants do not match the relations at p, s, d = ", {p, s, d}]];
   If[out === {}, <||>, AssociationThread[names[[out]], LinearSolve[null[[All, out]], -null[[All, in]]] . names[[in]]]]];
reductions[p_, d_] := reductions[p, d] = Join @@ Table[relationsAt[p, s, d], {s, 0, p}];


(* 8. Connected sources and projection on the dual basis ---------------------------
   Sources and dual polynomials are written in the invariants
   {f, tau1, tau2, tau3, omega0, omega1, omega2}, without tau3 and omega2 in two
   dimensions, in units sigma0 = sigma1 = 1. The Fischer product of the
   invariant monomials contracts the jet tensors exactly.                      *)

fieldVariables[d_] := Join[{f0}, gradient[d], Variables[hessian[d]]];
fieldWeights[d_] := fieldWeights[d] = Join[ConstantArray[1, 1 + d], matrixWeights[hessian[d]]];
fieldInvariants[d_] := fieldInvariants[d] = Expand[Join[{f0}, Table[Tr[power[hessian[d], k]], {k, 3}],
     Table[gradient[d] . power[hessian[d], k] . gradient[d], {k, 0, 2}]]];
invariantPowers[d_, p_] := Select[FrobeniusSolve[fieldNumber, p], d == 3 || (#[[4]] == 0 && #[[7]] == 0) &];
(* Fischer products of the invariant monomials of one class. Monomials with
   different powers of f or of the gradient are orthogonal.                    *)
class[e_] := {e . fieldNumber, e[[1]], e . {0, 0, 0, 0, 2, 2, 2}};
products[d_, key_] := products[d, key] = Module[{e = Select[invariantPowers[d, First[key]], class[#] === key &], rows, powers, weight, gram},
    rows = monomials[Times @@ (fieldInvariants[d]^#), fieldVariables[d]] & /@ e;
    powers = Union @@ (Keys /@ rows);
    weight = (Times @@ (#!)/Times @@ (fieldWeights[d]^#)) & /@ powers;
    rows = Lookup[rows, powers, 0];
    gram = rows . (weight Transpose[rows]);
    Association[Flatten[Table[{e[[i]], e[[j]]} -> gram[[i, j]], {i, Length[e]}, {j, Length[e]}]]]];
invariantProduct[d_, a_, b_] := If[class[a] === class[b], products[d, class[a]][{a, b}], 0];

(* kappa_p/p! as an invariant polynomial whose contractions are the reduced cumulants *)
source[d_, p_] := source[d, p] = Merge[Table[Module[{e = Select[invariantPowers[d, p], # . derivativePairs == s &], values},
      values = (masterTable[p] /@ e) /. Normal[reductions[p, d]];
      If[e === {}, <||>, AssociationThread[e, LinearSolve[Outer[invariantProduct[d, #1, #2] &, e, e, 1], values]]]],
     {s, 0, p}], Total];

(* Coefficient of sigma0^r in Exp[Sum_p sigma0^(p-2) kappa_p/p!] *)
multiply[a_, b_] := Merge[Flatten[Table[(e1 + e2) -> a[e1] b[e2], {e1, Keys[a]}, {e2, Keys[b]}]], Total];
density[d_, 0] = <|ConstantArray[0, 7] -> 1|>;
density[d_, r_] := density[d, r] = Map[Factor, Merge[
     Table[Map[p #/r &, multiply[source[d, p + 2], density[d, r - p]]], {p, 1, r}], Total]];

(* The invariants of T = H - tau1/d in terms of tau_k = tr H^k and omega_k = grad f.H^k.grad f *)
expansion[d_, k_, values_] := CoefficientList[(H - tau1/d)^k, H] . values[[;; k + 1]];
fieldSubstitution[d_] := Join[invariants[d, expansion[d, #, {d, tau1, tau2, tau3}] &, expansion[d, #, {omega0, omega1, omega2}] &],
   {alpha -> f, x -> -tau1}];
dualInvariant[d_, mu_] := dualInvariant[d, mu] =
   monomials[dualTop[d, mu] /. fieldSubstitution[d], {f, tau1, tau2, tau3, omega0, omega1, omega2}];
hessianDegree[{i_, j_, k_, l_, mode__}] := j + 2 l + vee[{mode}];    (* each factor zeta gives gamma *)
coefficients[d_, r_] := coefficients[d, r] = Module[{groups, rows, key, c},
    groups = GroupBy[Normal[density[d, r]], class[First[#]] &];
    rows = Flatten[Table[Table[
        key = {n, mu[[1]], 2 mu[[3]] + ell[mu[[5 ;; 7]]]};
        c = Total[Flatten[Map[Function[row, Last[row] KeyValueMap[#2 invariantProduct[d, First[row], #1] &, dualInvariant[d, mu]]],
            Lookup[groups, Key[key], {}]]]];
        c = FactorTerms[Expand[c]];
        If[c === 0, Nothing, mu -> gamma^hessianDegree[mu] c], {mu, basisIndices[d, n]}], {n, 0, 3 r}]];
    Association[rows]];


(* 9. Output --------------------------------------------------------------------- *)

text[e_] := ToString[e, InputForm, PageWidth -> Infinity];
symbolName[head_[s_, a_]] := StringRiffle[{SymbolName[head], s, a}, "_"];
wlFile[name_, comment_, lines_] := Export[FileNameJoin[{output, name <> ".wl"}],
   "(* " <> comment <> " *)\n<|\n" <> StringRiffle[lines, ",\n"] <> "\n|>\n", "Text"];
csvFile[name_, header_, rows_] := Export[FileNameJoin[{output, name <> ".csv"}],
   StringRiffle[StringRiffle[If[StringQ[#], #, text[#]] & /@ #, ","] & /@ Prepend[rows, header], "\n"] <> "\n", "Text"];
indexNames = {"i", "j", "k", "l", "m", "g", "h"};

(* generalized cumulants *)
master = Join @@ (masterTable /@ Range[3, 6]);
variables = {f, tau1, tau2, tau3, omega0, omega1, omega2};
reduced[d_] := Join @@ (reductions[#, d] & /@ Range[3, 6]);
free[d_] := Join @@ (Select[Values[masterTable[#]], Function[c, ! KeyExistsQ[reductions[#, d], c]]] & /@ Range[3, 6]);
wlFile["cumulants", "Generalized cumulants S[s,a], K[s,a], L[s,a], M[s,a] for p = 3, 4, 5, 6:
   connected average of the monomial, divided by sigma0^(2p-2-2s) sigma1^(2s).
   tau_k = tr H^k and omega_k = grad f . H^k . grad f, with H = grad grad f.
   \"Reductions\" expresses the dependent cumulants through the independent ones.",
  {"\"Monomials\" -> <|\n  " <> StringRiffle[KeyValueMap[text[#2] <> " -> " <> text[Times @@ (variables^#1)] &, master], ",\n  "] <> "|>",
   "\"Independent\" -> <|\n  2 -> " <> text[free[2]] <> ",\n  3 -> " <> text[free[3]] <> "|>",
   "\"Reductions\" -> <|\n" <> StringRiffle[Table["  " <> ToString[d] <> " -> <|\n    " <>
        StringRiffle[KeyValueMap[text[#1] <> " -> " <> text[#2] &, reduced[d]], ",\n    "] <> "|>", {d, 2, 3}], ",\n"] <> "|>"}];
csvFile["cumulants", {"name", "p", "s", "a", "f", "tau1", "tau2", "tau3", "omega0", "omega1", "omega2", "independent_2d", "independent_3d"},
  KeyValueMap[Join[{symbolName[#2], #1 . fieldNumber, #2[[1]], #2[[2]]}, #1,
     {Boole[MemberQ[free[2], #2]], Boole[MemberQ[free[3], #2]]}] &, master]];
csvFile["cumulant_reductions", {"d", "dependent", "independent", "coefficient"},
  Flatten[Table[KeyValueMap[Function[{name, value}, Splice[
       ({d, symbolName[name], symbolName[#], Coefficient[value, #]} & /@ SortBy[Cases[Variables[value], _], Position[free[d], #] &])]],
     reduced[d]], {d, 2, 3}], 1]];
report["cumulants: ", Length[master], " monomials, ", Length[reduced[2]], " (2D) and ", Length[reduced[3]], " (3D) relations found, ",
  Length[free[2]], " and ", Length[free[3]], " independent"];

(* angular polynomials *)
modes = Flatten[Table[{d, mode}, {d, 2, 3}, {mode, angularModes[d]}], 1];
wlFile["angular_polynomials", "Angular polynomials A_mgh of the invariants u, J2, J3, q1, Q2 and their norms <A_mgh^2>_G.
   {d, {m,g,h}} -> {A, norm}",
  Function[{d, mode}, text[{d, mode}] <> " -> " <> text[{angular[d, mode], angularNorm[d, mode]}]] @@@ modes];
csvFile["angular_polynomials", {"d", "m", "g", "h", "u", "J2", "J3", "q1", "Q2", "coefficient", "norm"},
  Flatten[Function[{d, mode}, Function[rule, Join[{d}, mode, First[rule], {Last[rule], angularNorm[d, mode]}]] /@
      CoefficientRules[angular[d, mode], {u, J2, J3, q1, Q2}]] @@@ modes, 1]];
report["angular polynomials: ", Length[modes]];

(* shape kernels *)
shapeKernels = Association[Flatten[Table[If[Flatten[kernel[o, d, sector]] === ConstantArray[0, 2 Length[functionNames[d]]],
      Nothing, {o, d, sector} -> kernel[o, d, sector]], {d, 2, 3}, {o, observables[d]}, {sector, shapeSectors[d]}]]];
display[d_, sign_, polynomials_] := Total[MapThread[FactorTerms[#1] #2 &, {polynomials, functionValues[d, sign]}]];
kernelText[d_, {plus_, minus_}] := If[plus === minus, text[display[d, 1, plus]],
   "Piecewise[{{" <> text[display[d, 1, plus]] <> ", x >= 0}}, " <> text[display[d, -1, minus]] <> "]"];
wlFile["shape_kernels", "Shape kernels f_lmgh(x). {observable, d, {l,m,g,h}} -> f. Kernels not listed vanish.",
  KeyValueMap[text[#1] <> " -> " <> kernelText[#1[[2]], #2] &, shapeKernels]];
csvFile["shape_kernels", {"observable", "d", "l", "m", "g", "h", "x_sign", "function", "x_power", "coefficient"},
  Flatten[KeyValueMap[Function[{key, f}, Flatten[Table[
        Join[key[[;; 2]], key[[3]], {{"+", "-"}[[side]], functionNames[key[[2]]][[n]], First[First[rule]], Last[rule]}],
        {side, 2}, {n, Length[functionNames[key[[2]]]]}, {rule, CoefficientRules[f[[side, n]], {x}]}], 2]], shapeKernels], 1]];
report["shape kernels: ", Length[shapeKernels]];

(* radial factors, for the (k, ell) that occur with a nonzero shape kernel, as
   number Sqrt[root] Pi^power times powers of the spectral moments             *)
radialKeys = DeleteDuplicates[Flatten[KeyValueMap[Function[{key, f}, Module[{o, d, sector}, {o, d, sector} = key;
       Table[{o, d, k, ell[Rest[sector]]}, {k, 0, Floor[(3 maxOrder - sector . rank[[4 ;;]])/2]}]]], shapeKernels], 1]];
radialKeys = Select[radialKeys, radial @@ # =!= 0 &];
radialKeys = SortBy[radialKeys, {#[[2]], Position[observables[#[[2]]], #[[1]]], #[[4]], #[[3]]} &];
radialParts[key_] := radialParts[key] = Module[{value = radial @@ key, sigma, square, piPower, root},
    sigma = Exponent[value, {sigma0, sigma1, sigma2}];
    value = value /. {sigma0 -> 1, sigma1 -> 1, sigma2 -> 1};
    square = Simplify[value^2]; piPower = Exponent[square, Pi]; square = Simplify[square/Pi^piPower];
    root = SelectFirst[{1, 2, 3, 6}, IntegerQ[Sqrt[Numerator[square/#]]] && IntegerQ[Sqrt[Denominator[square/#]]] &];
    {Sign[value] Sqrt[square/root], root, piPower/2, sigma}];
radialValue[{number_, root_, power_, sigma_}] := number Sqrt[root] Pi^power Times @@ ({sigma0, sigma1, sigma2}^sigma);
wlFile["radial_factors", "Gradient radial factors U_{k,ell}. {observable, d, k, ell} -> U",
  (text[#] <> " -> " <> text[radialValue[radialParts[#]]]) & /@ radialKeys];
csvFile["radial_factors", {"observable", "d", "k", "ell", "coefficient", "sqrt", "pi_power", "sigma0_power", "sigma1_power", "sigma2_power"},
  Function[key, With[{parts = radialParts[key]}, Join[key, parts[[1 ;; 2]],
       {If[IntegerQ[parts[[3]]], parts[[3]], ToString[N[parts[[3]]]]]}, parts[[4]]]]] /@ radialKeys];
report["radial factors: ", Length[radialKeys]];

(* coefficients of the unified formula *)
Do[
  Do[coefficients[d, r]; report["coefficients: d = ", d, ", order ", r, ", ", Length[coefficients[d, r]], " terms"], {r, 0, maxOrder}];
  wlFile["coefficients_" <> ToString[d] <> "d", "Coefficients c_mu of the unified formula in " <> {"two", "three"}[[d - 1]] <> " dimensions.
   Order r of the mean of any observable is sigma0^r Sum_mu c_mu G_mu(nu).
   r -> <| {i,j,k,l,m,g,h} -> c_mu |>, with gamma = sigma1^2/(sigma0 sigma2)",
   Table[ToString[r] -> KeyValueMap[text[#1] <> " -> " <> text[#2] &, coefficients[d, r]] /.
     (a_ -> b_) :> a <> " -> <|\n  " <> StringRiffle[b, ",\n  "] <> "|>", {r, 0, maxOrder}]];
  csvFile["coefficients_" <> ToString[d] <> "d", Join[{"order", "n"}, indexNames, {"gamma_power", "cumulants", "coefficient"}],
   Flatten[Table[KeyValueMap[Function[{mu, c}, Function[rule, Join[{r, mu . rank}, mu, {First[First[rule]],
           If[r == 0, "1", StringRiffle[MapThread[If[#2 == 1, symbolName[#1], symbolName[#1] <> "^" <> ToString[#2]] &,
              Transpose[Select[Transpose[{free[d], Rest[First[rule]]}], Last[#] > 0 &]]], "*"]], Last[rule]}]] /@
         CoefficientRules[Expand[c], Prepend[free[d], gamma]]], coefficients[d, r]], {r, 0, maxOrder}], 2]],
  {d, 2, 3}];
report["finished"];
