(* ::Package:: *)

(* Write ../examples/example.nb: the cells below, evaluated in a hidden front end.

   Usage:   wolframscript -file make_notebook.wls                              *)

root = ParentDirectory[DirectoryName[$InputFileName]];
path = FileNameJoin[{root, "examples", "example.nb"}];
title[s_] := Cell[s, "Title"]; section[s_] := Cell[s, "Section"]; text[s_] := Cell[s, "Text"];
input[s_] := Cell[First[FrontEndExecute[FrontEnd`UndocumentedTestFEParserPacket[s, False]]], "Input"];
cells := {
  title["Examples for GeomStatO4.wl"],
  text["Coefficients, Gaussian responses, Fourier projection coefficients, and numerical means. Evaluate the cells from the top."],
  section["Load the data"],
  input["Get[FileNameJoin[{ParentDirectory[NotebookDirectory[]], \"GeomStatO4.wl\"}]]"],
  input["Column[{GeomStatObservables[2], GeomStatObservables[3]}]"],
  section["Unified formula"],
  text["The coefficients are common to all observables. A basis index is {i,j,k,l,m,g,h}, with m = h = 0 in two dimensions. The table gives the number of coefficients at orders 0 to 4."],
  input["Table[Length[GeomStatCoefficients[d, r]], {d, 2, 3}, {r, 0, 4}]"],
  input["TraditionalForm[Total[KeyValueMap[#2 G @@ #1 &, GeomStatCoefficients[3, 1]]]]"],
  text["GeomStatFormula keeps the responses that do not vanish for the chosen observable and includes the factor sigma0^r. TeXForm gives LaTeX."],
  input["TraditionalForm[GeomStatFormula[\"V3\", 3, 1]]"],
  input["ToString[TeXForm[GeomStatFormula[\"V3\", 2, 1]]]"],
  section["Gaussian geometric responses"],
  text["The shape kernel, the radial factor, and the response of the Gaussian term, for ridges in two dimensions and for the Euler characteristic in three dimensions."],
  input["TraditionalForm[GeomStatShapeKernel[\"L1\", 2, {0, 0, 0, 0}]]"],
  input["TraditionalForm[GeomStatRadialFactor[\"L1\", 2, 0, 0]]"],
  input["TraditionalForm[GeomStatResponse[\"L1\", 2, {0, 0, 0, 0, 0, 0, 0}, \\[Nu]]]"],
  input["TraditionalForm[GeomStatResponse[\"V3\", 3, {0, 0, 0, 0, 0, 0, 0}, \\[Nu]]]"],
  section["Fourier projection coefficients"],
  input["GeomStatFourierCoefficient[2, {1, 0, 1, 0, 0, 0, 0}, {{k1x, k1y}, {k2x, k2y}, {k3x, k3y}}]"],
  section["Means of a lognormal field"],
  text["The example parameters are exact for \[Epsilon] = 0.3 and a Gaussian field with spectral ratio 0.6; see tests/test_lognormal.py. GeomStatMean gives the contributions of orders 0 to 4, including sigma0^r."],
  input["parameters = GeomStatParameters[FileNameJoin[{NotebookDirectory[], \"lognormal_2d.csv\"}]];"],
  input["orders = GeomStatMean[\"L1\", 2, 1, parameters]"],
  input["Total[orders]"],
  input["thresholds = Range[-3, 4, 1/10];\norders = GeomStatMean[\"L1\", 2, thresholds, parameters];\nListLinePlot[Table[Transpose[{thresholds, Total[orders[[All, ;; r + 1]], {2}]}], {r, 0, 4}],\n PlotLegends -> (\"through order \" <> ToString[#] & /@ Range[0, 4]),\n Frame -> True, FrameLabel -> {\"\[Nu]\", \"ridge length density\"}, ImageSize -> 420]"]};

(* Typeset output, also under wolframscript, where $Output is a temporary file *)
SetOptions[#, FormatType -> StandardForm] & /@ Union[$Output, Streams["stdout"]];
UsingFrontEnd[
  nb = NotebookPut[Notebook[cells, Visible -> False, WindowSize -> {900, 800}, StyleDefinitions -> "Default.nb"]];
  NotebookSave[nb, path];
  NotebookEvaluate[nb, InsertResults -> True];
  document = NotebookGet[nb];
  NotebookClose[nb]];
Developer`UninstallFrontEnd[];

(* Without identifiers, time stamps, and window positions the file is the same after
   every run.                                                                  *)
document = DeleteCases[document, (ExpressionUUID | CellChangeTimes | WindowMargins | Visible) -> _, Infinity];
Export[path, "(* Content-type: application/vnd.wolfram.mathematica *)\n\n" <> ToString[document, InputForm, PageWidth -> 100, CharacterEncoding -> "ASCII"] <> "\n", "Text"];
Print["example.nb: ", Count[document, Cell[_, "Output", ___], Infinity], " evaluated cells"];
good = $MessageList === {} && FreeQ[document, OutputFormData] && ! FreeQ[document, GraphicsBox];
If[! good, Print["The output is not complete. Messages: ", $MessageList]];
Exit[If[good, 0, 1]];
