(* ::Package:: *)

(* ::Title:: *)
(*NewtonErrorStudy.wl -- efecto de la proyeccion de Newton (Table 6 of the article)*)

(*Load the package: from a notebook saved in tests/ or from a script run in this folder.*)
Get[FileNameJoin[{If[$InputFileName === "", NotebookDirectory[], DirectoryName[$InputFileName]], "..", "Curv4D.wl"}]];
vars = {x, y, z, w};

(*Mismo muestreo que en la seccion 5 de Validation (semilla fija). El error se mide frente al valor en la proyeccion casi exacta (10 pasos).*)
NewtonErrorStudy[g_, c_, curvExpr_, tol_, stepsList_List, n_: 400] := Module[
  {gf, grf, cf, projN, pts = {}, l, r, p},
  gf = Function[{x1, x2, x3, x4}, Evaluate[(g - c) /. {x -> x1, y -> x2, z -> x3, w -> x4}]];
  grf = Function[{x1, x2, x3, x4}, Evaluate[Grad[g, {x, y, z, w}] /. {x -> x1, y -> x2, z -> x3, w -> x4}]];
  cf = Function[{x1, x2, x3, x4}, Evaluate[curvExpr /. {x -> x1, y -> x2, z -> x3, w -> x4}]];
  projN[q_, k_] := Nest[(# - (gf @@ #)/((grf @@ #) . (grf @@ #)) (grf @@ #)) &, q, k];
  SeedRandom[2026];
  Do[l = RandomReal[{-1, 1}, 4]; r = RandomReal[{-1, 1}, 4];
   If[(gf @@ l) (gf @@ r) < 0,
    p = Bisection[g - c, {x, y, z, w}, l, r, tol];
    If[VectorQ[p, NumericQ], AppendTo[pts, p]]], {n}];
  Table[
   With[{errs = (Abs[(cf @@ projN[#, k]) - (cf @@ projN[#, 10])]/Max[Abs[cf @@ projN[#, 10]], 10^-8]) & /@ pts},
    {"NewtonSteps" -> k, "puntos" -> Length[pts], "error medio" -> Mean[errs], "error max" -> Max[errs]}],
   {k, stepsList}]
];

g5 = x^4 + y^4 + z^4 + w^4;

(*Expresion simplificada con la restriccion y expresion sin simplificar (el valor fuera de M depende de la forma):*)
KexprC = Simplify[K[Grad[g5, vars], vars], g5 == 1];
KexprU = K[Grad[g5, vars], vars];

Table[{tol, "simplificada", NewtonErrorStudy[g5, 1, KexprC, tol, {0, 1, 2}]}, {tol, {0.01}}]
Table[{tol, "sin simplificar", NewtonErrorStudy[g5, 1, KexprU, tol, {0, 1, 2}]}, {tol, {0.01}}]


(* ::Section:: *)
(*4. Mismo estudio sobre los puntos de la malla real (aristas de Mesh4D)*)

(* ::Input:: *)
(*Los segmentos aleatorios de la seccion anterior son mas largos que las aristas de la malla de CurvaturePlot4D. Aqui los puntos son los que produce la misma biseccion sobre las aristas de Mesh4D (cubo [-1,1]^4, profundidad depth), sin duplicados.*)
MeshErrorStudy[g_, c_, curvExpr_, tol_, depth_, stepsList_List] := Module[
  {gf, grf, cf, projN, edges, pts},
  gf = Function[{x1, x2, x3, x4}, Evaluate[(g - c) /. {x -> x1, y -> x2, z -> x3, w -> x4}]];
  grf = Function[{x1, x2, x3, x4}, Evaluate[Grad[g, {x, y, z, w}] /. {x -> x1, y -> x2, z -> x3, w -> x4}]];
  cf = Function[{x1, x2, x3, x4}, Evaluate[curvExpr /. {x -> x1, y -> x2, z -> x3, w -> x4}]];
  projN[q_, k_] := Nest[(# - (gf @@ #)/((grf @@ #) . (grf @@ #)) (grf @@ #)) &, q, k];
  edges = DeleteDuplicates[Cases[Mesh4D[-1, 1, depth, -1, 1, depth, -1, 1, depth, -1, 1, depth],
     {l_?VectorQ, r_?VectorQ}, Infinity]];
  pts = DeleteDuplicates[Select[
     Function[{l, r}, Which[gf @@ l == 0, l, gf @@ r == 0, r, (gf @@ l) (gf @@ r) < 0,
        Bisection[g - c, {x, y, z, w}, l, r, tol], True, Nothing]] @@@ edges,
     VectorQ[#, NumericQ] &]];
  Table[
   With[{errs = (Abs[(cf @@ projN[#, k]) - (cf @@ projN[#, 10])]/Max[Abs[cf @@ projN[#, 10]], 10^-8]) & /@ pts},
    {"NewtonSteps" -> k, "aristas" -> Length[edges], "puntos" -> Length[pts], "error medio" -> Mean[errs], "error max" -> Max[errs]}],
   {k, stepsList}]
];

MeshErrorStudy[g5, 1, KexprC, 0.01, 5, {0, 1, 2}]
MeshErrorStudy[g5, 1, KexprU, 0.01, 5, {0, 1, 2}]
