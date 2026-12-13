(* ::Package:: *)

(* ::Title:: *)
(*Validation.wl -- Curv4D: seven validation cases (Table 4 of the article)*)

(* ::Text:: *)
(*Requisito: ninguno; este archivo carga ../Curv4D.wl (y con el 4DPlots.m).*)
(*Convencion de signo: con Z = c*Grad[g] (c>0), los autovalores k_i de T.Hess[g].T^t/|Grad g| (T = base ortonormal de T_pM) son las curvaturas principales; la esfera tiene curvaturas positivas.*)
(*Los valores de referencia analiticos de las pruebas 1, 3, 4 y 5 los verifique con un calculo numerico independiente (Python); falta reproducirlos aqui.*)

(* ::Section:: *)
(*0. Referencia independiente (autovalores de la Hessiana proyectada)*)

(* ::Input:: *)
(*Load the package: from a notebook saved in tests/ or from a script run in this folder.*)
Get[FileNameJoin[{If[$InputFileName === "", NotebookDirectory[], DirectoryName[$InputFileName]], "..", "Curv4D.wl"}]];
vars = {x, y, z, w};

RefCurvatures[g_, pt_List] := Module[{gr, hs, nrm, T, B, k},
  gr = N[Grad[g, vars] /. Thread[vars -> pt], 30];
  hs = N[D[g, {vars, 2}] /. Thread[vars -> pt], 30];
  nrm = Norm[gr];
  T = Orthogonalize[NullSpace[{gr}]];
  B = T . hs . Transpose[T]/nrm;
  k = Eigenvalues[B];
  <|"k" -> k, "K" -> Times @@ k,
    "KM" -> (k[[1]] k[[2]] + k[[1]] k[[3]] + k[[2]] k[[3]])/3,
    "H" -> Mean[k]|>
];

(* ::Section:: *)
(*1. Comparacion formula del Teorema 2 vs referencia*)

(* ::Input:: *)
(*Se aplica Simplify antes de sustituir para eliminar singularidades removibles (z_nzpd = 0 en el punto).*)
CompareCurv[name_, g_, Zf_, pt_List, opts___] := Module[{ref, mine, err},
  ref = RefCurvatures[g, pt];
  mine = N[Simplify[{K[Zf, vars, opts], KM[Zf, vars, opts], H[Zf, vars, opts]}] /. Thread[vars -> pt], 30];
  err = Abs[mine - {ref["K"], ref["KM"], ref["H"]}];
  {name, N[mine, 8], N[{ref["K"], ref["KM"], ref["H"]}, 8], Max[err]}
];

(* ::Section:: *)
(*2. Pruebas con valor analitico*)

(* ::Input:: *)
(*Prueba 1: 3-esfera de radio 2 en (1,1,1,1). Esperado {1/8, 1/4, 1/2}.*)
g1 = x^2 + y^2 + z^2 + w^2;
t1 = CompareCurv["S3 r=2", g1, Grad[g1, vars], {1, 1, 1, 1}];

(*Prueba 2: hiperciclindro esferico S2 x R, x^2+y^2+z^2=1. Esperado {0, 1/3, 2/3}. z4 = 0: hay que usar NonZeroPD -> 1 (el valor por defecto 4 divide por cero).*)
g2 = x^2 + y^2 + z^2;
t2 = CompareCurv["S2 x R", g2, Grad[g2, vars], {3/5, 4/5, 0, 3/10}, NonZeroPD -> 1];

(*Prueba 3: hipercilindro circular S1 x R2, x^2+y^2=1. Esperado {0, 0, 1/3}. NonZeroPD -> 1.*)
g3 = x^2 + y^2;
t3 = CompareCurv["S1 x R2", g3, Grad[g3, vars], {3/5, 4/5, 1/5, 3/10}, NonZeroPD -> 1];

(*Prueba 4: toro de revolucion S2 x S1: (Sqrt[x^2+y^2+z^2]-2)^2 + w^2 = 1, en (5/2,0,0,Sqrt[3]/2). Esperado {1/25, 11/75, 7/15}.*)
g4 = (Sqrt[x^2 + y^2 + z^2] - 2)^2 + w^2;
t4 = CompareCurv["S2 x S1 (R=2,r=1)", g4, Grad[g4, vars], {5/2, 0, 0, Sqrt[3]/2}];

(* ::Section:: *)
(*3. Pruebas contra la referencia numerica (sin formula cerrada)*)

(* ::Input:: *)
g5 = x^4 + y^4 + z^4 + w^4;
t5 = CompareCurv["Lame", g5, Grad[g5, vars], {1/2, 1/2, 1/2, (13/16)^(1/4)}];
(*Esperado (comprobacion previa): K=0.709414, KM=0.797271, H=0.894003*)

g6 = x^2/4 + y^2/9 + z^2/16 + w^2;
t6 = CompareCurv["Elipsoide", g6, Grad[g6, vars], {1, 1, 1, Sqrt[1 - 1/4 - 1/9 - 1/16]}];

g7 = E^w Cos[x] - Cos[y] + E^z;
t7 = CompareCurv["Scherk", g7, Grad[g7, vars], {Pi/2, 0, 0, 0}];
(*Esperado: {-1/(4 Sqrt[2]), 0, 1/(2 Sqrt[2])}; en este punto z4 = 0, por eso se aplica Simplify antes de sustituir.*)

(* ::Section:: *)
(*4. Propiedades estructurales*)

(* ::Input:: *)
(*4a. Independencia de NonZeroPD (punto con z1..z4 distintos de cero).*)
pt = {1/2, 1/2, 1/2, (13/16)^(1/4)}; Zl = Grad[g5, vars];
byPD = Table[N[Simplify[{K[Zl, vars, NonZeroPD -> i], KM[Zl, vars, NonZeroPD -> i], H[Zl, vars, NonZeroPD -> i]}] /. Thread[vars -> pt], 20], {i, 4}];
Max[Abs[byPD - ConstantArray[First[byPD], 4]]]  (* debe ser ~ 1e-15 *)

(*4b. Orientacion: Z -> -Z cambia el signo de K y H, no el de KM.*)
orient = Table[N[Simplify[{K[s Zl, vars], KM[s Zl, vars], H[s Zl, vars]}] /. Thread[vars -> pt], 20], {s, {1, -1}}];
orient[[2]]/orient[[1]]   (* esperado {-1, 1, -1} *)

(*4c. Invariancia bajo Z -> c Z, c>0 (c = 3.7).*)
scale = N[Simplify[{K[3.7 Zl, vars], KM[3.7 Zl, vars], H[3.7 Zl, vars]}] /. Thread[vars -> pt], 20];
Max[Abs[scale - First[byPD]]]  (* ~ 1e-15 *)

(*4d. Hipotesis del teorema V x W x U = Z: queda pendiente hasta extraer TangentFields[Z, nzpd] como funcion propia (hoy V, W, U son locales de K, KM, H).*)

(* ::Section:: *)
(*5. Efecto de evaluar fuera de M (tolerancia de la biseccion)*)

(* ::Input:: *)
(*Mide el error relativo de la curvatura evaluada en el punto devuelto por Bisection (|f|<tol) frente al mismo valor en su proyeccion sobre M.*)
OffManifoldError[g_, c_, curvExpr_, tol_, n_: 400] := Module[
  {gf, grf, cf, proj, l, r, p, pairs = 0, pts = {}, errs},
  (*Nombres auxiliares x1..x4 para evitar capturas de variables.*)
  gf = Function[{x1, x2, x3, x4}, Evaluate[(g - c) /. {x -> x1, y -> x2, z -> x3, w -> x4}]];
  grf = Function[{x1, x2, x3, x4}, Evaluate[Grad[g, {x, y, z, w}] /. {x -> x1, y -> x2, z -> x3, w -> x4}]];
  cf = Function[{x1, x2, x3, x4}, Evaluate[curvExpr /. {x -> x1, y -> x2, z -> x3, w -> x4}]];
  proj[q_] := Nest[(# - (gf @@ #)/((grf @@ #) . (grf @@ #)) (grf @@ #)) &, q, 8];
  Do[
    l = RandomReal[{-1, 1}, 4]; r = RandomReal[{-1, 1}, 4];
    If[(gf @@ l) (gf @@ r) < 0,
      pairs++;
      p = Bisection[g - c, {x, y, z, w}, l, r, tol];
      If[VectorQ[p, NumericQ], AppendTo[pts, p]]],
    {n}];
  If[pts === {}, Return[{"pares con cambio de signo" -> pairs, "puntos" -> 0}]];
  errs = Abs[(cf @@ #) - (cf @@ proj[#])]/Max[Abs[cf @@ proj[#]], 10^-8] & /@ pts;
  {"pares" -> pairs, "puntos" -> Length[pts], "error medio" -> Mean[errs], "error max" -> Max[errs]}
];

(*Ejemplo: curvatura de Gauss de Lame simplificada con la restriccion g = 1, para tol = 0.1, 0.01, 0.001.*)
Kexpr = Simplify[K[Grad[g5, vars], vars], g5 == 1];
Table[{tol, OffManifoldError[g5, 1, Kexpr, tol]}, {tol, {0.1, 0.01, 0.001}}]

(* ::Section:: *)
(*6. Tiempos (para la tabla del articulo)*)

(* ::Input:: *)
AbsoluteTiming[CurvaturePlot4D[g5 == 1, GC, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, {w, -1, 1}];]
(*Definir GC = Simplify[K[Grad[g5, vars], vars], g5 == 1] antes de esta celda.*)

(* ::Section:: *)
(*7. Resumen*)

(* ::Input:: *)
Grid[Prepend[{t1, t2, t3, t4, t5, t6, t7}, {"Caso", "Formula (K,KM,H)", "Referencia", "Error max"}], Frame -> All]
AllTrue[{t1, t2, t3, t4, t5, t6, t7}[[All, 4]], # < 10^-10 &]
