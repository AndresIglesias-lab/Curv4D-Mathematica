(* ::Package:: *)

(* ::Title:: *)
(*Timings.wl -- hardware y tiempos (Table 7 of the article)*)

(* ::Text:: *)
(*Usar un kernel NUEVO (Quit[] y reevaluar) para que el primer tiempo no incluya compilaciones previas. Este archivo carga ../Curv4D.wl.*)

(* ::Section:: *)
(*1. Hardware y software (copiar el resultado)*)

(* ::Input:: *)
{$Version, $System, $ProcessorCount, 
 Quiet@Check[SystemInformation["Kernel", "ProcessorType"], "n/d"],
 Quiet@Check[Round[Quantity[$SystemMemory/10.^9, "Gigabytes"], 0.1], "n/d"]}
(*Si $SystemMemory no existe en tu version, usa:  SystemInformation["Small"]  o mira Administrador de tareas / Acerca de este equipo y dime CPU y RAM.*)

(* ::Section:: *)
(*2. Tiempos por profundidad de malla*)

(* ::Input:: *)
Get[FileNameJoin[{If[$InputFileName === "", NotebookDirectory[], DirectoryName[$InputFileName]], "..", "Curv4D.wl"}]];
vars = {x, y, z, w};
g5 = x^4 + y^4 + z^4 + w^4;
GC = Simplify[K[Grad[g5, vars], vars], g5 == 1];

(*Una corrida de calentamiento (se descarta), luego 3 corridas medidas por cada caso. Solo se mide la construccion del objeto grafico, no el render.*)
timeCase[depth_, steps_] := Module[{runs, res},
  CurvaturePlot4D[g5 == 1, GC, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, {w, -1, 1}, MeshDepth -> 3, NewtonSteps -> steps];
  runs = Table[AbsoluteTiming[
     res = CurvaturePlot4D[g5 == 1, GC, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, {w, -1, 1}, MeshDepth -> depth, NewtonSteps -> steps];], {3}];
  {depth, steps, Count[res, _Polygon, Infinity], Median[runs[[All, 1]]], Min[runs[[All, 1]]], Max[runs[[All, 1]]]}];

tab = Table[timeCase[d, 2], {d, {4, 5, 6}}];
Grid[Prepend[tab, {"MeshDepth", "NewtonSteps", "poligonos", "mediana (s)", "min (s)", "max (s)"}], Frame -> All]

(*Costo de la proyeccion de Newton (profundidad 5):*)
tabN = Table[timeCase[5, s], {s, {0, 1, 2}}];
Grid[Prepend[tabN, {"MeshDepth", "NewtonSteps", "poligonos", "mediana (s)", "min (s)", "max (s)"}], Frame -> All]

(*OPCIONAL, puede tardar mucho: profundidad 7*)
(*timeCase[7, 2]*)

(* ::Section:: *)
(*3. Que enviarme*)

(* ::Text:: *)
(*Copia como texto: la salida de la seccion 1 y las dos tablas de la seccion 2. Si algun caso falla o tarda demasiado, dime cual; no inventare valores.*)
