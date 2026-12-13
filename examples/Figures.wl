(* Figures.wl -- figures of the article (Figures 1-3). Output: PNG files in ./figs next to this file.
   Convention: Z = Grad[g] (outward normal for the sphere); curvatures simplified with the restriction g = c. *)
(*Load the package (examples/ is one level below the repository root).*)
Get[FileNameJoin[{If[$InputFileName === "", NotebookDirectory[], DirectoryName[$InputFileName]], "..", "Curv4D.wl"}]];

(* ---- 0. Utilities ---- *)
vars = {x, y, z, w};
$figDir = FileNameJoin[{If[$InputFileName === "", NotebookDirectory[], DirectoryName[$InputFileName]], "figs"}];
If[! DirectoryQ[$figDir], CreateDirectory[$figDir]];
 (*Exporta con el nombre dado; ImageResolution 300 para el articulo.*)
saveFig[name_String, gr_] := Export[FileNameJoin[{$figDir, name <> ".png"}], gr, ImageResolution -> 300];
 (*Curvaturas simplificadas con la restriccion g = c.*)
curvs[g_, c_] := Module[{Z = Grad[g, vars]},
  <|"K" -> Simplify[K[Z, vars], g == c], "KM" -> Simplify[KM[Z, vars], g == c], "H" -> Simplify[H[Z, vars], g == c]|>];
 (*Un panel: solido g == c con la curvatura curv como quinta coordenada y color por curvatura, con leyenda. Requiere CurvaturePlot4D v3 (ColorFunction). El rango se recupera con Reap/Sow, sin variables globales.*)
panel[g_, c_, curv_, ranges_List, axes_, opts___] := Module[{gr, res, rng},
  {gr, res} = Reap[
    CurvaturePlot4D[g == c, curv,
     Sequence @@ Thread[{vars, ranges[[All, 1]], ranges[[All, 2]]}],
     ColorFunction -> "TemperatureMap", opts], "CurvRange"];
  rng = res[[1, 1]];
  Legended[
   Show[Graphics3D[Axes5D[axes,LabelStyle->Directive[24,FontFamily->"Times"]]], gr, Lighting -> "Neutral",
    PlotRange -> All, Boxed -> False, SphericalRegion -> True, ImageSize -> 600],
   BarLegend[{"TemperatureMap", rng}, LabelStyle -> Directive[FontSize -> 18]]]];

(* ---- 1. Figure 1: unit 3-sphere (K = KM = H = 1) ---- *)
g1 = x^2 + y^2 + z^2 + w^2;
c1 = curvs[g1, 1];  (*debe dar <|K->1, KM->1, H->1|>*)
 (*fig1a = Show[Graphics3D[Axes4D[2]], ImplicitPlot4D[g1 == 1, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, {w, -1, 1}], ImageSize -> 500];*)
fig1b = panel[g1, 1, c1["K"], {{-1, 1}, {-1, 1}, {-1, 1}, {-1, 1}}, {2,1,2,2,2}];
(*saveFig["fig1a_esfera_solido", fig1a];*) saveFig["fig1b_esfera_K", fig1b];
 (*Mirar cada figura por separado (no GraphicsRow) para evaluar el encuadre; los PNG exportados son los que cuentan.*)
fig1b

(* ---- 2. Figure 2: Lame x^4+y^4+z^4+w^4 = 1 (K, KM, H) ---- *)
g2 = x^4 + y^4 + z^4 + w^4;
c2 = curvs[g2, 1];
 (*Valores esperados en (1/2,1/2,1/2,(13/16)^(1/4)): K=0.709414, KM=0.797271, H=0.894003*)
N[c2 /. Thread[vars -> {1/2, 1/2, 1/2, (13/16)^(1/4)}]]
rg2 = {{-1, 1}, {-1, 1}, {-1, 1}, {-1, 1}};
fig2K = panel[g2, 1, c2["K"], rg2, {5, 2, 2, 2.5, 4}, MeshDepth -> 6, HeightScale -> 0.3];
fig2KM = panel[g2, 1, c2["KM"], rg2, {5, 2, 2, 2.5, 3}, MeshDepth -> 6, HeightScale -> 0.3];
fig2H = panel[g2, 1, c2["H"], rg2, {5, 2, 2, 2.5, 2.25}, MeshDepth -> 6, HeightScale -> 0.3];
saveFig["fig2a_lame_K", fig2K]; saveFig["fig2b_lame_KM", fig2KM]; saveFig["fig2c_lame_H", fig2H];
Column[{fig2K, fig2KM, fig2H}]

(* ---- 3. Figure 3: Scherk type e^w Cos[x] - Cos[y] + e^z = 0 ---- *)
(* At (Pi/2,0,0,0) the formula has a removable singularity (z4 = 0), hence Simplify in curvs. *)
g3 = E^w Cos[x] - Cos[y] + E^z;
c3 = curvs[g3, 0];
N[c3 /. Thread[vars -> {Pi/2, 0, 0, 0}]]  (*esperado {-0.176777, 0, 0.353553}*)
rg3 = {{-Pi/2, Pi/2}, {-Pi/2, Pi/2}, {-1, 1}, {-2, 2}};
fig3K = panel[g3, 0, c3["K"], rg3, {10,3,3,3,3}, HeightScale -> 3];
fig3KM = panel[g3, 0, c3["KM"], rg3, {10,3,3,3,3}, HeightScale -> 3];
fig3H = panel[g3, 0, c3["H"], rg3, {10,3,3,3,3}, HeightScale -> 3];
saveFig["fig3a_scherk_K", fig3K]; saveFig["fig3b_scherk_KM", fig3KM]; saveFig["fig3c_scherk_H", fig3H];
Column[{fig3K, fig3KM, fig3H}]
