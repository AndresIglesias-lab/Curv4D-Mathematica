(* ::Package:: *)
(* Prueba: las funciones nativas Region*Curvature (Mathematica 14.3+) en R^4. Resultado en Mathematica 15.0.1 (Windows): todas fallan con RegionXCurvature::rdim3 (se espera una region de dimension de inmersion 3); ver output_15.0.1.txt. Este archivo no necesita Curv4D. *)

$Version

(*1. 3-esfera unitaria en R^4, punto (1,0,0,0). Esperado con Curv4D: K = KM = H = 1 (normal exterior).*)
reg1 = ImplicitRegion[x^2 + y^2 + z^2 + w^2 == 1, {x, y, z, w}];
{RegionGaussianCurvature[reg1, {1, 0, 0, 0}], RegionMeanCurvature[reg1, {1, 0, 0, 0}],
 RegionMinCurvature[reg1, {1, 0, 0, 0}], RegionMaxCurvature[reg1, {1, 0, 0, 0}]}

(*2. Lame en R^4. Esperado con Curv4D: K = 0.709414, KM = 0.797271, H = 0.894003.*)
reg2 = ImplicitRegion[x^4 + y^4 + z^4 + w^4 == 1, {x, y, z, w}];
pt = N[{1/2, 1/2, 1/2, (13/16)^(1/4)}, 20];
{RegionGaussianCurvature[reg2, pt], RegionMeanCurvature[reg2, pt],
 RegionMinCurvature[reg2, pt], RegionMaxCurvature[reg2, pt]}

(*3. Para comparar: S^2 x R (curvaturas principales 1,1,0), punto (3/5,4/5,0,3/10). Esperado: K = 0, KM = 1/3, H = 2/3.*)
reg3 = ImplicitRegion[x^2 + y^2 + z^2 == 1, {x, y, z, w}];
{RegionGaussianCurvature[reg3, {3/5, 4/5, 0, 3/10}], RegionMeanCurvature[reg3, {3/5, 4/5, 0, 3/10}],
 RegionMinCurvature[reg3, {3/5, 4/5, 0, 3/10}], RegionMaxCurvature[reg3, {3/5, 4/5, 0, 3/10}]}
