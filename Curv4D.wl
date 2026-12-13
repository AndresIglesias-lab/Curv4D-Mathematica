(* Curv4D.wl -- curvatures K (Gauss-Kronecker), KM (mean principal sectional) and H (mean) of implicit
   3-manifolds g = c in R^4, and CurvaturePlot4D (curvature as a fifth coordinate, projected R^5 -> R^4 -> R^3).
   Part of the Curv4D repository (https://[[REPO-URL]]).  Code: Cristhian N. Aldana-Yarlequé, Andrés Iglesias-Prieto and Robert Ipanaqué-Chero. License: MIT.

   Usage:  Get["Curv4D.wl"]     (loads 4DPlots.m from the same folder if needed)
   Conventions: Z = c Grad[g] (c > 0) is the normal field; for the unit 3-sphere with Z = Grad[g] the three curvatures
   are +1 (outward normal). K and H change sign with Z -> -Z; KM does not; all three are invariant under Z -> c Z, c > 0.
   Formulas: Theorem 2.1 of the article (V x W x U = Z, A(X) = D_X (Z/|Z|)).

   Differences with the thesis notebook:
    (1) The subscript notations (v)_(p)[f] and (nabla)_(v)_(p)[W] are now the ASCII names DirDeriv[v,p][f,vars] and
        CovDeriv[v,p][W,vars] (same definitions), so the file can be read as plain text.
    (2) The four-case table for NonZeroPD, repeated in K, KM and H, is the single function tangentFrame (same vectors).
    (3) CurvaturePlot4D is the version with MeshDepth, BisectionTolerance, NewtonSteps, ColorFunction, ColorRange, HeightScale. *)

If[! ValueQ[M5],
  Get[FileNameJoin[{If[$InputFileName === "", NotebookDirectory[], DirectoryName[$InputFileName]], "4DPlots.m"}]]];

(* ---------------- Directional and covariant derivatives ---------------- *)
(* DirDeriv[v,p][f,vars] = v . (Grad f)(p). *)
DirDeriv[v_?VectorQ, p_?VectorQ][f_, vars_: {x, y, z, w}] :=
  v . (Grad[f, vars] /. MapThread[Rule, {vars, p}]) /;
   Dimensions[v] == Dimensions[p] == Dimensions[vars]

(* CovDeriv[v,p][W,vars] = componentwise derivative of the vector field W along v at p (flat connection of R^4). *)
CovDeriv[v_?VectorQ, p_?VectorQ][W_?VectorQ, vars_: {x, y, z, w}] :=
  Map[DirDeriv[v, p][#, vars] &, W] /;
   Dimensions[v] == Dimensions[p] == Dimensions[vars]

(* ---------------- Tangent frame {V, W, U} of the solid ---------------- *)
(* NonZeroPD = i: the i-th component of Z is the one used as denominator (it must be nonzero). Default 4. *)
tangentFrame::bad = "NonZeroPD must be 1, 2, 3 or 4; got `1`.";
tangentFrame[Z_List, nzpd_] := Module[{z1, z2, z3, z4},
  {z1, z2, z3, z4} = Z;
  Switch[nzpd,
   1, {{-z2/z1, 1, 0, 0}, {-z3/z1, 0, 1, 0}, {z4, 0, 0, -z1}},
   2, {{1, -z1/z2, 0, 0}, {0, -z3/z2, 1, 0}, {0, -z4, 0, z2}},
   3, {{1, 0, -z1/z3, 0}, {0, 1, -z2/z3, 0}, {0, 0, z4, -z3}},
   4, {{1, 0, 0, -z1/z4}, {0, 1, 0, -z2/z4}, {0, 0, z4, -z3}},
   _, Message[tangentFrame::bad, nzpd]; $Failed]]

(* ---------------- Curvatures (Theorem 2.1) ---------------- *)
(* K: Gauss-Kronecker.  K = Z . (D_V Z x D_W Z x D_U Z) / |Z|^5 *)
K[Z_, p_, OptionsPattern[{NonZeroPD -> 4}]] :=
  Module[{V, W, U},
   {V, W, U} = tangentFrame[Z, OptionValue[NonZeroPD]];
   Z . Cross[CovDeriv[V, p][Z], CovDeriv[W, p][Z], CovDeriv[U, p][Z]]/Sqrt[Z . Z]^5]

(* KM: mean principal sectional curvature.  KM = Z . (D_V Z x D_W Z x U + D_V Z x W x D_U Z + V x D_W Z x D_U Z) / (3 |Z|^4) *)
KM[Z_, p_, OptionsPattern[{NonZeroPD -> 4}]] :=
  Module[{V, W, U},
   {V, W, U} = tangentFrame[Z, OptionValue[NonZeroPD]];
   Z . (Cross[CovDeriv[V, p][Z], CovDeriv[W, p][Z], U] +
       Cross[CovDeriv[V, p][Z], W, CovDeriv[U, p][Z]] +
       Cross[V, CovDeriv[W, p][Z], CovDeriv[U, p][Z]])/(3 Sqrt[Z . Z]^4)]

(* H: mean curvature.  H = Z . (D_V Z x W x U + V x D_W Z x U + V x W x D_U Z) / (3 |Z|^3) *)
H[Z_, p_, OptionsPattern[{NonZeroPD -> 4}]] :=
  Module[{V, W, U},
   {V, W, U} = tangentFrame[Z, OptionValue[NonZeroPD]];
   Z . (Cross[CovDeriv[V, p][Z], W, U] + Cross[V, CovDeriv[W, p][Z], U] +
       Cross[V, W, CovDeriv[U, p][Z]])/(3 Sqrt[Z . Z]^3)]

(* ---------------- Curvature as a fifth coordinate ---------------- *)
(* CurvaturePlot4D[g == c, curv, {x,xmin,xmax}, {y,..}, {z,..}, {w,..}, options]
   Options: MeshDepth (5), BisectionTolerance (0.01), NewtonSteps (2), ColorFunction (None), ColorRange (Automatic), HeightScale (1).
   With a ColorFunction the range used is emitted with Sow[{lo,hi}, "CurvRange"]: Reap[CurvaturePlot4D[...], "CurvRange"]. *)
Options[CurvaturePlot4D] = {MeshDepth -> 5, BisectionTolerance -> 0.01, NewtonSteps -> 2,
   ColorFunction -> None, ColorRange -> Automatic, HeightScale -> 1};

CurvaturePlot4D[left_ == right_, curv_, {x_, xmin_, xmax_}, {y_, ymin_, ymax_},
   {z_, zmin_, zmax_}, {w_, wmin_, wmax_}, OptionsPattern[]] :=
  Module[{depth = OptionValue[MeshDepth], tol = OptionValue[BisectionTolerance],
    steps = OptionValue[NewtonSteps], cfOpt = OptionValue[ColorFunction],
    crange = OptionValue[ColorRange], hs = OptionValue[HeightScale], f, gr, projPt, pointOf, ss, aux, vals, lo, hi, colorOf},
   f = Function[{x, y, z, w}, left - right];
   gr = Function[{x, y, z, w}, Evaluate[Grad[left - right, {x, y, z, w}]]];
   (*Proyeccion de Newton sobre M; si el gradiente es casi nulo se deja el punto.*)
   projPt[p_] := Module[{q = p, gv, n2},
     Do[gv = gr @@ q; n2 = gv . gv;
      If[n2 < 10^-12, Break[]];
      q = q - (f @@ q)/n2 gv, {steps}];
     q];
   (*Devuelve {punto en R^3, valor de la curvatura}. HeightScale multiplica SOLO la coordenada geometrica de la quinta dimension (para que curvaturas grandes o pequenas se vean); el color usa siempre el valor real. Con HeightScale -> 1 es exactamente la imagen Psi_kappa de la tesis.*)
   pointOf[p_] := Module[{q = projPt[p], c},
     c = curv /. {x -> q[[1]], y -> q[[2]], z -> q[[3]], w -> q[[4]]};
     {P[Q[Append[q, hs c]]], c}];
   ss = Mesh4D[xmin, xmax, depth, ymin, ymax, depth, zmin, zmax, depth, wmin, wmax, depth] /.
          {l_?VectorQ, r_?VectorQ} :> Which[f @@ l == 0, l, f @@ r == 0, r,
            f @@ l f @@ r < 0, Bisection[left - right, {x, y, z, w}, l, r, tol],
            True, Nothing] /.
         Polyhedron[pts_] :> Polygon[DeleteDuplicates[pts]] /.
        Polygon[{}] | Polygon[{{a_, b_, c_, d_}}] |
          Polygon[{{a_, b_, c_, d_}, {e_, f_, g_, d_}}] :> Nothing /.
       Polygon[pts_] :> (aux = Last[FindShortestTour[pts]];
         With[{pr = pointOf /@ Part[pts, aux]},
          Polygon[pr[[All, 1]], VertexColors -> pr[[All, 2]]]]);
   (*Rango de curvatura (solo valores reales).*)
   vals = Select[Flatten[Cases[ss, Polygon[_, VertexColors -> v_] :> v, Infinity]],
     Internal`RealValuedNumericQ];
   {lo, hi} = If[crange === Automatic, If[vals === {}, {0, 1}, {Min[vals], Max[vals]}], crange];
   If[lo == hi, {lo, hi} = {lo - 1/2, hi + 1/2}];
   Sow[{lo, hi}, "CurvRange"];
   If[cfOpt === None,
    Graphics3D[{Yellow, EdgeForm[Gray], Opacity[0.1],
      ss /. Polygon[p_, VertexColors -> _] :> Polygon[p]}],
    colorOf = If[StringQ[cfOpt], ColorData[cfOpt], cfOpt];
    Graphics3D[{EdgeForm[{Thin, GrayLevel[0.35, 0.35]}], Opacity[0.9],
      ss /. Polygon[p_, VertexColors -> v_] :>
        Polygon[p, VertexColors -> (If[Internal`RealValuedNumericQ[#],
              colorOf[Clip[Rescale[#, {lo, hi}], {0, 1}]], GrayLevel[0.5]] & /@ v)]}]]];
