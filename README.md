# Curv4D

Wolfram Language (Mathematica) code to compute the **Gauss–Kronecker curvature K**, the **mean principal sectional curvature K_M** and the **mean curvature H** of an implicit solid `g(x,y,z,w) = c` in R⁴, and to draw the solid with the curvature as a **fifth coordinate** (projected R⁵ → R⁴ → R³) and colored by its value.

Companion code of the SoftwareX article *Curv4D: A Mathematica package for the symbolic computation and visualization of curvatures of implicit solids in $\mathbb{R}^4$* ([[article DOI]]). Archived release: [10.5281/zenodo.25148414]. License: MIT.

## Requirements

Mathematica 15.0 (developed and validated on 15.0.1, Windows 64-bit; earlier versions untested). No other dependency: the polygon-based `ImplicitPlot4D` of the package *4DPlots* is included (`4DPlots.m`).

## Quick start

```mathematica
Get["/path/to/Curv4D-repo/Curv4D.wl"]        (* also loads 4DPlots.m *)

g = x^4 + y^4 + z^4 + w^4;                    (* Lamé hypersurface g = 1 *)
Z = Grad[g, {x, y, z, w}];                    (* normal field *)
GC = Simplify[K[Z, {x, y, z, w}], g == 1];    (* Gauss–Kronecker curvature on g = 1 *)

(* the solid, projected to R^3 *)
Show[Graphics3D[Axes4D[2]], ImplicitPlot4D[g == 1, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, {w, -1, 1}]]

(* the curvature as a fifth coordinate, colored by its value *)
Show[Graphics3D[Axes5D[2]],
 CurvaturePlot4D[g == 1, GC, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, {w, -1, 1},
  MeshDepth -> 5, ColorFunction -> "TemperatureMap"]]
```

## Functions

| Function | Description |
|---|---|
| `K[Z, p]`, `KM[Z, p]`, `H[Z, p]` | Curvatures of the solid whose normal field is `Z` (use `p = {x,y,z,w}`). Option `NonZeroPD -> i` (1–4, default 4): component of `Z` used as denominator when building the tangent frame; it must not vanish (e.g. use `NonZeroPD -> 1` for cylinders `x²+y²+z²=1`). |
| `ImplicitPlot4D[g == c, {x,..}, {y,..}, {z,..}, {w,..}]` | Projection to R³ of the solid. Options `MeshDepth` (5), `BisectionTolerance` (0.01). |
| `CurvaturePlot4D[g == c, curv, {x,..}, {y,..}, {z,..}, {w,..}]` | The curvature `curv` as fifth coordinate. Options `MeshDepth` (5), `BisectionTolerance` (0.01), `NewtonSteps` (2), `ColorFunction` (`None`), `ColorRange` (`Automatic`), `HeightScale` (1). With a `ColorFunction` the range used is emitted by `Sow[{lo,hi}, "CurvRange"]`, so `Reap[CurvaturePlot4D[...], "CurvRange"]` recovers it for a legend. |
| `Axes4D[a]`, `Axes5D[a]` | Projected axes for `Show[Graphics3D[...], ...]` (`a` = length, or a list of lengths). |
| `DirDeriv`, `CovDeriv` | Directional and covariant derivative of a vector field. |
| `Bisection`, `Mesh4D`, `Interval4D`, `P`, `Q`, `M4`, `M5` | Building blocks (mesh, bisection, projections). |

**Conventions.** `Z = c·Grad[g]` with `c > 0` is the normal; for the unit 3-sphere with `Z = Grad[g]` the three curvatures are +1. `K` and `H` change sign under `Z → −Z`; `K_M` does not; all three are invariant under `Z → cZ`, `c > 0`.

## Reproducing the article

| File | Reproduces |
|---|---|
| `tests/Validation.wl` | Seven validation cases (S³, S²×ℝ, S¹×ℝ², S²×S¹, Lamé, ellipsoid, Scherk) against the eigenvalues of the projected Hessian, in 30-digit arithmetic. |
| `tests/NewtonErrorStudy.wl` | Effect of the Newton projection on the curvature error (random segments, and the edges of `Mesh4D`). |
| `tests/Timings.wl` | Hardware/software and timings by `MeshDepth` and `NewtonSteps`. |
| `tests/Test_RegionCurvature.wl` | The native `Region*Curvature` functions (Mathematica ≥ 14.3) fail on R⁴ implicit regions with `rdim3` (output in `tests/output_15.0.1.txt`). |
| `examples/Figures.wl` | Figures 1–3 (PNG in `examples/figs/`). |

Run each file in a fresh kernel (`wolframscript -file tests/Validation.wl`, or open it in a notebook saved in the same folder).

## Limitations

* The projections `M4` and `M5` are global matrices; redefine them to change the viewpoint.
* Mesh points come from bisection with tolerance `BisectionTolerance`; `NewtonSteps` projects them onto the solid before evaluating the curvature. The polygons are planar facets, not a smooth surface.
* `NonZeroPD` must name a nonzero component of `Z` at every evaluated point.

## Citation

See `CITATION.cff`. If you use `ImplicitPlot4D`, please also cite: L. A. Anto, A. M. Fiestas, E. J. Ojeda, R. Velezmoro, R. Ipanaqué, *A Mathematica package for plotting implicitly defined hypersurfaces in R⁴*, ICCSA 2020, LNCS 12250, 117–129, doi:10.1007/978-3-030-58802-1_9.
