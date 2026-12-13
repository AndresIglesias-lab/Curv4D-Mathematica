(* 4DPlots.m -- projected plots of implicit solids in R^4 (polygon-based version).
   Part of the Curv4D repository (https://[[REPO-URL]]).
   Code: Cristhian N. Aldana-Yarlequé, Andrés Iglesias-Prieto and Robert Ipanaqué-Chero. Package 4DPlots (command ImplicitPlot4D): L. A. Anto, A. M. Fiestas, E. J. Ojeda, R. Velezmoro, R. Ipanaque,
   ICCSA 2020, LNCS 12250, 117-129, doi:10.1007/978-3-030-58802-1_9. This file collects the functions of that package
   needed by Curv4D (the wireframe-only early version was never published; the polygon version is the one of the paper).

   Usage:  Get["4DPlots.m"]
   Provides: Axes4D, Axes5D, Bisection, Interval4D, Mesh4D, mesh4D, ImplicitPlot4D, and the global matrices M4, M5
             with the projections P: R^4 -> R^3 and Q: R^5 -> R^4.

   Differences with the thesis notebook (everything else is verbatim):
    (1) ImplicitPlot4D takes the options MeshDepth (default 5) and BisectionTolerance (default 0.01),
        which before were the constants d = 5 and 0.01; the defaults reproduce the previous behaviour.
    (2) The auxiliary vectors i, j, k, l, m (and the overscripted e-bar names) are no longer global symbols:
        M4 and M5 are defined directly with the same values.
    (3) Plain-ASCII comments added. *)



(* ---------------- Projections ---------------- *)

(* P: R^4 -> R^3 (rows of M4) and Q: R^5 -> R^4 (rows of M5). M4 and M5 are global: redefine them to change the view. *)

M4 = {{-1/Sqrt[3], -1/Sqrt[3], -1/Sqrt[3]}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};

P[{p1_, p2_, p3_, p4_}] := {p1, p2, p3, p4} . M4

M5 = Normalize /@ {{-1/2, -1/2, -1/2, -1/2}, {1, 1, 0, 0}, {0, 1, 1, 0}, {0, 1, 0, 1}, {0, 0, 0, 1}};

Q[{p1_, p2_, p3_, p4_, p5_}] := {p1, p2, p3, p4, p5} . M5

(* ---------------- Projected axes ---------------- *)

axes4d[{a1_,a2_,a3_,a4_},OptionsPattern[{AxesLabel->{"\<\!\(\*OverscriptBox[\(x\), \(_\)]\)\>","\<\!\(\*OverscriptBox[\(y\), \(_\)]\)\>","\<\!\(\*OverscriptBox[\(z\), \(_\)]\)\>","\<\!\(\*OverscriptBox[\(\[Xi]\), \(_\)]\)\>"},
AxesStyle->Directive[Black],LabelStyle->Directive[16,FontFamily->"\<Times\>"]}]]:=
Module[{al,as,ls},
{al,as,ls}={OptionValue[AxesLabel],OptionValue[AxesStyle],OptionValue[LabelStyle]};
{MapThread[Text[Style[#1,ls],#2]&,
{al/.(False|None):>{"\<\>","\<\>","\<\>","\<\>"},{a1,a2,a3,a4} M4}],
as,MapThread[Line[{{0,0,0},#1 #2}]&,{{a1,a2,a3,a4},M4}]}
]


axes4d[a_,Op___]:=axes4d[{a,a,a,a},Op]

Unprotect[Graphics3D];



Graphics3D[gr_?(!FreeQ[#,Axes4D[___]]&),Ops___]:=
Graphics3D[gr/.Axes4D[vects__]\[RuleDelayed] axes4d[vects],Ops]



Protect[Graphics3D];



Format[Axes4D[al_,Ops___]]:=
SequenceForm["\<{{Text[Style[...,Directive[...]]],...},{Directive[...],Line[...],...}}\>"]

axes5d[{a1_,a2_,a3_,a4_,a5_},OptionsPattern[{AxesLabel->{"\<\!\(\*OverscriptBox[\(x\), \(_\)]\)\>","\<\!\(\*OverscriptBox[\(y\), \(_\)]\)\>","\<\!\(\*OverscriptBox[\(z\), \(_\)]\)\>","\<\!\(\*OverscriptBox[\(\[Xi]\), \(_\)]\)\>","\<\!\(\*OverscriptBox[\(\[Psi]\), \(_\)]\)\>"},
AxesStyle->Directive[Black],LabelStyle->Directive[16,FontFamily->"\<Times\>"]}]]:=
Module[{al,as,ls},
{al,as,ls}={OptionValue[AxesLabel],OptionValue[AxesStyle],OptionValue[LabelStyle]};
{MapThread[Text[Style[#1,ls],P[#2]]&,
{al/.(False|None):>{"\<\>","\<\>","\<\>","\<\>","\<\>"},{a1,a2,a3,a4,a5} M5}],
as,MapThread[Line[{{0,0,0},P[#1 #2]}]&,{{a1,a2,a3,a4,a5},M5}]}
]


axes5d[a_,Op___]:=axes5d[{a,a,a,a,a},Op]

Unprotect[Graphics3D];



Graphics3D[gr_?(!FreeQ[#,Axes5D[___]]&),Ops___]:=
Graphics3D[gr/.Axes5D[vects__]\[RuleDelayed] axes5d[vects],Ops]



Protect[Graphics3D];



Format[Axes5D[al_,Ops___]]:=
SequenceForm["\<{{Text[Style[...,Directive[...]]],...},{Directive[...],Line[...],...}}\>"]

(* ---------------- Implicit solids ---------------- *)

(* Bisection on a segment [a,b] with f(a) f(b) < 0; stops when |f| < TOL or the half-length < TOL. *)

Bisection[fun_,var_?VectorQ,a_?VectorQ,b_?VectorQ,TOL_]:=Module[{f=Function[var,fun],A=a,B=b,FA,p,FP},FA=f@@a;
While[0.5 Norm[B-A]>=TOL,p=0.5 (A+B);
FP=f@@p;
If[FP==0||Abs[FP]<TOL,Return[p];Break];
If[FA FP>0,A=p;FA=FP,B=p];];
p]

(* Interval4D: the 8 cubic cells (3-faces) of a 4-dimensional box, as Polyhedron objects. *)

Interval4D[{a_,b_},{c_,d_},{e_,f_},{g_,h_}]:={Polyhedron[Part[Tuples[{{a,b},{c,d},{e,f},{g,h}}],#]&/@{{1,2},{1,3},{1,5},{2,4},{2,6},{3,4},{3,7},{4,8},{5,6},{5,7},{6,8},{7,8}}],Polyhedron[Part[Tuples[{{a,b},{c,d},{e,f},{g,h}}],#]&/@{{9,10},{9,11},{9,13},{10,12},{10,14},{11,12},{11,15},{12,16},{13,14},{13,15},{14,16},{15,16}}],Polyhedron[Part[Tuples[{{a,b},{c,d},{e,f},{g,h}}],#]&/@{{1,2},{1,5},{1,9},{2,6},{2,10},{5,6},{5,13},{6,14},{9,10},{9,13},{10,14},{13,14}}],Polyhedron[Part[Tuples[{{a,b},{c,d},{e,f},{g,h}}],#]&/@{{3,4},{3,7},{3,11},{4,8},{4,12},{7,8},{7,15},{8,16},{11,12},{11,15},{12,16},{15,16}}],Polyhedron[Part[Tuples[{{a,b},{c,d},{e,f},{g,h}}],#]&/@{{2,4},{2,6},{2,10},{4,8},{4,12},{6,8},{6,14},{8,16},{10,12},{10,14},{12,16},{14,16}}],Polyhedron[Part[Tuples[{{a,b},{c,d},{e,f},{g,h}}],#]&/@{{1,3},{1,5},{1,9},{3,7},{3,11},{5,7},{5,13},{7,15},{9,11},{9,13},{11,15},{13,15}}],Polyhedron[Part[Tuples[{{a,b},{c,d},{e,f},{g,h}}],#]&/@{{5,6},{5,7},{5,13},{6,8},{6,14},{7,8},{7,15},{8,16},{13,14},{13,15},{14,16},{15,16}}],Polyhedron[Part[Tuples[{{a,b},{c,d},{e,f},{g,h}}],#]&/@{{1,2},{1,3},{1,9},{2,4},{2,10},{3,4},{3,11},{4,12},{9,10},{9,11},{10,12},{11,12}}]}

Mesh4D[a_,b_,n_,c_,d_,m_,e_,f_,l_,g_,h_,k_]:=Flatten[Outer[Interval4D,Partition[Subdivide[a,b,n],2,1],Partition[Subdivide[c,d,m],2,1],Partition[Subdivide[e,f,l],2,1],Partition[Subdivide[g,h,k],2,1],1]]

mesh4D[a_,b_,n_,c_,d_,m_,e_,f_,l_,g_,h_,k_]:=Mesh4D[a,b,n,c,d,m,e,f,l,g,h,k]/.
Polyhedron:>Line

Options[ImplicitPlot4D] = {MeshDepth -> 5, BisectionTolerance -> 0.01};

ImplicitPlot4D[left_==right_,{x_,xmin_,xmax_},{y_,ymin_,ymax_},{z_,zmin_,zmax_},{w_,wmin_,wmax_},OptionsPattern[]]:=Module[{d=OptionValue[MeshDepth],tol=OptionValue[BisectionTolerance],f,ss,aux},f=Function[{x,y,z,w},left-right];
ss=Mesh4D[xmin,xmax,d,ymin,ymax,d,zmin,zmax,d,wmin,wmax,d]/.
{l_?VectorQ,r_?VectorQ}:>Which[f@@l==0,l,f@@r==0,r,f@@l f@@r<0,Bisection[left-right,{x,y,z,w},l,r,tol],True,Nothing]/.
Polyhedron[pts_]:>Polygon[DeleteDuplicates[pts]]/.
Polygon[{}]|Polygon[{{a_,b_,c_,d_}}]|Polygon[{{a_,b_,c_,d_},{e_,f_,g_,d_}}]:>Nothing/.
Polygon[pts_]:>(aux=Last[FindShortestTour[pts]];
Polygon[P/@Part[pts,aux]]);
Graphics3D[{Yellow,EdgeForm[Gray],Opacity[0.1],ss}]]

