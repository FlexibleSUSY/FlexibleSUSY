(* :Copyright:

   ====================================================================
   This file is part of FlexibleSUSY.

   FlexibleSUSY is free software: you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published
   by the Free Software Foundation, either version 3 of the License,
   or (at your option) any later version.

   FlexibleSUSY is distributed in the hope that it will be useful, but
   WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
   General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with FlexibleSUSY.  If not, see
   <http://www.gnu.org/licenses/>.
   ====================================================================

*)

Needs["TestSuite`", "TestSuite.m"];
Needs["THDMThresholds1L`", FileNameJoin[{Directory[], "meta", "THDM", "Thresholds_1L_full.m"}]];
Needs["THDMThresholds2LAtAs`", FileNameJoin[{Directory[], "meta", "THDM", "Thresholds_2L_AtAs.m"}]];
Get[FileNameJoin[{Directory[], "meta", "SM", "HSSUSY_corrections.m"}]];

(* quartic coupling of the light Higgs boson (V = lambda/2 |H|^4) if
   the other Higgs bosons are heavy, arxiv:1508.00576 *)
lightHiggs[lam_List] := With[{s = Sin[ArcTan[tb]], c = Cos[ArcTan[tb]]},
    c^4 lam[[1]] + s^4 lam[[2]] + 2 s^2 c^2 (lam[[3]] + lam[[4]] + lam[[5]])
    + 4 c^3 s lam[[6]] + 4 s^3 c lam[[7]]
];

(* ytSM = yt sinb *)
light2L[opts___] := Simplify[
    lightHiggs[GetTHDMThresholds2LAtAs[ytSM/Sin[ArcTan[tb]], g3, (x + m/tb) MS,
                                       m MS, MS, tb, opts]]/(ytSM^4 g3^2/(4 Pi)^4)
];

Print["testing 1-loop corrections O(yt^4) used in the 2-loop ones ..."];

stopsOnly = {
    gY -> 0, g2 -> 0,
    Yd[__] :> 0, Ye[__] :> 0, Td[__] :> 0, Te[__] :> 0,
    Yu[i_, j_] :> 0 /; i < 3 || j < 3,
    Tu[i_, j_] :> 0 /; i < 3 || j < 3,
    Yu[3, 3] -> yt, Tu[3, 3] -> a MS yt,
    (msq | msu | msd | msl | mse)[_] :> MS,
    M1 -> MS, M2 -> MS, Mu -> m MS, Q -> MS,
    Conjugate[p_] :> p, Abs[p_] :> p, Re[p_] :> p
};

lambda1L = GetTHDMThresholds1L[loopOrder -> {0, 1}] //. stopsOnly //.
    GetTHDMThresholds1LLoopFunctions[];

(* terms from h_t^4 = yt^4 (1 + 16/3 g3^2/(4 Pi)^2 Xt/MS); the only ones
   that depend on tanb *)
shift = GetTHDMThresholds2LAtAs[yt, g3, a MS, m MS, MS, tb] -
        GetTHDMThresholds2LAtAs[yt, g3, a MS, m MS, MS, Infinity];

TestEquality[
    Simplify[shift + 16/3 g3^2/(4 Pi)^2 m/tb lambda1L],
    Table[0, {7}]
];

Print["testing 2-loop corrections in the limit of heavy Higgs bosons ..."];

(* [1407.4081] Eq. (36) *)
hssusy = Simplify[
    lambda2LPhiHSSAlphaTAlphaSDegenerate/(ytSM^4 g3^2/(4 Pi)^4) //.
    { Yu[3,3] -> ytSM, signM3 -> 1, xt -> x SCALE }
];

TestEquality[Simplify[light2L[] - hssusy], 0];

(* [1508.00576] Eq. (58), in terms of the MSSM top Yukawa coupling and of
   Xt in the MS-bar scheme:
   Xt(MS-bar) = Xt(DR-bar) (1 - 4/3 g3^2/(4 Pi)^2) *)
lambda1LLight = 6 x^2 (1 - x^2/12);
schemeShift = -4/3 x D[lambda1LLight, x];

TestEquality[
    Simplify[light2L[] - 16/3 x lambda1LLight - schemeShift
             - 16 (-2 x + x^3/3 - x^4/12)],
    0
];

Print["testing 2-loop corrections with a light gluino ..."];

(* [1407.4081] Eq. (35) *)
TestEquality[
    Simplify[light2L[lightGluino -> True] + 8 (3 - 2 x^2 + x^4/6)],
    0
];

(* limit M3 -> 0 of the correction for a heavy gluino *)
lightM3[xt_] := N[
    lambda2LPhiHSSAlphaTAlphaSX1X2Degenerate/(Yu[3,3]^4 g3^2/(4 Pi)^4) //. {
        msq2[3,3] -> 1, msu2[3,3] -> 1, SCALE -> 1, M3Input -> 10^-8,
        MuInput -> 0, AtInput -> xt
    }, 30];

TestCloseRel[lightM3[#], N[light2L[lightGluino -> True] /. x -> #, 30], 10^-6]& /@
    {-2, 1/2, 1, 2};

Print["testing lambda_i against the potential of the Higgs doublets ..."];

(* complex doublets, given by their real and imaginary parts *)
H1 = {p1 + I q1, r1 + I s1};
H2 = {p2 + I q2, r2 + I s2};
w  = a H2 - m H1;

(* p^+ q *)
dot[p_, q_] := ComplexExpand[Conjugate[p]] . q;
re[z_] := ComplexExpand[Re[z]];
abs2[z_] := ComplexExpand[Re[z]^2 + Im[z]^2];

(* potential that gives lambda = Sum[c[[n + 1]] x^n, {n, 0, 4}] for one
   light doublet, w = x H2 *)
potential[c_List] := 1/2 (
    c[[1]] dot[H2, H2]^2
    + c[[2]] dot[H2, H2] re[dot[H2, w]]
    + c[[3]]/2 (dot[H2, H2] dot[w, w] + abs2[dot[H2, w]])
    + c[[4]] dot[w, w] re[dot[H2, w]]
    + c[[5]] dot[w, w]^2
);

potential2HDM[l_List] := (
    l[[1]]/2 dot[H1, H1]^2 + l[[2]]/2 dot[H2, H2]^2
    + l[[3]] dot[H1, H1] dot[H2, H2] + l[[4]] abs2[dot[H1, H2]]
    + l[[5]] re[dot[H1, H2]^2]
    + 2 (l[[6]] dot[H1, H1] + l[[7]] dot[H2, H2]) re[dot[H1, H2]]
);

(* tanb = Infinity removes the terms from the relation between the top
   Yukawa couplings that depend on mu/tanb *)
lambda2L[opts___] :=
    GetTHDMThresholds2LAtAs[1, 4 Pi, a, m, 1, Infinity, opts] (4 Pi)^2;

(* the terms from h_t = yt / (1 - 4/3 g3^2/(4 Pi)^2 Xt/MS) are of
   the form (At - mu/tanb) lambda1L *)
ytShift = 16/3 a (lambda1L /. yt -> 1) (4 Pi)^2;

TestEquality[
    Expand[potential[PadRight[
               CoefficientList[hssusy - 16/3 x lambda1LLight, x], 5]]
           - potential2HDM[lambda2L[] - ytShift]],
    0
];

TestEquality[
    Expand[potential[{-24, 0, 16, 0, -4/3}]
           - potential2HDM[lambda2L[lightGluino -> True]]],
    0
];

PrintTestSummary[];
