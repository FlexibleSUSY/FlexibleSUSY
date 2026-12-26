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

(* [1508.00576] Eq. (58) *)
TestEquality[
    Simplify[light2L[] - 16/3 x 6 x^2 (1 - x^2/12) - 16 (-2 x + x^3/3 - x^4/12)],
    0
];

(* [1407.4081] Eq. (36) *)
hssusy = Simplify[
    lambda2LPhiHSSAlphaTAlphaSDegenerate/(ytSM^4 g3^2/(4 Pi)^4) //.
    { Yu[3,3] -> ytSM, signM3 -> 1, xt -> x SCALE }
];

(* The parameters of [1508.00576] are given in the MS-bar scheme, the
   ones of [1407.4081] in the DR-bar scheme:
   Xt(MS-bar) = Xt(DR-bar) (1 - 4/3 g3^2/(4 Pi)^2) *)
schemeShift = -4/3 x D[6 x^2 (1 - x^2/12), x];

TestEquality[Simplify[light2L[] + schemeShift - hssusy], 0];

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

(* lambda_i from the potential of the Higgs doublets *)
dot[p_, q_] := p[[1]] q[[1]] + p[[2]] q[[2]];
H1 = {p1, r1};
H2 = {p2, r2};
w  = a H2 - m H1;

potential = 1/2 (- 24 dot[H2, H2]^2
                 + 8 dot[H2, H2] dot[w, w] + 8 dot[H2, w]^2
                 - 4/3 dot[w, w]^2);

lam = GetTHDMThresholds2LAtAs[1, 4 Pi, a, m, 1, tb, lightGluino -> True] (4 Pi)^2;

TestEquality[
    Expand[
        potential - (
            lam[[1]]/2 dot[H1, H1]^2 + lam[[2]]/2 dot[H2, H2]^2
            + lam[[3]] dot[H1, H1] dot[H2, H2]
            + (lam[[4]] + lam[[5]]) dot[H1, H2]^2
            + 2 (lam[[6]] dot[H1, H1] + lam[[7]] dot[H2, H2]) dot[H1, H2]
        )
    ],
    0
];

PrintTestSummary[];
