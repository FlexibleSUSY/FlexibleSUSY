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

Get["utils/load-FlexibleSUSY.m"];
Start["SM"];
Needs["TestSuite`", "TestSuite.m"];

FlexibleSUSY`FSEigenstates = SARAH`EWSB;

topQuark = TreeMasses`GetSMTopQuarkMultiplet[];

TestEquality[topQuark, SARAH`TopQuark /. head_[_] :> head];

FlexibleSUSY`UseHiggs3LoopSplit = False;
FlexibleSUSY`UseMSSMYukawa2Loop = False;

Print["Testing QCD corrections to the top quark pole mass (MS-bar) ..."];

FlexibleSUSY`FSRenormalizationScheme = FlexibleSUSY`MSbar;

(* Mt/mt(mt) = 1 + 0.4244 as + 0.8345 as^2 + 2.375 as^3 + 8.49 as^4,
   arXiv:1502.01030.  The corrections enter the pole mass as
   Mt = mt (1 - qcd_1l - qcd_2l - qcd_3l - qcd_4l), so all signs are
   negative. *)
corrections = LoopMasses`Private`GetMtPoleQCDSelfEnergies[topQuark, mt] /. {
    SARAH`strongCoupling -> Sqrt[4 Pi], (* as = 1 *)
    mt -> 165, Global`currentScale -> 165
};

TestCloseRel[corrections[[1]], -0.4244, 10^-3];
TestCloseRel[corrections[[2]], -0.8345, 10^-3];
TestCloseRel[corrections[[3]], -2.375, 10^-3];
TestCloseRel[corrections[[4]], -8.49, 10^-2];

Print["Testing renormalization scale dependence of the top quark pole mass ..."];

(* The pole mass doesn't depend on the renormalization scale Q.  When it
   is calculated up to n loops from the running parameters at Q, the
   scale dependence must cancel against the beta functions up to O(k^n),
   k = 1/(4 Pi)^2, for any top quark mass and strong coupling. *)

smDir = FileNameJoin[{Directory[], "meta", "SM"}];

(* coefficients of k^n in beta(g3)/g3 and beta(mt)/mt in QCD (MS-bar, 6 flavours) *)
gammaG = Expand[Get[FileNameJoin[{smDir, "beta_g3.m"}]]/g3] /. {
    g1 -> 0, g2 -> 0, gt -> 0, gb -> 0, g\[Tau] -> 0, \[Lambda] -> 0
};

(* beta(mt)/mt = beta(yt)/yt, because the VEV doesn't run in QCD *)
Get[FileNameJoin[{smDir, "beta_gt_4L.m"}]];

gammaM = Expand[Expand[betayt/yt] /. {
    yt -> 0, yb -> 0, ytau -> 0, g1 -> 0, g2 -> 0, lambda -> 0
} //. {
    cf -> 4/3, ca -> 3, tr -> 1/2, dR -> 3, ng -> 8, nf -> 6,
    dFA4 -> 15/2, dFF4 -> 5/12,
    z3 -> Zeta[3], z4 -> Zeta[4], z5 -> Zeta[5], gs -> g3
}];
gammaM = Table[Coefficient[gammaM, h, n], {n, 4}];

(* n-loop coefficients must be numbers times g3^(2n) *)
TestEquality[
    And @@ Flatten @ Table[
        NumericQ[Simplify[gamma[[n]]/g3^(2 n)]],
        {gamma, {gammaG, gammaM}}, {n, 4}],
    True];

(* Mt/mt - 1 at 1, ..., 4 loops, as used in the generated code, as
   coefficients of k^n with l = Log[mt^2/Q^2] *)
GetMtOvermtCoefficients[scheme_] :=
    Block[{FlexibleSUSY`FSRenormalizationScheme = scheme},
          Expand[
              -LoopMasses`Private`GetMtPoleQCDSelfEnergies[topQuark, mt] (4 Pi)^(2 Range[4]) /. {
                  Log[mt^2/Global`currentScale^2] -> l,
                  SARAH`strongCoupling -> g3
              }
          ]
    ];

(* d log(Mt) / d log(Q) up to O(k^loops), multiplied by Mt/mt *)
GetScaleDependence[coeffs_, gM_, gG_, loops_] :=
    Module[{ratio = 1 + Sum[k^n coeffs[[n]], {n, loops}],
            bM = Sum[k^n gM[[n]], {n, loops}],
            bG = Sum[k^n gG[[n]], {n, loops}]},
           Expand @ Normal @ Series[
               ratio bM + D[ratio, g3] g3 bG + D[ratio, l] (2 bM - 2),
               {k, 0, loops}]
    ];

(* largest coefficient of the polynomial in k, g3 and l *)
MaxCoefficient[expr_] := Max[0, Abs[N[Flatten[{CoefficientList[expr, {k, g3, l}]}]]]];

mtCoefficients = GetMtOvermtCoefficients[FlexibleSUSY`MSbar];

(* no other mass or scale dependence is left *)
TestEquality[Complement[Variables[mtCoefficients], {g3, l}], {}];

(* analytic test: all coefficients vanish.  The single terms are
   O(10^5) at 4 loops. *)
Do[
    TestLowerThan[
        MaxCoefficient[GetScaleDependence[mtCoefficients, gammaM, gammaG, loops]],
        10^-6],
    {loops, 4}
];

(* the test is sensitive to the sign of each loop correction *)
Do[
    TestGreaterThan[
        MaxCoefficient[GetScaleDependence[
            MapAt[Minus, mtCoefficients, loops], gammaM, gammaG, loops]],
        1],
    {loops, 4}
];

(* the same in the DR-bar scheme up to 2 loops.  The 2-loop mass
   anomalous dimension follows from the MS-bar one with

     g3(MS-bar) = g3 (1 - k g3^2 CA/6),  mt(MS-bar) = mt (1 + k g3^2 CF),

   CA = 3, CF = 4/3; the beta function of g3 is the same up to 2 loops *)
drCoefficients = GetMtOvermtCoefficients[FlexibleSUSY`DRbar];

gammaMDR = {
    gammaM[[1]],
    gammaM[[2]] - g3^3/2 D[gammaM[[1]], g3] - 4/3 2 g3^2 gammaG[[1]]
};

Do[
    TestLowerThan[
        MaxCoefficient[GetScaleDependence[drCoefficients, gammaMDR, gammaG, loops]],
        10^-6],
    {loops, 2}
];

(* numeric test: the scale dependence of Mt decreases with each loop
   order, when g3 and mt run from Q = mt(mt) to mt/2 < Q < 2 mt *)
mtInput = 163;
gInput = Sqrt[4 Pi 0.1085];
kappa = N[1/(4 Pi)^2];

{gRun, mRun} = NDSolveValue[
    {
        g'[t] == g[t] Sum[kappa^n gammaG[[n]], {n, 4}] /. g3 -> g[t],
        m'[t] == m[t] Sum[kappa^n gammaM[[n]], {n, 4}] /. g3 -> g[t],
        g[0] == gInput, m[0] == mtInput
    },
    {g, m}, {t, -Log[2], Log[2]}, PrecisionGoal -> 10, AccuracyGoal -> 10
];

GetMt[loops_, t_] :=
    mRun[t] (1 + Sum[kappa^n mtCoefficients[[n]], {n, loops}]) /. {
        l -> 2 Log[mRun[t]/mtInput] - 2 t, g3 -> gRun[t]
    };

scaleVariation = Table[
    Max[#] - Min[#]& @ Table[GetMt[loops, t], {t, -Log[2], Log[2], Log[2]/10}],
    {loops, 0, 4}
];

Print["Variation of Mt for mt/2 < Q < 2 mt at 0, ..., 4 loops: ", scaleVariation, " GeV"];

Do[
    TestLowerThan[scaleVariation[[i + 1]], scaleVariation[[i]]],
    {i, 4}
];

Print["Testing that a 1-dimensional top quark gets the same corrections ..."];

(* bug: the 3- and 4-loop corrections had the wrong sign if the top
   quark multiplet was 1-dimensional *)
code = LoopMasses`Private`Do1DimFermion[
    topQuark, "M_tree", "", "", "", "p",
    CConversion`ScalarType[CConversion`complexScalarCType]];

TestEquality[
    StringContainsQ[code, LoopMasses`Private`CreateMtPoleQCDCorrections[topQuark, FlexibleSUSY`M[topQuark]]],
    True];
TestEquality[StringContainsQ[code, "- M_tree * (qcd_1l + qcd_2l + qcd_3l + qcd_4l)"], True];

Print["Testing QCD corrections to the top quark pole mass (DR-bar) ..."];

FlexibleSUSY`FSRenormalizationScheme = FlexibleSUSY`DRbar;

corrections = LoopMasses`Private`GetMtPoleQCDSelfEnergies[topQuark, mt] /. {
    SARAH`strongCoupling -> Sqrt[4 Pi], mt -> 165, Global`currentScale -> 165
};

(* 1-loop: 5/(3 Pi) *)
TestCloseRel[corrections[[1]], N[-5/(3 Pi)], 10^-10];
TestEquality[Negative[corrections[[2]]], True];
TestEquality[corrections[[{3, 4}]] == {0, 0}, True];

PrintTestSummary[];
