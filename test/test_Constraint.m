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
Needs["Constraint`", "Constraint.m"];

BeginPackage["FlexibleSUSY`"];
BETA;
EndPackage[];

Parameters`SetInputParameters[{g0, m0}];
Parameters`SetModelParameters[{g1, g2, Yu, Yd}];
Parameters`SetOutputParameters[{VZ, Se}];
Constraint`SetBetaFunctions[
    { BetaFunction`BetaFunction[g1, CConversion`ScalarType["double"], 2 g1],
      BetaFunction`BetaFunction[g2, CConversion`ScalarType["double"], 3 g2],
      BetaFunction`BetaFunction[Yu[i1,i2], CConversion`MatrixType["DoubleMatrix", 3, 3], 4 Yu],
      BetaFunction`BetaFunction[Yd[i1,i2], CConversion`MatrixType["DoubleMatrix", 3, 3], 5 Yd]
    }];

Print["testing GetListOfIndexedParameters[] ..."];

TestEquality[Constraint`Private`GetListOfIndexedParameters[],
             {g1, g2,
              Yu[1,1], Yu[1,2], Yu[1,3],
              Yu[2,1], Yu[2,2], Yu[2,3],
              Yu[3,1], Yu[3,2], Yu[3,3],
              Yd[1,1], Yd[1,2], Yd[1,3],
              Yd[2,1], Yd[2,2], Yd[2,3],
              Yd[3,1], Yd[3,2], Yd[3,3]
             }];

Print["testing CalculateScaleFromExpr[] ..."];

TestEquality[Constraint`Private`CalculateScaleFromExprSymb[1 == 1],
             currentScale
            ];

TestEquality[Constraint`Private`CalculateScaleFromExprSymb[1 == 2],
             Null
            ];

TestEquality[Constraint`Private`CalculateScaleFromExprSymb[g1 == g2],
             currentScale*E^((-g1 + g2)/(BETA[g1] - BETA[g2]))
            ];

TestEquality[Constraint`Private`CalculateScaleFromExprSymb[g1 == 2 g2],
             Simplify[currentScale*E^((-g1 + 2*g2)/(BETA[g1] - 2*BETA[g2]))]
            ];

TestEquality[Constraint`Private`CalculateScaleFromExprSymb[g1 == g2^2],
             Simplify[currentScale*E^((-g1 + g2^2)/(BETA[g1] - 2*g2*BETA[g2]))]
            ];

TestEquality[Constraint`Private`CalculateScaleFromExprSymb[g1 == Yu[3,3]],
             Simplify[currentScale*E^((-g1 + Yu[3,3])/(BETA[g1] - BETA[Yu[3,3]]))]
            ];

TestEquality[Constraint`Private`CalculateScaleFromExprSymb[g1 == g2 Yu[3,3]],
             Simplify[currentScale*E^((-g1 + g2 Yu[3,3])/(BETA[g1] - g2 BETA[Yu[3,3]] - Yu[3,3] BETA[g2]))]
            ];

TestEquality[Constraint`Private`CalculateScaleFromExprSymb[Yd[3,3] == Yu[3,3]],
             Simplify[currentScale*E^((-Yd[3,3] + Yu[3,3])/(BETA[Yd[3,3]] - BETA[Yu[3,3]]))]
            ];

TestEquality[Simplify[Constraint`Private`CalculateScaleFromExprSymb[Sqrt[g1] == g2] -
                      currentScale/E^((-Sqrt[g1] + g2)/(-BETA[g1]/(2 Sqrt[g1]) + BETA[g2]))],
             0
            ];

TestEquality[Constraint`Private`CalculateScaleFromExprSymb[g1 == 2],
             FullSimplify[currentScale*E^((-g1 + 2)/(BETA[g1]))]
            ];

TestEquality[Constraint`Private`CalculateScaleFromExprSymb[g1 == MZ],
             FullSimplify[currentScale*E^((-g1 + MZ)/(BETA[g1]))]
            ];

SARAH`UpYukawa = Yu;
SARAH`DownYukawa = Yd;

Print["testing GetYukawaFromDRbarMasses[] ..."];

TestEquality[Constraint`Private`GetYukawaFromDRbarMasses[{Yu[3,3], Sqrt[2] upQuarksDRbar[3,3] / vu}], Yu];
TestEquality[Constraint`Private`GetYukawaFromDRbarMasses[{Yu, Automatic}], Yu];
TestEquality[Constraint`Private`GetYukawaFromDRbarMasses[{Yd[3,3], Sqrt[2] downQuarksDRbar[3,3] / vd}], Yd];
TestEquality[Constraint`Private`GetYukawaFromDRbarMasses[{Yu[3,3], g1}], None];
TestEquality[Constraint`Private`GetYukawaFromDRbarMasses[{g1, Sqrt[2] upQuarksDRbar[3,3] / vu}], None];
TestEquality[Constraint`Private`GetYukawaFromDRbarMasses[{g1, g0}], None];

Print["testing RemoveRepeatedYukawaSettings[] ..."];

(* only the first of consecutive settings of the same Yukawa matrix from
   the DR-bar masses is kept; separated settings and other repeated settings
   are kept *)
TestEquality[Constraint`Private`RemoveRepeatedYukawaSettings[
                {{Yu[1,1], upQuarksDRbar[1,1]}, {Yu[2,2], upQuarksDRbar[2,2]}, {g1, g0},
                 {g1, g0}, {Yu[3,3], upQuarksDRbar[3,3]}, {Yd[3,3], downQuarksDRbar[3,3]},
                 {Yd, Automatic}, {Yu[1,1], g1}, {Yu[2,2], g1}}],
             {{Yu[1,1], upQuarksDRbar[1,1]}, {g1, g0}, {g1, g0}, {Yu[3,3], upQuarksDRbar[3,3]},
              {Yd[3,3], downQuarksDRbar[3,3]}, {Yu[1,1], g1}, {Yu[2,2], g1}}
            ];

TestEquality[Constraint`Private`RemoveRepeatedYukawaSettings[{}], {}];

Print["testing ApplyConstraints[] with element-wise Yukawa settings (issue #665) ..."];

elementWiseYu = {
    {Yu[1,1], Sqrt[2] upQuarksDRbar[1,1] / vu},
    {Yu[2,2], Sqrt[2] upQuarksDRbar[2,2] / vu},
    {Yu[3,3], Sqrt[2] upQuarksDRbar[3,3] / vu}
};

TestEquality[StringCount[Constraint`ApplyConstraints[elementWiseYu], "calculate_Yu_DRbar();"], 1];

TestEquality[StringCount[Constraint`ApplyConstraints[{{Yu, Automatic}}], "calculate_Yu_DRbar();"], 1];

(* settings in between may use or change the Yukawas, so separated calls stay *)
interleaved = Constraint`ApplyConstraints[
    {elementWiseYu[[1]], elementWiseYu[[2]], {g1, g0}, elementWiseYu[[3]],
     {Yd[3,3], Sqrt[2] downQuarksDRbar[3,3] / vd}}];

TestEquality[StringCount[interleaved, "calculate_Yu_DRbar();"], 2];
TestEquality[StringCount[interleaved, "calculate_Yd_DRbar();"], 1];

Print["testing IsHiggsPoleMassCalculatedLast[] ..."];

SARAH`HiggsBoson = hh;
FlexibleSUSY`EWSBOutputParameters = {mHd2, mHu2};

findRootMh = FlexibleSUSY`FSFindRoot[{Lambdax}, {MhInput - FlexibleSUSY`Pole[FlexibleSUSY`M[hh[1]]]}];
minimizeMh = FlexibleSUSY`FSMinimize[{Lambdax}, (MhInput - FlexibleSUSY`Pole[FlexibleSUSY`M[hh]])^2];
solveEWSB  = FlexibleSUSY`FSSolveEWSBFor[{mHd2, mHu2}];

TestEquality[Constraint`IsHiggsPoleMassCalculatedLast[{findRootMh}], True];
TestEquality[Constraint`IsHiggsPoleMassCalculatedLast[{{vS, vSInput}, findRootMh, solveEWSB}], True];
TestEquality[Constraint`IsHiggsPoleMassCalculatedLast[{minimizeMh, solveEWSB}], True];
TestEquality[Constraint`IsHiggsPoleMassCalculatedLast[
    {findRootMh, {FlexibleSUSY`FSTemporary[g1], g0}, FlexibleSUSY`FSRestrictParameter[g1, {0, 1}]}], True];
(* a setting after the root finder may change the Higgs mass *)
TestEquality[Constraint`IsHiggsPoleMassCalculatedLast[{findRootMh, {vS, vSInput}}], False];
TestEquality[Constraint`IsHiggsPoleMassCalculatedLast[{findRootMh, {vS, vSInput}, solveEWSB}], False];
(* the function doesn't calculate the Higgs pole mass *)
TestEquality[Constraint`IsHiggsPoleMassCalculatedLast[
    {FlexibleSUSY`FSFindRoot[{vd, vu}, {MZ - FlexibleSUSY`Pole[FlexibleSUSY`M[VZ]], vd - vu}]}], False];
(* a varied EWSB output parameter: the EWSB isn't solved in the function *)
TestEquality[Constraint`IsHiggsPoleMassCalculatedLast[
    {FlexibleSUSY`FSFindRoot[{mHu2}, {MhInput - FlexibleSUSY`Pole[FlexibleSUSY`M[hh[1]]]}], solveEWSB}], False];
TestEquality[Constraint`IsHiggsPoleMassCalculatedLast[{solveEWSB}], False];
TestEquality[Constraint`IsHiggsPoleMassCalculatedLast[{}], False];

Print["testing RemoveRedundantSolveEWSB[] ..."];

findRootVZ = FlexibleSUSY`FSFindRoot[{vd, vu}, {MZ - FlexibleSUSY`Pole[FlexibleSUSY`M[VZ]], vd - vu}];
findRootEWSBOutput = FlexibleSUSY`FSFindRoot[{mHu2}, {MhInput - FlexibleSUSY`Pole[FlexibleSUSY`M[hh[1]]]}];
findRootNoPole = FlexibleSUSY`FSFindRoot[{g1}, {g1 - g0}];

(* the function solved the EWSB at the last evaluation *)
TestEquality[Constraint`RemoveRedundantSolveEWSB[{{vS, vSInput}, findRootMh, solveEWSB}],
             {{vS, vSInput}, findRootMh}];
TestEquality[Constraint`RemoveRedundantSolveEWSB[{minimizeMh, solveEWSB}], {minimizeMh}];
TestEquality[Constraint`RemoveRedundantSolveEWSB[{findRootVZ, solveEWSB, {g1, g0}}], {findRootVZ, {g1, g0}}];
(* a setting in between may change the EWSB solution *)
TestEquality[Constraint`RemoveRedundantSolveEWSB[{findRootMh, {vS, vSInput}, solveEWSB}],
             {findRootMh, {vS, vSInput}, solveEWSB}];
(* the function doesn't solve the EWSB *)
TestEquality[Constraint`RemoveRedundantSolveEWSB[{findRootEWSBOutput, solveEWSB}], {findRootEWSBOutput, solveEWSB}];
TestEquality[Constraint`RemoveRedundantSolveEWSB[{findRootNoPole, solveEWSB}], {findRootNoPole, solveEWSB}];
TestEquality[Constraint`RemoveRedundantSolveEWSB[{solveEWSB}], {solveEWSB}];
TestEquality[Constraint`RemoveRedundantSolveEWSB[{}], {}];
(* the generated code solves the EWSB only inside the function *)
TestEquality[StringCount[Constraint`ApplyConstraints[{findRootMh, solveEWSB}], "solve_ewsb();"], 1];
TestEquality[StringCount[Constraint`ApplyConstraints[{findRootEWSBOutput, solveEWSB}], "solve_ewsb();"], 1];

(* Print["testing for Mathematica 9 bug where the GUT condition cannot be solved ..."]; *)
(* TestEquality[Solve[(BETA[g1]-BETA[g2]) Log[x/a] == g1-g2, x, Reals], *)
(*              {{x -> a*E^((g1 - g2)/(BETA[g1] - BETA[g2]))}} *)
(*             ]; *)

PrintTestSummary[];
