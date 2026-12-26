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

(* This test compares the implementation of arxiv:0901.2065 with the
   implementation of arxiv:hep-ph/9307201 and arxiv:1508.00576 *)

Needs["TestSuite`", "TestSuite.m"];
Needs["THDMThresholds1L`", FileNameJoin[{Directory[], "meta", "THDM", "Thresholds_1L_full.m"}]];

Print["testing THDM loop order ..."];

TestEquality[GetTHDMThresholds1L[loopOrder -> {0,0}],
             Table[0, {i,1,7}]];

Print["testing THDM tree-level ..."];

(* tree-level lambda couplings in convention of
   arxiv:hep-ph/9307201 and arxiv:1508.00576 *)
lambdaTree = {
    1/4 (gY^2 + g2^2),
    1/4 (gY^2 + g2^2),
    1/4 (-gY^2 + g2^2),
    -1/2 g2^2,
    0, 0, 0
};

TestEquality[Simplify[lambdaTree - GetTHDMThresholds1L[loopOrder -> {1,0}]],
             Table[0, {i,1,7}]];

Print["testing THDM flags ..."];

zeroFlags = { flagSferm -> 0, flagIno -> 0, flagdg -> 0, flagMSDRlam -> 0 };

TestEquality[Simplify[lambdaTree - GetTHDMThresholds1L[flags -> zeroFlags]],
             Table[0, {i,1,7}]];

approx = {
    Yu[i_, j_] :> 0 /; i < 3 || j < 3 || i != j,
    Yd[i_, j_] :> 0 /; i < 3 || j < 3 || i != j,
    Ye[i_, j_] :> 0 /; i < 3 || j < 3 || i != j,
    Tu[i_, j_] :> 0 /; i < 3 || j < 3 || i != j,
    Td[i_, j_] :> 0 /; i < 3 || j < 3 || i != j,
    Te[i_, j_] :> 0 /; i < 3 || j < 3 || i != j,
    Yu[3, 3] -> ht,
    Yd[3, 3] -> hb,
    Ye[3, 3] -> htau,
    Tu[3, 3] -> At ht,
    Td[3, 3] -> Ab hb,
    Te[3, 3] -> Atau htau,
    mse[_] :> MSUSY,
    msu[_] :> MSUSY,
    msd[_] :> MSUSY,
    msq[_] :> MSUSY,
    msl[_] :> MSUSY,
    M1 -> Mu,
    M2 -> Mu,
    Abs[p_] :> p,
    Conjugate[p_] :> p,
    Re[p_] :> p
};

result = GetTHDMThresholds1L[];

TestEquality[FreeQ[result, Undef] && FreeQ[result, Null], True];

result = result //. approx //. GetTHDMThresholds1LLoopFunctions[] /. Q -> MSUSY // Expand;

(* collect only terms involving Yukawa couplings *)
result = Simplify[Plus @@ Select[List @@ Expand[#],
                                 Function[x,!FreeQ[x,ht] || !FreeQ[x,hb] || !FreeQ[x,htau]]]]& /@ result

Print["testing THDM threshold corrections[] ..."];

Get["test/model_files/THDMIIMSSMBC3G/FlexibleSUSY.m.in"];

renameRules = {
    AtauInput -> Atau,
    AtInput -> At,
    AbInput -> Ab,
    Yu[3,3] -> ht,
    Yd[3,3] -> hb,
    Ye[3,3] -> htau,
    MuInput -> Mu,
    \[Mu] -> Mu
};

gRules = {
    g1 -> gY Sqrt[5/3],
    GUTNormalization[g1] -> Sqrt[3/5]
};

deltaLambdaTh = {
    deltaLambda1th1L, deltaLambda2th1L, deltaLambda3th1L, 
    deltaLambda4th1L, deltaLambda5th1L, deltaLambda6th1L, 
    deltaLambda7th1L
} //. renameRules //. gRules //. approx;

deltaLambdaPhi = {
    deltaLambda1Phi1L, deltaLambda2Phi1L, deltaLambda3Phi1L, 
    deltaLambda4Phi1L, deltaLambda5Phi1L, deltaLambda6Phi1L, 
    deltaLambda7Phi1L
} //. renameRules //. gRules //. approx;

deltaLambdaFull = deltaLambdaTh + deltaLambdaPhi;

lamThDiff  = Simplify[result - deltaLambdaFull];

TestEquality[lamThDiff, Table[0, {i,1,7}]];

Print["testing MS-DR conversion ..."];

(* tag MS-DR conversion terms and filter them out *)
conv[fl_List] := Coefficient[
    GetTHDMThresholds1L[loopOrder -> {0, k (4 Pi)^2},
                        flags -> Join[{flagMSDRg2 -> tag, flagMSDRlam -> tag},
                                      fl, GetTHDMThresholds1LFlags[]]],
    tag
] /. gRules;

(* [1805.00867] Eqs.(104) *)
lit = {
    -1/12 k (7 g2^4 + 6 g2^2 gY^2 + 3 gY^4),
    -1/12 k (7 g2^4 + 6 g2^2 gY^2 + 3 gY^4),
    -1/12 k (7 g2^4 - 6 g2^2 gY^2 + 3 gY^4),
    -1/3  k g2^2 (g2^2 + 3 gY^2),
    0, 0, 0
};

TestEquality[conv[{}] - lit // Simplify, Table[0, {i,1,7}]];

(* the conversion terms don't depend on the gauginos and Higgsinos, so
   they are needed also if these are part of the THDM *)
TestEquality[conv[{flagIno -> 0}] - lit // Simplify, Table[0, {i,1,7}]];

(* light Higgs boson: [1407.4081] Eq. (9) *)
TestEquality[
    With[{c = Cos[b], s = Sin[b], l = conv[{flagIno -> 0}]},
         Simplify[c^4 l[[1]] + s^4 l[[2]] + 2 s^2 c^2 (l[[3]] + l[[4]] + l[[5]])
                  + k (gY^4/4 + g2^2 gY^2/2 + (3/4 - Cos[2 b]^2/6) g2^4)]],
    0
];

Print["testing exchange of left- and right-handed stops ..."];

(* Without gauge couplings and with y_t only, the potential of the
   neutral Higgs fields is symmetric under the exchange m_Q3 <-> m_U3.
   It depends on lambda_3 + lambda_4 only; the two aren't symmetric
   separately, because the charged Higgs fields couple to the
   left-handed sbottom, too. *)
stopsOnly = {
    gY -> 0, g2 -> 0,
    Yd[__] :> 0, Ye[__] :> 0, Td[__] :> 0, Te[__] :> 0,
    Yu[i_, j_] :> 0 /; i < 3 || j < 3,
    Tu[i_, j_] :> 0 /; i < 3 || j < 3,
    Yu[3, 3] -> 4/5, Tu[3, 3] -> 8/5,
    Conjugate[p_] :> p, Abs[p_] :> p, Re[p_] :> p,
    mse[_] :> 1, msd[_] :> 1, msl[_] :> 1,
    Mu -> 1, M1 -> 1, M2 -> 1, Q -> 1
};

lambdaStops[mq_, mu_] := N[
    GetTHDMThresholds1L[loopOrder -> {0, 1}] //. stopsOnly /.
    { msq[_] :> mq, msu[_] :> mu } //. GetTHDMThresholds1LLoopFunctions[],
    30];

neutral[lam_] := {lam[[1]], lam[[2]], lam[[3]] + lam[[4]], lam[[5]], lam[[6]], lam[[7]]};

TestCloseRel[neutral[lambdaStops[1, 2]], neutral[lambdaStops[2, 1]], 10^-20];

(* h_t^4 terms of lambda_{6,7} from the 4th derivatives of the 1-loop
   effective potential of the stops, for m_Q3 = 1, m_U3 = 2, A_t = 2 *)
TestCloseRel[lambdaStops[1, 2][[{6, 7}]], {0.00053690496, -0.0050439826}, 10^-7];

PrintTestSummary[];
