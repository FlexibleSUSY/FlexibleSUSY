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

(*
  Tests the terms for the uncertainty estimate of HSSUSY: the change of
  lambda when the matching scale is varied (HSSUSY_scale_variation.m) and
  the 3-loop shift from the re-parametrization in terms of yt^MSSM.

  Matching at the scale Q with the n-loop threshold correction and
  running back to SCALE changes lambda(SCALE) by minus the explicit
  logarithms Log[Q/SCALE] of the (n+1)-loop threshold correction.  So the
  scale variation, which is derived from the n-loop threshold corrections
  and the RGEs, is compared with the (n+1)-loop corrections from the
  literature.
 *)

Needs["TestSuite`", "TestSuite.m"];

Off[Piecewise::pairs]; (* pattern in HSSUSY_corrections.m *)
Get[FileNameJoin[{"meta", "SM", "HSSUSY_corrections.m"}]];
On[Piecewise::pairs];
Get[FileNameJoin[{"meta", "SM", "HSSUSY_scale_variation.m"}]];

(* The general formulas have shifted masses to avoid 0/0 for degenerate
   masses.  The points below are not degenerate and need no shifts. *)
{alphaTAlphaS, alphaT2} = {
    lambda2LPhiHSSAlphaTAlphaSFunction[M3Input^2, msq2[3,3]/M3Input^2, msu2[3,3]/M3Input^2],
    lambda2LHSSAlphaT2Function[msq2[3,3], msu2[3,3], MuInput^2]
};

(* loop functions, arXiv:1407.4081 *)
LogSq[x_] := Log[x^2];
F1[x_] := x LogSq[x]/(x^2 - 1);
F2[x_] := 6 x^2 (2 - 2 x^2 + (1 + x^2) LogSq[x])/(x^2 - 1)^3;
F3[x_] := 2 x (5 (1 - x^2) + (1 + 4 x^2) LogSq[x])/(3 (x^2 - 1)^2);
F4[x_] := 2 x (x^2 - 1 - LogSq[x])/(x^2 - 1)^2;
F5[x_] := 3 x (1 - x^4 + 2 x^2 LogSq[x])/(1 - x^2)^3;
F6[x_] := (x^2 - 3)/(4 (1 - x^2)) + x^2 (x^2 - 2) LogSq[x]/(2 (1 - x^2)^2);
F9[x_, y_] := 2/(x^2 - y^2) (x^2 LogSq[x]/(x^2 - 1) - y^2 LogSq[y]/(y^2 - 1));
GTilde[x_] := -3 (x^4 - 6 x^2 + 1)/(2 (x^2 - 1)^2) + 3 x^4 (x^2 - 3) LogSq[x]/(x^2 - 1)^3;
Fth1[r_] := 6 (r^2 + 3) r^2/(7 (r^2 - 1)^2) + 6 (r^2 - 5) r^4 LogSq[r]/(7 (r^2 - 1)^3);
Fth2[r_] := 2 (r^2 + 11) r^2/(9 (r^2 - 1)^2) + 2 (5 r^2 - 17) r^4 LogSq[r]/(9 (r^2 - 1)^3);
Fth3[r_] := 2 (r^4 + 9 r^2 + 2)/(3 (r^2 - 1)^2) + 2 (r^4 - 7 r^2 - 6) r^2 LogSq[r]/(3 (r^2 - 1)^3);
Fth4[r_] := 2 (5 r^4 + 25 r^2 + 6)/(7 (r^2 - 1)^2) + 2 (r^4 - 19 r^2 - 18) r^2 LogSq[r]/(7 (r^2 - 1)^3);
Fth5[a_, b_] := 3/4 ((1 + (a + b)^2 - a^2 b^2)/((a^2 - 1) (b^2 - 1)) +
    a^3 (a^2 + 1) LogSq[a]/((a^2 - 1)^2 (a - b)) - b^3 (b^2 + 1) LogSq[b]/((a - b) (b^2 - 1)^2));
Fth6[a_, b_] := 6/7 ((a^2 + b^2 + a b - a^2 b^2)/((a^2 - 1) (b^2 - 1)) +
    a^5 LogSq[a]/((a^2 - 1)^2 (a - b)) - b^5 LogSq[b]/((a - b) (b^2 - 1)^2));
Fth7[a_, b_] := 6 ((1 + a b)/((a^2 - 1) (b^2 - 1)) +
    a^3 LogSq[a]/((a^2 - 1)^2 (a - b)) - b^3 LogSq[b]/((a - b) (b^2 - 1)^2));
Fth8[a_, b_] := 3/2 ((a + b)/((a^2 - 1) (b^2 - 1)) +
    a^4 LogSq[a]/((a^2 - 1)^2 (a - b)) - b^4 LogSq[b]/((a - b) (b^2 - 1)^2));

Clausen2[t_] := Im[PolyLog[2, Exp[I t]]];

Phi[x_, y_, z_] :=
    Module[{u = x/z, v = y/z, l2, l, a, b},
        If[z < Max[x, y],
           Return[If[x > y, Phi[z, y, x] z/x, Phi[z, x, y] z/y]]];
        l2 = (1 - u - v)^2 - 4 u v;
        l = Sqrt[Abs[l2]];
        If[l2 < 0,
           2/l (Clausen2[2 ArcCos[(1 + u - v)/(2 Sqrt[u])]]
                + Clausen2[2 ArcCos[(1 - u + v)/(2 Sqrt[v])]]
                + Clausen2[2 ArcCos[(-1 + u + v)/(2 Sqrt[u v])]]),
           {a, b} = {1 - l + u - v, 1 - l - u + v}/2;
           (-Log[u] Log[v] + 2 Log[a] Log[b] - 2 PolyLog[2, a] - 2 PolyLog[2, b] + Pi^2/3)/l
        ]
    ];

loopFunctions = {
    TPhi -> Phi,
    TDelta -> Function[{x, y, z}, x^2 + y^2 + z^2 - 2 (x y + x z + y z)],
    TCF[9] -> F9, TCf0 -> F5, TCg0 -> GTilde, TCD1f0 -> F5', TCD1g0 -> GTilde',
    Sequence @@ MapIndexed[(TCF[First[#2]]   -> #1)&          , {F1, F2, F3, F4, F5, F6}],
    Sequence @@ MapIndexed[(TCD1F[First[#2]] -> #1')&         , {F1, F2, F3, F4, F5}],
    Sequence @@ MapIndexed[(TCf[First[#2]]   -> #1)&          , {Fth1, Fth2, Fth3, Fth4, Fth5, Fth6, Fth7, Fth8}],
    Sequence @@ MapIndexed[(TCD1f[First[#2]] -> #1')&         , {Fth1, Fth2, Fth3, Fth4}],
    Sequence @@ MapIndexed[(TCD10f[4 + First[#2]] -> Derivative[1,0][#1])&, {Fth5, Fth6, Fth7, Fth8}],
    Sequence @@ MapIndexed[(TCD01f[4 + First[#2]] -> Derivative[0,1][#1])&, {Fth5, Fth6, Fth7, Fth8}]
};

prec = 60;

(* couplings are scaled by x, so that expressions of n-loop order are
   proportional to x^(2n+2) and higher orders are negligible *)
x = 10^-12;

(* couplings: {g1, g2, g3, gt, gb, gtau} *)
Couplings[c_List] :=
    Thread[{g1, g2, g3, Yu[3,3], Yd[3,3], Ye[3,3]} -> SetPrecision[x c, prec]];

nonDegenerate = {
    TanBeta -> 7, MuInput -> 1200, mAInput -> 1700,
    M1Input -> 700, M2Input -> 900, M3Input -> 2600,
    AtInput -> 2100, AbInput -> 1500, AtauInput -> 900,
    msq2[3,3] -> 2000^2, msu2[3,3] -> 1500^2, msd2[3,3] -> 1800^2,
    msl2[3,3] -> 1300^2, mse2[3,3] -> 1100^2,
    msq2[i_,i_] -> 2300^2, msu2[i_,i_] -> 2200^2, msd2[i_,i_] -> 2400^2,
    msl2[i_,i_] -> 1400^2, mse2[i_,i_] -> 1250^2
};

(* all masses equal to 2 TeV up to differences of relative O(d) *)
NearlyDegenerate[Xt_, d_] := {
    TanBeta -> 7, MuInput -> 2000 (1 + 4 d), mAInput -> 2000 (1 - 5 d),
    M1Input -> 2000 (1 + 6 d), M2Input -> 2000 (1 - 6 d), M3Input -> 2000 (1 - 2 d),
    AtInput -> 2000 (Xt + (1 + 4 d)/7), AbInput -> 0, AtauInput -> 0,
    msq2[3,3] -> 2000^2 (1 + 2 d), msu2[3,3] -> 2000^2 (1 - 2 d),
    (msq2 | msu2 | msd2 | msl2 | mse2)[_,_] -> 2000^2 (1 + d)
};

Eval[expr_, point_, c_, scale_, Qm_:0] :=
    N[expr /. TCWithSeparatedMasses[m1_, m2_, m3_, e_] :> (e /. {TCm1 -> m1, TCm2 -> m2, TCm3 -> m3}) /.
      {DeltaEFT -> 0, Abs[a_] :> a} /. SCALE -> scale /. Qmatch -> Qm /.
      point /. Couplings[c] /. loopFunctions, 16];

scale = 1600;

(* minus the explicit logarithms *)
MinusLogs[expr_, point_, c_, Qm_] :=
    -(Eval[expr, point, c, Qm] - Eval[expr, point, c, scale]);

TestLogs[shift_, threshold_, point_, c_, eps_] :=
    TestCloseRel[Eval[shift, point, c, scale, #], MinusLogs[threshold, point, c, #], eps]& /@ {900, 3000};

Print["testing 1-loop scale variation ..."];

TestLogs[deltaLambdaQmatch1L,
         lambda1LReg + lambda1LPhi + lambda1LChi1 + lambda1LChi2 + lambda1Lbottom + lambda1Ltau,
         nonDegenerate, {46/100, 64/100, 1, 8/10, 3/10, 1/4}, 10^-12];

Print["testing 2-loop scale variation ..."];

(* O(at as) for mQ3 = mU3 != M3 is implemented for the exact masses. *)
TestLogs[deltaLambdaQmatch2L - (deltaLambdaQmatch2L /. g3 -> 0),
         lambda2LPhiHSSAlphaTAlphaSX1X2Degenerate,
         nonDegenerate /. (msu2[3,3] -> _) -> (msu2[3,3] -> 2000^2 (1 + 10^-8)),
         {0, 0, 1, 8/10, 0, 0}, 10^-6];

(* The masses in the general formulas are shifted by up to 4% in the
   corrections with bottom and tau, and mA by 1% in O(at^2). *)
TestLogs[deltaLambdaQmatch2L, lambda2LHSSTau, nonDegenerate, {0, 0, 0, 0, 0, 1/4}, 5 10^-2];
TestLogs[deltaLambdaQmatch2L, alphaT2,
         nonDegenerate, {0, 0, 0, 8/10, 0, 0}, 10^-2];
TestLogs[deltaLambdaQmatch2L,
         alphaTAlphaS + alphaT2,
         nonDegenerate, {0, 0, 1, 8/10, 0, 0}, 10^-2];
TestLogs[deltaLambdaQmatch2L,
         lambda2LPhiHSSAlphaBAlphaSFull + lambda2LHSSAlphaTAlphaBGeneric,
         nonDegenerate, {0, 0, 1, 0, 3/10, 0}, 10^-1];

Print["testing 3-loop scale variation ..."];

(* O(at as^2): lambda3LATASASDegenerate contains the terms up to O(Xt^2).
   The coefficients of g3^4 Yt^4 are extracted with g3 >> Yt. *)
TestLogs[deltaLambdaQmatch3L, lambda3LATASASDegenerate,
         NearlyDegenerate[#, 10^-7], {0, 0, 1, 10^-12, 0, 0}, 10^-5]& /@ {0, 1/100, -1/100};

(* coefficient of Log[Qmatch/SCALE]^n without the loop factor *)
LeadingLog[n_, expr_, c_] :=
    N[Coefficient[
        Eval[expr /. Log[Qmatch/SCALE] -> y, nonDegenerate, c, scale], y, n] (4 Pi)^(2 n)/x^(2 n + 2), 12];

TestCloseRel[LeadingLog[3, deltaLambdaQmatch3L, {0, 0, 1, 1, 0, 0}], 2944 - 960 - 396, 10^-8];

Print["testing shift from yt^MSSM ..."];

(* The masses in the general formula are shifted by 2%. *)
TestCloseRel[Eval[lambda3LAtAsAsYtShift   , NearlyDegenerate[#, 10^-3], {0, 0, 1, 8/10, 0, 0}, scale],
             Eval[lambda3LAtAsAsYtShiftDeg, NearlyDegenerate[#, 10^-3], {0, 0, 1, 8/10, 0, 0}, scale],
             5 10^-2]& /@ {-2, -1, 0, 1, 2};

PrintTestSummary[];
