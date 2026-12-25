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
   Change of lambda(SCALE) in HSSUSY, when the MSSM is matched to the SM
   at the scale Qmatch instead of SCALE.  Used for the uncertainty
   estimate (EXTPAR[203]).

   Matching at the scale Q gives lambda(Q) = F(p(Q), Q), where F is the
   sum of the threshold corrections up to n loops and p are the SM
   couplings and the MSSM parameters, which run with the SM and MSSM
   RGEs, respectively.  After running lambda back to SCALE the result
   differs from the one obtained by matching at SCALE by

      Integrate[R, {T, 0, Log[Qmatch/SCALE]}],   T = Log[Q/SCALE],

      R = dF/dT - betaLambda[lambda = F]

   up to terms of (n+2)-loop order.  R is of (n+1)-loop order, as the
   n-loop threshold corrections cancel the lower orders.  At this order
   the parameters in R can be taken at SCALE, so that R depends on T only
   via the explicit logarithms of Q in the threshold corrections and is a
   polynomial of degree n in T.

   deltaLambdaQmatch1L and deltaLambdaQmatch2L contain all couplings of
   the 3rd generation and the gauge couplings.  (The electroweak
   corrections to the relation between the SM and MSSM Yukawa couplings
   are included only up to the DR-bar/MS-bar conversion.)
   deltaLambdaQmatch3L contains gt and g3 only, as the 2-loop threshold
   corrections.

   The expressions are derived from the threshold corrections in
   HSSUSY_corrections.m and the beta functions in meta/SM and
   meta/MSSM.

   Note: HSSUSY_corrections.m must be loaded before.
 *)

{ deltaLambdaQmatch1L, deltaLambdaQmatch2L, deltaLambdaQmatch3L } =
Module[{
    kappa = 1/(4 Pi)^2,
    getBetaSM, getBetaMSSM, rge, smBeta, mssmSubst, mssmBeta, mssmBeta12,
    gutS, dLnTanBeta1L, dLnTanBeta2L, dMA2,
    sb2, cb2, c2b, s2b, mHu2, mHd2, BMuValue, ytM, ybM, ytauM,
    mQ, mU, mD, mL, mE, logQ, convYt, convYb, convYtau, convG3,
    convert, shiftFrom1L, betaP1, betaP2, betaP2Gaugeless,
    derivative, explicit, integrate, simplifyInput, gaugeless,
    bottomOrders, lambda1LLO, lambda1LNLO, lambda2LAtAs, lambda2LAtAt, R32L,
    betaLambdaSM, betaLambdaAt, R1, R2, R3, eps, lam,
    thresholdDerivatives, phiDerivative, li2
    },

    (**** beta functions ****)

    (* 3rd generation only, list of loop orders *)
    getBetaSM[name_] :=
        Get[FileNameJoin[{"meta", "SM", "beta_" <> name <> ".m"}]] /. {
            gt -> Yu[3,3], gb -> Yd[3,3], g\[Tau] -> Ye[3,3],
            \[Lambda] -> lam, z_Zeta :> N[z], z_PolyLog :> N[z]
        };

    (* The products of matrices are evaluated for the 3rd generation,
       traces of soft-breaking squared masses run over all generations. *)
    getBetaMSSM[name_] :=
        Get[FileNameJoin[{"meta", "MSSM", "beta_" <> name <> ".m"}]] /. {
            (h : trace | SARAH`trace)[m : mq | mt | mb | ml | me] :> mssmSubst["Tr", m]
        } //. {
            (trace | SARAH`trace)[a__] :> Times[a],
            (MatMul | SARAH`MatMul)[a__] :> Times[a],
            (Adj | SARAH`Adj)[a_] :> a
        };

    {sb2, cb2} = {TanBeta^2, 1}/(1 + TanBeta^2);
    c2b = cb2 - sb2;
    s2b = 2 TanBeta cb2;

    (* tree-level relations for v << MSUSY *)
    mHu2 = mAInput^2 cb2 - MuInput^2;
    mHd2 = mAInput^2 sb2 - MuInput^2;
    BMuValue = mAInput^2 s2b/2;

    mssmSubst["Tr", mq] = msq2[1,1] + msq2[2,2] + msq2[3,3];
    mssmSubst["Tr", mt] = msu2[1,1] + msu2[2,2] + msu2[3,3];
    mssmSubst["Tr", mb] = msd2[1,1] + msd2[2,2] + msd2[3,3];
    mssmSubst["Tr", ml] = msl2[1,1] + msl2[2,2] + msl2[3,3];
    mssmSubst["Tr", me] = mse2[1,1] + mse2[2,2] + mse2[3,3];

    (* Replaces the symbols in meta/MSSM by the ones of the model.
       ytM, ybM, ytauM are the MSSM Yukawa couplings. *)
    mssmSubst["rules", i_] := {
        Yt -> If[i === 3, ytM, 0], ht -> If[i === 3, ytM AtInput, 0],
        Yb -> If[i === 3, ybM, 0], hb -> If[i === 3, ybM AbInput, 0],
        Ye -> If[i === 3, ytauM, 0], he -> If[i === 3, ytauM AtauInput, 0],
        mq -> msq2[i,i], mt -> msu2[i,i], mb -> msd2[i,i],
        ml -> msl2[i,i], me -> mse2[i,i],
        mh1 -> mHd2, mh2 -> mHu2, Mu -> MuInput, BMu -> BMuValue,
        M1 -> M1Input, M2 -> M2Input, M3 -> M3Input
    };

    mssmBeta[name_, i_:3] := getBetaMSSM[name][[1;;2]] /. mssmSubst["rules", i];

    (* D-term contribution to the 1-loop beta functions of the soft
       squared masses, not contained in meta/MSSM *)
    gutS[y_] := 6/5 g1^2 y (
        mHu2 - mHd2 + mssmSubst["Tr", mq] - mssmSubst["Tr", ml]
        - 2 mssmSubst["Tr", mt] + mssmSubst["Tr", mb] + mssmSubst["Tr", me]);

    (* dLog[TanBeta]/dT, difference of the anomalous dimensions of Hd
       and Hu, hep-ph/9311340 *)
    dLnTanBeta1L = -3 ytM^2 + 3 ybM^2 + ytauM^2;
    dLnTanBeta2L = (
        + 9 ytM^4 - 9 ybM^4 - 3 ytauM^4
        - 16 g3^2 (ytM^2 - ybM^2)
        - 4/5 g1^2 ytM^2 - 2/5 g1^2 ybM^2 + 6/5 g1^2 ytauM^2
    );

    (* mA^2 = 2 BMu/Sin[2 beta] *)
    dMA2 = 2 mssmBeta["BMu"][[1]]/s2b - mAInput^2 c2b dLnTanBeta1L;

    (**** relation between SM and MSSM couplings, gMSSM = gSM (1 + kappa conv) ****)

    {mQ, mU, mD, mL, mE} = Sqrt[{msq2[3,3], msu2[3,3], msd2[3,3], msl2[3,3], mse2[3,3]}];
    logQ[m2_] := Log[m2/SCALE^2];

    (* arXiv:1407.4081, Eqs. (18)-(20) *)
    convYt = (
        g1^2/120 + 3/8 g2^2
        - 4/3 g3^2 (1 + logQ[M3Input^2] + TCF[6][mQ/M3Input] + TCF[6][mU/M3Input]
                    - xt/M3Input TCF[9][mQ/M3Input, mU/M3Input])
        - Yu[3,3]^2/sb2 (3/4 logQ[MuInput^2] + 3/8 cb2 (2 logQ[mAInput^2] - 1)
                         + TCF[6][mQ/MuInput] + 1/2 TCF[6][mU/MuInput])
        - Yd[3,3]^2/cb2 (1/4 logQ[MuInput^2] + 1/8 sb2 (2 logQ[mAInput^2] - 1)
                         + cb2 (logQ[mAInput^2] - 1) + 1/2 TCF[6][mD/MuInput]
                         + (Ab - MuInput TanBeta)/(2 TanBeta MuInput) TCF[9][mQ/MuInput, mD/MuInput])
        + 1/12 (3 Yu[3,3]^2 xtt TCF[5][xQU] + 3 Yd[3,3]^2 xbb TCF[5][xQD] + Ye[3,3]^2 xtaut TCF[5][xLE])
    );

    (* see lambda1Lbottom *)
    convYb = (
        - 13/120 g1^2 + 3/8 g2^2
        - 4/3 g3^2 (1 + logQ[M3Input^2] + TCF[6][mQ/M3Input] + TCF[6][mD/M3Input]
                    - xb/M3Input TCF[9][mQ/M3Input, mD/M3Input])
        - Yd[3,3]^2/cb2 (3/4 logQ[MuInput^2] + 3/8 sb2 (2 logQ[mAInput^2] - 1)
                         + TCF[6][mQ/MuInput] + 1/2 TCF[6][mD/MuInput])
        - Yu[3,3]^2/sb2 (1/4 logQ[MuInput^2] + 1/8 cb2 (2 logQ[mAInput^2] - 1)
                         + sb2 (logQ[mAInput^2] - 1) + 1/2 TCF[6][mU/MuInput]
                         + xt TanBeta/(2 MuInput) TCF[9][mQ/MuInput, mU/MuInput])
        + 1/12 (3 Yu[3,3]^2 xtt TCF[5][xQU] + 3 Yd[3,3]^2 xbb TCF[5][xQD] + Ye[3,3]^2 xtaut TCF[5][xLE])
    );

    convYtau = (
        - 9/40 g1^2 + 3/8 g2^2
        - Ye[3,3]^2/cb2 (3/4 logQ[MuInput^2] + 3/8 sb2 (2 logQ[mAInput^2] - 1)
                         + TCF[6][mL/MuInput] + 1/2 TCF[6][mE/MuInput])
        + 1/12 (3 Yu[3,3]^2 xtt TCF[5][xQU] + 3 Yd[3,3]^2 xbb TCF[5][xQD] + Ye[3,3]^2 xtaut TCF[5][xLE])
    );

    convG3 = g3^2 (
        1/2 - logQ[M3Input^2]
        - 1/12 Sum[2 logQ[msq2[i,i]] + logQ[msu2[i,i]] + logQ[msd2[i,i]], {i, 3}]
    );

    (* insert SM couplings at leading order *)
    convert[expr_] := expr /. {
        ytM -> Yu[3,3]/Sqrt[sb2], ybM -> Yd[3,3]/Sqrt[cb2], ytauM -> Ye[3,3]/Sqrt[cb2] };

    (* 2-loop contribution from inserting the 1-loop conversion into a
       1-loop beta function *)
    shiftFrom1L[expr_] := convert[
        D[expr, ytM] ytM convYt + D[expr, ybM] ybM convYb +
        D[expr, ytauM] ytauM convYtau + D[expr, g3] g3 convG3];

    (* dp/dT at 1-loop order *)
    betaP1 = Join[
        {
            {g1, getBetaSM["g1"][[1]]},
            {g2, getBetaSM["g2"][[1]]},
            {g3, getBetaSM["g3"][[1]]},
            {Yu[3,3], getBetaSM["gt"][[1]]},
            {Yd[3,3], getBetaSM["gb"][[1]]},
            {Ye[3,3], getBetaSM["gtau"][[1]]}
        },
        convert[{
            {TanBeta, TanBeta dLnTanBeta1L},
            {MuInput, mssmBeta["Mu"][[1]]},
            {mAInput, dMA2/(2 mAInput)},
            {M1Input, mssmBeta["M1"][[1]]},
            {M2Input, mssmBeta["M2"][[1]]},
            {M3Input, mssmBeta["M3"][[1]]},
            {AtInput  , Expand[(mssmBeta["TYu"] - AtInput mssmBeta["Yu"])[[1]]/ytM]},
            {AbInput  , Expand[(mssmBeta["TYd"] - AbInput mssmBeta["Yd"])[[1]]/ybM]},
            {AtauInput, Expand[(mssmBeta["TYe"] - AtauInput mssmBeta["Ye"])[[1]]/ytauM]}
        }],
        convert[Join @@ Table[{
            {msq2[i,i], mssmBeta["mq2", i][[1]] + gutS[ 1/6]},
            {msu2[i,i], mssmBeta["mu2", i][[1]] + gutS[-2/3]},
            {msd2[i,i], mssmBeta["md2", i][[1]] + gutS[ 1/3]},
            {msl2[i,i], mssmBeta["ml2", i][[1]] + gutS[-1/2]},
            {mse2[i,i], mssmBeta["me2", i][[1]] + gutS[ 1  ]}
        }, {i, 3}]]
    ];

    (* dp/dT at 2-loop order: parameters of the tree-level lambda *)
    betaP2 = {
        {g1, getBetaSM["g1"][[2]]},
        {g2, getBetaSM["g2"][[2]]},
        {TanBeta, TanBeta (convert[dLnTanBeta2L] + shiftFrom1L[dLnTanBeta1L])}
    };

    (**** threshold corrections ****)

    (* D[] numericizes the indices in PolyLog[2, x], if x contains inexact
       numbers.  Therefore li2 is used instead. *)
    simplifyInput = { DeltaEFT -> 0, Abs[a_] :> a, PolyLog[2, a_] :> li2[a] };
    gaugeless = { g1 -> 0, g2 -> 0, Yd[3,3] -> 0, Ye[3,3] -> 0 };

    (* dp/dT at 2-loop order: parameters of the 1-loop correction in the
       gaugeless limit *)
    betaP2Gaugeless = {
        {Yu[3,3], getBetaSM["gt"][[2]] /. lam -> 0},
        {TanBeta, TanBeta (convert[dLnTanBeta2L] + shiftFrom1L[dLnTanBeta1L])},
        Sequence @@ ({#1, convert[#2[[2]]] + shiftFrom1L[#2[[1]]]}& @@@ {
            {MuInput, mssmBeta["Mu"]},
            {AtInput, Expand[(mssmBeta["TYu"] - AtInput mssmBeta["Yu"])/ytM]},
            {msq2[3,3], mssmBeta["mq2"]},
            {msu2[3,3], mssmBeta["mu2"]}
        })
    } /. gaugeless;

    (* The bottom Yukawa coupling of the MSSM in lambda1Lbottom contains
       higher orders.  Loops are counted with the powers of the
       couplings. *)
    bottomOrders = lambda1Lbottom /. simplifyInput /. {
        g1 -> Sqrt[eps] g1, g2 -> Sqrt[eps] g2, g3 -> Sqrt[eps] g3,
        Yu[3,3] -> Sqrt[eps] Yu[3,3], Yd[3,3] -> Sqrt[eps] Yd[3,3],
        Ye[3,3] -> Sqrt[eps] Ye[3,3]
    };
    bottomOrders = PowerExpand[bottomOrders, eps]/eps^2 // Expand[#, eps]&;
    lambda1LLO = (lambda1LReg + lambda1LPhi + lambda1LChi1 + lambda1LChi2 + lambda1Ltau)/kappa /.
        simplifyInput;
    lambda1LLO = lambda1LLO + (bottomOrders /. eps -> 0)/kappa;
    lambda1LNLO = (D[bottomOrders, eps] /. eps -> 0)/kappa^2;

    (* The 2-loop corrections have removable singularities for equal
       masses, which are numerically more severe in their derivatives.
       TCWithSeparatedMasses[a, b, c, expr] evaluates expr with
       {TCm1, TCm2, TCm3} set to the squared masses {a, b, c}, moved apart
       if they are too close to each other. *)
    lambda2LAtAs = lambda2LPhiHSSAlphaTAlphaSFunction[TCm3, TCm1/TCm3, TCm2/TCm3]/kappa^2 /.
        simplifyInput;
    lambda2LAtAt = lambda2LHSSAlphaT2Function[TCm1, TCm2, TCm3]/kappa^2 /. simplifyInput;

    (**** derivatives ****)

    (* derivative of TPhi[x,y,z] w.r.t. x *)
    phiDerivative[x_, y_, z_] := (
        (y + z - x) TPhi[x,y,z] + 2 z Log[x/z] + z (z - x - y)/x Log[y/z]
        )/TDelta[x,y,z];

    thresholdDerivatives = {
        Derivative[1][li2][a_] :> -Log[1 - a]/a,
        Derivative[1,0,0][TPhi][x_,y_,z_] :> phiDerivative[x,y,z],
        Derivative[0,1,0][TPhi][x_,y_,z_] :> (phiDerivative[y,x,z] /. TPhi[y,x,z] -> TPhi[x,y,z]),
        Derivative[0,0,1][TPhi][x_,y_,z_] :> -(
            x phiDerivative[x,y,z] + y (phiDerivative[y,x,z] /. TPhi[y,x,z] -> TPhi[x,y,z]))/z,
        Derivative[1,0,0][TDelta][x_,y_,z_] :> 2 (x - y - z),
        Derivative[0,1,0][TDelta][x_,y_,z_] :> 2 (y - x - z),
        Derivative[0,0,1][TDelta][x_,y_,z_] :> 2 (z - x - y),
        Derivative[1][TCF[i_]]   :> TCD1F[i],
        Derivative[1][TCf[i_]]   :> TCD1f[i],
        Derivative[1][TCf0]      -> TCD1f0,
        Derivative[1][TCg0]      -> TCD1g0,
        Derivative[1,0][TCf[i_]] :> TCD10f[i],
        Derivative[0,1][TCf[i_]] :> TCD01f[i]
    };

    (* derivative w.r.t. T via the running parameters *)
    derivative[expr_, betas_] :=
        Plus @@ ((D[expr, #1] #2)& @@@ betas) /. thresholdDerivatives;

    (* derivative w.r.t. T via the explicit scale dependence *)
    explicit[expr_] := SCALE D[expr, SCALE] /. thresholdDerivatives;

    (* integral over T from 0 to Log[Qmatch/SCALE], for a polynomial of
       degree n in T *)
    integrate[r_, n_] :=
        Plus @@ MapIndexed[
            (Log[Qmatch/SCALE]^First[#2]/First[#2]! #1)&,
            NestList[explicit, r, n]];

    (**** result ****)

    betaLambdaSM = getBetaSM["lambda"];

    R1 = derivative[lambdaTree, betaP1] - (betaLambdaSM[[1]] /. lam -> lambdaTree);

    R2 = (
        + derivative[lambda1LLO, betaP1]
        + explicit[lambda1LNLO]
        + derivative[lambdaTree, betaP2]
        - (betaLambdaSM[[2]] /. lam -> lambdaTree)
        - (D[betaLambdaSM[[1]], lam] /. lam -> lambdaTree) lambda1LLO
    );

    (* lambdaTree = 0 in the gaugeless limit *)
    betaP1 = DeleteCases[betaP1 /. gaugeless, {0, _}];
    lambda1LLO = lambda1LLO /. gaugeless;
    betaLambdaAt[l_, n_] := D[betaLambdaSM[[l]], {lam, n}] /. lam -> 0 /. gaugeless;

    (* terms with the 2-loop threshold correction, where TCm3 = m3^2 *)
    R32L[expr_, m3_] := (
        + derivative[expr, Join[betaP1, {
              {TCm1, msq2[3,3] /. Rule @@@ betaP1},
              {TCm2, msu2[3,3] /. Rule @@@ betaP1},
              {TCm3, 2 m3 (m3 /. Rule @@@ betaP1)}
          }]]
        - betaLambdaAt[1, 1] expr
    );

    R3 = (
        + derivative[lambda1LLO, betaP2Gaugeless]
        - betaLambdaAt[3, 0]
        - betaLambdaAt[2, 1] lambda1LLO
        - betaLambdaAt[1, 2] lambda1LLO^2/2
    );

    {kappa integrate[R1, 0], kappa^2 integrate[R2, 1], kappa^3 (
        + integrate[R3, 2]
        + TCWithSeparatedMasses[msq2[3,3], msu2[3,3], M3Input^2,
                                integrate[R32L[lambda2LAtAs, M3Input], 2]]
        + TCWithSeparatedMasses[msq2[3,3], msu2[3,3], MuInput^2,
                                integrate[R32L[lambda2LAtAt, MuInput], 2]]
    )} /. li2[a_] :> PolyLog[2, a]
];
