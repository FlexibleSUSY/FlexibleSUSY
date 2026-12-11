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

(* Tests of the numerical checks of model-file formulas (VEVs from MZ,
   EffectiveMu, EffectiveMASqr) and of the conventions of the quark and
   sfermion mass matrices with hand-written MSSM-like mass
   matrices, in the conventions of SARAH's MSSM (GUT-normalized g1). *)

Needs["SARAH`"];
Needs["TestSuite`", "TestSuite.m"];
Needs["ModelFileChecks`", "ModelFileChecks.m"];

SARAH`VectorZ = VZ;
SARAH`PseudoScalar = Ah;
SARAH`VEVSM1 = vd;
SARAH`VEVSM2 = vu;
SARAH`hyperchargeCoupling = gY1;
SARAH`leftCoupling = gL2;
SARAH`BetaVEV = {{vd, 0, 0}, {vu, 0, 0}, {vS, 0, 0}, {vL[1], 0, 0}, {v, 0, 0}};
SARAH`BetaGauge = {{gY1, 0, 0}, {gL2, 0, 0}, {gS3, 0, 0}, {gp, 0, 0}};

vevDefinitions = {
    {SHd0, {vd, 1/Sqrt[2]}, {sigmad, I/Sqrt[2]}, {phid, 1/Sqrt[2]}},
    {SHu0, {vu, 1/Sqrt[2]}, {sigmau, I/Sqrt[2]}, {phiu, 1/Sqrt[2]}}
};

matterSector = {
    {{sigmad, sigmau}, {Ah, ZA}},
    {{fB, fW0, FHd0, FHu0}, {L0, ZN}},
    {{{fWm, FHdm}, {fWp, FHup}}, {{Lm, UM}, {Lp, UP}}}
};

IsTrue[x:{r_, _}] := (If[r =!= True, Print["   result: ", x]]; r === True);
IsFalse[x:{r_, _}] := (If[r =!= False, Print["   result: ", x]]; r === False);
IsIndeterminate[x:{r_, _}] := (If[r =!= Indeterminate, Print["   result: ", x]]; r === Indeterminate);

(* ===== VEVs from the Z mass ===== *)

Print["testing VEVs from MZ ..."];

v2 = vd^2 + vu^2;

vzMatrix = TreeMasses`FSMassMatrix[
    {{3/20 gY1^2 v2, -Sqrt[3/5] gY1 gL2 v2/4},
     {-Sqrt[3/5] gY1 gL2 v2/4, gL2^2 v2/4}},
    {VP, VZ}, ZZ];

mzSettings[norm_, cg1_] := {
    {Yu, Automatic},
    {vd, norm FlexibleSUSY`MZDRbar / Sqrt[cg1 gY1^2 + gL2^2] Cos[ArcTan[TanBeta]]},
    {vu, norm FlexibleSUSY`MZDRbar / Sqrt[cg1 gY1^2 + gL2^2] Sin[ArcTan[TanBeta]]}
};

TestEquality[IsTrue[CheckVEVsFromMZ[mzSettings[2, 3/5], {vzMatrix}]], True];
TestEquality[IsFalse[CheckVEVsFromMZ[mzSettings[Sqrt[2], 3/5], {vzMatrix}]], True];
(* g1 without GUT normalization *)
TestEquality[IsFalse[CheckVEVsFromMZ[mzSettings[2, 1], {vzMatrix}]], True];

(* tan(beta) from the old VEVs: all right-hand sides are evaluated with
   the old values, as in the generated code *)
TestEquality[IsTrue[CheckVEVsFromMZ[
    {{vd, 2 FlexibleSUSY`MZDRbar / Sqrt[3/5 gY1^2 + gL2^2] Cos[ArcTan[vu/vd]]},
     {vu, 2 FlexibleSUSY`MZDRbar / Sqrt[3/5 gY1^2 + gL2^2] Sin[ArcTan[vu/vd]]}}, {vzMatrix}]], True];

(* only one VEV set, the other one used on the right-hand side *)
TestEquality[IsTrue[CheckVEVsFromMZ[
    {{vu, Sqrt[4 FlexibleSUSY`MZDRbar^2 / (3/5 gY1^2 + gL2^2) - vd^2]}}, {vzMatrix}]], True];

(* Z' with Z-Z' mixing and a singlet VEV: the formula for the MSSM VEVs is
   checked in the limit gp -> 0 *)
vzpMatrix = TreeMasses`FSMassMatrix[
    {{3/20 gY1^2 v2, -Sqrt[3/5] gY1 gL2 v2/4, Sqrt[3/5] gY1 gp (vd^2 - vu^2)/4},
     {-Sqrt[3/5] gY1 gL2 v2/4, gL2^2 v2/4, -gL2 gp (vd^2 - vu^2)/4},
     {Sqrt[3/5] gY1 gp (vd^2 - vu^2)/4, -gL2 gp (vd^2 - vu^2)/4, gp^2 (v2 + vS^2)}},
    {VP, VZ, VZp}, ZZ];

TestEquality[IsTrue[CheckVEVsFromMZ[mzSettings[2, 3/5], {vzpMatrix}]], True];
TestEquality[IsFalse[CheckVEVsFromMZ[mzSettings[Sqrt[2], 3/5], {vzpMatrix}]], True];

(* sneutrino VEVs vL[i] (with generation index) contribute to MZ, but the
   formula neglects them: checked in the limit vL -> 0 *)
vzMatrixSneutrinoVEVs = vzMatrix /. vd^2 + vu^2 -> vd^2 + vu^2 + vL[0]^2 + vL[1]^2 + vL[2]^2;
TestEquality[IsTrue[CheckVEVsFromMZ[mzSettings[2, 3/5], {vzMatrixSneutrinoVEVs}]], True];

(* nothing to check *)
TestEquality[IsIndeterminate[CheckVEVsFromMZ[{{Yu, Automatic}}, {vzMatrix}]], True];
TestEquality[IsIndeterminate[CheckVEVsFromMZ[mzSettings[2, 3/5], {}]], True];

(* ===== EffectiveMu ===== *)

Print["testing EffectiveMu ..."];

chaMatrix = TreeMasses`FSMassMatrix[
    {{MassWB, gL2 vu/Sqrt[2]}, {gL2 vd/Sqrt[2], Mu}}, Cha, {UM, UP}];

TestEquality[IsTrue[CheckEffectiveMu[Mu, {chaMatrix}, vevDefinitions, matterSector]], True];
TestEquality[IsFalse[CheckEffectiveMu[-Mu, {chaMatrix}, vevDefinitions, matterSector]], True];
TestEquality[IsFalse[CheckEffectiveMu[Mu/Sqrt[2], {chaMatrix}, vevDefinitions, matterSector]], True];

(* NMSSM-like *)
chaMatrixNMSSM = chaMatrix /. TreeMasses`FSMassMatrix[m_, rest__] :>
    TreeMasses`FSMassMatrix[m /. Mu -> lam vS/Sqrt[2], rest];
TestEquality[IsTrue[CheckEffectiveMu[lam vS/Sqrt[2], {chaMatrixNMSSM}, vevDefinitions, matterSector]], True];
TestEquality[IsFalse[CheckEffectiveMu[lam vS, {chaMatrixNMSSM}, vevDefinitions, matterSector]], True];

TestEquality[IsIndeterminate[CheckEffectiveMu[Mu, {}, vevDefinitions, matterSector]], True];

(* ===== EffectiveMASqr ===== *)

Print["testing EffectiveMASqr ..."];

(* tree-level CP-odd mass matrix in the Feynman gauge: the gauge-fixing
   term gives the Goldstone boson (vd, -vu)/v the mass MZ^2 *)
dTerm = (3/5 gY1^2 + gL2^2) (vd^2 - vu^2)/8;
gaugeFixing = (gL2 Cos[ThetaW[]] + Sqrt[3/5] gY1 Sin[ThetaW[]])^2/4 {{vd^2, -vd vu}, {-vd vu, vu^2}};
ahMatrix = TreeMasses`FSMassMatrix[
    {{mHd2 + Mu^2 + dTerm, B[Mu]}, {B[Mu], mHu2 + Mu^2 - dTerm}} + gaugeFixing, Ah, ZA];
ewsbEqs = {
    vd (mHd2 + Mu^2 + dTerm) - vu B[Mu] - FlexibleSUSY`tadpole[1],
    vu (mHu2 + Mu^2 - dTerm) - vd B[Mu] - FlexibleSUSY`tadpole[2]
};

TestEquality[IsTrue[CheckEffectiveMASqr[B[Mu] (vd^2 + vu^2)/(vd vu), {ahMatrix}, ewsbEqs,
                                        vevDefinitions, matterSector]], True];
TestEquality[IsFalse[CheckEffectiveMASqr[2 B[Mu] (vd^2 + vu^2)/(vd vu), {ahMatrix}, ewsbEqs,
                                         vevDefinitions, matterSector]], True];
TestEquality[IsFalse[CheckEffectiveMASqr[B[Mu] (vd^2 + vu^2)/(2 vd vu), {ahMatrix}, ewsbEqs,
                                         vevDefinitions, matterSector]], True];

(* without massless Goldstone boson (wrong EWSB eqs.) nothing can be checked *)
TestEquality[IsIndeterminate[CheckEffectiveMASqr[B[Mu] (vd^2 + vu^2)/(vd vu), {ahMatrix},
                                                 ewsbEqs /. B[Mu] -> 2 B[Mu],
                                                 vevDefinitions, matterSector]], True];

(* ===== sfermion mass matrices ===== *)

Print["testing sfermion mass matrices ..."];

(* MSSM-like stop mass matrix with flavour violation, in the basis
   (uL1, uL2, uL3, uR1, uR2, uR3); gY without GUT normalization *)
gYSM = Sqrt[3/5] gY1;
dL = (gL2^2/2 - gYSM^2/6) (vd^2 - vu^2)/4;
dR = (2 gYSM^2/3) (vd^2 - vu^2)/4;
stopMatrix[sgnMu_, vUp_, vDown_] := Module[{ml, mr, x},
    ml = Table[mq2[i, j] + vUp^2/2 Sum[Yu[k, i] Yu[k, j], {k, 3}] + KroneckerDelta[i, j] dL, {i, 3}, {j, 3}];
    mr = Table[mu2[i, j] + vUp^2/2 Sum[Yu[i, k] Yu[j, k], {k, 3}] + KroneckerDelta[i, j] dR, {i, 3}, {j, 3}];
    x  = Table[(vUp T[Yu][j, i] - sgnMu vDown Yu[j, i] Mu)/Sqrt[2], {i, 3}, {j, 3}];
    ArrayFlatten[{{ml, x}, {Transpose[x], mr}}]
];
stopPars = {mq2, mu2, Yu, T[Yu]};
vevPars = {vd, vu, gYSM, gL2, Mu};

TestEquality[IsTrue[CheckSfermionMassMatrix[stopMatrix[1, vu, vd], "up", stopPars, vevPars]], True];
(* opposite sign of mu *)
TestEquality[IsFalse[CheckSfermionMassMatrix[stopMatrix[-1, vu, vd], "up", stopPars, vevPars]], True];
(* VEVs exchanged, i.e. tan(beta) inverted *)
TestEquality[IsFalse[CheckSfermionMassMatrix[stopMatrix[1, vd, vu], "up", stopPars, vevPars]], True];
(* A_t = T_u/Y_u would be wrong if T_u were defined with a factor *)
TestEquality[IsFalse[CheckSfermionMassMatrix[stopMatrix[1, vu, vd] /. T[Yu][i_, j_] :> 2 T[Yu][i, j],
                                             "up", stopPars, vevPars]], True];
(* g1 with GUT normalization taken for gY *)
TestEquality[IsFalse[CheckSfermionMassMatrix[stopMatrix[1, vu, vd], "up", stopPars, {vd, vu, gY1, gL2, Mu}]], True];
(* indices starting at 0, as in the generated code *)
TestEquality[IsTrue[CheckSfermionMassMatrix[stopMatrix[1, vu, vd] /. (p:(mq2 | mu2 | Yu | T[Yu]))[i_, j_] :> p[i - 1, j - 1],
                                            "up", stopPars, vevPars]], True];
(* Z' D-terms are neglected *)
TestEquality[IsTrue[CheckSfermionMassMatrix[stopMatrix[1, vu, vd] + gp^2 vS^2 IdentityMatrix[6], "up", stopPars, vevPars]], True];
(* NMSSM-like: mu_eff = lambda vS/Sqrt[2] *)
TestEquality[IsTrue[CheckSfermionMassMatrix[stopMatrix[1, vu, vd] /. Mu -> lam vS/Sqrt[2], "up", stopPars,
                                            {vd, vu, gYSM, gL2, lam vS/Sqrt[2]}]], True];

(* one generation only (NoFV models): 2x2 matrix of the third generation *)
stop2x2 = stopMatrix[1, vu, vd][[{3, 6}, {3, 6}]];
TestEquality[IsTrue[CheckSfermionMassMatrix[stop2x2, "up", stopPars, vevPars]], True];
TestEquality[IsFalse[CheckSfermionMassMatrix[stop2x2 /. Mu -> -Mu, "up", stopPars, vevPars]], True];

(* sneutrinos: only left-handed *)
sneutrinoMatrix = Table[ml2[i, j] + KroneckerDelta[i, j] (gL2^2/2 + gYSM^2/2) (vd^2 - vu^2)/4, {i, 3}, {j, 3}];
TestEquality[IsTrue[CheckSfermionMassMatrix[sneutrinoMatrix, "neutrino", {ml2, 0, 0, 0}, vevPars]], True];
TestEquality[IsFalse[CheckSfermionMassMatrix[sneutrinoMatrix /. vd^2 - vu^2 -> vu^2 - vd^2, "neutrino",
                                             {ml2, 0, 0, 0}, vevPars]], True];

TestEquality[IsIndeterminate[CheckSfermionMassMatrix[IdentityMatrix[4], "up", stopPars, vevPars]], True];

(* ===== quark masses ===== *)

Print["testing quark masses ..."];

topMatrix[s_, v_] := Table[s v Yu[j, i]/Sqrt[2], {i, 3}, {j, 3}];

TestEquality[IsTrue[CheckFermionMass[topMatrix[1, vu], Yu, vu, True]], True];
TestEquality[IsFalse[CheckFermionMass[topMatrix[-1, vu], Yu, vu, True]], True];
TestEquality[IsTrue[CheckFermionMass[topMatrix[-1, vu], Yu, vu, False]], True];
TestEquality[IsFalse[CheckFermionMass[topMatrix[1, vd], Yu, vu, True]], True];
TestEquality[IsFalse[CheckFermionMass[topMatrix[1, vu] Sqrt[2], Yu, vu, False]], True];
TestEquality[IsTrue[CheckFermionMass[{{vu Yu[3, 3]/Sqrt[2]}}, Yu, vu, True]], True];

(* ===== normalization of the VEVs ===== *)

Print["testing the normalization of the VEVs ..."];

TestEquality[IsTrue[CheckWMass[{{gL2^2 (vd^2 + vu^2)/4}}, gL2, {vd, vu}]], True];
TestEquality[IsFalse[CheckWMass[{{gL2^2 (vd^2 + vu^2)/2}}, gL2, {vd, vu}]], True];
(* triplet VEV neglected *)
TestEquality[IsTrue[CheckWMass[{{gL2^2 (vd^2 + vu^2 + 4 vS^2)/4}}, gL2, {vd, vu}]], True];

(* SM-like VEV normalized as v = 174 GeV (SplitMSSM): m_t = y_t v *)
wSplit = {{gL2^2 v^2/2}};
TestEquality[IsTrue[CheckFermionMass[{{v Yu[3, 3]}}, Yu, GetSMLikeVEV[wSplit, gL2, v], False]], True];
TestEquality[IsFalse[CheckFermionMass[{{v Yu[3, 3]/Sqrt[2]}}, Yu, GetSMLikeVEV[wSplit, gL2, v], False]], True];
(* SM: v = 246 GeV *)
TestEquality[IsTrue[CheckFermionMass[{{v Yu[3, 3]/Sqrt[2]}}, Yu, GetSMLikeVEV[{{gL2^2 v^2/4}}, gL2, v], False]], True];
TestEquality[IsIndeterminate[CheckFermionMass[{{v Yu[3, 3]}}, Yu, GetSMLikeVEV[{{1, 0}, {0, 1}}, gL2, v], False]], True];

PrintTestSummary[];
