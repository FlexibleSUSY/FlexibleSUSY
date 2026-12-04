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
   EffectiveMu, EffectiveMASqr) with hand-written MSSM-like mass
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
SARAH`BetaVEV = {{vd, 0, 0}, {vu, 0, 0}, {vS, 0, 0}, {vL[1], 0, 0}};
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

PrintTestSummary[];
