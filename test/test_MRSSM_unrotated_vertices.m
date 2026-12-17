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

Needs["TestSuite`", "TestSuite.m"];
Needs["Vertices`", "Vertices.m"];

Start["MRSSM"];

(* The MRSSM defines Cha1 -> {Lp1, conj[Lm1]} with the mixing
   {{Lm1, UM1}, {Lp1, UP1}}: its left-handed component is rotated by
   the second matrix of the mixing list, UP1.  Cha2 -> {Lm2, conj[Lp2]}
   follows the order of its list {{Lm2, UM2}, {Lp2, UP2}}. *)

Print["Testing the order of the mixing matrices of Dirac fermions ..."];

TestEquality[TreeMasses`OrderDiracMixingMatrices[Cha1, {UM1, UP1}], {UP1, UM1}];
TestEquality[TreeMasses`OrderDiracMixingMatrices[Cha2, {UM2, UP2}], {UM2, UP2}];
TestEquality[TreeMasses`OrderDiracMixingMatrices[Chi, {ZN1, ZN2}], {ZN1, ZN2}];
TestEquality[TreeMasses`OrderDiracMixingMatrices[Fd, {ZDL, ZDR}], {ZDL, ZDR}];
TestEquality[TreeMasses`OrderDiracMixingMatrices[hh, ZH], ZH];

TestEquality[TreeMasses`IsDiracMixingReversed[Cha1], True];
TestEquality[TreeMasses`IsDiracMixingReversed[Cha2], False];
TestEquality[TreeMasses`IsDiracMixingReversed[Chi], False];
TestEquality[TreeMasses`IsDiracMixingReversed[Fd], False];
TestEquality[TreeMasses`IsDiracMixingReversed[hh], False];

Print["Testing the back-rotation of chargino couplings to the gauge basis ..."];

massMatrices = {
    TreeMasses`FSMassMatrix[0, Cha1, {UM1, UP1}],
    TreeMasses`FSMassMatrix[0, Cha2, {UM2, UP2}],
    TreeMasses`FSMassMatrix[0, Chi, {ZN1, ZN2}]
};

(* The mass-basis coupling Chabar_i gamma^mu (cL P_L + cR P_R) Chi W of
   Cha1 contains UP1[i, a] in cL and conj[UM1[i, a]] in cR (SARAH's
   vertex, with i replaced by the gauge index gO1 by VertexExp).
   Rotated back to the gauge basis, each must be multiplied by the
   conjugate of the same matrix (a unit matrix after the sum), so cL
   must not contain UM1 and cR not UP1.  Before the fix, both were
   rotated back with UM1 (cL then contained UM1^dagger UP1). *)
BackRotated[vertex_, field_, chirality_] :=
    Vertices`Private`InTermsOfRotatedVertex[
        vertex, SARAH`LorentzProduct[SARAH`gamma[SARAH`lt3], chirality],
        {SARAH`bar[field[{gO1}]], Chi[{gI2}], Susyno`LieGroups`conj[VWm]},
        massMatrices];

cha1PL = BackRotated[UP1[gO1, 1], UCha1, SARAH`PL];
cha1PR = BackRotated[Susyno`LieGroups`conj[UM1[gO1, 1]], UCha1, SARAH`PR];
cha2PL = BackRotated[UM2[gO1, 1], UCha2, SARAH`PL];
cha2PR = BackRotated[Susyno`LieGroups`conj[UP2[gO1, 1]], UCha2, SARAH`PR];

Print[InputForm /@ {cha1PL, cha1PR, cha2PL, cha2PR}];

TestEquality[Union @ Cases[cha1PL, UM1 | UP1, {0, Infinity}, Heads -> True], {UP1}];
TestEquality[Union @ Cases[cha1PR, UM1 | UP1, {0, Infinity}, Heads -> True], {UM1}];
TestEquality[Union @ Cases[cha2PL, UM2 | UP2, {0, Infinity}, Heads -> True], {UM2}];
TestEquality[Union @ Cases[cha2PR, UM2 | UP2, {0, Infinity}, Heads -> True], {UP2}];

PrintTestSummary[];
