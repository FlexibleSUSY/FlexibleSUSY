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
Needs["SelfEnergies`", "SelfEnergies.m"];

Print["testing SARAH's 1-loop self-energy diagrams of complex external fields ..."];

(* Fields of the MRSSM: hh is real, Chi a Dirac fermion, the others are
   complex scalars.  The diagrams are written as SARAH's
   ThreeParticleVertex2 returns them. *)
With[{cj = Susyno`LieGroups`conj, cp = SARAH`Cp},
Block[{SARAH`AntiField},
      SARAH`AntiField[f_Susyno`LieGroups`conj] := First[f];
      SARAH`AntiField[f_SARAH`bar] := First[f];
      SARAH`AntiField[hh] := hh;
      SARAH`AntiField[Chi] := SARAH`bar[Chi];
      SARAH`AntiField[f_Symbol] := Susyno`LieGroups`conj[f];

      (* the loop of (Su, conj[Rh]) is dropped by SARAH as complex
         conjugate of (Su, Rh) *)
      TestEquality[
          FixDiagramsOfComplexField[Su, {
              {Su, Rh, cp[cj[Su[{gO1}]], Su[{gI1}], Rh[{gI2}]], SSS, 1, 1},
              {Su, hh, cp[cj[Su[{gO1}]], Su[{gI1}], hh[{gI2}]], SSS, 1, 1},
              {Chi, Fu, cp[cj[Su[{gO1}]], Chi[{gI1}], Fu[{gI2}]], FFS, 1, 1}}],
          {{Su, Rh, cp[cj[Su[{gO1}]], Su[{gI1}], Rh[{gI2}]], SSS, 1, 1},
           {Su, hh, cp[cj[Su[{gO1}]], Su[{gI1}], hh[{gI2}]], SSS, 1, 1},
           {Chi, Fu, cp[cj[Su[{gO1}]], Chi[{gI1}], Fu[{gI2}]], FFS, 1, 1},
           {Su, cj[Rh], cp[cj[Su[{gO1}]], Su[{gI1}], cj[Rh[{gI2}]]], SSS, 1, 1}}];

      (* the external field at the second position, and a field without
         generation index *)
      TestEquality[
          FixDiagramsOfComplexField[Su, {
              {Rh, Su, cp[cj[Su[{gO1}]], Rh[{gI1}], Su[{gI2}]], SSS, 1, 1},
              {Su, SRdp, cp[cj[Su[{gO1}]], Su[{gI1}], SRdp], SSS, 1, 1}}],
          {{Rh, Su, cp[cj[Su[{gO1}]], Rh[{gI1}], Su[{gI2}]], SSS, 1, 1},
           {Su, SRdp, cp[cj[Su[{gO1}]], Su[{gI1}], SRdp], SSS, 1, 1},
           {cj[Rh], Su, cp[cj[Su[{gO1}]], cj[Rh[{gI1}]], Su[{gI2}]], SSS, 1, 1},
           {Su, cj[SRdp], cp[cj[Su[{gO1}]], Su[{gI1}], cj[SRdp]], SSS, 1, 1}}];

      (* no diagram is added twice *)
      TestEquality[
          FixDiagramsOfComplexField[Su, {
              {Su, Rh, cp[cj[Su[{gO1}]], Su[{gI1}], Rh[{gI2}]], SSS, 1, 1},
              {Su, cj[Rh], cp[cj[Su[{gO1}]], Su[{gI1}], cj[Rh[{gI2}]]], SSS, 1, 1}}],
          {{Su, Rh, cp[cj[Su[{gO1}]], Su[{gI1}], Rh[{gI2}]], SSS, 1, 1},
           {Su, cj[Rh], cp[cj[Su[{gO1}]], Su[{gI1}], cj[Rh[{gI2}]]], SSS, 1, 1}}];

      (* symmetry factor 1 for {conj[Su], Su}, 1/2 for identical fields *)
      TestEquality[
          FixDiagramsOfComplexField[Rh, {
              {cj[Su], Su, cp[cj[Rh[{gO1}]], cj[Su[{gI1}]], Su[{gI2}]], SSS, 3, 1/2},
              {Chi, Chi, cp[cj[Rh[{gO1}]], Chi[{gI1}], Chi[{gI2}]], FFS, 1, 1/2},
              {hh, hh, cp[cj[Rh[{gO1}]], hh[{gI1}], hh[{gI2}]], SSS, 1, 1/4}}],
          {{cj[Su], Su, cp[cj[Rh[{gO1}]], cj[Su[{gI1}]], Su[{gI2}]], SSS, 3, 1},
           {Chi, Chi, cp[cj[Rh[{gO1}]], Chi[{gI1}], Chi[{gI2}]], FFS, 1, 1/2},
           {hh, hh, cp[cj[Rh[{gO1}]], hh[{gI1}], hh[{gI2}]], SSS, 1, 1/2}}];

      (* a self-conjugate external field is left to SARAH *)
      With[{diagrams = {{cj[Su], Su, cp[hh[{gO1}], cj[Su[{gI1}]], Su[{gI2}]], SSS, 3, 1/2}}},
           TestEquality[FixDiagramsOfComplexField[hh, diagrams], diagrams]];
     ]];

(* SARAH's colour placeholder 999 *)

ColorPlaceholderQ = SelfEnergies`Private`ColorPlaceholderQ;
ReplaceUnresolved = SelfEnergies`Private`ReplaceUnresolvedContactColorFactors;
CheckPlaceholders = SelfEnergies`Private`CheckColorPlaceholders;

TestEquality[ColorPlaceholderQ /@ {999, 999/2, -999, 1/999, 998, 999., x}, {True, True, True, False, False, False, False}];

(* contact terms: 999 -> C, 999/2 -> C/2; 3-point terms are left alone *)
TestEquality[ReplaceUnresolved[999 sum[gI1, 1, 6, A0[m[gI1]] SARAH`Cp[VG, VG, conj[Sd[{gI1}]], Sd[{gI1}]]]],
             C sum[gI1, 1, 6, A0[m[gI1]] SARAH`Cp[VG, VG, conj[Sd[{gI1}]], Sd[{gI1}]]]];
TestEquality[ReplaceUnresolved[999/2 A0[m] SARAH`Cp[VG, VG, hh, hh]], C/2 A0[m] SARAH`Cp[VG, VG, hh, hh]];
TestEquality[ReplaceUnresolved[999 B0[p, m1, m2] SARAH`Cp[VG, Fu, Fu]], 999 B0[p, m1, m2] SARAH`Cp[VG, Fu, Fu]];

(* CheckColorPlaceholders returns its input when no placeholder is left
   and stops the code generation otherwise *)
withoutPlaceholder = {SelfEnergies`FSSelfEnergy[VG, C A0[m] SARAH`Cp[VG, VG, hh, hh]],
                      SelfEnergies`Tadpole[hh, 3 A0[m] SARAH`Cp[hh, Su, conj[Su]]]};
TestEquality[CheckPlaceholders[withoutPlaceholder, "self-energies"], withoutPlaceholder];

quitStatus[expr_] := Block[{Quit = Throw[{"quit", ##}, "quit"] &, WriteString = Null &}, Catch[expr; "no quit", "quit"]];
SetAttributes[quitStatus, HoldAll];

TestEquality[quitStatus[CheckPlaceholders[{SelfEnergies`FSSelfEnergy[VG, 999 B0[p, m1, m2] SARAH`Cp[VG, Fu, Fu]]}, "self-energies"]],
             {"quit", 1}];
TestEquality[quitStatus[CheckPlaceholders[{SelfEnergies`Tadpole[hh, 999/2 A0[m] SARAH`Cp[hh, Su, conj[Su]]]}, "tadpoles"]],
             {"quit", 1}];
TestEquality[quitStatus[CheckPlaceholders[withoutPlaceholder, "tadpoles"]], "no quit"];

Print["testing tables of loop functions and vertices ..."];

(* B1[0,0,0] (e.g. with p and the masses set to 0 by FSSelfEnergyRules)
   is written as 0 in C++: it gets no table, and the other zeros of the
   term (0.5, summation bounds) are left alone *)
Module[{tables, terms, sum, massless, massive},
       sum[b1_] := -1/2 SARAH`sum[gI2, 0, 2, (1/2 + b1) CpTest[gI2, gO1]];
       massless = sum[SARAH`B1[0, 0, 0]];
       massive  = sum[SARAH`B1[0, massSqr[gI2], 0]];
       {tables, terms} = SelfEnergies`TabulateCalls[
           {SARAH`B1[0, 0, 0], massless, massive} /. SARAH`sum -> FlexibleSUSY`SUM,
           {CpTest}, {"gO1" -> {0, 2}, "gO2" -> {0, 2}}, {}];
       TestEquality[StringCount[tables, "const auto "], 2];
       TestEquality[StringFreeQ[tables, " = 0;"], True];
       TestEquality[First[terms], "0"];
       TestEquality[StringFreeQ[terms, RegularExpression["tab\\d+\\.\\d"]], {True, True, True}];
       TestEquality[StringCount[terms, "SUM(gI2,0,2,"], {0, 1, 1}];
       (* the vertex and the massive loop function are still stored in tables *)
       TestEquality[StringCount[terms, RegularExpression["tab\\d+\\("]], {0, 1, 2}];
      ];

PrintTestSummary[];
