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

PrintTestSummary[];
