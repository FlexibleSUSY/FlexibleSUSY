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
