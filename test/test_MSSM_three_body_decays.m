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

(* Tests the creation of the tree-level three-body decays (ThreeBodyDecays`)
   in the MSSM: final states, diagrams, colour factors, the mapping of the
   vertices onto the canonical couplings and the generated code. *)

Get["utils/load-FlexibleSUSY.m"];

Needs["TestSuite`", "TestSuite.m"];
Needs["CXXDiagrams`", "CXXDiagrams.m"];
Needs["Decays`", "Decays.m"];
Needs["ThreeBodyDecays`", "ThreeBodyDecays.m"];

Start["MSSM"];

{susyBetaFunctions, susyBreakingBetaFunctions} =
  FlexibleSUSY`ReadSARAHBetaFunctions[];
allParameters =
  FlexibleSUSY`SetupModelParameters[susyBetaFunctions,
   susyBreakingBetaFunctions];

{massMatrices, Lat$massMatrices} =
  FlexibleSUSY`SetupMassMatrices[allParameters];
FlexibleSUSY`SetupOutputParameters[massMatrices];
FlexibleSUSY`FSModelName = "MSSM";

finalStateParticles = Decays`CreateCompleteParticleList[
   Select[TreeMasses`GetParticles[], !TreeMasses`IsGhost[#]&]];

(* the decay with the given final state (in any order) *)
FindDecay[decays_List, finalState_List] :=
   Select[decays, Sort[#[[2]]] === Sort[finalState]&];

Diagrams[decay_] := decay[[3]];
Pairing[d_] := d[[1]];
Propagator[d_] := d[[2]];

Print["testing the order of the fermions in a vertex ..."];

(* the desired order is {barred, unbarred, boson}: Cp[Cha, Chi, ...] is
   sorted to Cp[Chi, Cha, ...], the reversed chain *)
With[{v = ThreeBodyDecays`Private`SortVertex[{Cha, Chi, conj[VWm]}, {"a", "b", "c"}]},
   TestEquality[v[[1]], {Chi, Cha, conj[VWm]}];
   TestEquality[v[[2]], {"b", "a", "c"}];
   TestEquality[v[[3]], True];
];
With[{v = ThreeBodyDecays`Private`SortVertex[{Chi, Cha, conj[VWm]}, {"a", "b", "c"}]},
   TestEquality[v[[3]], False];
];
(* identical fields keep their order (no reversal) *)
With[{v = ThreeBodyDecays`Private`SortVertex[{Chi, Chi, VZ}, {"a", "b", "c"}]},
   TestEquality[v[[2]], {"a", "b", "c"}];
   TestEquality[v[[3]], False];
];

Print["testing F -> F F F ..."];

chiDecays = ThreeBodyDecays`GetThreeBodyDecaysForParticle[Chi, finalStateParticles];

With[{dec = FindDecay[chiDecays, {Chi, Fd, bar[Fd]}]},
   TestEquality[Length[dec], 1];
   (* h, A, Z between (Chi Chi) and (d dbar), sdown in the two other pairings *)
   TestEquality[Sort[Pairing /@ Diagrams[First[dec]]], {1, 1, 1, 2, 3}];
   TestEquality[Sort[(Propagator /@ Diagrams[First[dec]]) /. conj -> Identity], Sort[{Ah, hh, VZ, Sd, Sd}]];
   (* colour factor N_c = 3 for all pairs of diagrams *)
   TestEquality[Union[Flatten[ThreeBodyDecays`ColourMatrix[First[dec]]]], {3.}];
   TestEquality[StringContainsQ[ThreeBodyDecays`Private`CreateThreeBodyWidthFunction[First[dec]],
                                "three_body::FFFF_width"], True];
];

(* chi -> chi chi chi exists (h, A, Z in all three pairings) *)
With[{dec = FindDecay[chiDecays, {Chi, Chi, Chi}]},
   TestEquality[Length[dec], 1];
   TestEquality[Length[Diagrams[First[dec]]], 9];
];

(* no decays into final states without a vertex with the decaying particle *)
TestEquality[FindDecay[chiDecays, {Glu, Glu, Glu}], {}];

Print["testing colour factors ..."];

gluDecays = ThreeBodyDecays`GetThreeBodyDecaysForParticle[Glu, finalStateParticles];

With[{dec = FindDecay[gluDecays, {Chi, Fd, bar[Fd]}]},
   TestEquality[Length[dec], 1];
   (* sdown in pairings 2 and 3 *)
   TestEquality[Sort[Pairing /@ Diagrams[First[dec]]], {2, 3}];
   (* sum_{a,i,j} |lambda^a_ij|^2 / 8 = 16/8 = 2 per |coefficient of lambda|^2,
      with the 1/8 of the gluino colour average: the matrix holds sum C C^* / 8 *)
   TestCloseRel[Flatten[ThreeBodyDecays`ColourMatrix[First[dec]]], {2., 2., 2., 2.}, 1*^-12];
];

(* a gluino can't decay into a gluino *)
TestEquality[Select[gluDecays, MemberQ[#[[2]], Glu]&], {}];

Print["testing S -> S F F and S -> F F V ..."];

suDecays = ThreeBodyDecays`GetThreeBodyDecaysForParticle[Su, finalStateParticles];

(* stop -> b W+ chi0: top and chargino propagators, and sdown with Su -> Sd W+ *)
With[{dec = FindDecay[suDecays, {Chi, Fd, conj[VWm]}]},
   TestEquality[Length[dec], 1];
   TestEquality[ThreeBodyDecays`Private`DecayClass[Su, First[dec][[2]]], "SFFV"];
   TestEquality[Sort[DeleteDuplicates[(Propagator /@ Diagrams[First[dec]]) /. {conj -> Identity, bar -> Identity}]],
                Sort[{Fu, Cha, Sd}]];
   TestEquality[StringContainsQ[ThreeBodyDecays`Private`CreateThreeBodyWidthFunction[First[dec]],
                                "three_body::SFFV_width"], True];
];

(* stop -> b sneutrino l+ via charginos *)
With[{dec = FindDecay[suDecays, {Sv, Fd, bar[Fe]}]},
   TestEquality[Length[dec], 1];
   TestEquality[ThreeBodyDecays`Private`DecayClass[Su, First[dec][[2]]], "SFFS"];
   TestEquality[DeleteDuplicates[(Propagator /@ Diagrams[First[dec]]) /. bar -> Identity], {Cha}];
];

(* no final-state photons or gluons *)
TestEquality[Select[suDecays, MemberQ[#[[2]], VP | VG]&], {}];

Print["testing the switch between two- and three-body decays ..."];

(* the sum of the tree-level two-body widths is only calculated with three-body decays *)
With[{code = Decays`Private`CreateDecaysCalculationFunction[{Chi, {}}, "// three-body\n"]},
   TestEquality[StringContainsQ[code, "double tree_level_2body_width = 0.;"], True];
   TestEquality[StringContainsQ[code, "// three-body"], True];
];
With[{code = Decays`Private`CreateDecaysCalculationFunction[{Chi, {}}]},
   TestEquality[StringContainsQ[code, "tree_level_2body_width"], False];
];

(* the three-body decays are only calculated if no tree-level two-body decay is open *)
With[{code = ThreeBodyDecays`CallThreeBodyDecays[chiDecays]},
   TestEquality[StringContainsQ[code, "if (tree_level_2body_width == 0.) {"], True];
   TestEquality[StringContainsQ[code, "with a BSM fermion"], False];
];

Print["testing the decays h -> V f f' with BSM fermions ..."];

hhDecays = ThreeBodyDecays`GetThreeBodyDecaysForParticle[hh, finalStateParticles];

IsOffShellVV[fs_List] := ThreeBodyDecays`IsOffShellVVDecay /@ FindDecay[hhDecays, fs];

TestEquality[IsOffShellVV[{Chi, Chi, VZ}], {True}];
TestEquality[IsOffShellVV[{Cha, bar[Cha], VZ}], {True}];
TestEquality[IsOffShellVV[{Cha, Chi, conj[VWm]}], {True}];
(* SM fermions: part of h -> Z Z and h -> W W *)
TestEquality[IsOffShellVV[{Fe, bar[Fe], VZ}], {False}];
TestEquality[IsOffShellVV[{Fv, bar[Fv], VZ}], {False}];
TestEquality[IsOffShellVV[{Fu, bar[Fd], VWm}], {False}];
(* no W or Z *)
TestEquality[IsOffShellVV[{hh, Chi, Chi}], {False}];
(* only the Higgs boson has the special treatment of h -> V V *)
TestEquality[ThreeBodyDecays`IsOffShellVVDecay /@
                FindDecay[ThreeBodyDecays`GetThreeBodyDecaysForParticle[Ah, finalStateParticles], {Chi, Chi, VZ}],
             {False}];

(* BSM generations of a field with SM ones, e.g. heavy neutrinos *)
TestEquality[ThreeBodyDecays`Private`BSMFermionCondition[{Chi, Chi, VZ}], "true"];
TestEquality[ThreeBodyDecays`Private`BSMFermionCondition[{Fe, bar[Fe], VZ}], "false"];
Block[{TreeMasses`IsSMParticleElementwise},
   TreeMasses`IsSMParticleElementwise[Fv] = {True, True, True, False, False, False};
   TreeMasses`IsSMParticleElementwise[Fe] = {True, True, True};
   TestEquality[ThreeBodyDecays`Private`BSMFermionCondition[{Fv, bar[Fv], VZ}], "gO1 >= 3 || gO2 >= 3"];
   TestEquality[ThreeBodyDecays`Private`BSMFermionCondition[{Fe, bar[Fv], VWm}], "gO2 >= 3"];
];

(* h -> Z LSP LSP with Z -> nu nubar adds to the invisible width *)
TestEquality[StringContainsQ[ThreeBodyDecays`Private`AddInvisibleWidth[First[FindDecay[hhDecays, {Chi, Chi, VZ}]]],
                             "add_invisible_width(field_as_string<hh>(in_idx), BR_Z_to_invisible*partial_width)"], True];
TestEquality[ThreeBodyDecays`Private`AddInvisibleWidth[First[FindDecay[hhDecays, {Cha, Chi, conj[VWm]}]]], ""];
TestEquality[ThreeBodyDecays`Private`AddInvisibleWidth[First[FindDecay[hhDecays, {Fv, bar[Fv], VZ}]]], ""];

(* below the V V threshold also with open two-body decays *)
TestEquality[ThreeBodyDecays`Private`OffShellVVGate[First[FindDecay[hhDecays, {Chi, Chi, VZ}]]],
             "tree_level_2body_width == 0. || (context.physical_mass<hh>(in_idx) < " <>
             "2*final_state_vector_mass<VZ>(context, qedqcd.displayPoleMZ(), out_idx_3))"];

(* calculated after the decays that need closed two-body decays *)
With[{code = ThreeBodyDecays`CallThreeBodyDecays[hhDecays],
      call = "partial_width_3body_hh_to_ChiChiVZ(context"},
   TestEquality[StringContainsQ[code, "if (tree_level_2body_width == 0.) {"], True];
   TestEquality[StringContainsQ[code, call], True];
   TestEquality[First[First[StringPosition[code, "with a BSM fermion"]]] <
                First[First[StringPosition[code, call]]], True];
   TestEquality[First[First[StringPosition[code, "partial_width_3body_hh_to_FebarFeVZ(context"]]] <
                First[First[StringPosition[code, "with a BSM fermion"]]], True];
];

Print["testing the per-particle switch FSEnableThreeBodyDecays ..."];

Block[{FlexibleSUSY`FSDecayParticles = {Chi, Cha, Glu, Su, VZ},
       FlexibleSUSY`FSEnableThreeBodyDecays},
   FlexibleSUSY`FSEnableThreeBodyDecays = True;
   FlexibleSUSY`Private`CheckThreeBodyDecaysOption[];
   TestEquality[FlexibleSUSY`FSEnableThreeBodyDecays, True];
   (* only fermions and scalars *)
   TestEquality[FlexibleSUSY`Private`ThreeBodyDecayParticles[{Chi, Cha, Glu, Su, VZ}], {Chi, Cha, Glu, Su}];

   FlexibleSUSY`FSEnableThreeBodyDecays = False;
   FlexibleSUSY`Private`CheckThreeBodyDecaysOption[];
   TestEquality[FlexibleSUSY`Private`ThreeBodyDecayParticles[{Chi, Cha, Glu, Su, VZ}], {}];

   (* conjugates are mapped to the particle; particles that don't decay and vectors are removed *)
   FlexibleSUSY`FSEnableThreeBodyDecays = {bar[Cha], Chi, Sd, VZ, Chi};
   FlexibleSUSY`Private`CheckThreeBodyDecaysOption[];
   TestEquality[FlexibleSUSY`FSEnableThreeBodyDecays, {Cha, Chi}];
   (* in the order of the decaying particles *)
   TestEquality[FlexibleSUSY`Private`ThreeBodyDecayParticles[{Chi, Cha, Glu, Su, VZ}], {Chi, Cha}];

   FlexibleSUSY`FSEnableThreeBodyDecays = Chi;
   FlexibleSUSY`Private`CheckThreeBodyDecaysOption[];
   TestEquality[FlexibleSUSY`FSEnableThreeBodyDecays, False];
];

PrintTestSummary[];
