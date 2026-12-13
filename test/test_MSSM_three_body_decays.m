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

Print["testing the numerical colour algebra ..."];

(* ColorMath's o: trace of generators, t = lambda/2 *)
TestEquality[ThreeBodyDecays`Private`EvaluateColour[Superscript[ColorMath`CMo, {1, 1}], {}], 1/2];
TestEquality[ThreeBodyDecays`Private`EvaluateColour[Superscript[ColorMath`CMo, {1, 2, 3}], {}], I/4];
TestEquality[ThreeBodyDecays`Private`EvaluateColour[Superscript[ColorMath`CMo, {1, 2, 1, 2}], {}], -1/8];
(* the form of MRSSM2 (gluino and sgluon vertices), with free indices *)
With[{expr = -2 Superscript[ColorMath`CMo, {a, b, d, c}] + 2 Superscript[ColorMath`CMo, {a, c, b, d}]},
   TestEquality[NumericQ[ThreeBodyDecays`Private`EvaluateColour[expr, {a -> 1, b -> 2, c -> 1, d -> 2}]], True];
];
TestEquality[ThreeBodyDecays`Private`EvaluateColour[ColorMath`TR ColorMath`Nc, {}], 3/2];

Print["testing the switch between two- and three-body decays ..."];

(* the three-body decays are calculated after the two-body decays of all
   particles, with the models kept from the two-body decays *)
With[{code = Decays`Private`CreateDecaysCalculationFunction[{Chi, {}}, True]},
   TestEquality[StringContainsQ[code, "three_body_models_Chi.at(gI1) = std::move(dec_model);"], True];
];
With[{code = Decays`Private`CreateDecaysCalculationFunction[{Chi, {}}]},
   TestEquality[StringContainsQ[code, "three_body_models"], False];
];
With[{code = ThreeBodyDecays`CreateThreeBodyDecaysFunctions[{{Chi, chiDecays}}]},
   TestEquality[StringContainsQ[code, "void CLASSNAME::calculate_Chi_three_body_decays(int gI1)"], True];
   TestEquality[StringContainsQ[code, "const auto& dec_model = three_body_models_Chi.at(gI1);"], True];
   TestEquality[StringContainsQ[code, "three_body_models_Chi.at(gI1).reset();"], True];
   (* no switch on the two-body decays: a final state is calculated if no propagator is resonant *)
   TestEquality[StringContainsQ[code, "tree_level_2body_width"], False];
];
(* one task for each state, also without ENABLE_THREADS, the heaviest first *)
With[{code = ThreeBodyDecays`CallThreeBodyDecaysFunctions[{{Chi, chiDecays}, {Cha, {}}}]},
   TestEquality[StringStartsQ[code, "set_propagator_widths();"], True];
   TestEquality[StringContainsQ[code, "tasks.reserve(6);"], True];
   TestEquality[StringContainsQ[code, "for (int i = 0; i < 2; ++i) {"], True];
   TestEquality[StringContainsQ[code, "tasks.push_back({three_body_weight_Cha(i), &CLASSNAME::calculate_Cha_three_body_decays, i});"], True];
   TestEquality[StringContainsQ[code, "std::stable_sort("], True];
   TestEquality[StringContainsQ[code, "Thread_pool tp(number_of_three_body_threads(n_working));"], True];
   TestEquality[StringContainsQ[code, "(this->*t.calculate)(t.index)"], True];
   TestEquality[StringContainsQ[code, "r.get();"], True];
];
(* the weight of a state: open channels times the squared number of diagrams *)
With[{code = ThreeBodyDecays`CreateThreeBodyDecaysFunctions[{{Chi, chiDecays}}]},
   TestEquality[StringContainsQ[code, "double CLASSNAME::three_body_weight_Chi(int gI1) const"], True];
   TestEquality[StringContainsQ[code, "weight += "], True];
];
(* 6 states of each squark propagator *)
With[{n = ThreeBodyDecays`Private`ThreeBodyDiagramCount[
                {ThreeBodyDecays`ThreeBodyDiagram[1, Sd, {}, {}], ThreeBodyDecays`ThreeBodyDiagram[2, Su, {}, {}]}]},
   TestEquality[n, 12];
];
TestEquality[ThreeBodyDecays`CallThreeBodyDecaysFunctions[{}], ""];
TestEquality[StringContainsQ[ThreeBodyDecays`CreateThreeBodyModelsMembers[{{Chi, chiDecays}}],
                             "std::array<std::shared_ptr<MSSM_mass_eigenstates_interface>, 4> three_body_models_Chi{};"], True];

(* the propagators have the total widths of the two-body decays *)
TestEquality[StringContainsQ[ThreeBodyDecays`Private`CreateThreeBodyWidthFunction[First[chiDecays]],
                             "d.width = propagator_width(fieldPDG<"], True];

Print["testing the decays h -> V f f' ..."];

hhDecays = ThreeBodyDecays`GetThreeBodyDecaysForParticle[hh, finalStateParticles];

IsHiggsVV[fs_List] := ThreeBodyDecays`IsHiggsVVDecay /@ FindDecay[hhDecays, fs];

TestEquality[IsHiggsVV[{Chi, Chi, VZ}], {True}];
TestEquality[IsHiggsVV[{Cha, bar[Cha], VZ}], {True}];
TestEquality[IsHiggsVV[{Cha, Chi, conj[VWm]}], {True}];
(* no W or Z *)
TestEquality[IsHiggsVV[{hh, Chi, Chi}], {False}];
(* SM fermions only: part of h -> Z Z and h -> W W, not created *)
TestEquality[FindDecay[hhDecays, {Fe, bar[Fe], VZ}], {}];
TestEquality[FindDecay[hhDecays, {Fv, bar[Fv], VZ}], {}];
TestEquality[FindDecay[hhDecays, {Fu, bar[Fd], VWm}], {}];
(* only the Higgs boson has the special treatment of h -> V V *)
With[{ahDecays = ThreeBodyDecays`GetThreeBodyDecaysForParticle[Ah, finalStateParticles]},
   TestEquality[ThreeBodyDecays`IsHiggsVVDecay /@ FindDecay[ahDecays, {Chi, Chi, VZ}], {False}];
   TestEquality[Length[FindDecay[ahDecays, {Fe, bar[Fe], VZ}]], 1];
];

(* BSM generations of a field with SM ones, e.g. heavy neutrinos *)
TestEquality[ThreeBodyDecays`Private`BSMFermionCondition[{Chi, Chi, VZ}], "true"];
TestEquality[ThreeBodyDecays`Private`BSMFermionCondition[{Fe, bar[Fe], VZ}], "false"];
Block[{TreeMasses`IsSMParticleElementwise},
   TreeMasses`IsSMParticleElementwise[Fv] = {True, True, True, False, False, False};
   TreeMasses`IsSMParticleElementwise[Fe] = {True, True, True};
   TestEquality[ThreeBodyDecays`Private`BSMFermionCondition[{Fv, bar[Fv], VZ}], "gO1 >= 3 || gO2 >= 3"];
   TestEquality[ThreeBodyDecays`Private`BSMFermionCondition[{Fe, bar[Fv], VWm}], "gO2 >= 3"];
];
(* such a condition skips the SM generations *)
TestEquality[StringContainsQ[ThreeBodyDecays`Private`CallThreeBodyDecay[First[FindDecay[hhDecays, {Chi, Chi, VZ}]],
                                                                        "gO1 >= 3 || gO2 >= 3"],
                             "if (!(gO1 >= 3 || gO2 >= 3)) {"], True];
TestEquality[StringContainsQ[ThreeBodyDecays`CallThreeBodyDecays[FindDecay[hhDecays, {Chi, Chi, VZ}]], "if (!("], False];

(* a negative remainder after the subtraction of resonances is no channel *)
With[{code = ThreeBodyDecays`CallThreeBodyDecays[FindDecay[hhDecays, {Chi, Chi, VZ}]]},
   TestEquality[StringContainsQ[code, "} else if (partial_width < -abs_tolerance) {"], True];
   TestEquality[StringContainsQ[code, "decays.add_unlisted_width(partial_width);"], True];
   (* a remainder within the integration tolerance is listed as zero *)
   TestEquality[StringContainsQ[code, "decays.set_decay(std::max(0., partial_width), {"], True];
];

(* h -> Z LSP LSP with Z -> nu nubar adds to the invisible width *)
TestEquality[StringContainsQ[ThreeBodyDecays`Private`AddInvisibleWidth[First[FindDecay[hhDecays, {Chi, Chi, VZ}]]],
                             "add_invisible_width(field_as_string<hh>(in_idx), BR_Z_to_invisible*partial_width)"], True];
TestEquality[ThreeBodyDecays`Private`AddInvisibleWidth[First[FindDecay[hhDecays, {Cha, Chi, conj[VWm]}]]], ""];
(* the states of the Higgs boson add to its invisible width in parallel *)
TestEquality[StringContainsQ[ThreeBodyDecays`Private`AddInvisibleWidth[First[FindDecay[hhDecays, {Chi, Chi, VZ}]]],
                             "const std::lock_guard<std::mutex> lock(neutral_higgs_effc_mutex);"], True];

Print["testing the per-particle switch FSEnableThreeBodyDecays ..."];

Block[{FlexibleSUSY`FSDecayParticles = {Chi, Cha, Glu, Su, VZ},
       FlexibleSUSY`FSCalculateDecays = True,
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

   (* without decays, three-body decays are switched off (with a warning) *)
   FlexibleSUSY`FSCalculateDecays = False;
   FlexibleSUSY`FSEnableThreeBodyDecays = True;
   FlexibleSUSY`Private`CheckThreeBodyDecaysOption[];
   TestEquality[FlexibleSUSY`FSEnableThreeBodyDecays, False];
   FlexibleSUSY`FSEnableThreeBodyDecays = {Chi};
   FlexibleSUSY`Private`CheckThreeBodyDecaysOption[];
   TestEquality[FlexibleSUSY`FSEnableThreeBodyDecays, False];
];

PrintTestSummary[];
