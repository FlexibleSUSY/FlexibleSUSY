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

(* Tests the selection of 2-body final states in Decays` in the MSSM. *)

Needs["TestSuite`", "TestSuite.m"];
Needs["Decays`", "Decays.m"];

workingDirectory = Directory[];
SARAH`SARAH[OutputDirectory] = CreateDirectory[];
SARAH`SARAH[InputDirectories] = {
    FileNameJoin[{workingDirectory, "sarah"}],
    ToFileName[{$sarahDir, "Models"}]
};
Print["SARAH output directory: ", SARAH`SARAH[OutputDirectory]];

Start["MSSM"];

FlexibleSUSY`FSEigenstates = SARAH`EWSB;

Print["testing IsScalarToScalarAndMasslessVector[] ..."];

isForbidden = Decays`Private`IsScalarToScalarAndMasslessVector;

(* scalar -> scalar + photon or gluon vanishes at every order *)
TestEquality[isForbidden[hh, {Ah, VP}], True];
TestEquality[isForbidden[Ah, {VP, hh}], True];
TestEquality[isForbidden[Sv, {Sv, VP}], True];
TestEquality[isForbidden[Su, {Su, VG}], True];
TestEquality[isForbidden[Su, {VP, Su}], True];
TestEquality[isForbidden[Hpm, {Hpm, VP}], True];
TestEquality[isForbidden[conj[Se], {conj[Se], VP}], True];

(* massive vectors have a longitudinal polarization *)
TestEquality[isForbidden[hh, {Ah, VZ}], False];
TestEquality[isForbidden[Hpm, {hh, VWm}], False];
TestEquality[isForbidden[Su, {Sd, conj[VWm]}], False];

(* other final states with a massless vector *)
TestEquality[isForbidden[hh, {VP, VP}], False];
TestEquality[isForbidden[hh, {VP, VZ}], False];
TestEquality[isForbidden[Hpm, {VWm, VP}], False];
TestEquality[isForbidden[hh, {VG, VG}], False];

(* the initial particle isn't a scalar *)
TestEquality[isForbidden[Chi, {Chi, VP}], False];
TestEquality[isForbidden[VZ, {hh, VP}], False];

(* no vector in the final state *)
TestEquality[isForbidden[hh, {Ah, Ah}], False];
TestEquality[isForbidden[Su, {Fu, Chi}], False];

Print["testing IsScalarToMasslessChiralFermionPair[] ..."];

TestEquality[Decays`Private`GetSingleChirality[Fv], "L"];
TestEquality[Decays`Private`GetSingleChirality[bar[Fv]], "L"];
TestEquality[Decays`Private`GetSingleChirality[Fe], None];
TestEquality[Decays`Private`GetSingleChirality[Chi], None];
TestEquality[Decays`Private`GetSingleChirality[hh], None];

isChiralZero = Decays`Private`IsScalarToMasslessChiralFermionPair;

(* scalar -> nu nubar with massless left-handed neutrinos vanishes *)
TestEquality[isChiralZero[hh, {bar[Fv], Fv}], True];
TestEquality[isChiralZero[Ah, {Fv, bar[Fv]}], True];

(* massive fermions or a massive partner *)
TestEquality[isChiralZero[hh, {bar[Fe], Fe}], False];
TestEquality[isChiralZero[Hpm, {bar[Fe], Fv}], False];
TestEquality[isChiralZero[Hpm, {Fv, bar[Fe]}], False];

(* no fermion-antifermion pair: not forbidden by chirality *)
TestEquality[isChiralZero[hh, {Fv, Fv}], False];
TestEquality[isChiralZero[hh, {bar[Fv], bar[Fv]}], False];

(* Majorana fermions have both chiralities *)
TestEquality[isChiralZero[hh, {Chi, Chi}], False];

(* the decaying particle isn't a scalar *)
TestEquality[isChiralZero[VZ, {bar[Fv], Fv}], False];
TestEquality[isChiralZero[Chi, {Fv, Sv}], False];

(* not two final-state particles *)
TestEquality[isChiralZero[hh, {bar[Fv], Fv, VZ}], False];

Print["testing OrderFinalState[] ..."];

order = Decays`Private`OrderFinalState;

(* X -> anti-X + Y: only the decaying particle is removed from the sorted
   vertex, not its antiparticle.  The fields only test the order; the
   MSSM has no such decays (they need e.g. a doubly charged scalar). *)
TestEquality[order[Fe, {bar[Fe], Hpm}], {bar[Fe], Hpm}];
TestEquality[order[Fe, {Hpm, bar[Fe]}], {bar[Fe], Hpm}];
TestEquality[order[bar[Fe], {Fe, Hpm}], {Fe, Hpm}];
TestEquality[order[Su, {conj[Su], hh}] // Sort, Sort[{conj[Su], hh}]];
TestEquality[order[VWm, {conj[VWm], hh}], {conj[VWm], hh}];
TestEquality[order[VWm, {hh, conj[VWm]}], {conj[VWm], hh}];

(* X -> X + Y: the decaying particle is removed once *)
TestEquality[order[Chi, {hh, Chi}], {Chi, hh}];
TestEquality[order[hh, {hh, hh}], {hh, hh}];
TestEquality[order[Fe, {VZ, Fe}], {Fe, VZ}];

(* X -> Y + anti-Y *)
TestEquality[order[hh, {Fe, bar[Fe]}], {bar[Fe], Fe}];
TestEquality[order[VZ, {VWm, conj[VWm]}] // Sort, Sort[{VWm, conj[VWm]}]];

Print["testing GetDecayCreationStatus[] ..."];

status = Decays`Private`GetDecayCreationStatus;
someDiagrams = {{1, {{topology, {insertion}}}}};

TestEquality[status[hh, {VP, VP}, {FSParticleDecay[hh, {VP, VP}, someDiagrams]}], "Done."];
(* a final state without any diagram, such as h -> nu nu in the SM *)
TestEquality[status[hh, {Fv, Fv}, {}], "No diagrams."];
TestEquality[status[hh, {Fv, Fv}, {FSParticleDecay[hh, {Fv, Fv}, {}]}], "No diagrams."];
(* loop-induced decay into two different octets, left out with a warning *)
TestEquality[status[Glu, {Glu, VG}, {}], "Left out."];

(* IsCPForbiddenScalarDecay[] checks the tree-level vertex, which needs
   SARAH's vertex lists *)
SA`CurrentStates = SARAH`EWSB;
SARAH`InitVertexCalculation[SARAH`EWSB, False];
SARAH`partDefinition = SARAH`ParticleDefinitions[SARAH`EWSB];
SARAH`Particles[SARAH`Current] = SARAH`Particles[SARAH`EWSB];
SARAH`MakeVertexList[SARAH`EWSB, SARAH`VerticesForLoops -> True];
SARAH`VertexList3 = {};
SARAH`VertexList4 = {};

Print["testing IsCPForbiddenScalarDecay[] ..."];

TestEquality[Decays`Private`GetDefiniteCP[hh], 1];
TestEquality[Decays`Private`GetDefiniteCP[Ah], -1];
TestEquality[Decays`Private`GetDefiniteCP[Hpm], 0];
TestEquality[Decays`Private`GetDefiniteCP[Sv], 0];

isCPForbidden = Decays`Private`IsCPForbiddenScalarDecay;

(* CP(S) != CP(S1) CP(S2) *)
TestEquality[isCPForbidden[hh, {hh, Ah}], True];
TestEquality[isCPForbidden[hh, {Ah, hh}], True];
TestEquality[isCPForbidden[Ah, {hh, hh}], True];
TestEquality[isCPForbidden[Ah, {Ah, Ah}], True];

(* CP(S) = CP(S1) for S -> S1 Z *)
TestEquality[isCPForbidden[hh, {hh, VZ}], True];
TestEquality[isCPForbidden[Ah, {VZ, Ah}], True];

(* CP-conserving decays *)
TestEquality[isCPForbidden[hh, {hh, hh}], False];
TestEquality[isCPForbidden[hh, {Ah, Ah}], False];
TestEquality[isCPForbidden[Ah, {hh, Ah}], False];
TestEquality[isCPForbidden[hh, {Ah, VZ}], False];
TestEquality[isCPForbidden[Ah, {hh, VZ}], False];

(* particles without a definite CP property, other final states *)
TestEquality[isCPForbidden[Hpm, {Hpm, hh}], False];
TestEquality[isCPForbidden[Hpm, {hh, VWm}], False];
TestEquality[isCPForbidden[hh, {Sv, conj[Sv]}], False];
TestEquality[isCPForbidden[Ah, {VZ, VZ}], False];
TestEquality[isCPForbidden[Ah, {VP, VP}], False];
TestEquality[isCPForbidden[Ah, {bar[Fd], Fd}], False];
TestEquality[isCPForbidden[Chi, {Chi, hh}], False];

PrintTestSummary[];
