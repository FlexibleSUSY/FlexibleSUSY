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

(* NPointFunctions settings of the BSM corrections to muon decay in Delta r
   (WeinbergAngle`CreateDeltaVBNPointFunctions), not an observable: the
   process {l_i, nu_j} -> {nu_k, l_l} (fields 1, 2 -> 3, 4), with the W
   between 1-3 and 2-4 (T channel), spinor chains <3|..|1> <4|..|2>, and the
   1PI self-energies {f} -> {f} of the leptons.

   Processes:
     muonDecayTree        tree level, charged vector exchange (W)
     muonDecayBoxes       1-loop boxes
     muonDecayVertex      1-loop vertex correction at the 1-3 vertex and the
                          self-energy on the leg of field 1 with another
                          internal lepton (the diagonal one is the wave
                          function); the legs of the neutrinos are left out,
                          the C++ code takes their self-energies as a matrix
                          (muon_decay_amplitudes.hpp)
     muonDecaySelfEnergy  1PI self-energy of a lepton

   The 1-loop processes leave out loops with vector bosons, as the
   analytic calculation in WeinbergAngle.m does; the Goldstone bosons are
   left out in the C++ code. *)

(* any 1PI topology of the 2-point function (no tree-level propagator) *)
selfEnergyIrreducible[t_] := FreeQ[t, FeynArts`Internal];

topologies[0] = {
   muonDecayTree -> treeT
};

topologies[1] = {
   muonDecayBoxes -> boxAll,
   muonDecayVertex -> penguinT,
   muonDecaySelfEnergy -> selfEnergyIrreducible
};

diagrams[0, Present] = {
   muonDecayTree -> {
      treeT -> {"remove tree scalars", FreeQ[TreeFields@##, FeynArts`S]&}
   }
};

diagrams[1, Present] = {
   muonDecayBoxes -> {
      boxAll -> {"remove loop vectors", FreeQ[LoopFields@##, FeynArts`V]&}
   },
   muonDecayVertex -> {
      triangleT -> {"remove loop vectors", FreeQ[LoopFields@##, FeynArts`V]&},
      inSelfT -> {"remove loop vectors", FreeQ[LoopFields@##, FeynArts`V]&},
      outSelfT -> {"remove the neutrino leg", False&}
   },
   muonDecaySelfEnergy -> {
      selfEnergyIrreducible -> {"remove loop vectors", FreeQ[LoopFields@##, FeynArts`V]&}
   }
};

order[] := If[Tr@$externalFieldNumbers === 2, {2, 1}, {3, 1, 4, 2}];

regularization[1] = {
   boxAll -> D
};

momenta[1] = {
   penguinT -> 2,
   boxAll -> 2
};

sum[1] = {
   inSelfT -> {"skip the external lepton", {6, Field[#, 1]&}}
};

(* the chain rules are chosen by the option ZeroExternalMomenta: ExceptLoops
   for the vertex, True for the boxes, False for the self-energies *)
chains[1] = {
   ExceptLoops -> {1[k[4|2], ___] -> 0, 2[k[3|1], ___] -> 0},
   True -> {},
   False -> {}
};

mass[1] = {
   inSelfT -> {"keep the external lepton mass", Hold :> ExternalMass[1]}
};
