(* Settings of the n-point function l q -> l' q (1: incoming lepton, 2: quark,
   3: outgoing lepton, 4: quark), the same as for d l -> d' l' in DLToDLCoefficients with
   the roles of quarks and leptons exchanged: tree-level exchange of vector
   and scalar bosons; at one loop the vector and scalar penguins of the lepton
   line (the photon penguin is added from the lepton-photon form factors) and
   the boxes. *)
topologies[0] = {
   {Vectors, Scalars} -> treeAll
};

topologies[1] = {
   {Vectors, Scalars} -> penguinT,
   Boxes -> boxAll
};

diagrams[0, Absent] = {
   Vectors -> {
      treeAll -> {"remove vector bosons", FreeQ[TreeFields@##, FeynArts`V]&}
   },
   Scalars -> {
      treeAll -> {"remove scalar bosons", FreeQ[TreeFields@##, FeynArts`S]&}
   }
};

diagrams[1, Present] = {
   Vectors -> {
      penguinT -> {"remove external leptons", FreeQ[LoopFields@##, FieldPattern[#, 1|3]]&},
      penguinT -> {"remove massless loop vectors", FreeQ[LoopFields@##, v:FeynArts`V[__] /; FeynArts`TheMass[v] === 0]&}
   },
   Scalars -> {
      penguinT -> {"remove external leptons", FreeQ[LoopFields@##, FieldPattern[#, 1|3]]&},
      penguinT -> {"remove massless loop vectors", FreeQ[LoopFields@##, v:FeynArts`V[__] /; FeynArts`TheMass[v] === 0]&}
   },
   Boxes -> {
      boxAll -> {"remove external fermions", FreeQ[LoopFields@##, FieldPattern[#, 1|2|3|4]]&},
      boxAll -> {"remove massless loop vectors", FreeQ[LoopFields@##, v:FeynArts`V[__] /; FeynArts`TheMass[v] === 0]&},
      boxAll -> {"remove boxes with two loop vectors", Count[LoopFields@##, FeynArts`V[__], Infinity] < 2&}
   }
};

diagrams[1, Absent] = {
   Vectors -> {
      penguinT -> {"remove tree vectors", FreeQ[TreeFields@##, FeynArts`V]&}
   },
   Scalars -> {
      penguinT -> {"remove tree scalars", FreeQ[TreeFields@##, FeynArts`S]&}
   }
};

amplitudes[0, Present] = {
   Vectors -> {
      treeAll -> {"remove photons", FreeQ[{##}, InternalMass[FeynArts`V, 5] -> 0]&}
   }
};

amplitudes[1, Present] = {
   Vectors -> {
      penguinT -> {"remove tree photons", FreeQ[{##}, InternalMass[FeynArts`V, 5] -> 0]&}
   }
};

order[] = {3, 1, 4, 2};

(* boxes in D dimensions: FormCalc's Fierz rearrangement is wrong with
   Dimension -> 4 (see DLToDLCoefficients, DeltaF2) *)
regularization[1] = {
   boxAll -> D
};

momenta[1] = {
   penguinT -> 2,
   boxAll -> 2
};

sum[1] = {
   inSelfT  -> {"skip initial lepton", {6, Field[#, 1]&}},
   outSelfT -> {"skip final lepton",   {6, Field[#, 3]&}}
};

chains[1] = {
   {ExceptLoops} -> {1[k[4], ___] -> 0, 2[k[1], ___] -> 0}
};

mass[1] = {
   triangleT -> {"initial lepton mass to first order", FirstOrder :> ExternalMass[1]},
   triangleT -> {"final lepton mass to first order", FirstOrder :> ExternalMass[3]},
   inSelfT -> {"keep initial lepton mass untouched", Hold :> ExternalMass[1]},
   outSelfT -> {"keep final lepton mass untouched", Hold :> ExternalMass[3]}
};
