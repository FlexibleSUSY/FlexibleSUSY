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
      penguinT -> {"remove massless loop vectors", FreeQ[LoopFields@##, v:FeynArts`V[__] /; FeynArts`TheMass[v] === 0]&}
   },
   Scalars -> {
      penguinT -> {"remove massless loop vectors", FreeQ[LoopFields@##, v:FeynArts`V[__] /; FeynArts`TheMass[v] === 0]&}
   },
   (* boxes with fields of the external types in the loop are kept: they
      contribute e.g. with leptoquarks (an internal quark of the target type
      or an internal charged lepton) *)
   Boxes -> {
      boxAll -> {"remove massless loop vectors", FreeQ[LoopFields@##, v:FeynArts`V[__] /; FeynArts`TheMass[v] === 0]&}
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

(* all boxes in D dimensions (see DLToDLCoefficients) *)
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
   {ExceptLoops, OperatorsOnly} -> {1[k[4], ___] -> 0, 2[k[1], ___] -> 0}
};

mass[1] = {
   triangleT -> {"initial lepton mass to first order", FirstOrder :> ExternalMass[1]},
   triangleT -> {"final lepton mass to first order", FirstOrder :> ExternalMass[3]},
   inSelfT -> {"keep initial lepton mass untouched", Hold :> ExternalMass[1]},
   outSelfT -> {"keep final lepton mass untouched", Hold :> ExternalMass[3]}
};
