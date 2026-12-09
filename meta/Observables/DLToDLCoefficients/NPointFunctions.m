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

(* Diagrams with W or Z bosons in the loop are kept: e.g. the W-H+ boxes, which
   form a gauge-independent set with the G+-H+ boxes (Feynman gauge).  Diagrams
   whose loop fields are all SM (W-top, G+-top, ...) are skipped in the
   generated sums.  Photons and gluons in the loop only appear in SM diagrams
   (QED/QCD corrections, infrared divergent at zero momenta) and are removed.
   Boxes with two vector bosons (W-W) are SM-only in the MSSM; their Dirac
   structure isn't reduced to the operator basis, so they are removed. *)
diagrams[1, Present] = {
   Vectors -> {
      penguinT -> {"remove external quarks", FreeQ[LoopFields@##, FieldPattern[#, 1|3]]&},
      penguinT -> {"remove massless loop vectors", FreeQ[LoopFields@##, v:FeynArts`V[__] /; FeynArts`TheMass[v] === 0]&}
   },
   Scalars -> {
      penguinT -> {"remove external quarks", FreeQ[LoopFields@##, FieldPattern[#, 1|3]]&},
      penguinT -> {"remove massless loop vectors", FreeQ[LoopFields@##, v:FeynArts`V[__] /; FeynArts`TheMass[v] === 0]&}
   },
   Boxes -> {
      boxAll -> {"remove external quarks", FreeQ[LoopFields@##, FieldPattern[#, 1|2|3|4]]&},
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

(* All boxes in D dimensions: FormCalc's Fierz rearrangement (FermionOrder)
   of one-loop chains is wrong with Dimension -> 4.  Boxes with scalars that
   couple fermion-number violating to a quark and a lepton (leptoquarks, e.g.
   S3: chains with charge-conjugation matrices) need it in every topology. *)
regularization[1] = {
   boxAll -> D
};

momenta[1] = {
   penguinT -> 2,
   boxAll -> 2
};

sum[1] = {
   inSelfT  -> {"skip initial quark", {6, Field[#, 1]&}},
   outSelfT -> {"skip final quark",   {6, Field[#, 3]&}}
};

chains[1] = {
   {ExceptLoops} -> {1[k[4], ___] -> 0, 2[k[1], ___] -> 0}
};

mass[1] = {
   triangleT -> {"initial quark mass to first order", FirstOrder :> ExternalMass[1]},
   triangleT -> {"final quark mass to first order", FirstOrder :> ExternalMass[3]},
   inSelfT -> {"keep initial quark mass untouched", Hold :> ExternalMass[1]},
   outSelfT -> {"keep final quark mass untouched", Hold :> ExternalMass[3]}
};
