(* Settings of the n-point function q q -> q' q' (two incoming quarks of the
   flavour qI, two outgoing of the flavour qO) for Delta F = 2 meson mixing.
   FormCalc rearranges all Dirac chains to (3 ... 1)(4 ... 2) with Fierz
   identities (FermionOrder), including the crossed
   diagrams and those with Majorana fermions (gluino, neutralino boxes). *)
topologies[0] = {
   {Vectors, Scalars} -> treeAll
};

topologies[1] = {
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

(* Photons and gluons only appear in QED and QCD corrections to the tree
   level (infrared divergent at zero momenta).  Boxes with the external
   quarks in the loop need a flavour-changing neutral coupling of a boson;
   at one loop they are a correction to the tree-level exchange of that
   boson. *)
diagrams[1, Present] = {
   Boxes -> {
      boxAll -> {"remove external quarks", FreeQ[LoopFields@##, FieldPattern[#, 1|2|3|4]]&},
      boxAll -> {"remove massless loop vectors", FreeQ[LoopFields@##, v:FeynArts`V[__] /; FeynArts`TheMass[v] === 0]&}
   }
};

amplitudes[0, Present] = {
   Vectors -> {
      treeAll -> {"remove photons", FreeQ[{##}, InternalMass[FeynArts`V, 5] -> 0]&}
   }
};

order[] = {3, 1, 4, 2};

(* The boxes are calculated in D dimensions (they are UV finite): with
   Dimension -> 4 FormCalc's Fierz rearrangement (FermionOrder) of one-loop
   chains gives wrong results, e.g. -2 instead of +1 times the directly
   ordered boxes with two Goldstone bosons (checked with FeynArts/FormCalc
   alone; BrLTo3L uses D for the same reason). *)
regularization[1] = {
   boxAll -> D
};

momenta[1] = {
   boxAll -> 2
};

(* terms with external momenta are suppressed by m_q/M and dropped *)
chains[1] = {
   {ExceptLoops} -> {1[___, k[_], ___] -> 0, 2[___, k[_], ___] -> 0}
};
