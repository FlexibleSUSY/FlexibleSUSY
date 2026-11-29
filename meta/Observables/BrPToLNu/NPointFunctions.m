(* Charged-current d nu -> u l at tree level (W, charged Higgs, leptoquark
   exchange).  The leading order of P -> l nu is the tree level; one-loop
   corrections to an amplitude that the Standard Model has at tree level would
   be an incomplete next-to-leading order correction. *)
topologies[0] = {
   {Vectors, Scalars} -> treeAll
};

diagrams[0, Absent] = {
   Vectors -> {
      treeAll -> {"remove vector bosons", FreeQ[TreeFields@##, FeynArts`V]&}
   },
   Scalars -> {
      treeAll -> {"remove scalar bosons", FreeQ[TreeFields@##, FeynArts`S]&}
   }
};

order[] = {3, 1, 4, 2};
