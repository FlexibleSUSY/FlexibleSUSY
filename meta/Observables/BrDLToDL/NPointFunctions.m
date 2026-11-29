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
(* Leptoquark-like scalars with a fermion-number violating coupling (both
   fermions incoming or both outgoing in FeynArts, C[F_q, F_l, S] or
   C[-F_q, -F_l, -S]) to a coloured fermion and a lepton, e.g. the S3
   leptoquark, which couples q l.  The leptons are the external lepton and the
   fermions that share a coupling with it and a vector boson (its W partner).
   Boxes with them have Dirac chains from a quark to a lepton with
   charge-conjugation matrices, which aren't mapped to the operator basis yet
   (TODO: support them).  These boxes are removed: they only give operators that
   already have a tree-level part from the same scalars, so the leading order
   of each coefficient doesn't change, unless the tree level vanishes for the
   transition while the box doesn't.  Charge-conjugate couplings between other
   fermions (e.g. C[F_u, F_chargino, S] in the MSSM) are handled and kept. *)
fieldClass[f_] := (f /. -x_ :> x) /. (h:FeynArts`F | FeynArts`S | FeynArts`V)[n_, ___] :> h[n];
couplingFields[] := List @@@ FeynArts`M$CouplingMatrices[[All, 1]];
colouredQ[f_] := !FreeQ[FeynArts`Indices@fieldClass@f, c_Symbol /; SymbolName@c === "Colour"];
leptonClasses[lepton_] := leptonClasses[lepton] = DeleteDuplicates@Join[{fieldClass@lepton},
   Cases[couplingFields[], {a_, b_, v_} /;
      MatchQ[fieldClass@v, FeynArts`V[_]] && MatchQ[fieldClass /@ {a, b}, {FeynArts`F[_], FeynArts`F[_]}] &&
      MemberQ[fieldClass /@ {a, b}, fieldClass@lepton] :>
      Sequence @@ DeleteCases[fieldClass /@ {a, b}, fieldClass@lepton]]];
fermionNumberViolatingScalars[lepton_] :=
   fermionNumberViolatingScalars[lepton] =
   DeleteDuplicates@Cases[couplingFields[],
      {a_, b_, s_} /;
         MatchQ[{a, b}, {FeynArts`F[__], FeynArts`F[__]} | {-FeynArts`F[__], -FeynArts`F[__]}] &&
         MatchQ[fieldClass@s, FeynArts`S[_]] &&
         Count[colouredQ /@ {a, b}, True] === 1 &&
         IntersectingQ[fieldClass /@ {a, b}, leptonClasses@lepton] :>
         First[fieldClass@s]
   ];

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
      boxAll -> {"remove boxes with two loop vectors", Count[LoopFields@##, FeynArts`V[__], Infinity] < 2&},
      boxAll -> {"remove fermion-number violating",
         FreeQ[LoopFields@##, FeynArts`S[Alternatives @@
            fermionNumberViolatingScalars[Field[#, 2]], ___]]&}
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

regularization[1] = {
   boxS -> D,
   boxU -> D
};

momenta[1] = {
   penguinT -> 2,
   boxS -> 2,
   boxU -> 2
};

sum[1] = {
   inSelfT  -> {"skip initial quark", {6, Field[#, 1]&}},
   outSelfT -> {"skip final quark",   {6, Field[#, 3]&}}
};

chains[1] = {
   {ExceptLoops} -> {1[k[4], ___] -> 0, 2[k[1], ___] -> 0}
};

mass[1] = {
   inSelfT -> {"keep initial quark mass untouched", Hold :> ExternalMass[1]},
   outSelfT -> {"keep final quark mass untouched", Hold :> ExternalMass[3]}
};
