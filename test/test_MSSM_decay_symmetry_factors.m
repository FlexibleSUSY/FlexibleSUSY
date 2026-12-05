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

(* Tests the symmetry factor S_gen/S_class of the 1-loop decay diagrams
   (Decays`Private`SymmetryFactorForInsertion), which corresponds to
   FeynArts' RelativeCF, with fields of the MSSM. *)

Get["utils/load-FlexibleSUSY.m"];

Needs["TestSuite`", "TestSuite.m"];
Needs["Decays`", "Decays.m"];

Start["MSSM"];

sf = Decays`Private`SymmetryFactorForInsertion;

(* Field[1], Field[2], Field[3] are the external fields at the external
   vertices 1, 2 and 3, the internal fields follow *)
assoc[internal__] :=
   MapIndexed[Field[First[#2]] -> #1&, {hh, VP, VP, internal}];

(* tadpole-like diagram: a line from vertex 4 that closes on itself *)
selfLoopEdges = {{1, 4} -> Field[1], {2, 5} -> Field[2], {3, 5} -> Field[3],
                 {4, 5} -> Field[4], {4, 4} -> Field[5]};

selfLoop[f_] := sf[selfLoopEdges, assoc[hh, f]];

(* bubble: two lines between the internal vertices 4 and 5 *)
bubbleEdges = {{1, 4} -> Field[1], {2, 5} -> Field[2], {3, 5} -> Field[3],
               {4, 5} -> Field[4], {5, 4} -> Field[5]};

bubble[f1_, f2_] := sf[bubbleEdges, assoc[f1, f2]];

(* triangle: no two lines between the same vertices *)
triangleEdges = {{1, 4} -> Field[1], {2, 5} -> Field[2], {3, 6} -> Field[3],
                 {4, 5} -> Field[4], {5, 6} -> Field[5], {6, 4} -> Field[6]};

Print["testing self-loops ..."];

(* a self-conjugate field: S_class = S_gen = 2 *)
TestEquality[selfLoop[hh], 1];
TestEquality[selfLoop[Ah], 1];
TestEquality[selfLoop[VZ], 1];
TestEquality[selfLoop[VG], 1];
(* a complex field: S_class = 1 *)
TestEquality[selfLoop[Hpm], 2];
TestEquality[selfLoop[conj[Hpm]], 2];
TestEquality[selfLoop[Su], 2];
TestEquality[selfLoop[conj[Su]], 2];
TestEquality[selfLoop[VWm], 2];

Print["testing bubbles ..."];

(* identical self-conjugate fields *)
TestEquality[bubble[hh, hh], 1];
TestEquality[bubble[VZ, VZ], 1];
TestEquality[bubble[VG, VG], 1];
TestEquality[bubble[Chi, Chi], 1];
TestEquality[bubble[Glu, Glu], 1];
(* a complex field and its antifield *)
TestEquality[bubble[Hpm, conj[Hpm]], 2];
TestEquality[bubble[conj[Su], Su], 2];
TestEquality[bubble[VWm, conj[VWm]], 2];
TestEquality[bubble[Cha, bar[Cha]], 2];
TestEquality[bubble[Fu, bar[Fu]], 2];
(* different fields of the same generic type *)
TestEquality[bubble[hh, Ah], 2];
TestEquality[bubble[VZ, VP], 2];
TestEquality[bubble[Su, conj[Sd]], 2];
TestEquality[bubble[Chi, Cha], 2];
(* fields of different generic types are never interchangeable *)
TestEquality[bubble[hh, VZ], 1];
TestEquality[bubble[Hpm, VWm], 1];
TestEquality[bubble[Su, VG], 1];

(* the order of the vertices of a line doesn't matter *)
TestEquality[
   sf[bubbleEdges /. ({5, 4} -> f_) :> ({4, 5} -> f), assoc[hh, hh]],
   1
];
TestEquality[
   sf[bubbleEdges /. ({5, 4} -> f_) :> ({4, 5} -> f), assoc[Hpm, conj[Hpm]]],
   2
];

Print["testing triangles ..."];

TestEquality[sf[triangleEdges, assoc[Fu, Fu, Fu]], 1];
TestEquality[sf[triangleEdges, assoc[hh, hh, hh]], 1];
TestEquality[sf[triangleEdges, assoc[Hpm, VWm, Hpm]], 1];

Print["testing lines at external vertices ..."];

(* two lines between an external and an internal vertex, and a line
   that closes on an external vertex, are not internal lines *)
TestEquality[
   sf[{{1, 4} -> Field[1], {1, 4} -> Field[4], {2, 4} -> Field[2],
       {3, 4} -> Field[3], {1, 1} -> Field[5]}, assoc[hh, hh]],
   1
];

PrintTestSummary[];
