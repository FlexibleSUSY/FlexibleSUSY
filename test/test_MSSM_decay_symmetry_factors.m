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
   FeynArts' RelativeCF, with fields of the MSSM. Two parallel lines of the
   same charged field occur only in models with e.g. doubly charged scalars
   (LRLR), but the factor depends only on the fields of the lines, so they
   are tested with fields of the MSSM too. *)

Get["utils/load-FlexibleSUSY.m"];

Needs["TestSuite`", "TestSuite.m"];
Needs["Decays`", "Decays.m"];

Start["MSSM"];

sf = Decays`Private`SymmetryFactorForInsertion;

(* The lines are {vertex1, vertex2} -> field at vertex1 with
   vertex1 <= vertex2. The vertices 1, 2 and 3 are the external ones. *)

(* tadpole-like diagram: a line from vertex 4 that closes on itself *)
selfLoop[f_] := sf[{{1, 4} -> hh, {2, 5} -> VP, {3, 5} -> VP,
                    {4, 4} -> f, {4, 5} -> hh}];

(* bubble: two lines between the internal vertices 4 and 5 *)
bubble[f1_, f2_] := sf[{{1, 4} -> hh, {2, 5} -> VP, {3, 5} -> VP,
                        {4, 5} -> f1, {4, 5} -> f2}];

(* triangle: no two lines between the same vertices *)
triangle[f1_, f2_, f3_] := sf[{{1, 4} -> hh, {2, 5} -> VP, {3, 6} -> VP,
                               {4, 5} -> f1, {4, 6} -> f2, {5, 6} -> f3}];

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
(* the same complex field in both lines, in the same direction: the lines are
   interchangeable *)
TestEquality[bubble[Hpm, Hpm], 1];
TestEquality[bubble[conj[Hpm], conj[Hpm]], 1];
TestEquality[bubble[VWm, VWm], 1];
TestEquality[bubble[conj[VWm], conj[VWm]], 1];
TestEquality[bubble[Fu, Fu], 1];
TestEquality[bubble[bar[Fu], bar[Fu]], 1];
(* different fields of the same generic type *)
TestEquality[bubble[hh, Ah], 2];
TestEquality[bubble[VZ, VP], 2];
TestEquality[bubble[Su, conj[Sd]], 2];
TestEquality[bubble[Chi, Cha], 2];
(* fields of different generic types are never interchangeable *)
TestEquality[bubble[hh, VZ], 1];
TestEquality[bubble[Hpm, VWm], 1];
TestEquality[bubble[Su, VG], 1];

Print["testing triangles ..."];

TestEquality[triangle[Fu, bar[Fu], Fu], 1];
TestEquality[triangle[hh, hh, hh], 1];
TestEquality[triangle[Hpm, conj[VWm], Hpm], 1];

Print["testing lines at external vertices ..."];

(* two lines between an external and an internal vertex, and a line
   that closes on an external vertex, are not internal lines *)
TestEquality[
   sf[{{1, 1} -> hh, {1, 4} -> hh, {1, 4} -> hh, {2, 4} -> VP, {3, 4} -> VP}],
   1
];

PrintTestSummary[];
