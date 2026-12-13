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

(* Tree-level decays of a fermion into three fermions through one scalar
   or massive vector boson, F0 -> F1 F2 F3.

   Every diagram is mapped onto one of the canonical forms of
   src/decays/three_body_decays.hpp:

      pairing p = 1, 2, 3:  [ubar_i A u_0] X [ubar_j B v_k],
      (i; j, k) = (1; 2, 3), (2; 1, 3), (3; 1, 2).

   The first fermion of a vertex Cp[F1, F2, X] is the barred field of the
   bilinear, so A = Cp[in(F_i), F0, X] and B = Cp[in(F_j), in(F_k), X^*],
   where in(F) is the label of the outgoing F as an incoming particle
   (its anti-field).  The generated code evaluates the vertices with the
   fields sorted by SortFieldsInCp; if the sorting swaps the two fermions,
   the vertex is the reversed chain, and the vector couplings are mapped
   back with (L, R) -> (-R, -L) (scalar couplings don't change).

   Propagators: physical scalars and massive vectors (unitary gauge);
   Goldstone bosons, ghosts and massless vectors are left out.

   Decays of a scalar into a scalar and two fermions, S0 -> S1 F2 F3, have the
   single fermion chain [ubar_2 ... v_3] (src/decays/three_body_decays.hpp,
   utils/three_body_decays/sffs.py):

      pairing 1: boson X between (S0, S1) and (F2, F3): A = Cp[S0, in(S1), X]
                 (for a vector the coefficient of p(S0) - p(in(S1)) = p0 + p1),
                 B = Cp[in(F2), in(F3), X^*];
      pairing 2: fermion Y, S0 at the vertex with F2:
                 A = Cp[in(F2), Y, S0], B = Cp[Y^*, in(F3), in(S1)];
      pairing 3: fermion Y, S0 at the vertex with F3:
                 A = Cp[in(F2), Y^*, in(S1)], B = Cp[Y, in(F3), S0],

   where Y is the label of the internal fermion at the vertex with S0.

   Decays of a scalar into two fermions and a massive vector, S0 -> F1 F2 V3,
   have the chain [ubar_1 ... v_2] (sffv.py):

      pairing 1: fermion Y, S0 at the vertex with F1, V3 at F2:
                 A = Cp[in(F1), Y, S0], B = Cp[Y^*, in(F2), in(V3)];
      pairing 2: fermion Y, S0 at the vertex with F2, V3 at F1:
                 A = Cp[in(F1), Y^*, in(V3)], B = Cp[Y, in(F2), S0];
      pairing 3: boson X, S0 -> X V3: A = Cp[S0, in(V3), X] (for a scalar X
                 the coefficient of p(S0) - p(X) = p0 + q, for a vector X of
                 g^{mu nu}), B = Cp[in(F1), in(F2), X^*]. *)

BeginPackage["ThreeBodyDecays`", {"SARAH`", "TreeMasses`", "CXXDiagrams`", "Vertices`",
                                  "Utils`", "CConversion`", "TextFormatting`"}];

FSThreeBodyDecay::usage = "FSThreeBodyDecay[initial, {p1, p2, p3}, {diagrams}, colourMatrix]: \
tree-level decay of a fermion into three fermions, of a scalar into a scalar p1 and two \
fermions p2, p3, or of a scalar into two fermions p1, p2 and a massive vector p3.";
ThreeBodyDiagram::usage = "ThreeBodyDiagram[pairing, propagator, vertexA, vertexB]: \
diagram of a three-body decay; vertexA and vertexB are {sorted fields, legs, reversed}.";

GetThreeBodyDecaysForParticle::usage = "GetThreeBodyDecaysForParticle[particle, \
finalStateParticles] returns the FSThreeBodyDecay[] of a fermion.";
GetVerticesForThreeBodyDecays::usage = "GetVerticesForThreeBodyDecays[decays] returns \
the (sorted) vertices needed by the three-body decays.";
CreateThreeBodyWidthPrototypes::usage = "";
CreateThreeBodyWidthFunctions::usage = "";
CallThreeBodyDecays::usage = "CallThreeBodyDecays[decays] returns the C++ code that \
calculates the three-body decays of one particle and adds them to the decay table.";
IsHiggsVVDecay::usage = "IsHiggsVVDecay[decay] returns True for a decay of the Higgs \
boson into two fermions and a W or Z boson.";
CreateThreeBodyDecaysPrototypes::usage = "CreateThreeBodyDecaysPrototypes[threeBodyDecays] \
returns the prototypes of the functions calculate_<particle>_three_body_decays(state); \
threeBodyDecays = {{particle, decays}, ...}.";
CreateThreeBodyDecaysFunctions::usage = "CreateThreeBodyDecaysFunctions[threeBodyDecays] \
returns the definitions of the functions calculate_<particle>_three_body_decays(state).";
ClearThreeBodyModels::usage = "ClearThreeBodyModels[threeBodyDecays] returns the code \
that resets the kept models of the decaying states.";
CreateThreeBodyModelsMembers::usage = "CreateThreeBodyModelsMembers[threeBodyDecays] returns \
the members that keep the models of the decaying states.";
CallThreeBodyDecaysFunctions::usage = "CallThreeBodyDecaysFunctions[particles] returns the \
calls of calculate_<particle>_three_body_decays(state) in parallel, after the two-body decays.";
ColourMatrix::usage = "ColourMatrix[decay] returns the colour matrix of a three-body decay.";

Begin["`Private`"];

(* graph vertices: 1 = F0, 2, 3, 4 = F1, F2, F3, 5 = vertex with F0, 6 = other vertex *)
ThreeBodyTopology[pairing_Integer /; 1 <= pairing <= 3] :=
    Module[{a = ConstantArray[0, {6, 6}], partner = pairing + 1,
            rest = Complement[{2, 3, 4}, {pairing + 1}]},
           a[[1, 5]] = a[[5, 1]] = 1;
           a[[partner, 5]] = a[[5, partner]] = 1;
           a[[5, 6]] = a[[6, 5]] = 1;
           (a[[#, 6]] = a[[6, #]] = 1)& /@ rest;
           a
          ];
Utils`MakeUnknownInputDefinition[ThreeBodyTopology];

(* final-state positions (1, 2, 3) of the partner of F0 and of the fermions at the other vertex *)
PairingLegs[1] = {1, {2, 3}};
PairingLegs[2] = {2, {1, 3}};
PairingLegs[3] = {3, {1, 2}};

StripConj[f_] := f /. {SARAH`bar -> Identity, Susyno`LieGroups`conj -> Identity};

IsAllowedPropagator[field_] :=
    !TreeMasses`IsGhost[field] &&
    (TreeMasses`IsScalar[field] || (TreeMasses`IsVector[field] && !TreeMasses`IsMassless[field])) &&
    TreeMasses`GetDimensionWithoutGoldstones[field] > 0;

(* Sorts the fields of a vertex as SortFieldsInCp does and returns
   {sorted fields, legs in sorted order, reversed}, where legs are the
   labels of the index arrays and reversed is True if the sorting swaps the
   two fermions (the desired order is {barred, unbarred, boson}). *)
SortVertex[fields_List, legs_List] :=
    Module[{sorted = Vertices`SortFieldsInCp[fields], used = {}, perm, firstFermion},
           (* greedy matching keeps the order of identical fields *)
           perm = (Function[f, With[{pos = First[Complement[Flatten[Position[fields, f, {1}, Heads -> False]], used]]},
                                    AppendTo[used, pos]; pos]] /@ sorted);
           firstFermion = First[Select[perm, (# <= 2)&]];
           {sorted, legs[[perm]], firstFermion === 2}
          ];

(* the diagram from CXXDiagrams`FeynmanDiagramsOfType in canonical form *)
ToThreeBodyDiagram[pairing_Integer, diagram_List] :=
    Module[{legs = diagram[[1 ;; 4]], vA = diagram[[5]], vB = diagram[[6]], i, j, k, X},
           {i, {j, k}} = PairingLegs[pairing];
           (* the internal field at the vertex with F0 *)
           X = Last[vA];
           ThreeBodyDiagram[
              pairing, X,
              SortVertex[{legs[[i + 1]], legs[[1]], X}, {"idx_" <> ToString[i], "idx_0", "idx_X"}],
              SortVertex[{legs[[j + 1]], legs[[k + 1]], TreeMasses`FSAntiField[X]},
                         {"idx_" <> ToString[j], "idx_" <> ToString[k], "idx_X"}]
           ]
          ];

IsAllowedFermionPropagator[field_] := TreeMasses`IsFermion[field] && !TreeMasses`IsGhost[field];

(* allowed propagator of a diagram from FeynmanDiagramsOfType *)
IsAllowedDiagram[initial_, pairing_, diagram_List] :=
    With[{X = Last[diagram[[5]]]},
         Which[
            !TreeMasses`IsScalar[initial], IsAllowedPropagator[X],
            (* S -> F F V: fermion propagators in pairings 1, 2 *)
            TreeMasses`IsVector[diagram[[4]]], If[pairing < 3, IsAllowedFermionPropagator[X], IsAllowedPropagator[X]],
            (* S -> S F F: fermion propagators in pairings 2, 3 *)
            True, If[pairing > 1, IsAllowedFermionPropagator[X], IsAllowedPropagator[X]]
         ]];

(* scalar decays S0 -> S1 F2 F3, see the comment at the top *)
ToSFFSDiagram[pairing_Integer, diagram_List] :=
    Module[{legs = diagram[[1 ;; 4]], vA = diagram[[5]], Y},
           Y = Last[vA];
           Switch[pairing,
              1, ThreeBodyDiagram[pairing, Y,
                    SortVertex[{legs[[1]], legs[[2]], Y}, {"idx_0", "idx_1", "idx_X"}],
                    SortVertex[{legs[[3]], legs[[4]], TreeMasses`FSAntiField[Y]}, {"idx_2", "idx_3", "idx_X"}]],
              2, ThreeBodyDiagram[pairing, Y,
                    SortVertex[{legs[[3]], Y, legs[[1]]}, {"idx_2", "idx_X", "idx_0"}],
                    SortVertex[{TreeMasses`FSAntiField[Y], legs[[4]], legs[[2]]}, {"idx_X", "idx_3", "idx_1"}]],
              3, ThreeBodyDiagram[pairing, Y,
                    SortVertex[{legs[[3]], TreeMasses`FSAntiField[Y], legs[[2]]}, {"idx_2", "idx_X", "idx_1"}],
                    SortVertex[{Y, legs[[4]], legs[[1]]}, {"idx_X", "idx_3", "idx_0"}]]
           ]
          ];

(* scalar decays S0 -> F1 F2 V3, see the comment at the top *)
ToSFFVDiagram[pairing_Integer, diagram_List] :=
    Module[{legs = diagram[[1 ;; 4]], vA = diagram[[5]], Y},
           Y = Last[vA];
           Switch[pairing,
              1, ThreeBodyDiagram[pairing, Y,
                    SortVertex[{legs[[2]], Y, legs[[1]]}, {"idx_1", "idx_X", "idx_0"}],
                    SortVertex[{TreeMasses`FSAntiField[Y], legs[[3]], legs[[4]]}, {"idx_X", "idx_2", "idx_3"}]],
              2, ThreeBodyDiagram[pairing, Y,
                    SortVertex[{legs[[2]], TreeMasses`FSAntiField[Y], legs[[4]]}, {"idx_1", "idx_X", "idx_3"}],
                    SortVertex[{Y, legs[[3]], legs[[1]]}, {"idx_X", "idx_2", "idx_0"}]],
              3, ThreeBodyDiagram[pairing, Y,
                    SortVertex[{legs[[1]], legs[[4]], Y}, {"idx_0", "idx_3", "idx_X"}],
                    SortVertex[{legs[[2]], legs[[3]], TreeMasses`FSAntiField[Y]}, {"idx_1", "idx_2", "idx_X"}]]
           ]
          ];

ToScalarDecayDiagram[pairing_Integer, diagram_List] :=
    If[TreeMasses`IsVector[diagram[[4]]], ToSFFVDiagram[pairing, diagram], ToSFFSDiagram[pairing, diagram]];

GetThreeBodyDiagrams[initial_, finalState_List] :=
    Module[{ext, diagrams},
           ext = {1 -> initial, 2 -> TreeMasses`FSAntiField[finalState[[1]]],
                  3 -> TreeMasses`FSAntiField[finalState[[2]]], 4 -> TreeMasses`FSAntiField[finalState[[3]]]};
           diagrams = Function[pairing,
                         {pairing, #, ThreeBodyTopology[pairing]}& /@
                            CXXDiagrams`FeynmanDiagramsOfType[ThreeBodyTopology[pairing], ext]] /@ {1, 2, 3};
           diagrams = Join @@ diagrams;
           Select[diagrams, IsAllowedDiagram[initial, #[[1]], #[[2]]]&]
          ];

(* numerical colour algebra *)
GellMann = {
   {{0, 1, 0}, {1, 0, 0}, {0, 0, 0}}, {{0, -I, 0}, {I, 0, 0}, {0, 0, 0}},
   {{1, 0, 0}, {0, -1, 0}, {0, 0, 0}}, {{0, 0, 1}, {0, 0, 0}, {1, 0, 0}},
   {{0, 0, -I}, {0, 0, 0}, {I, 0, 0}}, {{0, 0, 0}, {0, 0, 1}, {0, 1, 0}},
   {{0, 0, 0}, {0, 0, -I}, {0, I, 0}}, {{1, 0, 0}, {0, 1, 0}, {0, 0, -2}}/Sqrt[3]};
fNum[a_, b_, c_] := -I/4 Tr[GellMann[[a]] . GellMann[[b]] . GellMann[[c]] - GellMann[[b]] . GellMann[[a]] . GellMann[[c]]];
dNum[a_, b_, c_] := 1/4 Tr[GellMann[[a]] . GellMann[[b]] . GellMann[[c]] + GellMann[[b]] . GellMann[[a]] . GellMann[[c]]];

ColourDimension[f_] :=
    Switch[TreeMasses`GetColorRepresentation[f], S, 1, T | -T, 3, O, 8,
           _, Utils`AssertOrQuit[False, ThreeBodyDecays::colour, f]];
ThreeBodyDecays::colour = "Error: unsupported colour representation of `1` in a three-body decay.";
ThreeBodyDecays::colourexpr = "Error: can't evaluate the colour factor `1` of a three-body decay.";

(* colour factor of a diagram as a function of the colour indices of the 4 external legs *)
ColourFunction[pairing_, diagram_, topology_] :=
    Module[{indexed, cf, legIndices, vars},
           indexed = CXXDiagrams`IndexDiagramFromGraph[diagram, topology];
           cf = CXXDiagrams`ColourFactorForIndexedDiagramFromGraph[indexed, topology];
           legIndices = (Cases[#, ct_Symbol /; Vertices`SarahColorIndexQ[ct], {0, Infinity}]&) /@ indexed[[1 ;; 4]];
           Utils`AssertOrQuit[And @@ (Length[#] <= 1& /@ legIndices), ThreeBodyDecays::colourexpr, cf];
           vars = If[# === {}, Null, First[#]]& /@ legIndices;
           {vars, cf}
          ];

EvaluateColour[expr_, rules_List] :=
    Module[{res = expr /. rules /. {
               SARAH`Delta[a_Integer, b_Integer] :> KroneckerDelta[a, b],
               SARAH`Lam[a_Integer, b_Integer, c_Integer] :> GellMann[[a, b, c]],
               SARAH`fSU3[a_Integer, b_Integer, c_Integer] :> fNum[a, b, c],
               (* ColorMath objects, in the form they evaluate to (t = lambda/2) *)
               Subscript[Superscript[Superscript[ColorMath`CMt, {as__Integer}], i_Integer], j_Integer] :>
                  (Dot @@ (GellMann[[#]]/2& /@ {as}))[[i, j]],
               Superscript[ColorMath`CMf, {a_Integer, b_Integer, c_Integer}] :> fNum[a, b, c],
               Superscript[ColorMath`CMd, {a_Integer, b_Integer, c_Integer}] :> dNum[a, b, c],
               (* trace of generators, e.g. in diagrams with several colour octets *)
               Superscript[ColorMath`CMo, {as__Integer}] :> Tr[Dot @@ (GellMann[[#]]/2& /@ {as})],
               ColorMath`Nc -> 3, ColorMath`TR -> 1/2,
               Subscript[Superscript[Symbol["ColorMath`CM\[Delta]"], i_Integer], j_Integer] :> KroneckerDelta[i, j],
               Superscript[Symbol["ColorMath`CM\[CapitalDelta]"], {a_Integer, b_Integer}] :> KroneckerDelta[a, b]}},
           Utils`AssertOrQuit[NumericQ[res], ThreeBodyDecays::colourexpr, expr];
           res
          ];

ComputeColourMatrix[initial_, finalState_List, colourFunctions_List] :=
    Module[{dims, ranges, assignments, values, n = Length[colourFunctions]},
           dims = ColourDimension /@ Join[{initial}, finalState];
           ranges = Range /@ dims;
           assignments = Tuples[ranges];
           (* values[[d, c]]: colour factor of diagram d for colour assignment c *)
           values = Function[cf,
                       With[{vars = cf[[1]], e = cf[[2]]},
                            EvaluateColour[e, DeleteCases[Thread[vars -> #], Null -> _]]& /@ assignments]] /@
                    colourFunctions;
           Table[Chop[N[Total[values[[a]] Conjugate[values[[b]]]]/dims[[1]]], 10^-12], {a, n}, {b, n}]
          ];

GetThreeBodyDecaysForParticle[particle_?TreeMasses`IsFermion, finalStateParticles_List] :=
    Module[{fermions, bosons, candidates, partners},
           fermions = Select[finalStateParticles, TreeMasses`IsFermion[#] && !TreeMasses`IsGhost[#]&];
           fermions = DeleteDuplicates[Join[fermions, TreeMasses`FSAntiField /@ fermions]];
           (* fermions that can be emitted together with an allowed boson at a vertex with the particle *)
           bosons = Select[TreeMasses`GetParticles[], IsAllowedPropagator];
           bosons = DeleteDuplicates[Join[bosons, TreeMasses`FSAntiField /@ bosons]];
           partners = Select[fermions,
                         Function[f, Or @@ (Vertices`IsNonZeroVertex[{particle, TreeMasses`FSAntiField[f], #}]& /@ bosons)]];
           candidates = DeleteDuplicates[Sort /@ Tuples[fermions, 3]];
           candidates = Select[candidates,
                               (Intersection[#, partners] =!= {} &&
                                (* a particle with one generation can't decay into itself *)
                                !(TreeMasses`GetDimension[particle] === 1 && MemberQ[#, particle]) &&
                                Decays`Private`IsElectricChargeConservingDecay[particle, #] &&
                                !Vertices`ViolatesGlobalSymmetryQ[Join[{TreeMasses`FSAntiField[particle]}, #]])&];
           CreateThreeBodyDecays[particle, candidates, ToThreeBodyDiagram]
          ];

GetThreeBodyDecaysForParticle[particle_?TreeMasses`IsScalar, finalStateParticles_List] :=
    Module[{fermions, scalars, vectors, bosons, partnersS, partnersF, partnersV, candidates, candidatesV},
           fermions = Select[finalStateParticles, TreeMasses`IsFermion[#] && !TreeMasses`IsGhost[#]&];
           fermions = DeleteDuplicates[Join[fermions, TreeMasses`FSAntiField /@ fermions]];
           scalars = Select[finalStateParticles, TreeMasses`IsScalar[#] && !TreeMasses`IsGhost[#] &&
                                                 TreeMasses`GetDimensionWithoutGoldstones[#] > 0&];
           scalars = DeleteDuplicates[Join[scalars, TreeMasses`FSAntiField /@ scalars]];
           bosons = Select[TreeMasses`GetParticles[], IsAllowedPropagator];
           bosons = DeleteDuplicates[Join[bosons, TreeMasses`FSAntiField /@ bosons]];
           (* scalars emitted with a boson, fermions emitted with a fermion at a vertex with the particle *)
           partnersS = Select[scalars,
                          Function[sc, Or @@ (Vertices`IsNonZeroVertex[{particle, TreeMasses`FSAntiField[sc], #}]& /@ bosons)]];
           partnersF = Select[fermions,
                          Function[f, Or @@ (Vertices`IsNonZeroVertex[{particle, TreeMasses`FSAntiField[f], #}]& /@ fermions)]];
           candidates = Join @@ Table[{sc, Sequence @@ fp}, {sc, scalars},
                                      {fp, DeleteDuplicates[Sort /@ Tuples[fermions, 2]]}];
           candidates = Select[candidates,
                               ((MemberQ[partnersS, #[[1]]] || Intersection[Rest[#], partnersF] =!= {}) &&
                                !(TreeMasses`GetDimension[particle] === 1 && MemberQ[#, particle]) &&
                                Decays`Private`IsElectricChargeConservingDecay[particle, #] &&
                                !Vertices`ViolatesGlobalSymmetryQ[Join[{TreeMasses`FSAntiField[particle]}, #]])&];
           (* S -> F F V with a massive vector *)
           vectors = Select[finalStateParticles, TreeMasses`IsVector[#] && !TreeMasses`IsMassless[#]&];
           vectors = DeleteDuplicates[Join[vectors, TreeMasses`FSAntiField /@ vectors]];
           partnersV = Select[vectors,
                          Function[v, Or @@ (Vertices`IsNonZeroVertex[{particle, TreeMasses`FSAntiField[v], #}]& /@ bosons)]];
           candidatesV = Join @@ Table[{Sequence @@ fp, v}, {fp, DeleteDuplicates[Sort /@ Tuples[fermions, 2]]},
                                       {v, vectors}];
           candidatesV = Select[candidatesV,
                                ((MemberQ[partnersV, #[[3]]] || Intersection[#[[1 ;; 2]], partnersF] =!= {}) &&
                                 Decays`Private`IsElectricChargeConservingDecay[particle, #] &&
                                 !Vertices`ViolatesGlobalSymmetryQ[Join[{TreeMasses`FSAntiField[particle]}, #]])&];
           (* h -> W f f' and h -> Z f f with SM fermions are part of h -> W W and h -> Z Z *)
           Select[CreateThreeBodyDecays[particle, Join[candidates, candidatesV], ToScalarDecayDiagram],
                  !(IsHiggsVVDecay[#] && BSMFermionCondition[#[[2]]] === "false")&]
          ];

GetThreeBodyDecaysForParticle[particle_, _] := {};

CreateThreeBodyDecays[particle_, candidates_List, toDiagram_] :=
    Function[finalState,
       With[{diagrams = GetThreeBodyDiagrams[particle, finalState]},
            If[diagrams === {},
               Nothing,
               FSThreeBodyDecay[
                  particle, finalState,
                  toDiagram[#[[1]], #[[2]]]& /@ diagrams,
                  ComputeColourMatrix[particle, finalState,
                                      ColourFunction[#[[1]], #[[2]], #[[3]]]& /@ diagrams]]
              ]
           ]] /@ candidates;

ColourMatrix[FSThreeBodyDecay[_, _, _, colour_]] := colour;

DecayClass[initial_?TreeMasses`IsFermion, _] := "FFFF";
DecayClass[initial_?TreeMasses`IsScalar, finalState_List] :=
    If[AnyTrue[finalState, TreeMasses`IsVector], "SFFV", "SFFS"];

GetVerticesForThreeBodyDecays[decays_List] :=
    DeleteDuplicates[Join @@ (Cases[#, ThreeBodyDiagram[_, _, a_, b_] :> Sequence[First[a], First[b]], {0, Infinity}]& /@ decays)];

(* C++ code *)

FieldsNS = "fields";

CXXField[f_] := CXXDiagrams`CXXNameOfField[f];

ThreeBodyWidthName[FSThreeBodyDecay[initial_, finalState_List, __], scope_:""] :=
    scope <> If[scope =!= "", "::", ""] <> "partial_width_3body_" <> CConversion`ToValidCSymbolString[initial] <>
    "_to_" <> StringJoin[CConversion`ToValidCSymbolString /@ finalState];

(* qualified: names with namespaces, for the class declaration in the header,
   where the cxx_diagrams namespaces aren't open *)
ThreeBodyWidthArguments[FSThreeBodyDecay[initial_, finalState_List, __], qualified_:False] :=
    Module[{ns = FlexibleSUSY`FSModelName <> "_cxx_diagrams", field},
           field[f_] := If[qualified, CXXDiagrams`CXXNameOfField[f, prefixNamespace -> ns <> "::fields"], CXXField[f]];
           "const " <> If[qualified, ns <> "::", ""] <> "context_base& context, " <>
           "typename cxx_diagrams::field_indices<" <> field[initial] <> ">::type const& idx_0" <>
           StringJoin[MapIndexed[", typename cxx_diagrams::field_indices<" <> field[#1] <> ">::type const& idx_" <>
                                 ToString[First[#2]]&, finalState]] <>
           ", double abs_tolerance, bool estimate"
          ];

CreateThreeBodyWidthPrototype[decay_FSThreeBodyDecay] :=
    "std::optional<double> " <> ThreeBodyWidthName[decay] <> "(" <> ThreeBodyWidthArguments[decay, True] <> ") const;";

CreateThreeBodyWidthPrototypes[decays_List] :=
    StringRiffle[CreateThreeBodyWidthPrototype /@ decays, "\n"];

(* C++ leg (src/cxx_qft/diagram_indices.hpp) of a field of a vertex,
   labelled as in SortVertex: idx_0 ... idx_3 are the external fields, idx_X
   the propagator, the only internal line *)
LegOfLabel["idx_X"] := "cxx_diagrams::Internal<0>";
LegOfLabel[label_String] := "cxx_diagrams::External<" <> StringDrop[label, 4] <> ">";

AttachedVertex[{sorted_List, legs_List, _}] :=
    "cxx_diagrams::Attached_vertex<Vertex<" <> StringRiffle[CXXField /@ sorted, ", "] <> ">, " <>
    StringRiffle[LegOfLabel /@ legs, ", "] <> ">";

(* mass of an external particle; for a final-state vector boson as in the
   two-body decays, e.g. the input pole mass of the Z boson (see
   final_state_vector_mass in src/decays/decay.hpp) *)
FinalStateMass[f_, idx_String] :=
    If[TreeMasses`IsVector[f],
       "final_state_vector_mass<" <> CXXField[StripConj[f]] <> ">(context, qedqcd.displayPoleMZ(), " <> idx <> ")",
       "context.physical_mass<" <> CXXField[StripConj[f]] <> ">(" <> idx <> ")"];

(* reversal of an FFV vertex: (L, R) -> (-R, -L); FFS couplings don't change *)
SetCouplings[{sorted_List, _, reversed_}, name_String, prefix_String] :=
    If[reversed && AnyTrue[sorted, TreeMasses`IsVector],
       "d." <> prefix <> "L = -" <> name <> ".right();\n" <>
       "d." <> prefix <> "R = -" <> name <> ".left();\n",
       "d." <> prefix <> "L = " <> name <> ".left();\n" <>
       "d." <> prefix <> "R = " <> name <> ".right();\n"
      ];

(* coupling of the bosonic vertex with S0 of a scalar decay: S0-S1-X of
   S -> S F F (pairing 1) or S0-V3-X of S -> F F V (pairing 3) *)
SetScalarVertexCoupling[{sorted_List, legs_List, _}, name_String] :=
    Module[{pos, scalars},
           pos[l_] := First[Flatten[Position[legs, l]]] - 1;
           scalars = Count[sorted, f_ /; TreeMasses`IsScalar[f]];
           Which[
              (* S0-S1-X (scalar X): SSS; S0-V3-X (vector X): SVV *)
              scalars === 3 || (scalars === 1 && Count[sorted, f_ /; TreeMasses`IsVector[f]] === 2),
              "d.aL = " <> name <> ".value();\n",
              (* S0-S1-V: coefficient of p(S0) - p(in(S1)) *)
              MemberQ[legs, "idx_1"] && TreeMasses`IsScalar[sorted[[pos["idx_1"] + 1]]],
              "d.aL = " <> name <> ".value(" <> ToString[pos["idx_0"]] <> ", " <> ToString[pos["idx_1"]] <> ");\n",
              (* S0-V3-X (scalar X): coefficient of p(S0) - p(X) *)
              True,
              "d.aL = " <> name <> ".value(" <> ToString[pos["idx_0"]] <> ", " <> ToString[pos["idx_X"]] <> ");\n"
           ]
          ];

(* A diagram for each generation of the propagator X, without Goldstone
   bosons, whose vertices are both non-zero (zero couplings give no
   contribution and no resonance) *)
CreateDiagramCode[ThreeBodyDiagram[pairing_, X_, vA_, vB_], n_Integer, isScalarDecay_] :=
    Module[{isVector = TreeMasses`IsVector[X], isFermion = TreeMasses`IsFermion[X], body},
           body = "const auto& idx_X = std::get<0>(lines);\n" <>
                  "three_body::Diagram d;\n" <>
                  "d.pairing = " <> ToString[pairing] <> ";\n" <>
                  "d.propagator = three_body::Propagator::" <>
                     Which[isVector, "vector", isFermion, "fermion", True, "scalar"] <> ";\n" <>
                  If[isScalarDecay && !AnyTrue[First[vA], TreeMasses`IsFermion],
                     SetScalarVertexCoupling[vA, "vA"],
                     SetCouplings[vA, "vA", "a"]] <>
                  SetCouplings[vB, "vB", "b"] <>
                  "d.mass = context.physical_mass<" <> CXXField[StripConj[X]] <> ">(idx_X);\n" <>
                  "d.width = propagator_width(fieldPDG<" <> CXXField[StripConj[X]] <> ">(idx_X));\n" <>
                  If[isVector, "d.kappa = 1./(d.mass*d.mass);\n", ""] <>
                  "d.colour = " <> ToString[n - 1] <> ";\n" <>
                  "diagrams.push_back(d);\n";
           "// diagram " <> ToString[n] <> ": pairing " <> ToString[pairing] <> ", propagator " <> ToString[X] <> "\n" <>
           "cxx_diagrams::for_each_internal_index<\n" <>
           TextFormatting`IndentText[
              "cxx_diagrams::Internal_lines<cxx_diagrams::Without_goldstones<" <> CXXField[X] <> ">>,\n" <>
              AttachedVertex[vA] <> ",\n" <>
              AttachedVertex[vB]] <> ">(\n" <>
           TextFormatting`IndentText[
              "context, std::tie(idx_0, idx_1, idx_2, idx_3),\n" <>
              "[&](const auto& lines, const auto& vA, const auto& vB) {\n" <>
              TextFormatting`IndentText[body] <>
              "});\n"]
          ];

ColourMatrixCode[colour_List] :=
    If[And @@ Flatten[Map[(# == 1)&, colour, {2}]],
       "const three_body::Colour_matrix colour{};\n",
       "const three_body::Colour_matrix colour{" <>
          StringRiffle[("{" <> StringRiffle[CConversion`RValueToCFormString /@ #, ", "] <> "}")& /@ colour, ", "] <>
          "};\n"
      ];

CreateThreeBodyWidthFunction[decay:FSThreeBodyDecay[initial_, finalState_List, diagrams_List, colour_]] :=
    Module[{body},
           body = "const std::array<double, 4> masses {\n" <>
                  TextFormatting`IndentText[
                     StringRiffle[MapIndexed[FinalStateMass[#1, "idx_" <> ToString[First[#2] - 1]]&,
                                             Join[{initial}, finalState]], ",\n"]] <> "\n};\n\n" <>
                  "std::vector<three_body::Diagram> diagrams;\n\n" <>
                  StringJoin[MapIndexed[CreateDiagramCode[#1, First[#2], TreeMasses`IsScalar[initial]]&, diagrams]] <> "\n" <>
                  "// all couplings vanish\n" <>
                  "if (diagrams.empty()) {\n" <> TextFormatting`IndentText["return std::nullopt;\n"] <> "}\n\n" <>
                  "// provisional: no 3-body width if a propagator can be on shell\n" <>
                  "for (const auto& d : diagrams) {\n" <>
                  TextFormatting`IndentText["if (three_body::is_resonant(masses, d)) {\n" <>
                                            TextFormatting`IndentText["return std::nullopt;\n"] <> "}\n"] <>
                  "}\n\n" <>
                  ColourMatrixCode[colour] <> "\n" <>
                  "if (estimate) {\n" <>
                  TextFormatting`IndentText["return three_body::" <> DecayClass[initial, finalState] <>
                                            "_width_estimate(masses, diagrams, colour);\n"] <> "}\n\n" <>
                  "return three_body::" <> DecayClass[initial, finalState] <>
                     "_width(masses, diagrams, colour, three_body::default_rel_tolerance, abs_tolerance).value;\n";
           "std::optional<double> " <> ThreeBodyWidthName[decay, "CLASSNAME"] <> "(" <>
              ThreeBodyWidthArguments[decay] <> ") const\n{\n" <> TextFormatting`IndentText[body] <> "}\n"
          ];

CreateThreeBodyWidthFunctions[decays_List] :=
    StringRiffle[CreateThreeBodyWidthFunction /@ decays, "\n"];

PDGCode[f_, idx_String] :=
    Module[{dim = TreeMasses`GetDimension[f], sign = If[MatchQ[f, _SARAH`bar | _Susyno`LieGroups`conj], "-", ""]},
           sign <> FlexibleSUSY`FSModelName <> "_info::get_pdg_code_for_particle(" <> FlexibleSUSY`FSModelName <>
           "_info::" <> CConversion`ToValidCSymbolString[StripConj[f]] <> If[dim > 1, ", " <> idx, ""] <> ")"
          ];

IndexArray[f_, idx_String] :=
    "typename cxx_diagrams::field_indices<" <> CXXField[f] <> ">::type" <>
    If[TreeMasses`GetDimension[f] > 1, "{{" <> idx <> "}}", "{}"];

(* h -> Z LSP LSP with Z -> nu nubar is invisible: adds its width to the
   invisible width of the Higgs boson (for HiggsTools and Lilith) *)
AddInvisibleWidth[decay:FSThreeBodyDecay[initial_, {f1_, f2_, v_}, __]] :=
    "// with Z -> nu nubar invisible if LSPs\n" <>
    "if (needs_invisible_width() && is_invisible_LSP<" <> CXXField[f1] <> ">(context, out_idx_1) && " <>
    "is_invisible_LSP<" <> CXXField[f2] <> ">(context, out_idx_2)) {\n" <>
    TextFormatting`IndentText[
       "// the Higgs states run in parallel\n" <>
       "const std::lock_guard<std::mutex> lock(neutral_higgs_effc_mutex);\n" <>
       "neutral_higgs_effc.add_invisible_width(field_as_string<" <> CXXField[initial] <>
       ">(in_idx), BR_Z_to_invisible*partial_width);\n"] <>
    "}\n" /; IsHiggsVVDecay[decay] && StripConj[v] === TreeMasses`GetZBoson[] && StripConj[f1] === StripConj[f2];
AddInvisibleWidth[_] := "";

(* C++ condition that one of the two fermions of S -> F F V is a BSM particle
   ("true" or "false" if it doesn't depend on the indices gO1, gO2).  BSM
   generations of a field with SM ones (e.g. heavy neutrinos) come after
   them (TreeMasses`IsSMParticleElementwise). *)
BSMFermionCondition[finalState_List] :=
    Module[{conds},
           conds = Table[
              With[{sm = TreeMasses`IsSMParticleElementwise[StripConj[finalState[[n]]]]},
                   Which[And @@ sm, Nothing,
                         !(Or @@ sm), "true",
                         True, "gO" <> ToString[n] <> " >= " <> ToString[First[FirstPosition[sm, False]] - 1]]],
              {n, 2}];
           Which[conds === {}, "false",
                 MemberQ[conds, "true"], "true",
                 True, StringRiffle[conds, " || "]]
          ];

(* S -> F F V of the Higgs boson with a W or Z.  The final states with SM
   fermions are part of the decays h -> W W and h -> Z Z, which include the
   off-shell vector bosons with SM decays (decay_H_to_WpWm.inc,
   decay_H_to_ZZ.inc), as experiments and the LHC Higgs cross section working
   group define them; only those with a BSM fermion are three-body decays. *)
IsHiggsVVDecay[FSThreeBodyDecay[initial_, finalState_List, __]] :=
    StripConj[initial] === TreeMasses`GetHiggsBoson[] &&
    DecayClass[initial, finalState] === "SFFV" &&
    MemberQ[{TreeMasses`GetZBoson[], TreeMasses`GetWBoson[]}, StripConj[Last[finalState]]];

(* code for the decays of one particle, inside
   calculate_<particle>_three_body_decays, where context, decays, gI1,
   abs_tolerance, estimate and estimated_width are defined; the decay is
   skipped if the C++ condition gate is false.  With estimate, the rough
   width is only added to estimated_width.  With mode "weight" (in
   three_body_weight_<particle>), an open channel only adds the square of
   its number of diagrams to weight. *)
CallThreeBodyDecay[decay:FSThreeBodyDecay[initial_, finalState_List, diagrams_List, __], gate_String:"true", mode_String:"width"] :=
    Module[{dims = TreeMasses`GetDimension /@ finalState, idx, body, loops, symmetry},
           idx = Table["gO" <> ToString[n], {n, 3}];
           body = "const auto in_idx = " <> IndexArray[initial, "gI1"] <> ";\n" <>
                  StringJoin[Table["const auto out_idx_" <> ToString[n] <> " = " <>
                                   IndexArray[finalState[[n]], idx[[n]]] <> ";\n", {n, 3}]] <>
                  If[gate === "true", "",
                     "if (!(" <> gate <> ")) {\n" <> TextFormatting`IndentText["continue;\n"] <> "}\n"] <>
                  "if (context.physical_mass<" <> CXXField[StripConj[initial]] <> ">(in_idx) <= " <>
                  StringRiffle[Table[FinalStateMass[finalState[[n]], "out_idx_" <> ToString[n]], {n, 3}], " + "] <> ") {\n" <>
                  TextFormatting`IndentText["continue;\n"] <> "}\n";
           (* identical final-state particles: 1/2 for two, 1/6 for three *)
           symmetry = Module[{same = {}},
                             Do[If[finalState[[a]] === finalState[[b]],
                                   AppendTo[same, If[dims[[a]] > 1, idx[[a]] <> " == " <> idx[[b]], "true"]]],
                                {a, 3}, {b, a + 1, 3}];
                             (* number of equal pairs: 1 -> 1/2, 3 -> 1/6 *)
                             If[same === {}, "1.",
                                "[&] { const int n_equal = " <>
                                   StringRiffle[("(" <> # <> " ? 1 : 0)")& /@ same, " + "] <>
                                   "; return n_equal == 3 ? 1./6. : (n_equal == 1 ? 0.5 : 1.); }()"]];
           body = If[mode === "weight",
                  body <> "weight += " <> ToString[ThreeBodyDiagramCount[diagrams]^2] <> ".;\n",
                  body <>
                  "const auto width = " <> ThreeBodyWidthName[decay] <> "(context, in_idx, out_idx_1, out_idx_2, out_idx_3, abs_tolerance, estimate);\n" <>
                  "if (width) {\n" <>
                  TextFormatting`IndentText[
                     "const double partial_width = " <> symmetry <> "*(*width);\n" <>
                     "if (estimate) {\n" <>
                     TextFormatting`IndentText["estimated_width += partial_width;\n"] <>
                     "} else {\n" <>
                     TextFormatting`IndentText[
                        "decays.set_decay(partial_width, {" <>
                        StringRiffle[Table[PDGCode[finalState[[n]], idx[[n]]], {n, 3}], ", "] <> "}, " <>
                        "create_process_string<" <> StringRiffle[CXXField /@ Join[{initial}, finalState], ", "] <>
                        ">(in_idx, out_idx_1, out_idx_2, out_idx_3));\n" <>
                        AddInvisibleWidth[decay]] <>
                     "}\n"] <>
                  "}\n"];
           (* loops over the final-state indices; identical fields with non-decreasing indices *)
           loops = Reverse[Table[
                      If[dims[[n]] > 1,
                         With[{prev = Select[Range[n - 1], finalState[[#]] === finalState[[n]]&]},
                              {idx[[n]],
                               If[prev === {},
                                  (* Goldstone bosons are not physical final states *)
                                  ToString[TreeMasses`GetDimensionStartSkippingGoldstones[finalState[[n]]] - 1],
                                  idx[[Last[prev]]]],
                               dims[[n]]}],
                         Nothing],
                      {n, 3}]];
           body = If[loops === {}, "do {\n" <> TextFormatting`IndentText[body] <> "} while (false);\n",
                     Fold["for (int " <> #2[[1]] <> " = " <> #2[[2]] <> "; " <> #2[[1]] <> " < " <>
                          ToString[#2[[3]]] <> "; ++" <> #2[[1]] <> ") {\n" <>
                          TextFormatting`IndentText[#1] <> "}\n"&, body, loops]];
           "// " <> ToString[initial] <> " -> " <> ToString[finalState] <> "\n" <> body
          ];

(* A three-body final state is calculated if none of its propagators can be
   on shell (three_body::is_resonant); otherwise it is part of a two-body
   decay followed by the decay of the propagator particle (narrow-width
   approximation).  h -> V f f' are calculated only with a BSM fermion. *)
CallThreeBodyDecays[decays_List, mode_String:"width"] :=
    If[decays === {}, "",
       StringJoin[CallThreeBodyDecay[#, If[IsHiggsVVDecay[#], BSMFermionCondition[#[[2]]], "true"], mode]& /@ decays]];

(* number of diagrams of a decay, with the states of the propagators;
   the cost of |M|^2 grows like its square *)
ThreeBodyDiagramCount[diagrams_List] :=
    Total[(TreeMasses`GetDimension[#[[2]]] - TreeMasses`GetDimensionStartSkippingGoldstones[#[[2]]] + 1)& /@ diagrams];

ThreeBodyDecaysFunctionName[particle_, scope_:""] :=
    scope <> If[scope =!= "", "::", ""] <> "calculate_" <> CConversion`ToValidCSymbolString[particle] <>
    "_three_body_decays";

ThreeBodyWeightFunctionName[particle_, scope_:""] :=
    scope <> If[scope =!= "", "::", ""] <> "three_body_weight_" <> CConversion`ToValidCSymbolString[particle];

CreateThreeBodyDecaysPrototypes[threeBodyDecays_List] :=
    StringJoin[("void " <> ThreeBodyDecaysFunctionName[First[#]] <> "(int);\n" <>
                "double " <> ThreeBodyWeightFunctionName[First[#]] <> "(int) const;\n")& /@ threeBodyDecays];

(* members, in the private part of the class; shared_ptr keeps the class
   copyable (the models are only set during calculate_decays()) *)
CreateThreeBodyModelsMembers[threeBodyDecays_List] :=
    StringJoin[("/// models of the states of " <> ToString[First[#]] <> ", for the three-body decays\n" <>
                "std::array<std::shared_ptr<" <> FlexibleSUSY`FSModelName <> "_mass_eigenstates_interface>, " <>
                ToString[TreeMasses`GetDimension[First[#]]] <> "> " <> Decays`ThreeBodyModelsName[First[#]] <> "{};\n")& /@
               threeBodyDecays];

(* in clear(): a model of an earlier calculation must not be used again *)
ClearThreeBodyModels[threeBodyDecays_List] :=
    StringJoin[("for (auto& m : " <> Decays`ThreeBodyModelsName[First[#]] <> ") {\n" <>
                TextFormatting`IndentText["m.reset();\n"] <> "}\n")& /@ threeBodyDecays];

(* the three-body decays of one state gI1 of the particle; they only write
   to the decay list of this state, so the states can be calculated in
   parallel *)
CreateThreeBodyDecaysFunction[{particle_, decays_List}] :=
    Module[{dim = TreeMasses`GetDimension[particle], body},
           body = "const auto& dec_model = " <> Decays`ThreeBodyModelsName[particle] <> ".at(gI1);\n" <>
                  "if (!dec_model) {\n" <> TextFormatting`IndentText["return;\n"] <> "}\n" <>
                  "context_base context {dec_model.get()};\n" <>
                  "auto& decays = decay_table.get_" <> CConversion`ToValidCSymbolString[particle] <>
                     "_decays(" <> If[dim > 1, "gI1", ""] <> ");\n" <>
                  "// absolute integration tolerance: a fraction of the two-body width or,\n" <>
                  "// for a state without two-body decays, of a rough estimate of the\n" <>
                  "// three-body widths (first pass); without it, channels that vanish up to\n" <>
                  "// rounding would be integrated to the iteration limit\n" <>
                  "double abs_tolerance = three_body_negligible_width*decays.get_total_width();\n" <>
                  "const bool needs_estimate = three_body_negligible_width > 0. && !(abs_tolerance > 0.);\n" <>
                  "double estimated_width = 0.;\n\n" <>
                  "for (const bool estimate : {true, false}) {\n" <>
                  TextFormatting`IndentText[
                     "if (estimate && !needs_estimate) {\n" <> TextFormatting`IndentText["continue;\n"] <> "}\n" <>
                     CallThreeBodyDecays[decays] <>
                     "if (estimate) {\n" <>
                     TextFormatting`IndentText["abs_tolerance = three_body_negligible_width*estimated_width;\n"] <>
                     "}\n"] <>
                  "}\n" <>
                  "\n" <> Decays`ThreeBodyModelsName[particle] <> ".at(gI1).reset();\n";
           "void " <> ThreeBodyDecaysFunctionName[particle, "CLASSNAME"] <> "(int gI1)\n{\n" <>
           TextFormatting`IndentText[body] <> "}\n"
          ];

(* rough measure of the work of the three-body decays of one state gI1, to
   start the longest tasks first: the open channels, each weighted with the
   square of its number of diagrams *)
CreateThreeBodyWeightFunction[{particle_, decays_List}] :=
    Module[{body},
           body = "const auto& dec_model = " <> Decays`ThreeBodyModelsName[particle] <> ".at(gI1);\n" <>
                  "if (!dec_model) {\n" <> TextFormatting`IndentText["return 0.;\n"] <> "}\n" <>
                  "context_base context {dec_model.get()};\n" <>
                  "double weight = 0.;\n\n" <>
                  CallThreeBodyDecays[decays, "weight"] <>
                  "\nreturn weight;\n";
           "double " <> ThreeBodyWeightFunctionName[particle, "CLASSNAME"] <> "(int gI1) const\n{\n" <>
           TextFormatting`IndentText[body] <> "}\n"
          ];

CreateThreeBodyDecaysFunctions[threeBodyDecays_List] :=
    StringRiffle[Join[CreateThreeBodyDecaysFunction /@ threeBodyDecays,
                      CreateThreeBodyWeightFunction /@ threeBodyDecays], "\n"];

(* after the two-body decays of all particles (the widths of the propagators
   are their total two-body widths): one task for each state, in parallel
   with three_body_threads threads, independently of ENABLE_THREADS, as
   they don't use the loop libraries.  The tasks with the most work start
   first, as the run can't end before the longest task.  The futures pass on
   exceptions. *)
CallThreeBodyDecaysFunctions[threeBodyDecays_List] :=
    Module[{particles = First /@ threeBodyDecays, nTasks},
       nTasks = Plus @@ (TreeMasses`GetDimension /@ particles);
       If[particles === {}, "",
          "set_propagator_widths();\n" <>
          "{\n" <>
          TextFormatting`IndentText[
             "struct Three_body_task {\n" <>
             TextFormatting`IndentText[
                "double weight{};\n" <>
                "void (CLASSNAME::*calculate)(int){};\n" <>
                "int index{};\n"] <>
             "};\n" <>
             "std::vector<Three_body_task> tasks;\n" <>
             "tasks.reserve(" <> ToString[nTasks] <> ");\n" <>
             StringJoin[("for (int i = 0; i < " <> ToString[TreeMasses`GetDimension[#]] <> "; ++i) {\n" <>
                         TextFormatting`IndentText[
                            "tasks.push_back({" <> ThreeBodyWeightFunctionName[#] <> "(i), &" <>
                            ThreeBodyDecaysFunctionName[#, "CLASSNAME"] <> ", i});\n"] <>
                         "}\n")& /@ particles] <>
             "// the heaviest first; stable: equal weights keep their order\n" <>
             "std::stable_sort(tasks.begin(), tasks.end(),\n" <>
             "   [](const auto& a, const auto& b) { return a.weight > b.weight; });\n" <>
             "const auto n_working = static_cast<unsigned>(std::count_if(\n" <>
             "   tasks.cbegin(), tasks.cend(), [](const auto& t) { return t.weight > 0.; }));\n" <>
             "Thread_pool tp(number_of_three_body_threads(n_working));\n" <>
             "std::vector<std::future<void>> results;\n" <>
             "results.reserve(tasks.size());\n" <>
             "for (const auto& t : tasks) {\n" <>
             TextFormatting`IndentText[
                "results.push_back(tp.run_packaged_task([this, t] { (this->*t.calculate)(t.index); }));\n"] <>
             "}\n" <>
             "for (auto& r : results) {\n" <> TextFormatting`IndentText["r.get();\n"] <> "}\n"] <>
          "}\n"]];

End[];

EndPackage[];
