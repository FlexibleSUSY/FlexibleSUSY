(* ::Package:: *)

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

BeginPackage["FFVFormFactors`",
   {"SARAH`", "TextFormatting`", "TreeMasses`", "Vertices`", "CXXDiagrams`", "Utils`"}
];

FFVFormFactorsCreateInterfaceFunction::usage = "Creates the function that
calculates the form factors of Fj -> Fi V.  Its arguments m_in and m_out are
the masses of Fj and Fi where they flip the chirality on the external lines;
the dipole form factors are normalized by m_in.";
FFVGraphs::usage = "Returns adjacency matrix, which is wrapped in a List
for a triangle diagram which can be seen by typing a command:
AdjacencyGraph[FFVFormFactors`FFVGraphs[][[1]], VertexLabels -> \"Name\"]

why such a weird numbering?
because some procedure uses this order for fermion number flow.";
FFVContributingDiagramsForGraph::usage = "";
IsDiagramSupported::usage = "For the input FFV graph, determines whether
the input diagram is valid, by checking whether the internal structure is
supported and the emitting fields can in fact emit the vector."
IsChargedUnder::usage="Returns whether or not a field is charged under a given vectors gauge";

Begin["`Private`"];

vertexCorrectionGraph = {
   {0, 1, 0, 0, 0, 0},
   {1, 0, 1, 0, 1, 0},
   {0, 1, 0, 0, 1, 1},
   {0, 0, 0, 0, 1, 0},
   {0, 1, 1, 1, 0, 0},
   {0, 0, 1, 0, 0, 0}
};
contributingGraphs = {vertexCorrectionGraph};
FFVGraphs[] := contributingGraphs;

EmitterL[diagram_] := diagram[[3,2]];
EmitterR[diagram_] := diagram[[2,2]];
Spectator[diagram_] := diagram[[2,3]];
EmittedV[diagram_] := diagram[[3,3]];

FFVContributingDiagramsForGraph[graph_, Fj_ -> {Fi_, V_}] :=
   Module[{diagrams},
      diagrams =
         CXXDiagrams`FeynmanDiagramsOfType[
            graph,
            {4 -> Fj, 1 -> CXXDiagrams`LorentzConjugate[Fi], 6 -> CXXDiagrams`LorentzConjugate[V]}
         ];

      (* for now we only support selected classes of diagrams *)
      Select[diagrams, IsDiagramSupported[graph, #]&]
   ];

IsDiagramSupported[graph_, diagram_] :=
   Module[{vectorEmitter, exchangeParticle, vectorEmitterAfter, vectorBoson},

      vectorEmitter = EmitterL[diagram]; (* Edge between vertices ? and ? (3rd edge of vertex 4) *)
      vectorEmitterAfter = EmitterR[diagram];
      exchangeParticle = Spectator[diagram]; (* Edge between vertices ? and ? (2nd edge of vertex 4) *)
      vectorBoson = EmittedV[diagram];

      If[Not[IsChargedUnder[vectorEmitter,vectorBoson] && IsChargedUnder[vectorEmitterAfter,vectorBoson]],
         Return[False];
      ];

      If[TreeMasses`IsFermion[vectorEmitter] && TreeMasses`IsFermion[vectorEmitterAfter] && TreeMasses`IsScalar[exchangeParticle],
         Return[True]
      ];

      If[TreeMasses`IsFermion[exchangeParticle] && TreeMasses`IsScalar[vectorEmitter] &&TreeMasses`IsScalar[vectorEmitterAfter],
         Return[True]
      ];

      If[TreeMasses`IsFermion[vectorEmitter] && TreeMasses`IsFermion[vectorEmitterAfter] && TreeMasses`IsVector[exchangeParticle],
         Return[True]
      ];

      If[TreeMasses`IsFermion[exchangeParticle] && TreeMasses`IsVector[vectorEmitter] && TreeMasses`IsVector[vectorEmitterAfter],
         Return[True]
      ];

      If[TreeMasses`IsFermion[exchangeParticle] && TreeMasses`IsVector[vectorEmitter] && TreeMasses`IsScalar[vectorEmitterAfter],
         Return[True]
      ];

      If[TreeMasses`IsFermion[exchangeParticle] && TreeMasses`IsScalar[vectorEmitter] && TreeMasses`IsVector[vectorEmitterAfter],
         Return[True]
      ];

      Utils`FSFancyWarning[
         "Diagram with internal particles of type ",
         StringJoin[ToString/@ SARAH`getType/@ {EmitterL[diagram], EmitterR[diagram], Spectator[diagram]}],
         " is currently not supported. Discarding diagram with particles ",
         ToString@{EmitterL[diagram], EmitterR[diagram], Spectator[diagram]},
         "."
      ];
      Return[False];
   ];

IsChargedUnder[field_, vector_?IsVector] :=
  Which[(*Check 2 special cases first which are quicker*)
    TreeMasses`IsPhoton[vector], TreeMasses`IsElectricallyCharged[field],
    TreeMasses`IsGluon[vector],  TreeMasses`ColorChargedQ[field],
    (*Else check that this field coupled with its anti-field can emit this vector*)
    (*Note this will not work for vectors that couple to two different fields, e.g. W-bosons*)
    True, SARAH`Vertex[{SARAH`AntiField[field], field,
        vector}, UseDependences -> True][[2, 1]] =!= 0
  ]

FFVFormFactorsCreateInterfaceFunction[Fj_ -> {Fi_, V_}, topologies_, diagrams_] :=
   Module[{prototype, definition, templateWrapperDecl, templateWrapperDef,
           numberOfIndices1 = CXXDiagrams`NumberOfFieldIndices[Fj],
           numberOfIndices2 = CXXDiagrams`NumberOfFieldIndices[Fi],
           numberOfIndices3 = CXXDiagrams`NumberOfFieldIndices[V], temp = {},
           defPrefix = FlexibleSUSY`FSModelName <> "_cxx_diagrams::fields"},

      Utils`AssertWithMessage[Length[topologies] === Length[diagrams],
         "Length of diagrams should be the same as length of topologies"];

      For[i = 1, i <= Length[topologies], i++,
         For[j = 1, j <= Length[diagrams[[i]]], j++,
                 temp = temp <> CreateCall[Fj, Fi, V, topologies[[i]], diagrams[[i,j]]];
            ];
         ];

      templateWrapperDecl =
         "template <typename Fj, typename Fi, typename V>\n" <>
         "requires (std::is_same_v<Fj, " <> CXXNameOfField[Fj, prefixNamespace->defPrefix] <> "> && std::is_same_v<Fi, " <> CXXNameOfField[Fi, prefixNamespace->defPrefix] <> "> && std::is_same_v<V, " <> CXXNameOfField[V, prefixNamespace->defPrefix] <> ">)\n" <>
         "std::valarray<std::complex<double>>\n" <>
         "calculate_form_factors(" <>
            IndentText[
               If[TreeMasses`GetDimension[Fj] =!= 1,
                  "int, ",
                  " "
               ] <>
               If[TreeMasses`GetDimension[Fi] =!= 1,
                  "int,\n",
                  " "
               ]
            ] <>
            "const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates&, bool, double, double);";

      templateWrapperDef =
         "template <typename Fj, typename Fi, typename V>\n" <>
         "requires (std::is_same_v<Fj, " <> CXXNameOfField[Fj, prefixNamespace->defPrefix] <> "> && std::is_same_v<Fi, " <> CXXNameOfField[Fi, prefixNamespace->defPrefix] <> "> && std::is_same_v<V, " <> CXXNameOfField[V, prefixNamespace->defPrefix] <> ">)\n" <>
         "std::valarray<std::complex<double>>\n" <>
         "calculate_form_factors(" <>
            IndentText[
               If[TreeMasses`GetDimension[Fj] =!= 1,
                  "int generationIndex1, ",
                  " "
               ] <>
               If[TreeMasses`GetDimension[Fi] =!= 1,
                  "int generationIndex2,\n",
                  " "
               ] <>
               "const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates& model, bool discard_SM_contributions, double m_in, double m_out) {\n"
            ] <>
            "return calculate_" <> CXXNameOfField[Fj] <>
            "_" <> CXXNameOfField[Fi] <> "_" <> CXXNameOfField[V] <> "_form_factors(" <>
            IndentText[
               If[TreeMasses`GetDimension[Fj] =!= 1,
                  "generationIndex1, ",
                  " "
               ] <>
               If[TreeMasses`GetDimension[Fi] =!= 1,
                  "generationIndex2,\n",
                  " "
               ] <>
               "model, discard_SM_contributions, m_in, m_out);"
            ] <> "\n}\n" <>
         "template std::valarray<std::complex<double>> calculate_form_factors<" <>
         StringRiffle[CXXNameOfField /@ {Fj, Fi, V}, ","] <> ">(" <>
            IndentText[
               If[TreeMasses`GetDimension[Fj] =!= 1,
                  "int, ",
                  " "
               ] <>
               If[TreeMasses`GetDimension[Fi] =!= 1,
                  "int,\n",
                  " "
               ] <>
               "const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates&, bool, double, double);"
            ];

      prototype =
         "std::valarray<std::complex<double>> calculate_" <> CXXNameOfField[Fj] <>
            "_" <> CXXNameOfField[Fi] <> "_" <> CXXNameOfField[V] <> "_form_factors (\n" <>
            IndentText[
               If[TreeMasses`GetDimension[Fj] =!= 1,
                  "int generationIndex1, ",
                  " "
               ] <>
               If[TreeMasses`GetDimension[Fi] =!= 1,
                  "int generationIndex2,\n",
                  " "
               ] <>
               "const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates& model, bool discard_SM_contributions,\n" <>
               "double m_in, double m_out)"
            ];

      definition =
         prototype <> " {\n\n" <>
            IndentText[
               "context_base context {model};\n" <>
               "std::array<int, " <> ToString @ numberOfIndices1 <> "> indices1 = {" <>
                       If[TreeMasses`GetDimension[Fj] =!= 1,
                          "generationIndex1" <>
                          If[numberOfIndices1 =!= 1,
                             StringJoin @ Table[", 0", {numberOfIndices1-1}],
                             ""] <> " ",
                          If[numberOfIndices1 =!= 0,
                             StringRiffle[Table[" 0", {numberOfIndices1}], ", "],
                             ""]
                         ] <> "};\n" <>
                   "std::array<int, " <> ToString @ numberOfIndices2 <>
                     "> indices2 = {" <>
                       If[TreeMasses`GetDimension[Fi] =!= 1,
                          "generationIndex2" <>
                          If[numberOfIndices2 =!= 1,
                             StringJoin @ Table[", 0", {numberOfIndices2-1}],
                             ""] <> " ",
                          If[numberOfIndices2 =!= 0,
                             StringRiffle[Table[" 0", {numberOfIndices2}], ", "] <> " ",
                             ""]
                         ] <> "};\n\n" <>

               "std::valarray<std::complex<double>> val {0.0, 0.0, 0.0, 0.0};\n\n" <>

               temp <>

               "\n" <>
               "return val;"

            ] <> "\n}\n\n";

      {prototype <> ";", definition, templateWrapperDecl, templateWrapperDef}
   ];

CreateCall[Fj_, Fi_, V_, topology_, diagram_] :=
   "val += std::complex<double> " <>
      ToString @ N @ ReIm @ CXXDiagrams`ExtractColourFactor @ CXXDiagrams`ColorFactorForDiagram[topology, diagram] <> " * FFV_" <>
      StringJoin @@ (ToString /@ SARAH`getType /@ {EmitterL[diagram], EmitterR[diagram], Spectator[diagram]}) <> "<" <>
         StringRiffle[CXXDiagrams`CXXNameOfField /@ {Fj, Fi, V, EmitterL[diagram], EmitterR[diagram], Spectator[diagram]}, ","]  <>
                     ">::value(indices1, indices2, context, discard_SM_contributions, m_in, m_out);\n";

CalculateFormFactorsForwardDeclaration[Fj_, Fi_, V_] :=
"template calculate_form_factors<" <> StringRiffle[CXXDiagrams`CXXNameOfField /@ {Fj, Fi, V}, ","] <> ">(" <>
"int, int, const " <> FlexibleSUSY`FSModelName <> " _mass_eigenstates&, bool, double, double);"

End[];
EndPackage[];
