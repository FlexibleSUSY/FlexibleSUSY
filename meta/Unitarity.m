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

BeginPackage["Unitarity`", {"SARAH`", "Parameters`", "CConversion`", "TreeMasses`", "TextFormatting`", "Vertices`", "CXXDiagrams`"}];

GetScatteringMatrix::usage = "";

Begin["`Private`"];

(* Number of two-particle states of a pair of fields.  For identical
   fields the states |i j> and |j i> are the same, so only i <= j is
   counted (1/Sqrt[2] for i = j is part of the amplitude).  Counting
   both would give the symmetric state a coupling that is too large by
   Sqrt[2] relative to |i i>, and wrong eigenvalues. *)
ScatteringPairSize[{f_, f_}] :=
   With[{n = TreeMasses`GetDimension[f]}, n (n + 1)/2];
ScatteringPairSize[{f1_, f2_}] :=
   TreeMasses`GetDimension[f1] TreeMasses`GetDimension[f2];
ScatteringPairSize[args___] := Utils`AssertOrQuit[False, ScatteringPairSize::args, {args}];
ScatteringPairSize::args = "Not a pair of fields: `1`";

(* index of the first state of the i-th pair *)
ScatteringPairOffset[pairs_List, i_Integer /; i > 0] :=
   Plus @@ (ScatteringPairSize /@ Take[pairs, i - 1]);

(* C++ expression for the index of a state within its pair, as a
   string that starts with "+" (or is empty for a single state).  For
   identical fields with n generations the state (a, b), a <= b, has
   index a (2 n - 1 - a)/2 + b. *)
ScatteringPairIndex[{f_, f_}, a_String, b_String] /; TreeMasses`GetDimension[f] > 1 :=
   "+" <> a <> "*(" <> ToString[2 TreeMasses`GetDimension[f] - 1] <> "-" <> a <> ")/2+" <> b;
ScatteringPairIndex[{f1_, f2_}, a_String, b_String] :=
   With[{n1 = TreeMasses`GetDimension[f1], n2 = TreeMasses`GetDimension[f2]},
      If[n1 > 1, "+" <> a, ""] <>
      If[n2 > 1, "+" <> b <> If[n1 > 1, "*" <> ToString[n1], ""], ""]
   ];
ScatteringPairIndex[args___] := Utils`AssertOrQuit[False, ScatteringPairIndex::args, {args}];
ScatteringPairIndex::args = "Wrong arguments: `1`";

(* lower bound of the loop over the second particle of a pair *)
SecondIndexStart[{f_, f_}, first_String] := first;
SecondIndexStart[{_, _}, _String] := "0";

(* Simplify, not FullSimplify: FullSimplify (Wolfram Engine 15.0) leaks
   memory outside the kernel's own accounting (MemoryInUse), which
   ClearSystemCache[] doesn't release.  In CSE6SSM it took 6.5 GB for the
   311 non-zero elements and made the code generation run out of memory;
   Simplify needs 0.4 GB, is 12x faster and gives 14% longer C++ code. *)
InfiniteS[a0Input_, generationSizes_, FSScatteringPairs_] := Module[{params = Parameters`FindAllParametersClassified[a0Input], paramsCPP, mixingCPP, a0, decrementIndices, removeFactor=16*Pi, inputPars},
   (* CPP definitions of parameters present in the expression *)
   paramsCPP =
      StringJoin[
         ("const auto " <> ToString@CConversion`ToValidCSymbol[#] <>
            " = model.get_" <> ToString@CConversion`ToValidCSymbol[#] <> "();\n")& /@ Join[Parameters`FSModelParameters /. params, Parameters`FSPhases /. params, Parameters`FSOutputParameters /. params]
      ];
   inputPars = ("const auto " <> ToString@CConversion`ToValidCSymbol[#] <> " = model.get_input_parameters()." <> ToString@CConversion`ToValidCSymbol[#] <> ";\n")& /@ (Parameters`FSInputParameters /. params);
   decrementIndices = (#[i_, j_] /; Or@@(IntegerQ/@{i,j}) :> #@@(If[IntegerQ@#, #-1, #]& /@ {i, j}))& /@ Select[Join[Parameters`FSModelParameters /. params, Parameters`FSOutputParameters /. params], Length[GetParameterDimensions[#]]===2&];

   (* replace input parameters with their FS names *)
   a0 = a0Input /. Thread[(Parameters`FSModelParameters /. params) -> CConversion`ToValidCSymbol /@ (Parameters`FSModelParameters /. params)];
   a0 = a0 /. Susyno`LieGroups`conj -> Conj;
   a0 = a0 //. SARAH`sum[idx_, start_, stop_, exp_] :> FlexibleSUSY`SUM[idx, start-1, stop-1, exp];
   (* only for test
   a0 = a0 /. Delta[c1_?SarahColorIndexQ, c2_?SarahColorIndexQ] :> 1;*)
   resultInfinite = "";
   For[i=1, i<=Length[a0], i++,
      For[j=i, j<=Length[a0[[i]]], j++,
         If[a0[[i,j]] =!= 0,
            resultInfinite = resultInfinite <> "\n// " <> ToString[FSScatteringPairs[[i]]] <> "->" <> ToString[FSScatteringPairs[[j]]] <> "\n" <>
                     If[Count[generationSizes[[i,j]], x_/;x>1] === 0, "{\n", ""] <>
                        If[generationSizes[[i,j,1]] > 1,
                           "for (int in1=0; in1<" <> CXXNameOfField[First@FSScatteringPairs[[i]] /. Susyno`LieGroups`conj -> Identity] <> "::numberOfGenerations; ++in1) {\n",
                           ""
                        ] <>
                        If[generationSizes[[i,j,2]] > 1,
                           Nest[TextFormatting`IndentText, "for (int in2=" <> If[generationSizes[[i,j,1]] > 1, SecondIndexStart[FSScatteringPairs[[i]], "in1"], "0"] <> "; in2<" <> CXXNameOfField[Last@FSScatteringPairs[[i]] /. Susyno`LieGroups`conj -> Identity] <> "::numberOfGenerations; ++in2) {\n", If[generationSizes[[i,j,1]] > 1, 1, 0]],
                           ""
                        ] <>
                        If[generationSizes[[i,j,3]] > 1,
                           Nest[TextFormatting`IndentText, "for (int out1=0; out1<" <> CXXNameOfField[First@FSScatteringPairs[[j]] /. Susyno`LieGroups`conj -> Identity] <> "::numberOfGenerations; ++out1) {\n", If[generationSizes[[i,j,1]] > 1, 1, 0] +If[generationSizes[[i,j,2]] > 1, 1, 0] ],
                           ""
                        ] <>
                        If[generationSizes[[i,j,4]] > 1,
                           Nest[TextFormatting`IndentText, "for (int out2=" <> If[generationSizes[[i,j,3]] > 1, SecondIndexStart[FSScatteringPairs[[j]], "out1"], "0"] <> "; out2<" <> CXXNameOfField[Last@FSScatteringPairs[[j]] /. Susyno`LieGroups`conj -> Identity] <> "::numberOfGenerations; ++out2) {\n", If[generationSizes[[i,j,1]] > 1, 1, 0] +If[generationSizes[[i,j,2]] > 1, 1, 0] + If[generationSizes[[i,j,3]] > 1, 1, 0]],
                           ""
                        ] <>
                        Nest[
                           TextFormatting`IndentText,
                              WrapLines["const std::complex<double> temp = " <> ToString@CForm[Simplify[removeFactor*a0[[i,j]]] /. decrementIndices] <> ";\n"] <>
                                    With[
                                    {
                                       rowIdxStr = ToString[ScatteringPairOffset[FSScatteringPairs, i]] <> ScatteringPairIndex[FSScatteringPairs[[i]], "in1", "in2"],
                                       columnIdxStr = ToString[ScatteringPairOffset[FSScatteringPairs, j]] <> ScatteringPairIndex[FSScatteringPairs[[j]], "out1", "out2"]
                                    },
                                    "matrix.coeffRef(" <> rowIdxStr <> ", " <> columnIdxStr <> ") = temp;\n" <>
                                    If[ToExpression[rowIdxStr] =!= ToExpression[columnIdxStr], If[!IntegerQ@ToExpression[rowIdxStr] || !IntegerQ@ToExpression[columnIdxStr], "if (" <> rowIdxStr <> " != " <> columnIdxStr <> ") ", ""] <> "matrix.coeffRef(" <> columnIdxStr <> ", " <> rowIdxStr <> ") = std::conj(temp);\n", ""]
                                 ],
                              If[MemberQ[{0, 1}, Count[generationSizes[[i,j]], x_/;x>1]], 1, Count[generationSizes[[i,j]], x_/;x>1]]
                        ] <>
                        If[generationSizes[[i,j,4]] > 1,
                           Nest[TextFormatting`IndentText, "}\n", If[generationSizes[[i,j,1]] > 1, 1, 0] +If[generationSizes[[i,j,2]] > 1, 1, 0] + If[generationSizes[[i,j,3]] > 1, 1, 0]],
                           ""
                        ] <>
                        If[generationSizes[[i,j,3]] > 1,
                           Nest[TextFormatting`IndentText, "}\n", If[generationSizes[[i,j,1]] > 1, 1, 0] +If[generationSizes[[i,j,2]] > 1, 1, 0] ],
                           ""
                        ] <>
                        If[generationSizes[[i,j,2]] > 1,
                           Nest[TextFormatting`IndentText, "}\n", If[generationSizes[[i,j,1]] > 1, 1, 0]],
                           ""
                        ] <>
                        If[Count[generationSizes[[i,j]], x_/;x>1] ===0 || generationSizes[[i,j, 1]] > 1,
                           "}\n",
                           ""
                        ]
         ]
      ]
   ];
   TextFormatting`IndentText[paramsCPP <> inputPars <> resultInfinite]
];

(* Limit s -> infinity of a full 2 -> 2 amplitude a0 from
   SARAH`GetScatteringDiagrams[] (which is kept complete for a finite-s
   calculation, see 1805.07306).  Only the contact diagrams (qChan)
   survive.  Their s dependence is the kinematic factor
   (KL[s,m1^2,m2^2] KL[s,m3^2,m4^2])^(1/4)/s with KL = s^2 + O(s),
   which goes to 1, so the fourth root is replaced by its leading term
   s.  This gives the same result as Limit[], which takes seconds per
   element in larger models.  If s remains, Limit[] is used. *)
InfiniteSLimit[amplitude_] :=
   Module[{s = Susyno`LieGroups`s,
           a = amplitude /. qChan -> 1 /. sChan|tChan|uChan -> 0},
      a = a /. Power[x_ /; !FreeQ[x, s], 1/4] :> s;
      If[FreeQ[a, s], Simplify[a], Limit[a, s -> Infinity]]
   ];

GetScatteringMatrix[] := Module[{generationSizes, a0InfiniteS, FSScatteringPairs},
   InitUnitarity[];

   (* only color neutral final states *)
   FSScatteringPairs = Select[scatteringPairs, (TreeMasses`GetColorRepresentation /@ #) == {S,S}&];

   (* SARAH's GetScatteringDiagrams[{a, b} -> {c, d}] treats all fields
      as incoming, i.e. it gives the amplitude of a b -> conj[c] conj[d].
      The element (i, j) of the matrix is the amplitude of the state i
      into the state j, so the fields of the final state are conjugated
      (as in SARAH's SPheno output).
      The full amplitude of each pair is calculated and its limit
      s -> infinity taken right away, so that only one full amplitude is
      kept in memory at a time (all 136^2 of SE6SSM at once took about
      3 GB).  InfiniteS[] fills the matrix from the elements with j >= i
      only, so the others aren't calculated. *)
   a0InfiniteS = Table[
      If[j >= i,
         InfiniteSLimit[GetScatteringDiagrams[FSScatteringPairs[[i]] -> (Susyno`LieGroups`conj /@ FSScatteringPairs[[j]])]],
         0
      ],
      {i, Length[FSScatteringPairs]}, {j, Length[FSScatteringPairs]}
   ];

   generationSizes = Table[{i, j}, {i, Length[FSScatteringPairs]}, {j, Length[FSScatteringPairs]}];
   generationSizes = Apply[Join[TreeMasses`GetDimension /@ FSScatteringPairs[[#1]], TreeMasses`GetDimension /@ FSScatteringPairs[[#2]]]&, generationSizes, {2}];

   {Plus @@ (ScatteringPairSize /@ FSScatteringPairs), InfiniteS[a0InfiniteS, generationSizes, FSScatteringPairs]}
];

End[];
EndPackage[];

