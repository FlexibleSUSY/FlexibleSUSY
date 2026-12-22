BeginPackage["OneLoopDecaysUtils`"];

ExtractFormFactors::usage="given a FormCalc Amp object, returns the expression for the
amplitude as a list of the form
    {{matrix element, coefficient}, {matrix element, coefficient}, ...}
where the first element of each pair is a non-trivial Lorentz structure
and the second is its corresponding coefficient in the amplitude";
ToFSConventions::usage="replaces FeynArts/FormCalc symbols in an expression by their
equivalents used by SARAH and FlexibleSUSY";

GetGraphCombinatorialFactor::usage="returns the combinatorial factor associated with a
FeynArts FeynmanGraph object";
GetGraphNumber::usage="returns the graph number of a FeynArts FeymanGraph object";
GetGraphInsertions::usage="returns the insertions associated with a FeynmanGraph object as a list";
GetAdjacencyMatrix::usage="determines the adjacency matrix from a FeynArts Topology object";

CollectLorentzStructures::missterms="Missing terms from form factor decomposition: ``";
ExtractFormFactors::missterms="Could not associate the following terms with a matrix element: ``";
CheckFormCalcVersion::usage="";

OneLoopDecayTopologies::usage="returns the 1-loop topologies of a 1 -> 2 decay
(FeynArts must be loaded).  The 10 topologies without tadpoles come first, in
the order of FeynArts, so that their diagrams keep their names (t1 ... t10).
With includeTadpoles = True, the 4 tadpole topologies follow (t11 ... t14: a
tadpole at the vertex of the three external lines, and a tadpole on each
external line).  The tadpoles are needed in a loop-induced decay when the
external fields couple to a VEV-carrying scalar at tree level although they
don't couple to each other, e.g. W' -> gamma H+ (W'-gamma-H+-h vertex,
H+-G+ mixing): the 1-loop tadpoles don't vanish, as the decays solve the EWSB
at tree level, and without them the g^{mu nu} form factor isn't gauge
invariant and UV-finite.";

MatchMomentaToCouplingFields::usage="writes the field in each SARAH`Mom[field] of a
coupling SARAH`Cp[fields][lorentz] as it appears in fields (the same generic field
with the same sign).  The replacement of class-level external fields by generic ones
renames the fields of the coupling, but not the ones inside SARAH`Mom, which then
refer to a field that isn't in the coupling (e.g. Mom[-V[3]] in Cp[V[3], V[5], V[6]]).";

Begin["`Private`"];

OneLoopDecayTopologies[includeTadpoles_:False] :=
    Module[{noTadpoles, all, isNoTadpole},
           noTadpoles = FeynArts`CreateTopologies[1, 1 -> 2, FeynArts`ExcludeTopologies -> FeynArts`Tadpoles];
           If[!TrueQ[includeTadpoles], Return[noTadpoles]];
           all = FeynArts`CreateTopologies[1, 1 -> 2];
           isNoTadpole = MemberQ[List @@ noTadpoles, #]&;
           (* both parts keep the head (and options) of all *)
           Join[Select[all, isNoTadpole], Select[all, !isNoTadpole[#]&]]
          ];

CheckFormCalcVersion[fcver_String] :=
    With[{version = StringSplit[fcver][[2]]},
      If[!StringMatchQ[version, DigitCharacter.. ~~ "." ~~ DigitCharacter..],
        Print["Error: Could not identify the version of FormCalc"];
        Quit[1]
      ];
      (* tested versions; 9.10 is not 9.1 *)
      If[!MemberQ[{"9.5", "9.6", "9.10"}, version],
        Print["Error: This script only works with FormCalc version 9.5, 9.6 or 9.10"];
        Quit[1]
      ];
    ];
CheckFormCalcVersion[___] :=
    (Print["String expected"]; Quit[1]);

GetGenericFieldSymbol[{field_[indices__], properties__}] := field;
GetGenericFieldSymbol[{field_, properties__}] := field;

GetGenericProcess[Rule[inFields_List, outFields_List]] :=
    Rule[GetGenericFieldSymbol /@ inFields, GetGenericFieldSymbol /@ outFields];

GetGraphCombinatorialFactor[FeynArts`FeynmanGraph[s_, level_][insertions__]] := s;

GetGraphNumber[FeynArts`FeynmanGraph[s_, level_ == n_][insertions__]] := n;

GetGraphInsertions[FeynArts`FeynmanGraph[s_, level_][insertions__]] := List[insertions];

IsLoopFunction[LoopTools`A0[__]] := True;
IsLoopFunction[LoopTools`A00[__]] := True;
IsLoopFunction[LoopTools`A0i[__]] := True;
IsLoopFunction[LoopTools`B0[__]] := True;
IsLoopFunction[LoopTools`DB0[__]] := True;
IsLoopFunction[LoopTools`B00[__]] := True;
IsLoopFunction[LoopTools`DB00[__]] := True;
IsLoopFunction[LoopTools`B001[__]] := True;
IsLoopFunction[LoopTools`B0i[__]] := True;
IsLoopFunction[LoopTools`B1[__]] := True;
IsLoopFunction[LoopTools`DB1[__]] := True;
IsLoopFunction[LoopTools`B11[__]] := True;
IsLoopFunction[LoopTools`DB11[__]] := True;
IsLoopFunction[LoopTools`B111[__]] := True;
IsLoopFunction[LoopTools`C0[__]] := True;
IsLoopFunction[LoopTools`C0i[__]] := True;
IsLoopFunction[LoopTools`D0[__]] := True;
IsLoopFunction[LoopTools`D0i[__]] := True;
IsLoopFunction[LoopTools`E0[__]] := True;
IsLoopFunction[LoopTools`E0i[__]] := True;
IsLoopFunction[LoopTools`F0[__]] := True;
IsLoopFunction[LoopTools`F0i[__]] := True;
IsLoopFunction[f_] := False;

IsNonTrivialLorentzStructure[FormCalc`Pair[FormCalc`k[i_Integer], FormCalc`k[j_Integer]]] := False;
IsNonTrivialLorentzStructure[FormCalc`Pair[__]] := True;
IsNonTrivialLorentzStructure[FormCalc`Eps[__]] := True;
IsNonTrivialLorentzStructure[FormCalc`DiracChain[__]] := True;
IsNonTrivialLorentzStructure[FormCalc`WeylChain[__]] := True;
IsNonTrivialLorentzStructure[FormCalc`Mat[__]] := True;
IsNonTrivialLorentzStructure[_] := False;

JoinStructureLists[args__StructureList] := Join[args];

CollectCoefficients[StructureList[pairs__]] :=
    Module[{likeTerms, sumTerms},
           likeTerms = Gather[List[pairs], (First[#1] === First[#2])&];
           sumTerms[terms_List] :=
               Module[{lorentzStructure},
                      lorentzStructure = First[First[terms]];
                      {lorentzStructure, Simplify[Plus @@ (Last /@ terms)]}
                     ];
           StructureList @@ (sumTerms /@ likeTerms)
          ];

MultiplyStructureLists[factors__StructureList] := Distribute[Times[factors], StructureList];

FactorOutLorentzStructure[expr_Times] :=
    Module[{factors, lorentz, scalar},
           factors = List @@ expr;
           factored = FactorOutLorentzStructure /@ factors;
           MultiplyStructureLists @@ factored
          ]

IsPositiveInteger[n_] := IntegerQ[n] && n > 0;

FactorOutLorentzStructure[Power[expr_, exponent_?IsPositiveInteger]] :=
    Module[{i},
           MultiplyStructureLists @@ Table[FactorOutLorentzStructure[expr], {i, 1, exponent}]
          ];

FactorOutLorentzStructure[expr_Plus] :=
   CollectCoefficients[JoinStructureLists @@ (FactorOutLorentzStructure /@ (List @@ expr))];

FactorOutLorentzStructure[expr_?IsNonTrivialLorentzStructure] := StructureList[{expr, 1}];

FactorOutLorentzStructure[expr_] := StructureList[{1, expr}];

ToTermList[expr_Plus] := List @@ expr;
ToTermList[expr_Times] := List[expr];

CollectLorentzStructures[FormCalc`Amp[process_][expr_]] :=
    Module[{couplingRules, loopFuncRules, compactExpr, terms, result, difference},
           couplingRules = Rule[#, Unique["coup"]]& /@ DeleteDuplicates[Cases[expr, G[_][_][__][__]]];
           loopFuncRules = Rule[#, Unique["lpFn"]]& /@ DeleteDuplicates[Cases[expr, f_[args__] /; IsLoopFunction[f[args]]]];
           compactExpr = expr /. couplingRules /. loopFuncRules;
           terms = ToTermList[Expand[compactExpr]];
           result = CollectCoefficients[JoinStructureLists @@ (FactorOutLorentzStructure /@ terms)];
           result = List @@ (result /. (Reverse /@ Join[couplingRules, loopFuncRules]));
           (* Check result is consistent with original expression *)
           difference = Simplify[expr - Plus @@ ((Times @@ #)& /@ result)];
           If[difference =!= 0,
              Message[CollectLorentzStructures::missterms, difference];
             ];
           result
          ];

ExtractFormFactors[FormCalc`Amp[process_][expr_]] :=
    CollectLorentzStructures[FormCalc`Amp[process][expr]];

SARAHLorentzIndex[i_Integer] := Symbol["lt" <> ToString[i]];

CouplingToSARAHCpRules[] :=
    {
     RuleDelayed[FeynArts`G[_][0][fields__][1], SARAH`Cp[fields][1]],
     RuleDelayed[FeynArts`G[_][0][fields__][FeynArts`NonCommutative[Global`ChiralityProjector[1]]], SARAH`Cp[fields][SARAH`PR]],
     RuleDelayed[FeynArts`G[_][0][fields__][FeynArts`NonCommutative[Global`ChiralityProjector[-1]]], SARAH`Cp[fields][SARAH`PL]],
     RuleDelayed[FeynArts`G[_][0][fields__][FormCalc`Private`ga[6]], SARAH`Cp[fields][SARAH`PR]],
     RuleDelayed[FeynArts`G[_][0][fields__][FormCalc`Private`ga[7]], SARAH`Cp[fields][SARAH`PL]],
     RuleDelayed[FeynArts`G[_][0][fields__][Global`MetricTensor[FeynArts`KI1[i1_], FeynArts`KI1[i2_]]], SARAH`Cp[fields][SARAH`g[SARAHLorentzIndex[i1], SARAHLorentzIndex[i2]]]],
     RuleDelayed[FeynArts`G[_][0][fields__][
       Global`MetricTensor[FeynArts`KI1[i1_], FeynArts`KI1[i2_]] (-FeynArts`Mom[i1_] + FeynArts`Mom[i2_]) +
           Global`MetricTensor[FeynArts`KI1[i1_], FeynArts`KI1[i3_]] (FeynArts`Mom[i1_] - FeynArts`Mom[i3_]) +
           Global`MetricTensor[FeynArts`KI1[i2_], FeynArts`KI1[i3_]] (-FeynArts`Mom[i2_] + FeynArts`Mom[i3_])
     ],
       SARAH`Cp[fields][
         SARAH`g[SARAHLorentzIndex[i1], SARAHLorentzIndex[i2]] (-SARAH`Mom[{fields}[[i1]]] + SARAH`Mom[{fields}[[i2]]]) +
         SARAH`g[SARAHLorentzIndex[i1], SARAHLorentzIndex[i3]] (SARAH`Mom[{fields}[[i1]]] - SARAH`Mom[{fields}[[i3]]]) +
         SARAH`g[SARAHLorentzIndex[i2], SARAHLorentzIndex[i3]] (-SARAH`Mom[{fields}[[i2]]] + SARAH`Mom[{fields}[[i3]]])
      ]
      ],
     RuleDelayed[
       FeynArts`G[_][0][fields__][
         Global`MetricTensor[FeynArts`KI1[i1_], FeynArts`KI1[i2_]]
         Global`MetricTensor[FeynArts`KI1[i3_], FeynArts`KI1[i4_]]
       ],
       SARAH`Cp[fields][
         SARAH`g[SARAHLorentzIndex[i1], SARAHLorentzIndex[i2]]
         SARAH`g[SARAHLorentzIndex[i3], SARAHLorentzIndex[i4]]
       ]
     ],
     RuleDelayed[
        FeynArts`G[_][0][fields__][FeynArts`NonCommutative[Global`DiracMatrix[FeynArts`KI1[i1_]], Global`ChiralityProjector[1]]],
        SARAH`Cp[fields][SARAH`LorentzProduct[SARAH`gamma[SARAHLorentzIndex[i1]], SARAH`PR]]
     ],
     RuleDelayed[
        FeynArts`G[_][0][fields__][FeynArts`NonCommutative[Global`DiracMatrix[FeynArts`KI1[i1_]], Global`ChiralityProjector[-1]]],
        SARAH`Cp[fields][SARAH`LorentzProduct[SARAH`gamma[SARAHLorentzIndex[i1]], SARAH`PL]]
     ],
     RuleDelayed[
        FeynArts`G[_][0][fields__][FeynArts`Mom[i1_] - FeynArts`Mom[i2_]],
        SARAH`Cp[fields][SARAH`Mom[{fields}[[i1]]] - SARAH`Mom[{fields}[[i2]]]]
     ],
     RuleDelayed[
        FeynArts`G[_][0][fields__][FeynArts`Mom[i1_]],
        SARAH`Cp[fields][SARAH`Mom[{fields}[[i1]]]]
     ],
       (*
     RuleDelayed[FeynArts`G[_][0][fields__]["d_"[FeynArts`KI1[i1_], FeynArts`KI1[i2_]]], SARAH`Cp[fields][SARAH`g[SARAHLorentzIndex[i1], SARAHLorentzIndex[i2]]]],
      RuleDelayed[FeynArts`G[_][0][fields__][NonCommutativeMultiply[FeynArts`KI1[i1_], FormCalc`Private`ga[6]]], SARAH`Cp[fields][SARAH`LorentzProduct[SARAH`gamma[SARAHLorentzIndex[i1]], SARAH`PR]]],
     RuleDelayed[FeynArts`G[_][0][fields__][NonCommutativeMultiply[FeynArts`KI1[i1_], FormCalc`Private`ga[7]]], SARAH`Cp[fields][SARAH`LorentzProduct[SARAH`gamma[SARAHLorentzIndex[i1]], SARAH`PL]]],
     RuleDelayed[FeynArts`G[_][0][fields__]["d_"[FeynArts`KI1[i1_], FeynArts`KI1[i2_]] (FeynArts`Mom[i2_] - FeynArts`Mom[i1_])
                                            + "d_"[FeynArts`KI1[i1_], FeynArts`KI1[i3_]] (FeynArts`Mom[i1_] - FeynArts`Mom[i3_])
                                            + "d_"[FeynArts`KI1[i2_], FeynArts`KI1[i3_]] (FeynArts`Mom[i3_] - FeynArts`Mom[i2_])],
                 Print[fields];SARAH`Cp[fields][SARAH`g[SARAHLorentzIndex[i1], SARAHLorentzIndex[i2]] (SARAH`Mom[{fields}[[i2]]] - SARAH`Mom[{fields}[[i1]]])
                                  + SARAH`g[SARAHLorentzIndex[i1], SARAHLorentzIndex[i3]] (SARAH`Mom[{fields}[[i1]]] - SARAH`Mom[{fields}[[i3]]])
                                  + SARAH`g[SARAHLorentzIndex[i2], SARAHLorentzIndex[i3]] (SARAH`Mom[{fields}[[i3]]] - SARAH`Mom[{fields}[[i2]]])]],
     RuleDelayed[FeynArts`G[_][0][fields__]["d_"[FeynArts`KI1[i1_], FeynArts`KI1[i2_]] "d_"[FeynArts`KI1[i3_], FeynArts`KI1[i4_]]],
                 SARAH`Cp[fields][SARAH`g[SARAHLorentzIndex[i1], SARAHLorentzIndex[i2]] SARAH`g[SARAHLorentzIndex[i3], SARAHLorentzIndex[i4]]]],
*)
     RuleDelayed[FeynArts`G[_][0][fields__][lor__], (Print["Unknown coupling ", fields, FullForm@lor];Quit[1])]
    };

IsFeynArtsField[FeynArts`S] := True;
IsFeynArtsField[FeynArts`F] := True;
IsFeynArtsField[FeynArts`V] := True;
IsFeynArtsField[FeynArts`U] := True;
IsFeynArtsField[sym_] := False;

RemoveFieldLineSpecifiers[] :=
    {
     RuleDelayed[field_[indices__, FeynArts`Loop] /; IsFeynArtsField[field], field[indices]],
     RuleDelayed[field_[indices__, FeynArts`External] /; IsFeynArtsField[field], field[indices]],
     RuleDelayed[field_[indices__, FeynArts`Internal] /; IsFeynArtsField[field], field[indices]]
    };

(* FeynArts >= 3.10 writes momenta in couplings as FourVector[p, KI1[i]],
   older versions as p alone *)
StripFourVectors[expr_] :=
    expr /. RuleDelayed[FeynArts`G[s_][o_][fields__][lor_],
                        FeynArts`G[s][o][fields][lor /. Global`FourVector[p_, FeynArts`KI1[_]] :> p]];

ToSARAHCouplings[expr_] := StripFourVectors[expr] /. CouplingToSARAHCpRules[] /. RemoveFieldLineSpecifiers[];

LoopFunctionToFSNotationRules[] :=
    {
     RuleDelayed[LoopTools`B0i[LoopTools`bb0, args__], SARAH`B0[args]],
     RuleDelayed[LoopTools`B0i[LoopTools`bb00, args__], SARAH`B00[args]],
     RuleDelayed[LoopTools`B0i[LoopTools`bb1, args__], SARAH`B1[args]],
     RuleDelayed[LoopTools`B0i[LoopTools`bb11, args__], SARAH`B11[args]],
     RuleDelayed[LoopTools`C0i[LoopTools`cc0, args__], SARAH`C0[args]],
     RuleDelayed[LoopTools`C0i[LoopTools`cc1, args__], SARAH`C1[args]],
     RuleDelayed[LoopTools`C0i[LoopTools`cc2, args__], SARAH`C2[args]],
     RuleDelayed[LoopTools`C0i[LoopTools`cc00, args__], SARAH`C00[args]],
     RuleDelayed[LoopTools`C0i[LoopTools`cc11, args__], SARAH`C11[args]],
     RuleDelayed[LoopTools`C0i[LoopTools`cc12, args__], SARAH`C12[args]],
     RuleDelayed[LoopTools`C0i[LoopTools`cc22, args__], SARAH`C22[args]],
     (* rank 3, in the decays of vectors into vectors *)
     RuleDelayed[LoopTools`C0i[LoopTools`cc001, args__], SARAH`C001[args]],
     RuleDelayed[LoopTools`C0i[LoopTools`cc002, args__], SARAH`C002[args]],
     RuleDelayed[LoopTools`C0i[LoopTools`cc111, args__], SARAH`C111[args]],
     RuleDelayed[LoopTools`C0i[LoopTools`cc112, args__], SARAH`C112[args]],
     RuleDelayed[LoopTools`C0i[LoopTools`cc122, args__], SARAH`C122[args]],
     RuleDelayed[LoopTools`C0i[LoopTools`cc222, args__], SARAH`C222[args]],
     RuleDelayed[LoopTools`C0i[id_, args__], (Print["Error: unknown loop function ", id]; Quit[1])]
    };

ToFSLoopFunctions[expr_] := expr /. LoopFunctionToFSNotationRules[];

ToFSConventions[expr_] := ToFSLoopFunctions[ToSARAHCouplings[expr]];

(* Converts a list of integer pairs {{from, to}, {from, to}, ...}
   representing a graph to the corresponding adjacency matrix *)
GetAdjacencyMatrix[edgeList_List, undirected_:True] :=
    Module[{edgeTest, edgeCount},
           edgeTest = If[undirected,
                         Function[{e1, e2}, Or[e1[[1]] == e2[[1]] && e1[[2]] == e2[[2]],
                                               e1[[2]] == e2[[1]] && e1[[1]] == e2[[2]]]],
                         Function[{e1, e2}, e1[[1]] == e2[[1]] && e1[[2]] == e2[[2]]]
                        ];
           (* Use convention in which self-edges contribute 2 to the diagonal entries
              for undirected graphs *)
           edgeCount = Tally[edgeList, edgeTest] /. If[undirected, {{{i_, i_}, c_} :> {{i, i}, 2 c}}, {}];
           If[undirected,
              edgeCount = DeleteDuplicates[Join[edgeCount, {Reverse[#[[1]]], #[[2]]}& /@ edgeCount]];
             ];
           SparseArray[Rule[#[[1]], #[[2]]]& /@ edgeCount]
          ];

GetAdjacencyMatrix[FeynArts`Topology[s_][propagators__], undirected_:True] :=
    Module[{propList, edgeList},
           propList = List[propagators];
           edgeList = {#[[1]], #[[2]]}& /@ propList;
           Normal[GetAdjacencyMatrix[edgeList, undirected]]
          ];

StripFieldSign[-f_] := f;
StripFieldSign[f_] := f;

MatchMomentaToCouplingFields[expr_] :=
    expr /. RuleDelayed[SARAH`Cp[fields__][lor_],
                        SARAH`Cp[fields][lor /. SARAH`Mom[f_] :> SARAH`Mom[MatchFieldInCoupling[f, {fields}]]]];

MatchFieldInCoupling[f_, fields_List] :=
    Module[{matches = Select[fields, (StripFieldSign[#] === StripFieldSign[f])&]},
           If[Length[matches] =!= 1,
              Print["Error: momentum of ", f, " doesn't match exactly one field of the coupling ", fields];
              Quit[1];
             ];
           First[matches]
          ];

End[];

EndPackage[];
