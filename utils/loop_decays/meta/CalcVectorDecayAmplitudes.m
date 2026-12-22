(* Calculates the generic 1-loop amplitudes of the decay of a vector
   boson into two bosons, process (set before this file is loaded). *)

<< "meta/OneLoopDecaysUtils.m";

status = 0;

baseDir = DirectoryName[$InputFileName];
AppendTo[$Path, baseDir];

CheckDirectoryContains[dir_String, files_List] :=
    Module[{workDir = Directory[], result = False},
           If[DirectoryQ[dir],
              result = FileNames[files, {dir}] =!= {};
             ];
           result
          ];

ToFieldString[field_[indices__Integer]] := ToString[field] <> StringJoin[ToString /@ List[indices]];
ToFieldString[field_] := ToString[field];

ToGenericFieldString[field_[indices__Integer]] := ToFieldString[field];
ToGenericFieldString[field_] := ToFieldString[field];

CreateDiagramsOutputFileName[Rule[{initial_}, finalState_List]] :=
    "diagrams_" <> ToGenericFieldString[initial] <> StringJoin[Sort[ToGenericFieldString /@ finalState]] <> ".m";

CreateAmplitudesOutputFileName[Rule[{initial_}, finalState_List]] :=
    "amplitudes_" <> ToGenericFieldString[initial] <> StringJoin[Sort[ToGenericFieldString /@ finalState]] <> ".m";

CreateAmplitudesExprsOutputFileName[Rule[{initial_}, finalState_List]] :=
    "amplitudes_exprs_" <> ToGenericFieldString[initial] <> StringJoin[Sort[ToGenericFieldString /@ finalState]] <> ".m";

CreateFormFactorsOutputFileName[Rule[{initial_}, finalState_List]] :=
    "form_factors_" <> ToGenericFieldString[initial] <> StringJoin[Sort[ToGenericFieldString /@ finalState]] <> ".m";

loadFeynArts = Needs["FeynArts`"];
loadFormCalc = Needs["FormCalc`"];

If[loadFeynArts === $Failed || loadFormCalc === $Failed,
   Quit[1];
  ];
OneLoopDecaysUtils`CheckFormCalcVersion[$FormCalcVersion];

WriteFeynArtsOutputFile[fileName_, expr_] :=
    Module[{result, commentStr},
           commentStr = "(* Generated with " <> $FeynArtsVersion <>
                        " at " <> DateString[] <> " *)";
           result = Put[OutputForm[commentStr], fileName];
           If[result === $Failed,
              Return[result];
             ];
           PutAppend[expr, fileName]
          ];

WriteFormCalcOutputFile[fileName_, expr_] :=
    Module[{result, commentStr},
           commentStr = "(* Generated with " <> $FormCalcVersion <>
                        " at " <> DateString[] <> " *)";
           result = Put[OutputForm[commentStr], fileName];
           If[result === $Failed,
              Return[result];
             ];
           PutAppend[expr, fileName]
          ];

WriteFormFactorsOutputFile[fileName_, expr_] :=
    Module[{result, commentStr},
           commentStr = "(* Generated at " <> DateString[] <> " *)";
           result = Put[OutputForm[commentStr], fileName];
           If[result === $Failed,
              Return[result];
             ];
           PutAppend[expr, fileName]
          ];

CalculateAmplitudes[amplitudeHead_, amplitudeExpr_] :=
    (
     FormCalc`ClearProcess[];
     FormCalc`CalcFeynAmp[amplitudeHead[amplitudeExpr], OnShell -> False, MomElim -> 1] //. Subexpr[] //. Abbr[] //. GenericList[]
    );

(* processString is set by the calling script, e.g. calc_amplitudes_VSV.m *)
process = ToExpression[processString];

(* Calculate all contributing graphs using FeynArts/FormCalc.  The
   decays V -> V S and V -> V V include the tadpole topologies (see
   OneLoopDecayTopologies in OneLoopDecaysUtils.m). *)
topologies = OneLoopDecaysUtils`OneLoopDecayTopologies[MemberQ[{{V} -> {V, S}, {V} -> {V, V}}, process]];

diagramsOutputFile = CreateDiagramsOutputFileName[process];
amplitudesOutputFile = CreateAmplitudesOutputFileName[process];
amplitudesExprsOutputFile = CreateAmplitudesExprsOutputFileName[process];
formFactorsOutputFile = CreateFormFactorsOutputFileName[process];

diags = FeynArts`InsertFields[topologies, process, InsertionLevel -> Generic, Model -> "SM"];
diagsOutputStatus = WriteFeynArtsOutputFile[FileNameJoin[{resultsDir, diagramsOutputFile}], diags];
If[diagsOutputStatus === $Failed,
   status = 2;
  ];

amplitudes = FeynArts`CreateFeynAmp[diags];
ampsOutputStatus = WriteFeynArtsOutputFile[FileNameJoin[{resultsDir, amplitudesOutputFile}], amplitudes];
If[ampsOutputStatus === $Failed,
   status = 2;
  ];

GetGraphID[FeynAmp[GraphID[details__], rest__]] := GraphID[details];
graphIDs = List @@ (GetGraphID /@ amplitudes);

genericAmplitudes = FeynArts`PickLevel[Generic][amplitudes];


amplitudesExprs = CalculateAmplitudes[Head[genericAmplitudes], #]& /@ genericAmplitudes;

exprsOutputStatus = WriteFormCalcOutputFile[FileNameJoin[{resultsDir, amplitudesExprsOutputFile}], amplitudesExprs];
If[exprsOutputStatus === $Failed,
   status = 2;
  ];

loadUtils = Needs["OneLoopDecaysUtils`"];
If[loadUtils === $Failed,
   Quit[1];
  ];

(* The Lorentz structures of the decay V(k1, e1) -> X(k2) Y(k3) in a
   basis of independent structures.  k1 is eliminated by FormCalc
   (MomElim -> 1), the transversality of the decaying vector,
   e1.k1 = e1.(k2 + k3) = 0, is used to write e1.k3 = -e1.k2, and the
   arguments of Eps are sorted in the order e[1], ec[2], ec[3], k[2],
   k[3] (with the signature of the permutation).  The coefficient of
   Eps is that of FormCalc's Eps; the squared amplitude doesn't depend
   on its phase convention, as the P-odd and P-even structures don't
   interfere in the width. *)
$structureOrder = {e[1], ec[2], ec[3], k[2], k[3]};

CanonicalEps[args__] :=
    Module[{pos = Flatten[Position[$structureOrder, #]& /@ {args}]},
           If[Length[pos] =!= 4,
              Print["Error: unexpected argument of Eps: ", {args}]; Quit[1];
             ];
           Signature[pos] Eps @@ $structureOrder[[Sort[pos]]]
          ];

ToStructureBasis[matElem_] :=
    Expand[matElem /. { Pair[e[1], k[3]] -> -Pair[e[1], k[2]],
                        Pair[ec[2], k[2]] -> 0,
                        Pair[ec[3], k[3]] -> 0 } /. Eps[args__] :> CanonicalEps[args]];

AllowedStructures[{V} -> {S, S}] := { Pair[e[1], k[2]] };
AllowedStructures[{V} -> {V, S}] := { Pair[e[1], ec[2]],
                                      Pair[e[1], k[2]] Pair[ec[2], k[3]],
                                      Eps[e[1], ec[2], k[2], k[3]] };
AllowedStructures[{V} -> {V, V}] := { Pair[e[1], ec[2]] Pair[ec[3], k[2]],
                                      Pair[e[1], ec[3]] Pair[ec[2], k[3]],
                                      Pair[ec[2], ec[3]] Pair[e[1], k[2]],
                                      Pair[e[1], k[2]] Pair[ec[2], k[3]] Pair[ec[3], k[2]],
                                      Eps[e[1], ec[2], ec[3], k[2]],
                                      Eps[e[1], ec[2], ec[3], k[3]],
                                      Eps[ec[2], ec[3], k[2], k[3]] Pair[e[1], k[2]],
                                      Eps[e[1], ec[3], k[2], k[3]] Pair[ec[2], k[3]],
                                      Eps[e[1], ec[2], k[2], k[3]] Pair[ec[3], k[2]] };

(* V -> S S: the amplitude c e1.k2 = (c/2) e1.(k2 - k3) is written with
   the structure e1.(k2 - k3) of the tree-level amplitude *)
FinalStructure[{V} -> {S, S}, Pair[e[1], k[2]], coeff_] := {Pair[e[1], k[2]] - Pair[e[1], k[3]], coeff/2};
FinalStructure[_, structure_, coeff_] := {structure, coeff};

ExpandMomenta[formFactors_List] :=
    Module[{terms, structureOf, collected},
           structureOf[t_] := Times @@ Cases[If[Head[t] === Times, List @@ t, {t}], _Pair | _Eps];
           terms = Flatten[
              Function[{matElem, coeff},
                 With[{expanded = ToStructureBasis[matElem]},
                      ({structureOf[#], # / structureOf[#] coeff})& /@
                         If[Head[expanded] === Plus, List @@ expanded, {expanded}]]
              ] @@@ formFactors, 1];
           terms = DeleteCases[terms, {_, 0} | {0, _}];
           collected = {#[[1, 1]], Plus @@ #[[All, 2]]}& /@ GatherBy[terms, First];
           If[!MemberQ[AllowedStructures[process], #[[1]]],
              Print["Error: unexpected Lorentz structure ", InputForm[#[[1]]], " in process ", process];
              Quit[1];
             ]& /@ collected;
           FinalStructure[process, Sequence @@ #]& /@ collected
          ];

(* Given a list of matrix element and coefficients, apply simplifications assumed
   to hold in SARAH and FlexibleSUSY
*)
CanonicalizeCouplings[formFactors_List] :=
    Module[{countGhosts, countVectors, couplingsUUV, dupCouplingsUUV,
            couplingSubs, result},
           result = formFactors;
           countGhosts[fields_List] := Count[fields, U[__] | -U[__]];
           countVectors[fields_List] := Count[fields, V[__] | -V[__]];
           couplingsUUV = Cases[formFactors, SARAH`Cp[fields__][lor_] /; (countGhosts[List[fields]] == 2 &&
                                                                          countVectors[List[fields]] == 1), {0, Infinity}];
           dupCouplingsUUV = Select[GatherBy[couplingsUUV, #[[0]]&], (Length[#] > 1) &];
           (* Assume that only one component of the kinematic vector for a given U-U-V
              coupling has non-vanishing coefficient *)
           If[dupCouplingsUUV =!= {},
              couplingSubs = DeleteCases[#, SARAH`Cp[f1_, f2_, f3_][SARAH`Mom[f1_]]]& /@ dupCouplingsUUV;
              couplingSubs = Rule[#, 0]& /@ Flatten[couplingSubs];
              result = result /. couplingSubs;
             ];
           result
          ];

(* Converts a FeynmanGraph object to a list containing the graph number,
   combinatorial factors, and insertions *)
ConvertFeynmanGraphToList[graph_] :=
    {OneLoopDecaysUtils`GetGraphNumber[graph],
     OneLoopDecaysUtils`GetGraphCombinatorialFactor[graph],
     OneLoopDecaysUtils`GetGraphInsertions[graph]
    };

(* Combines the lists of graph IDs, diagrams, and amplitudes (expressed as a list of matrix
   elements and corresponding coefficients) into a single list where each element is of the form
   {graph ID, topology, insertions, form factors}
*)
CollectDiagramInfo[ids_, diagrams_, formFactors_] :=
    Module[{i, j, nTopologies = Length[diagrams],
            topology, insertions, nGenericInsertions, genericInsertions,
            genericAmps, genericIDs, count = 1},
           First[Last[
               Reap[
                    For[i = 1, i <= nTopologies, i++,
                        topology = diagrams[[i, 1]];
                        insertions = diagrams[[i, 2]];
                        genericInsertions = List @@ insertions;
                        nGenericInsertions = Length[genericInsertions];
                        genericAmps = (List @@ formFactors[[count ;; count + nGenericInsertions - 1]]) /. SARAH`Cp[x__][y__] :> SARAH`Cp[Sequence@@(List[x] /. f_[u__, Internal]:>f[u])][y];
                        genericIDs = ids[[count ;; count + nGenericInsertions - 1]];
                        count += nGenericInsertions;
                        MapThread[Sow[List[#1, topology, #2, Simplify[#3]]]&, {genericIDs, genericInsertions, genericAmps}];
                       ];
                   ]]]
          ];

Print["Extracting form factors ..."];

(* delete Amp[_][0] from amplitudesExprs *)
(*)amplitudesExprs = amplitudesExprs /. FeynAmpList[a___][b___] :> FeynAmpList[a][Sequence@@DeleteCases[{b}, Amp[_ -> _][0]]];*)

formFactors = OneLoopDecaysUtils`ExtractFormFactors /@ amplitudesExprs;

Print["Converting form factors ..."];

formFactors = OneLoopDecaysUtils`ToFSConventions /@ formFactors;
formFactors = CanonicalizeCouplings /@ ExpandMomenta /@ formFactors;

Print["Combining graph info ..."];

contributions = CollectDiagramInfo[graphIDs, diags, formFactors];

formFactorsOutputStatus = WriteFormFactorsOutputFile[FileNameJoin[{resultsDir, formFactorsOutputFile}], contributions];
If[formFactorsOutputStatus === $Failed,
   status = 3;
  ];
