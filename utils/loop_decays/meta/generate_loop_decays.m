status = 0;

baseDir = DirectoryName[$InputFileName];
(* fsDir, srcOutputDir and metaOutputDir can be set before this file is loaded *)
If[!ValueQ[fsDir], fsDir = Nest[ParentDirectory, baseDir, 3]];
If[!ValueQ[srcOutputDir], srcOutputDir = FileNameJoin[{fsDir, "src", "decays"}]];
If[!ValueQ[metaOutputDir], metaOutputDir = FileNameJoin[{fsDir, "meta"}]];

AppendTo[$Path, FileNameJoin[{fsDir, "meta"}]];
AppendTo[$Path, baseDir];

loadFSStatus = Needs["WriteOut`"];
If[loadFSStatus === $Failed,
   Quit[1];
  ];

Clear[SARAH`AntiField];
Clear[Vertex];

loadUtilsStatus = Needs["OneLoopDecaysUtils`"];
If[loadUtilsStatus === $Failed,
   Quit[1];
  ];

ToFieldString[-field_[indices__Integer]] := "c" <> ToFieldString[field[indices]];
ToFieldString[-field_] := "c" <> ToFieldString[field];
ToFieldString[field_[indices__Integer]] := ToString[field] <> StringJoin[ToString /@ List[indices]];
ToFieldString[field_] := ToString[field];

ToGenericFieldString[field_[indices__Integer]] := ToFieldString[field];
ToGenericFieldString[field_] := ToFieldString[field];

IsNonZeroDiagram[diagram_] :=
    Module[{formFactors},
           formFactors = Last[diagram];
           Select[formFactors, (Last[#] =!= 0)&] =!= {}
          ];

CreateProcessName[Rule[{initial_}, finalState_List]] :=
    ToGenericFieldString[initial] <> StringJoin[Sort[ToGenericFieldString /@ finalState]];

CreateFormFactorsOutputFileName[process_] :=
    "form_factors_" <> CreateProcessName[process] <> ".m";

(* FormCalc 9.10 writes the masses of internal fields as Mass[field]
   instead of Mass[field, Loop] or Mass[field, Internal] (as FormCalc
   <= 9.6 did).  Restore the specifier from the propagator type of the
   field in the topology. *)
RestoreInternalMassSpecifiers[{graphID_, topology_, insertions_, formFactors_}] :=
    Module[{propagatorTypes, specifier},
           propagatorTypes = Cases[List @@ topology,
                                   Propagator[type_][_, _, Field[i_]] :> Rule[i, type]];
           specifier[i_] := Switch[i /. propagatorTypes,
                                   Loop[_], Loop,
                                   Internal, Internal,
                                   _, None];
           {graphID, topology, insertions,
            formFactors /. Mass[field_[Index[Generic, i_]]] /; specifier[i] =!= None :>
                              Mass[field[Index[Generic, i]], specifier[i]]}
          ];

(* FormCalc 9.10 sorts the masses of the symmetric two-point functions
   B0 and B00, but not of B1 and B11.  The generated code evaluates all
   B functions of a diagram with a single call, so write B0 and B00
   with the mass order of B1 or B11 in the same diagram. *)
AlignSymmetricTwoPointFunctions[{graphID_, topology_, insertions_, formFactors_}] :=
    Module[{asymmetric, p, m1, m2},
           asymmetric = DeleteDuplicates @ Cases[formFactors, (SARAH`B1|SARAH`B11)[args__] :> {args}, {0, Infinity}];
           If[Length[asymmetric] > 1,
              Print["Error: B1 and B11 with different arguments in diagram ", graphID];
              Quit[1];
             ];
           If[asymmetric === {},
              Return[{graphID, topology, insertions, formFactors}];
             ];
           {p, m1, m2} = First[asymmetric];
           {graphID, topology, insertions,
            formFactors /. (h:(SARAH`B0|SARAH`B00))[p, m2, m1] :> h[p, m1, m2]}
          ];

ReadFormFactorsExprs[process_, dataDir_] :=
    Module[{formFactorsFile},
           formFactorsFile = FileNameJoin[{dataDir, CreateFormFactorsOutputFileName[process]}];
           If[FileExistsQ[formFactorsFile],
              result = AlignSymmetricTwoPointFunctions /@ RestoreInternalMassSpecifiers /@ Get[formFactorsFile],
              Print["Error: input file ", formFactorsFile, " does not exist."];
              Quit[2];
             ]
          ];

GetInsertionsAsList[FeynmanGraph[props__][insertions__]] := List[insertions];
GetInsertionsAsList[insertions_List] := insertions;

GetAmplitudeCType[Rule[{S}, {S, S}]] := "Decay_amplitude_SSS";
GetAmplitudeCType[Rule[{S}, {F, F}]] := "Decay_amplitude_SFF";
GetAmplitudeCType[Rule[{S}, {S, V}]] := "Decay_amplitude_SSV";
GetAmplitudeCType[Rule[{S}, {V, S}]] := "Decay_amplitude_SSV";
GetAmplitudeCType[Rule[{S}, {V, V}]] := "Decay_amplitude_SVV";
GetAmplitudeCType[Rule[{F}, {F, S}]] := "Decay_amplitude_FFS";
GetAmplitudeCType[Rule[{F}, {S, F}]] := "Decay_amplitude_FFS";
GetAmplitudeCType[Rule[{F}, {F, V}]] := "Decay_amplitude_FFV";
GetAmplitudeCType[Rule[{F}, {V, F}]] := "Decay_amplitude_FFV";
GetAmplitudeCType[Rule[{V}, {S, S}]] := "Decay_amplitude_VSS";
GetAmplitudeCType[Rule[{V}, {F, F}]] := "Decay_amplitude_VFF";
GetAmplitudeCType[Rule[{V}, {V, S}]] := "Decay_amplitude_VVS";
GetAmplitudeCType[Rule[{V}, {V, V}]] := "Decay_amplitude_VVV";

GetFormFactorName[Rule[{S}, {S, S}], 1] := "form_factor";

GetFormFactorName[Rule[{S}, {S, V}], Pair[ec[3], k[1]]] := "form_factor";

GetFormFactorName[Rule[{S}, {V, V}], Pair[ec[2], ec[3]]] := "form_factor_g";
GetFormFactorName[Rule[{S}, {V, V}], Pair[ec[2], k[2]] Pair[ec[3], k[2]]] := "form_factor_11";
GetFormFactorName[Rule[{S}, {V, V}], Pair[ec[2], k[2]] Pair[ec[3], k[3]]] := "form_factor_12";
GetFormFactorName[Rule[{S}, {V, V}], Pair[ec[2], k[3]] Pair[ec[3], k[2]]] := "form_factor_21";
GetFormFactorName[Rule[{S}, {V, V}], Pair[ec[2], k[3]] Pair[ec[3], k[3]]] := "form_factor_22";
GetFormFactorName[Rule[{S}, {V, V}], Eps[ec[2], ec[3], k[2], k[3]]] := "form_factor_eps";

GetFormFactorName[Rule[{S}, {F, F}], Mat[DiracChain[Spinor[k[2], Mass[F[Index[Generic, 2]]], 1], 6,
                                                    Spinor[k[3], Mass[F[Index[Generic, 3]]], -1]]]] := "form_factor_right";
GetFormFactorName[Rule[{S}, {F, F}], Mat[DiracChain[Spinor[k[2], Mass[F[Index[Generic, 2]]], 1], 7,
                                                    Spinor[k[3], Mass[F[Index[Generic, 3]]], -1]]]] := "form_factor_left";

(* F -> F S: ubar(k2) (form_factor_left PL + form_factor_right PR) u(k1) *)
GetFormFactorName[Rule[{F}, {F, S}], Mat[DiracChain[Spinor[k[2], Mass[F[Index[Generic, 2]]], 1], 6,
                                                    Spinor[k[1], Mass[F[Index[Generic, 1]]], 1]]]] := "form_factor_right";
GetFormFactorName[Rule[{F}, {F, S}], Mat[DiracChain[Spinor[k[2], Mass[F[Index[Generic, 2]]], 1], 7,
                                                    Spinor[k[1], Mass[F[Index[Generic, 1]]], 1]]]] := "form_factor_left";

(* F -> F V: ubar(k2) [gamma.eps* (form_factor_gam_left PL + form_factor_gam_right PR)
                       + k1.eps* (form_factor_p_1 PL + form_factor_p_2 PR)] u(k1)

   FormCalc writes the chirality projector of a chiral chain first:
   DiracChain[s1, 6, mu, s2] = s1 omega_+ gamma^mu s2 = s1 gamma^mu PL s2,
   with 6 = omega_+ = PR and 7 = omega_- = PL. *)
GetFormFactorName[Rule[{F}, {F, V}], Mat[DiracChain[Spinor[k[2], Mass[F[Index[Generic, 2]]], 1], 6, ec[3],
                                                    Spinor[k[1], Mass[F[Index[Generic, 1]]], 1]]]] := "form_factor_gam_left";
GetFormFactorName[Rule[{F}, {F, V}], Mat[DiracChain[Spinor[k[2], Mass[F[Index[Generic, 2]]], 1], 7, ec[3],
                                                    Spinor[k[1], Mass[F[Index[Generic, 1]]], 1]]]] := "form_factor_gam_right";
GetFormFactorName[Rule[{F}, {F, V}], Mat[DiracChain[Spinor[k[2], Mass[F[Index[Generic, 2]]], 1], 6,
                                                    Spinor[k[1], Mass[F[Index[Generic, 1]]], 1]]] Pair[ec[3], k[1]]] := "form_factor_p_2";
GetFormFactorName[Rule[{F}, {F, V}], Mat[DiracChain[Spinor[k[2], Mass[F[Index[Generic, 2]]], 1], 7,
                                                    Spinor[k[1], Mass[F[Index[Generic, 1]]], 1]]] Pair[ec[3], k[1]]] := "form_factor_p_1";

(* decays of vectors V(k1, e1) -> X(k2) Y(k3), with the structures of
   CalcVectorDecayAmplitudes.m and calc_amplitudes_VFF.m (e1.k3 written
   as -e1.k2) and the form factors of src/decays/decay_amplitudes.hpp *)
GetFormFactorName[Rule[{V}, {S, S}], Pair[e[1], k[2]] - Pair[e[1], k[3]]] := "form_factor";

GetFormFactorName[Rule[{V}, {V, S}], Pair[e[1], ec[2]]] := "form_factor";
GetFormFactorName[Rule[{V}, {V, S}], Pair[e[1], k[2]] Pair[ec[2], k[3]]] := "form_factor_p";
GetFormFactorName[Rule[{V}, {V, S}], Eps[e[1], ec[2], k[2], k[3]]] := "form_factor_eps";

GetFormFactorName[Rule[{V}, {V, V}], Pair[e[1], ec[2]] Pair[ec[3], k[2]]] := "form_factor_g12";
GetFormFactorName[Rule[{V}, {V, V}], Pair[e[1], ec[3]] Pair[ec[2], k[3]]] := "form_factor_g13";
GetFormFactorName[Rule[{V}, {V, V}], Pair[ec[2], ec[3]] Pair[e[1], k[2]]] := "form_factor_g23";
GetFormFactorName[Rule[{V}, {V, V}], Pair[e[1], k[2]] Pair[ec[2], k[3]] Pair[ec[3], k[2]]] := "form_factor_ppp";
GetFormFactorName[Rule[{V}, {V, V}], Eps[e[1], ec[2], ec[3], k[2]]] := "form_factor_eps_2";
GetFormFactorName[Rule[{V}, {V, V}], Eps[e[1], ec[2], ec[3], k[3]]] := "form_factor_eps_3";
GetFormFactorName[Rule[{V}, {V, V}], Eps[ec[2], ec[3], k[2], k[3]] Pair[e[1], k[2]]] := "form_factor_eps_23";
GetFormFactorName[Rule[{V}, {V, V}], Eps[e[1], ec[3], k[2], k[3]] Pair[ec[2], k[3]]] := "form_factor_eps_13";
GetFormFactorName[Rule[{V}, {V, V}], Eps[e[1], ec[2], k[2], k[3]] Pair[ec[3], k[2]]] := "form_factor_eps_12";

(* V -> F F: ubar(k2) [gamma.e1 (form_factor_left PL + form_factor_right PR)
                      + e1.k2 (form_factor_p_left PL + form_factor_p_right PR)] v(k3),
   with 6 = omega_+ = PR written left of gamma^mu, as for F -> F V *)
GetFormFactorName[Rule[{V}, {F, F}], Mat[DiracChain[Spinor[k[2], Mass[F[Index[Generic, 2]]], 1], 6, e[1],
                                                    Spinor[k[3], Mass[F[Index[Generic, 3]]], -1]]]] := "form_factor_left";
GetFormFactorName[Rule[{V}, {F, F}], Mat[DiracChain[Spinor[k[2], Mass[F[Index[Generic, 2]]], 1], 7, e[1],
                                                    Spinor[k[3], Mass[F[Index[Generic, 3]]], -1]]]] := "form_factor_right";
GetFormFactorName[Rule[{V}, {F, F}], Mat[DiracChain[Spinor[k[2], Mass[F[Index[Generic, 2]]], 1], 6,
                                                    Spinor[k[3], Mass[F[Index[Generic, 3]]], -1]]] Pair[e[1], k[2]]] := "form_factor_p_right";
GetFormFactorName[Rule[{V}, {F, F}], Mat[DiracChain[Spinor[k[2], Mass[F[Index[Generic, 2]]], 1], 7,
                                                    Spinor[k[3], Mass[F[Index[Generic, 3]]], -1]]] Pair[e[1], k[2]]] := "form_factor_p_left";

GetFormFactorName[process_, structure_] :=
    (Print["Error: unknown Lorentz structure ", InputForm[structure], " in process ", process]; Quit[1]);

ExternalMomentumSymbol[idx_] := k[idx];
CreateExternalMomentumCString[ExternalMomentumSymbol[idx_]] := "mext" <> ToString[idx];
CreateExternalMomentumCString[Pair[k[i_], k[i_]]] := "k" <> ToString[i] <> "sq";

IsExternalMomentumSquared[Pair[ExternalMomentumSymbol[i_], ExternalMomentumSymbol[i_]]] := True;
IsExternalMomentumSquared[_] := False;

GetExternalMomentumCType[psq_] := CConversion`CreateCType[CConversion`ScalarType[realScalarCType]];

IsLoopMass[Mass[fields_[indices__], Loop]] := True;
IsLoopMass[_] := False;

GetLoopMassCType[msq_] := CConversion`CreateCType[CConversion`ScalarType[realScalarCType]];

CreateLoopMassCString[Mass[field_[Index[Generic, idx_], indices___], Loop]^2] :=
    "mL" <> ToGenericFieldString[field] <> ToString[idx] <> "sq";

CreateLoopMassCString[Mass[field_[Index[Generic, idx_], indices___], Loop]] :=
    "mL" <> ToGenericFieldString[field] <> ToString[idx];

CreateLoopMassCString[Mass[field_[Index[Generic, idx_], indices___], Internal]^2] :=
    "mI" <> ToGenericFieldString[field] <> ToString[idx] <> "sq";

CreateLoopMassCString[Mass[field_[Index[Generic, idx_], indices___], Internal]] :=
    "mI" <> ToGenericFieldString[field] <> ToString[idx];

GetCouplingCType[cp_] := "const " <> CConversion`CreateCType[CConversion`ScalarType[complexScalarCType]] <> "&";

GetCouplingCType[couplings_List] := GetCouplingCType /@ couplings;

CreateCouplingCString[SARAH`Cp[fields__]] :=
    Module[{edgeLabels},
           edgeLabels = ToFieldString /@ (List[fields] /. (field_[___, Index[Generic, i_], ___] :> field[i]));
           "Cp" <> StringJoin[edgeLabels]
          ];

CreateCouplingCString[SARAH`Cp[fields__][SARAH`PL]] :=
    CreateCouplingCString[SARAH`Cp[fields]] <> "PL";

CreateCouplingCString[SARAH`Cp[fields__][SARAH`PR]] :=
    CreateCouplingCString[SARAH`Cp[fields]] <> "PR";

CreateCouplingCString[SARAH`Cp[fields__][SARAH`LorentzProduct[SARAH`gamma[_], SARAH`PL]]] :=
    CreateCouplingCString[SARAH`Cp[fields]] <> "PL";

CreateCouplingCString[SARAH`Cp[fields__][SARAH`LorentzProduct[SARAH`gamma[_], SARAH`PR]]] :=
    CreateCouplingCString[SARAH`Cp[fields]] <> "PR";

CreateCouplingCString[SARAH`Cp[fields__][lor_]] :=
    CreateCouplingCString[SARAH`Cp[fields]];

CreateCouplingCString[couplings_List] :=
    Module[{i, j, couplingStrs, repeatedCounts, count},
           couplingStrs = CreateCouplingCString /@ couplings;
           repeatedCounts = Select[Tally[couplingStrs], (#[[2]] > 1)&];
           For[i = 1, i <= Length[repeatedCounts], i++,
               count = 1;
               For[j = 1, j <= Length[couplingStrs], j++,
                   If[couplingStrs[[j]] == repeatedCounts[[i,1]],
                      couplingStrs = ReplacePart[couplingStrs, j -> couplingStrs[[j]] <> ToString[count]];
                      count++;
                     ];
                  ];
              ];
           couplingStrs
          ];

GetExternalMomentumIndex[ExternalMomentumSymbol[i_]] := i;
GetExternalMomentumIndex[Pair[ExternalMomentumSymbol[i_], ExternalMomentumSymbol[i_]]] := i;

GetExternalMomenta[process_, diagram_] :=
    Module[{nExt},
           nExt = Length[Join[process[[1]], process[[2]]]];
           Table[ExternalMomentumSymbol[i], {i, 1, nExt}]
          ];

SortMassesByGenericIndex[masses_List] :=
    Module[{orderingFn},
           orderingFn[Mass[field1_[___, Index[Generic, i1_], ___], Loop|Internal],
                      Mass[field2_[___, Index[Generic, i2_], ___], Loop|Internal]] := i1 <= i2;
           Sort[masses, orderingFn]
          ];

GetLoopMassField[Mass[field_[___, Index[Generic, i_], ___], Loop|Internal]] := field[i];

GetLoopMasses[process_, diagram_] :=
    Module[{formFactors, masses},
           formFactors = Last[diagram];
           masses = Cases[formFactors, Mass[field_, Internal|Loop], {0, Infinity}];
           masses = DeleteDuplicates[masses];
           SortMassesByGenericIndex[masses]
          ];

GetInternalMasses[process_, diagram_] :=
    Module[{formFactors, masses},
      formFactors = Last[diagram];
      masses = Cases[formFactors, Mass[field_, Internal], {0, Infinity}];
      masses = DeleteDuplicates[masses];
      SortMassesByGenericIndex[masses]
    ];

GroupByFieldContent[couplings_List] :=
    Module[{fieldsGather, result},
           fieldsGather[SARAH`Cp[fields__]] := List[fields];
           fieldsGather[SARAH`Cp[fields__][lor_]] := List[fields];
           GatherBy[couplings, fieldsGather]
          ];

SortChiralCouplings[couplings_List] :=
    Module[{chiralCouplings, chiralSort},
           chiralCouplings = Cases[couplings, SARAH`Cp[fields__][SARAH`PL|SARAH`PR|
                                                                 SARAH`LorentzProduct[SARAH`gamma[_], SARAH`PL|SARAH`PR]], {0, Infinity}];
           If[chiralCouplings === {},
              Return[couplings];
             ];
           If[chiralCouplings =!= couplings,
              Print["Error: cannot sort mixture of chiral and non-chiral couplings"];
              Quit[1];
             ];
           (* PL before PR, independent of the order in which FormCalc
              writes the terms *)
           chirality[SARAH`Cp[__][SARAH`PL|SARAH`LorentzProduct[_, SARAH`PL]]] := 0;
           chirality[SARAH`Cp[__][SARAH`PR|SARAH`LorentzProduct[_, SARAH`PR]]] := 1;
           SortBy[couplings, chirality]
          ];

GetCouplings[process_, diagram_] :=
    Module[{formFactors},
           formFactors = Last[diagram];
           couplings = Join[Cases[formFactors, SARAH`Cp[fields__], {0, Infinity}],
                            Cases[formFactors, SARAH`Cp[fields__][lor__], {0, Infinity}]];
           couplings = DeleteDuplicates[couplings];
           SortChiralCouplings /@ GroupByFieldContent[couplings]
          ];

CreateProcessString[Rule[{initial_}, finalState_List]] :=
    Module[{initialField, finalFields},
           initialField = ToFieldString[initial];
           finalFields = ToFieldString /@ finalState;
           initialField <> " -> " <> StringJoin[finalFields]
          ];

CreateGraphIDString[GraphID[Topology == t_, Generic == g_, Number == n_]] :=
    "t" <> ToString[t] <> "g" <> ToString[g] <> "n" <> ToString[n];

CreateOneLoopDiagramName[process_, graphID_, insertions_] :=
    Module[{processName, idString, nExt, internalFields, internalFieldsOrder},
           processName = CreateProcessName[process];
           idString = CreateGraphIDString[graphID];
           nExt = Length[Join[process[[1]], process[[2]]]];
           internalFields = DeleteCases[GetInsertionsAsList[insertions], (Field[i_] -> field_) /; i <= nExt];
           internalFieldsOrder = Ordering[internalFields /. (Field[i_] -> f_) :> i];
           internalFieldsLabel = StringJoin[ToGenericFieldString /@ ((#[[2]]& /@ internalFields)[[internalFieldsOrder]])];
           "diagram_" <> processName <> "_" <> idString <> "_" <> internalFieldsLabel
          ];

CreateDiagramEvaluatorName[process_, diagram_] :=
    Module[{diagramName},
           diagramName = CreateOneLoopDiagramName[process, diagram[[1]], diagram[[3]]];
           "calculate_" <> diagramName
          ];

CreateOneLoopDiagramDeclaration[process_, diagram_] :=
    Module[{returnType, externalMomenta, loopMasses, internalMasses, couplings,
            formFactors, args = ""},
           returnType = GetAmplitudeCType[process];
           externalMomenta = GetExternalMomenta[process, diagram];
           loopMasses = GetLoopMasses[process, diagram];
(*           internalMasses = GetInternalMassesVars[process, diagram];*)
           couplings = Flatten[GetCouplings[process, diagram]];
           formFactors = Last[diagram];
           args = StringJoin[Riffle[Join[GetExternalMomentumCType /@ externalMomenta,
                                         GetLoopMassCType /@ loopMasses,
(*                                         GetLoopMassCType /@ internalMasses,*)
                                         GetCouplingCType /@ couplings], ", "]] <>
                  ", double" <> If[!FreeQ[formFactors, Finite], ", double", ""];
           returnType <> " " <> CreateDiagramEvaluatorName[process, diagram] <> "(" <> args <> ");"
          ];

CreateOneLoopDiagramDeclarations[process_, diagrams_] :=
    StringJoin[Riffle[CreateOneLoopDiagramDeclaration[process, #]& /@ diagrams, "\n\n"]];

GetExternalMomentaVars[process_, diagram_] :=
    Module[{i, externalMomenta, vars, types, fields},
           externalMomenta = GetExternalMomenta[process, diagram];
           vars = CreateExternalMomentumCString /@ externalMomenta;
           types = GetExternalMomentumCType /@ externalMomenta;
           fields = Table[Field[i][Index[Generic, i]], {i, 1, Length[externalMomenta]}] /. (List @@ diagram[[3]]);
           MapThread[{#1, #2, #3, #4}&, {externalMomenta, vars, types, fields}]
          ];

GetLoopMassesVars[process_, diagram_] :=
    Module[{loopMasses, vars, types},
           loopMasses = GetLoopMasses[process, diagram];
           vars = CreateLoopMassCString /@ loopMasses;
           types = GetLoopMassCType /@ loopMasses;
           MapThread[{#1, #2, #3}&, {loopMasses, vars, types}]
          ];

GetInternalMassesVars[process_, diagram_] :=
    Module[{loopMasses, vars, types},
      loopMasses = GetInternalMasses[process, diagram];
      vars = CreateLoopMassCString /@ loopMasses;
      types = GetLoopMassCType /@ loopMasses;
      MapThread[{#1, #2, #3}&, {loopMasses, vars, types}]
    ];

GetCouplingsVars[process_, diagram_] :=
    Module[{couplings, vars, types},
           couplings = GetCouplings[process, diagram];
           vars = CreateCouplingCString /@ couplings;
           types = GetCouplingCType /@ couplings;
           MapThread[{#1, #2, #3}&, Flatten /@ {couplings, vars, types}]
          ];

CreateCouplingDescription[SARAH`Cp[fields__]] :=
    "coupling " <> ToString[SARAH`Cp[fields] /. f_[___, Index[Generic, i_], ___] :> f[i]]

CreateCouplingDescription[SARAH`Cp[fields__][1]] :=
    CreateCouplingDescription[SARAH`Cp[fields]];

CreateCouplingDescription[SARAH`Cp[fields__][lor__]] :=
    "coupling " <> ToString[SARAH`Cp[fields][lor] /. f_[___, Index[Generic, i_], ___] :> f[i]]

FillAmplitudeMasses[Rule[{S}, {S, S}], diagram_, struct_:"result"] :=
    Module[{topology, incomingIndex, outgoingIndices, incomingMass, outgoingOne, outgoingTwo},
           topology = diagram[[2]];
           incomingIndex = Cases[topology, Propagator[Incoming][vertices___, Field[i_]] :> i, {0, Infinity}];
           If[Length[incomingIndex] != 1,
              Print["Error: number of incoming fields is not one."];
              Quit[1];
             ];
           outgoingIndices = Cases[topology, Propagator[Outgoing][vertices___, Field[i_]] :> i, {0, Infinity}];
           If[Length[outgoingIndices] != 2,
              Print["Error: number of outgoing fields is not two."];
              Quit[1];
             ];
           incomingMass = CreateExternalMomentumCString[ExternalMomentumSymbol[First[incomingIndex]]];
           outgoingOne = CreateExternalMomentumCString[ExternalMomentumSymbol[First[outgoingIndices]]];
           outgoingTwo = CreateExternalMomentumCString[ExternalMomentumSymbol[Last[outgoingIndices]]];
           struct <> ".m_decay = " <> incomingMass <> ";\n" <>
           struct <> ".m_scalar_1 = " <> outgoingOne  <> ";\n"<>
           struct <> ".m_scalar_2 = " <> outgoingTwo  <> ";\n"
          ];

FillAmplitudeMasses[Rule[{S}, {V, V}], diagram_, struct_:"result"] :=
    Module[{topology, incomingIndex, outgoingIndices, incomingMass, outgoingOne, outgoingTwo},
           topology = diagram[[2]];
           incomingIndex = Cases[topology, Propagator[Incoming][vertices___, Field[i_]] :> i, {0, Infinity}];
           If[Length[incomingIndex] != 1,
              Print["Error: number of incoming fields is not one."];
              Quit[1];
             ];
           outgoingIndices = Cases[topology, Propagator[Outgoing][vertices___, Field[i_]] :> i, {0, Infinity}];
           If[Length[outgoingIndices] != 2,
              Print["Error: number of outgoing fields is not two."];
              Quit[1];
             ];
           incomingMass = CreateExternalMomentumCString[ExternalMomentumSymbol[First[incomingIndex]]];
           outgoingOne = CreateExternalMomentumCString[ExternalMomentumSymbol[First[outgoingIndices]]];
           outgoingTwo = CreateExternalMomentumCString[ExternalMomentumSymbol[Last[outgoingIndices]]];
           struct <> ".m_decay = " <> incomingMass <> ";\n" <>
           struct <> ".m_vector_1 = " <> outgoingOne  <> ";\n"<>
           struct <> ".m_vector_2 = " <> outgoingTwo  <> ";\n"
          ];

FillAmplitudeMasses[Rule[{S}, {V, S}], diagram_, struct_:"result"] :=
    FillAmplitudeMasses[Rule[{S}, {S, V}] , diagram, struct];

FillAmplitudeMasses[Rule[{S}, {S, V}], diagram_, struct_:"result"] :=
    Module[{topology, insertions, incomingIndex, outgoingIndices,
            scalarIndex, vectorIndex, incomingMass, outgoingScalar, outgoingVector},
           topology = diagram[[2]];
           insertions = List @@ diagram[[3]] /. (Field[i_] -> f_) :> {i, f};
           incomingIndex = Cases[topology, Propagator[Incoming][vertices___, Field[i_]] :> i, {0, Infinity}];
           If[Length[incomingIndex] != 1,
              Print["Error: number of incoming fields is not one."];
              Quit[1];
             ];
           outgoingIndices = Cases[topology, Propagator[Outgoing][vertices___, Field[i_]] :> i, {0, Infinity}];
           If[Length[outgoingIndices] != 2,
              Print["Error: number of outgoing fields is not two."];
              Quit[1];
             ];
           scalarIndex = Cases[insertions, ({i_, S} /; MemberQ[outgoingIndices, i]) :> i];
           vectorIndex = Complement[outgoingIndices, scalarIndex];
           incomingMass = CreateExternalMomentumCString[ExternalMomentumSymbol[First[incomingIndex]]];
           outgoingScalar = CreateExternalMomentumCString[ExternalMomentumSymbol[First[scalarIndex]]];
           outgoingVector = CreateExternalMomentumCString[ExternalMomentumSymbol[First[vectorIndex]]];
           struct <> ".m_decay = " <> incomingMass <> ";\n" <>
           struct <> ".m_scalar = " <> outgoingScalar  <> ";\n"<>
           struct <> ".m_vector = " <> outgoingVector  <> ";\n"
          ];

FillAmplitudeMasses[Rule[{S}, {F, F}], diagram_, struct_:"result"] :=
    Module[{topology, incomingIndex, outgoingIndices, incomingMass, outgoingOne, outgoingTwo},
           topology = diagram[[2]];
           incomingIndex = Cases[topology, Propagator[Incoming][vertices___, Field[i_]] :> i, {0, Infinity}];
           If[Length[incomingIndex] != 1,
              Print["Error: number of incoming fields is not one."];
              Quit[1];
             ];
           outgoingIndices = Cases[topology, Propagator[Outgoing][vertices___, Field[i_]] :> i, {0, Infinity}];
           If[Length[outgoingIndices] != 2,
              Print["Error: number of outgoing fields is not two."];
              Quit[1];
             ];
           incomingMass = CreateExternalMomentumCString[ExternalMomentumSymbol[First[incomingIndex]]];
           outgoingOne = CreateExternalMomentumCString[ExternalMomentumSymbol[First[outgoingIndices]]];
           outgoingTwo = CreateExternalMomentumCString[ExternalMomentumSymbol[Last[outgoingIndices]]];
           struct <> ".m_decay = " <> incomingMass <> ";\n" <>
           struct <> ".m_fermion_1 = " <> outgoingOne  <> ";\n"<>
           struct <> ".m_fermion_2 = " <> outgoingTwo  <> ";\n"
          ];

(* fermion decays: the decaying fermion, the outgoing fermion and the
   outgoing boson (S or V) *)
FillFermionDecayAmplitudeMasses[diagram_, bosonType_, bosonMassName_String, struct_] :=
    Module[{topology, insertions, incomingIndex, outgoingIndices, fermionIndex, bosonIndex},
           topology = diagram[[2]];
           insertions = List @@ diagram[[3]] /. (Field[i_] -> f_) :> {i, f};
           incomingIndex = Cases[topology, Propagator[Incoming][vertices___, Field[i_]] :> i, {0, Infinity}];
           If[Length[incomingIndex] != 1,
              Print["Error: number of incoming fields is not one."];
              Quit[1];
             ];
           outgoingIndices = Cases[topology, Propagator[Outgoing][vertices___, Field[i_]] :> i, {0, Infinity}];
           If[Length[outgoingIndices] != 2,
              Print["Error: number of outgoing fields is not two."];
              Quit[1];
             ];
           fermionIndex = Cases[insertions, ({i_, F} /; MemberQ[outgoingIndices, i]) :> i];
           bosonIndex = Cases[insertions, ({i_, bosonType} /; MemberQ[outgoingIndices, i]) :> i];
           If[Length[fermionIndex] != 1 || Length[bosonIndex] != 1,
              Print["Error: final state is not a fermion and a boson."];
              Quit[1];
             ];
           struct <> ".m_decay = " <> CreateExternalMomentumCString[ExternalMomentumSymbol[First[incomingIndex]]] <> ";\n" <>
           struct <> ".m_fermion = " <> CreateExternalMomentumCString[ExternalMomentumSymbol[First[fermionIndex]]] <> ";\n" <>
           struct <> "." <> bosonMassName <> " = " <> CreateExternalMomentumCString[ExternalMomentumSymbol[First[bosonIndex]]] <> ";\n"
          ];

FillAmplitudeMasses[Rule[{F}, {F, S}], diagram_, struct_:"result"] :=
    FillFermionDecayAmplitudeMasses[diagram, S, "m_scalar", struct];

FillAmplitudeMasses[Rule[{F}, {F, V}], diagram_, struct_:"result"] :=
    FillFermionDecayAmplitudeMasses[diagram, V, "m_vector", struct];

(* the members of the masses of the vector decay amplitudes have the same
   names as those of the scalar decay amplitudes with the same final state *)
FillAmplitudeMasses[Rule[{V}, finalState_], diagram_, struct_:"result"] :=
    FillAmplitudeMasses[Rule[{S}, finalState /. {V, S} -> {S, V}], diagram, struct];

CreateOneLoopDiagramDocString[process_, diagram_] :=
    Module[{idString, brief, externalMomenta, momentaInfo,
            loopMasses, massesInfo, couplings, couplingsInfo, docString = ""},
           idString = CreateGraphIDString[diagram[[1]]];
           brief = " * @brief Evaluates " <> ToUpperCase[idString] <>
                   " diagram for process " <> CreateProcessString[process] <> "\n";
           docString = docString <> brief <> " *\n";
           externalMomenta = GetExternalMomentaVars[process, diagram];
           momentaInfo = (" * @param[in] " <> #[[2]] <> " mass of external field " <>
                          ToString[#[[4]] /. field_[___, Index[Generic, i_], ___] :> field[i]])& /@ externalMomenta;
           loopMasses = GetLoopMassesVars[process, diagram];
           massesInfo = (" * @param[in] " <> #[[2]] <> " mass of internal field " <>
                          ToString[GetLoopMassField[#[[1]]]])& /@ loopMasses;
           couplings = GetCouplingsVars[process, diagram];
           couplingsInfo = (" * @param[in] " <> #[[2]] <> " " <>
                          CreateCouplingDescription[#[[1]]])& /@ couplings;
           docString = docString <> StringJoin[Riffle[momentaInfo, "\n"]] <> "\n" <>
                       StringJoin[Riffle[massesInfo, "\n"]] <> "\n" <>
                       StringJoin[Riffle[couplingsInfo, "\n"]] <> "\n";
           docString = docString <> " *\n * @return value of the one-loop diagram\n";
           "/**\n" <> docString <> " */\n"
          ];

IsSARAHLoopFunction[SARAH`A0] := True;
IsSARAHLoopFunction[SARAH`B0] := True;
IsSARAHLoopFunction[SARAH`B1] := True;
IsSARAHLoopFunction[SARAH`B00] := True;
IsSARAHLoopFunction[SARAH`C0] := True;
IsSARAHLoopFunction[SARAH`C1] := True;
IsSARAHLoopFunction[SARAH`C2] := True;
IsSARAHLoopFunction[SARAH`C00] := True;
IsSARAHLoopFunction[SARAH`C11] := True;
IsSARAHLoopFunction[SARAH`C12] := True;
IsSARAHLoopFunction[SARAH`C22] := True;
IsSARAHLoopFunction[SARAH`C001] := True;
IsSARAHLoopFunction[SARAH`C002] := True;
IsSARAHLoopFunction[SARAH`C111] := True;
IsSARAHLoopFunction[SARAH`C112] := True;
IsSARAHLoopFunction[SARAH`C122] := True;
IsSARAHLoopFunction[SARAH`C222] := True;
IsSARAHLoopFunction[f_] := False;

(* rank-3 coefficients of the three-point function, which the loop
   library returns with C3() instead of C() *)
IsRankThreeLoopFunction[SARAH`C001|SARAH`C002|SARAH`C111|SARAH`C112|SARAH`C122|SARAH`C222] := True;
IsRankThreeLoopFunction[_] := False;

CreateSavedLoopFunctionName[SARAH`A0[args__]] := "a0tmp";
CreateSavedLoopFunctionName[SARAH`B0[args__]] := "b0tmp";
CreateSavedLoopFunctionName[SARAH`B1[args__]] := "b1tmp";
CreateSavedLoopFunctionName[SARAH`B00[args__]] := "b00tmp";
CreateSavedLoopFunctionName[SARAH`C0[args__]] := "c0tmp";
CreateSavedLoopFunctionName[SARAH`C1[args__]] := "c1tmp";
CreateSavedLoopFunctionName[SARAH`C2[args__]] := "c2tmp";
CreateSavedLoopFunctionName[SARAH`C00[args__]] := "c00tmp";
CreateSavedLoopFunctionName[SARAH`C11[args__]] := "c11tmp";
CreateSavedLoopFunctionName[SARAH`C12[args__]] := "c12tmp";
CreateSavedLoopFunctionName[SARAH`C22[args__]] := "c22tmp";
CreateSavedLoopFunctionName[SARAH`C001[args__]] := "c001tmp";
CreateSavedLoopFunctionName[SARAH`C002[args__]] := "c002tmp";
CreateSavedLoopFunctionName[SARAH`C111[args__]] := "c111tmp";
CreateSavedLoopFunctionName[SARAH`C112[args__]] := "c112tmp";
CreateSavedLoopFunctionName[SARAH`C122[args__]] := "c122tmp";
CreateSavedLoopFunctionName[SARAH`C222[args__]] := "c222tmp";

CreateLoopFunctionArgumentName[Pair[ExternalMomentumSymbol[i_], ExternalMomentumSymbol[j_]]] :=
    CreateExternalMomentumCString[ExternalMomentumSymbol[i]] <> "*" <>
    CreateExternalMomentumCString[ExternalMomentumSymbol[j]];

CreateLoopFunctionArgumentName[arg_^2 /; IsLoopMass[arg]] :=
    CreateLoopMassCString[arg] <> "*" <> CreateLoopMassCString[arg];

CreateLoopFunctionArgumentName[arg_ /; IsLoopMass[arg]] :=
    CreateLoopMassCString[arg];

CallLoopFunction[fn_?IsRankThreeLoopFunction[args__], renScale_String] :=
    Module[{argsStr},
           argsStr = StringJoin[Riffle[CreateLoopFunctionArgumentName /@ List[args], ", "]];
           "looplibrary::C3coeff_t C3_coeffs;\n" <>
           "lib.C3(C3_coeffs, " <> argsStr <> ", " <> renScale <> "*" <> renScale <> ");\n\n"
          ];

CallLoopFunction[fn_[args__], renScale_String] :=
    Module[{argsStr, funcType = First@Characters@ToString[fn], returnType},
           argsStr = StringJoin[Riffle[CreateLoopFunctionArgumentName /@ List[args], ", "]];
           returnType = "looplibrary::" <> funcType <> "coeff_t";
           returnType <> " "  <> funcType <> "_coeffs;\n" <>
           "lib." <> funcType <> "(" <> funcType <> "_coeffs, " <> argsStr <> ", " <> renScale <> "*" <> renScale <> ");\n\n"
          ];

GetLoopFunctionFromCoefficient[fn_?IsRankThreeLoopFunction[args__]] :=
    "C3_coeffs.at(" <>
    ToString[Position[{SARAH`C001, SARAH`C002, SARAH`C111, SARAH`C112, SARAH`C122, SARAH`C222}, fn][[1, 1]] - 1] <>
    ")";

GetLoopFunctionFromCoefficient[fn_[args__]] :=
   Module[{funcType = First@Characters@ToString[fn], coeffIndexAsStr, coeffIndexAsInt},
      coeffIndexAsStr = StringJoin@Drop[Characters@ToString[fn], 1];
      coeffIndexAsInt =
         Switch[funcType,
            "A",
               Switch[coeffIndexAsStr,
                  "0", 0,
                  _, Print[coeffIndexAsStr <> "is and unknown type of A function"]; Quit[1];
               ],
            "B",
               Switch[coeffIndexAsStr,
                   "0", 0,
                   "1", 1,
                  "00", 2,
                  _, Print[coeffIndexAsStr <> "is an unknown type of B function"]; Quit[1];
               ],
            "C",
               Switch[coeffIndexAsStr,
                  "0", 0,
                  "1", 1,
                  "2", 2,
                  "00", 3,
                  "11", 4,
                  "12", 5,
                  "22", 6,
                  _, Print[coeffIndexAsStr <> "is an unknown type of C function"]; Quit[1];
               ],
            _, Print["Unknown loop function"]; Quit[1];
         ];
      funcType <> "_coeffs.at(" <> ToString@coeffIndexAsInt <> ")"
   ];


SaveLoopIntegrals[diagram_, renScale_String] :=
    Module[{formFactors, loopFunctions, tmpVars, savedValues, subs},
           formFactors = Last[diagram];
           loopFunctions = Sort[DeleteDuplicates[Cases[formFactors, fn_[args__] /; IsSARAHLoopFunction[fn], {0, Infinity}]]];
           tmpVars = MapIndexed[(CreateSavedLoopFunctionName[#1] <> ToString[First[#2]])&, loopFunctions];
           If[Max[{
                  CountDistinct[List @@@ Select[loopFunctions, First@Characters@ToString@Head[#] == "A"&]],
                  CountDistinct[List @@@ Select[loopFunctions, First@Characters@ToString@Head[#] == "B"&]],
                  CountDistinct[List @@@ Select[loopFunctions, First@Characters@ToString@Head[#] == "C"&]]
              }] > 1,
              Print["Not all loop functions of the same type (e.g. C*) are called with the same arguments"]; Quit[1]
           ];
           savedValues = StringJoin[DeleteDuplicates[CallLoopFunction[#, renScale]& /@ loopFunctions]];
           savedValues = savedValues <> MapThread[("const auto " <> #1 <> " = " <> GetLoopFunctionFromCoefficient[#2] <> ";\n")&, {tmpVars, loopFunctions}];
           savedValues = StringJoin[savedValues];
           subs = MapThread[Rule[#1, Symbol[#2]]&, {loopFunctions, tmpVars}];
           {savedValues, subs}
          ];

CreateOneLoopDiagramDefinition[process_, diagram_] :=
    Module[{returnType, externalMomenta, externalMomentaArgs, externalMomentaSubs,
            externalMassSubs, loopMasses, loopMassesArgs, loopMassesSubs,
            internalMasses, internalMassesArgs, internalMassesSubs,
            couplings, couplingsArgs, couplingsSubs, argSubs,
            saveLoopIntegrals, loopIntegralSubs,
            formFactorExprs, fillExternalMasses, calculateFormFactors, renScale = "scale",
            args = "", body = "", docString = "", formFactorValues},
           returnType = GetAmplitudeCType[process];

           externalMomenta = GetExternalMomentaVars[process, diagram];
           externalMomentaArgs = (#[[3]] <> " " <> #[[2]])& /@ externalMomenta;
           externalMomentaSubs = Flatten[{Rule[Pair[#[[1]], #[[1]]], Symbol[#[[2]]]^2], Rule[#[[1]], Symbol[#[[2]]]]}& /@ externalMomenta];
           externalMassSubs = Table[Rule[Mass[Field[i][Index[Generic, i]]],
                                         Symbol[CreateExternalMomentumCString[ExternalMomentumSymbol[i]]]], {i, 1, 3}] /. (List @@ diagram[[3]]);

           loopMasses = GetLoopMassesVars[process, diagram];
           loopMassesArgs = (#[[3]] <> " " <> #[[2]])& /@ loopMasses;
           loopMassesSubs = Rule[#[[1]], Symbol[#[[2]]]]& /@ loopMasses;

(*           internalMasses = GetInternalMassesVars[process, diagram];*)
(*           internalMassesArgs = (#[[3]] <> " " <> #[[2]])& /@ internalMasses;*)
(*           internalMassesSubs = Rule[#[[1]], Symbol[#[[2]]]]& /@ internalMasses;*)

           couplings = GetCouplingsVars[process, diagram];
           couplingsArgs = (#[[3]] <> " " <> #[[2]])& /@ couplings;
           couplingsSubs = Rule[#[[1]], Symbol[#[[2]]]]& /@ couplings;
           argSubs = Join[couplingsSubs, loopMassesSubs, externalMomentaSubs];

           {saveLoopIntegrals, loopIntegralSubs} = SaveLoopIntegrals[diagram, renScale];

           body = body <> "auto& lib = Loop_library::get();\n\n" <> saveLoopIntegrals <> "\n";

           formFactorExprs = Last[diagram];
           formFactorValues = {GetFormFactorName[process, #[[1]]], "oneOver16PiSqr*(" <>
                               CConversion`RValueToCFormString[Simplify[(16 Pi^2 #[[2]]) /. loopIntegralSubs /. argSubs /. externalMassSubs]] <> ")"}& /@ formFactorExprs;
           fillExternalMasses = FillAmplitudeMasses[process, diagram, "result"];
           calculateFormFactors = returnType <> " result;\n\n" <> fillExternalMasses <> "\n" <>
                                  StringJoin[("result." <> #[[1]] <> " = " <> #[[2]] <> ";\n")& /@ formFactorValues];
           body = body <> StringReplace[calculateFormFactors, "Finite" -> "finite"] <> "\nreturn result;\n";

           (*                  If[Length[internalMassesArgs] > 0, StringJoin[Riffle[internalMassesArgs, ", "]] <>  ",\n", ""] <>*)
           args = StringJoin[Riffle[externalMomentaArgs, ", "]] <> ",\n" <>
                  StringJoin[Riffle[loopMassesArgs, ", "]] <> ",\n" <>
                  StringJoin[Riffle[couplingsArgs, ", "]] <>
                  ",\ndouble " <> renScale <>
                  If[!FreeQ[formFactorExprs, Finite], ", double finite", ""];

           docString = CreateOneLoopDiagramDocString[process, diagram];

           docString <>
           returnType <> " " <> CreateDiagramEvaluatorName[process, diagram] <> "(\n" <>
           TextFormatting`IndentText[args] <> ")\n{\n" <>
           TextFormatting`IndentText[body] <> "}"
          ];

CreateOneLoopDiagramDefinitions[process_, diagrams_] :=
    StringJoin[Riffle[CreateOneLoopDiagramDefinition[process, #]& /@ diagrams, "\n\n"]];

CreateDiagramEvaluators[process_, diagrams_] :=
    Module[{decls, defs},
           decls = CreateOneLoopDiagramDeclarations[process, diagrams];
           defs = CreateOneLoopDiagramDefinitions[process, diagrams];
           {decls, defs}
          ];

GetNumberOfVertices[topology_] :=
    Length[DeleteDuplicates[Cases[List @@ topology, Vertex[_][_], {0, Infinity}]]];

GetDirectedAdjacencyMatrix[topology_] :=
    Module[{propagators, edges, nVertices},
           propagators = List @@ topology;
           edges = propagators /. Propagator[type_][Vertex[i_][from_], Vertex[j_][to_], Field[k_]] :> {from, to};
           nVertices = GetNumberOfVertices[topology];
           Normal[SparseArray[Rule @@@ Tally[edges], {nVertices, nVertices}]]
          ];

GetUndirectedAdjacencyMatrix[topology_] :=
    Module[{directedAdjacencyMatrix, m1, m2},
                   directedAdjacencyMatrix = GetDirectedAdjacencyMatrix[topology];
           m1 = directedAdjacencyMatrix + Transpose[directedAdjacencyMatrix];
           m2 = m1;
           For[ii = 1, ii <= Length[m1], ii++,
             m2[[ii]] = MapAt[(#/2)&, m1[[ii]], ii];
           ];
           m2
           ];

GetEdgeLabels[topology_] :=
    Module[{propagators},
          propagators = List @@ topology;
          propagators /. Propagator[type_][Vertex[i_][from_], Vertex[j_][to_], Field[k_]] :> Rule[{from, to}, Field[k]]
         ];

GetCouplings[expr_] :=
    Module[{allCouplings},
           allCouplings = Join[Cases[expr, SARAH`Cp[fields__], {0, Infinity}],
                               Cases[expr, SARAH`Cp[fields__][lor__], {0, Infinity}]];
           allCouplings = DeleteDuplicates[allCouplings];
           Flatten[SortChiralCouplings /@ GroupByFieldContent[allCouplings]]
          ];

GetEdgeLists[adjacencyMatrix_List, vertexLabels_List] :=
    Module[{i, k},
           edgeTriples = Flatten[(Flatten[Position[adjacencyMatrix[[#]], Except[0], Heads -> False]]
                                  /. {i_Integer :> Table[{#, i, k}, {k, 1, adjacencyMatrix[[#,i]]}]}), 1]&
                         /@ vertexLabels
          ];

GetPropagatorType[Propagator[Incoming][info__]] := Incoming;
GetPropagatorType[Propagator[Outgoing][info__]] := Outgoing;
GetPropagatorType[Propagator[Loop[i_]][info__]] := Loop;
GetPropagatorType[Propagator[Internal][info__]] := Internal;

GetInternalEdgeLists[topology_] :=
    Module[{propagators, internalPropagators, internalEdges},
           propagators = List @@ topology;
           internalPropagators = Select[propagators, (GetPropagatorType[#] === Loop || GetPropagatorType[#] === Internal)&];
           internalEdges = Cases[internalPropagators, Propagator[type_][Vertex[i_][from_], Vertex[j_][to_], Field[k_]] :> Rule[{from, to}, Field[k]], {0, Infinity}];
           internalEdges = internalEdges /. (Rule[{i_, j_}, f_] /; i > j) :> Rule[{j, i}, SARAH`AntiField[f]];
           Flatten @ (MapIndexed[Rule[{#[[1,1]], #[[1,2]], First[#2]}, #[[2]]]&, #]& /@ Gather[internalEdges, (First[#1] === First[#2])&])
          ];

GetCXXDiagramsDiagram[topology_] :=
    Module[{propagators, externalFields, externalFieldRules, vertices, externalVertices, internalVertices,
            adjacencyMatrix, internalFieldCouplings, internalEdges, internalFieldRules, resolvedCouplings},
           propagators = List @@ topology;
           externalFields = Flatten @ Join[Cases[propagators, Propagator[Incoming][Vertex[i_][from_], Vertex[j_][to_], Field[k_]] :> Rule[from, Field[k]], {0, Infinity}],
                                           Cases[propagators, Propagator[Outgoing][Vertex[i_][from_], Vertex[j_][to_], Field[k_]] :> Rule[from, Field[k]], {0, Infinity}]];
           externalVertices = externalFields[[All, 1]];
           externalFieldRules = Flatten @ ({{_,#,_} :> SARAH`AntiField[# /. externalFields],
                                            {#,_,_} :> SARAH`AntiField[# /. externalFields]} & /@ externalVertices);
           vertices = Table[i, {i, 1, GetNumberOfVertices[topology]}];
           internalVertices = Complement[vertices, externalVertices];
           adjacencyMatrix = GetUndirectedAdjacencyMatrix[topology];
           internalFieldCouplings = GetEdgeLists[adjacencyMatrix, internalVertices] /. externalFieldRules;
           internalEdges = GetInternalEdgeLists[topology];
           internalFieldRules = Join[internalEdges, internalEdges /. (Rule[{i_, j_, k_}, f_]) :> Rule[{j, i, k}, SARAH`AntiField[f]]];
           resolvedCouplings = internalFieldCouplings /. internalFieldRules;
           vertices /. externalFields /. Thread[Rule[internalVertices, resolvedCouplings]]
          ];

GetGenericDiagramClass[process_, {graphID_, topology_, insertions_, formFactors_}] :=
    Module[{graphName, adjacencyMatrix, edgeLabels, couplings, cxxDiagramsFormat,
            hasLocalTerms = FreeQ[formFactors, Finite]
            },
           graphName = CreateOneLoopDiagramName[process, graphID, insertions];
           adjacencyMatrix = GetUndirectedAdjacencyMatrix[topology];
           edgeLabels = GetEdgeLabels[topology];
           couplings = GetCouplings[formFactors];
           cxxDiagramsFormat = GetCXXDiagramsDiagram[topology];
           {graphName, adjacencyMatrix, edgeLabels, List @@ insertions,
            couplings, cxxDiagramsFormat, hasLocalTerms}
          ];

GetGenericGraphClassesFileName[] :=
    "generic_loop_decay_diagram_classes.m"

WriteGraphClassesFile[fileName_String, expr_] :=
    Module[{result, commentStr},
           commentStr = "(* Generated at " <> DateString[] <> " *)";
           result = Put[OutputForm[commentStr], fileName];
           If[result === $Failed,
              Return[result];
             ];
           PutAppend[expr, fileName]
          ];

genericProcesses = {
    {S} -> {S, S},
    {S} -> {V, V},
    {S} -> {S, V},
    {S} -> {F, F},
    {F} -> {F, S},
    {F} -> {F, V},
    {V} -> {S, S},
    {V} -> {V, S},
    {V} -> {V, V},
    {V} -> {F, F}
};

genericOneLoopDiagramEvaluatorDecls = "";
genericOneLoopDiagramEvaluatorDefs = "";
genericOneLoopDiagramClasses = {};

For[i = 1, i <= Length[genericProcesses], i++,
    process = genericProcesses[[i]];
    Print["Creating C++ code for process: ", process, " ..."];
    Print["... reading input files"];
    diagramExprs = ReadFormFactorsExprs[process, resultsDir];
(*    diagramExprs = Select[diagramExprs, IsNonZeroDiagram];*)
    Print["... generating evaluation functions"];
    {decls, defs} = CreateDiagramEvaluators[process, Select[diagramExprs, IsNonZeroDiagram]];
    genericOneLoopDiagramEvaluatorDecls = genericOneLoopDiagramEvaluatorDecls <>
                                          If[genericOneLoopDiagramEvaluatorDecls != "", "\n\n", ""] <> decls;
    genericOneLoopDiagramEvaluatorDefs = genericOneLoopDiagramEvaluatorDefs <>
                                         If[genericOneLoopDiagramEvaluatorDefs != "", "\n\n", ""] <> defs;
    genericOneLoopDiagramClasses = Join[genericOneLoopDiagramClasses, GetGenericDiagramClass[process, #]& /@ diagramExprs]/.Cp->FACp;
   ];

Print["Writing output files ..."];
decayAmplitudesFiles = {{FileNameJoin[{templatesDir, "one_loop_decay_diagrams.hpp.in"}],
                         FileNameJoin[{srcOutputDir, "one_loop_decay_diagrams.hpp"}]},
                        {FileNameJoin[{templatesDir, "one_loop_decay_diagrams.cpp.in"}],
                         FileNameJoin[{srcOutputDir, "one_loop_decay_diagrams.cpp"}]}};
WriteOut`ReplaceInFiles[decayAmplitudesFiles,
                        { "@genericOneLoopDiagramEvaluatorDecls@" -> TextFormatting`WrapLines[genericOneLoopDiagramEvaluatorDecls],
                          "@genericOneLoopDiagramEvaluatorDefs@"  -> TextFormatting`WrapLines[genericOneLoopDiagramEvaluatorDefs]
                        }];

Print["Generating C++ code finished"];

Print["Writing generic graph classes to file ..."];
propertiesFileName = FileNameJoin[{metaOutputDir, GetGenericGraphClassesFileName[]}];
genericOneLoopDiagramClasses = DeleteDuplicates[genericOneLoopDiagramClasses];
classesOutputStatus = WriteGraphClassesFile[propertiesFileName, genericOneLoopDiagramClasses];
If[classesOutputStatus === $Failed,
   Quit[2];
  ];
