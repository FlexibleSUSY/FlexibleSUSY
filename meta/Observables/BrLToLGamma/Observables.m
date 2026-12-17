FlexibleSUSYObservable`BrLToLGamma[pIn_, idxIn_ -> idxOut_] := FlexibleSUSYObservable`BrLToLGamma[pIn[idxIn] -> {pIn[idxOut], TreeMasses`GetPhoton[]}];

DefineObservable[
   FlexibleSUSYObservable`BrLToLGamma[pIn_[idxIn_] -> {pOut_[idxOut_], V_}],
   GetObservableName ->
      "pInidxIn_to_pOutidxOut_V",
   GetObservableDescription ->
      "BR(pIn$(idxIn+1) -> pOut$(idxOut+1) V)",
   GetObservableType ->
      CConversion`ScalarType[CConversion`realScalarCType],
   CalculateObservable ->
      "calculate_pIn_to_pOut_V(idxIn, idxOut, lfv_model, qedqcd, physical_input, lfv_run_to_msusy)",
   GetObservablePrototype -> "dummy()"
];

DefineObservable[
   FlexibleSUSYObservable`BrLToLGamma[pIn_ -> {pOut_, V_}],
   GetObservableName ->
      "pIn_to_pOut_V",
   GetObservableDescription ->
      "BR(pIn -> pOut V)",
   GetObservableType ->
      CConversion`ScalarType[CConversion`realScalarCType],
   CalculateObservable ->
      "calculate_pIn_to_pOut_V(lfv_model, qedqcd, physical_input, lfv_run_to_msusy)",
   GetObservablePrototype -> "dummy()"
];

CheckObservableArguments[FlexibleSUSYObservable`BrLToLGamma[pIn_ -> {pOut_, V_}]] :=
   Module[{problems = Join[FieldProblems[pIn], FieldProblems[pOut]]},
      If[problems === {} &&
         !(TreeMasses`IsLepton[pIn] && TreeMasses`IsLepton[pOut] && V === TreeMasses`GetPhoton[]),
         problems = {"BrLToLGamma works only for leptons and a photon"}
      ];
      (* fields with generations; a field with one generation has no index *)
      If[problems === {},
         problems = Replace[{pIn, pOut},
            {{_[i_], _[o_]} :> LeptonDecayProblems["BrLToLGamma", i, {o}], _ -> {}}]
      ];
      problems
   ];
