DefineObservable[
   FlexibleSUSYObservable`BrLTo3L[lep_, iI_ -> {iJ_, iK_, iK_}, contr_, loopN_],
   GetObservableType        -> {13},
   GetObservableName        -> "lepiItoiJiKbariK_contr_loopNloop",
   GetObservableDescription -> "BR(lep(iI)->lep(iJ)lep(iK)barlep(iK)) for contr at loopN loop",
   CalculateObservable ->
      "calculate_lep_to_leplepbarlep_for_contr_loopNloop($(iI-1), $(iJ-1), $(iK-1), lfv_model, qedqcd, lfv_run_to_msusy, &MODEL, wet)",
   GetObservablePrototype ->
      "calculate_lep_to_leplepbarlep_for_contr_loopNloop(int nI, int nO, int nA, auto model, auto qedqcd, bool run_to_msusy = true, auto* model_json = nullptr, wcxf::Coefficients* wet = nullptr)"
];

CheckObservableArguments[
   FlexibleSUSYObservable`BrLTo3L[lep_, iI_ -> {iJ_, iK_, iK_}, contr_, loopN_]] :=
   Join[GenerationProblems[lep, {iI, iJ, iK}], ContributionProblems[contr, loopN]];
