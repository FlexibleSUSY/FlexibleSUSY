Observables`DefineObservable[
FlexibleSUSYObservable`DLToDLCoefficients[{qd_[qI_], lep_[lI_]} -> {qd_[qO_], lep_[lO_]}, contr_, loopN_],
   GetObservableType        -> {13},
   GetObservableName        -> "qdqIleplI_to_qdqOleplO_contr_loopN",
   GetObservableDescription -> "Wilson coefficients of qd$(qI+1) -> qd$(qO+1) lep$(lI+1) barlep$(lO+1)",
   CalculateObservable      -> "calculate_qdlep_qdlep_contr_loopN(qI, qO, lI, lO, model, qedqcd, physical_input, wet)",
   GetObservablePrototype   -> "calculate_qdlep_qdlep_contr_loopN(int qi, int qo, int li, int lo, auto model, auto qedqcd, const Physical_input& physical_input = Physical_input(), wcxf::Coefficients* wet = nullptr)"
];
