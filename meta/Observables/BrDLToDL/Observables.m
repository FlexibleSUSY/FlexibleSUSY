Observables`DefineObservable[
FlexibleSUSYObservable`BrDLToDL[{qd_[qI_], lep_[lI_]} -> {qd_[qO_], lep_[lO_]}, contr_, loopN_],
   GetObservableType        -> {13},
   GetObservableName        -> "qdqIleplI_to_qdqOleplO_contr_loopN",
   GetObservableDescription -> "qd$(qI+1) lep$(lI+1) -> qd$(qO+1) lep$(lO+1) contr at loopN loops",
   CalculateObservable      -> "calculate_qdlep_qdlep_contr_loopN(qI, qO, lI, lO, model, qedqcd, physical_input)",
   GetObservablePrototype   -> "calculate_qdlep_qdlep_contr_loopN(int qi, int qo, int li, int lo, auto model, auto qedqcd, const Physical_input& physical_input = Physical_input())"
];
