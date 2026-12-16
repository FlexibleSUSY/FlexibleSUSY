(* Wilson coefficients of the Delta F = 2 operators (qbar_iOut Gamma q_iIn)
   (qbar_iOut Gamma' q_iIn) of meson mixing (B_s, B_d, K, D), e.g.
   DeltaF2[Fd[3] -> Fd[2], {Vectors, Scalars, Boxes}, {0, 1}] for B_s mixing
   (the pattern names must not contain each other, as they are replaced in
   the strings below) *)
Observables`DefineObservable[
FlexibleSUSYObservable`DeltaF2[qf_[iIn_] -> qf_[iOut_], contr_, loopN_],
   GetObservableType        -> {8},
   GetObservableName        -> "qfiIn_to_qfiOut_DeltaF2_contr_loopN",
   GetObservableDescription -> "Delta F = 2 Wilson coefficients of qf$(iIn+1) -> qf$(iOut+1)",
   CalculateObservable      -> "calculate_qf_DeltaF2_contr_loopN(iIn, iOut, model, qedqcd, physical_input, wet)",
   GetObservablePrototype   -> "calculate_qf_DeltaF2_contr_loopN(int qi, int qo, auto model, auto qedqcd, const Physical_input& physical_input = Physical_input(), wcxf::Coefficients* wet = nullptr)"
];
