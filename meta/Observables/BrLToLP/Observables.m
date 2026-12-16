(* BR(l_iIn -> l_iOut P) of a charged lepton into a lighter one and a neutral
   pseudoscalar meson (P = pi0) and the lepton-quark Wilson coefficients of
   l_iIn -> l_iOut q qbar (q = u, d, s) in the flavio basis, e.g.
   BrLToLP[Fe[3] -> Fe[2], {Vectors, Scalars, Boxes}, {0, 1}] for tau -> pi0 mu
   (the pattern names must not contain each other, as they are replaced in
   the strings below) *)
Observables`DefineObservable[
FlexibleSUSYObservable`BrLToLP[lf_[iIn_] -> lf_[iOut_], contr_, loopN_],
   GetObservableType        -> {31},
   GetObservableName        -> "lfiIn_to_lfiOut_P_contr_loopN",
   GetObservableDescription -> "BR(lf$(iIn+1) -> lf$(iOut+1) pi0)",
   CalculateObservable      -> "calculate_lf_to_lf_P_contr_loopN(iIn, iOut, model, qedqcd, wet)",
   GetObservablePrototype   -> "calculate_lf_to_lf_P_contr_loopN(int li, int lo, auto model, auto qedqcd, wcxf::Coefficients* wet = nullptr)"
];
