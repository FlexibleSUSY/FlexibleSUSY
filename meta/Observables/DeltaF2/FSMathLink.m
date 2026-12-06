Begin@"FSMathLink`Private`";

(* rule DeltaF2[...] -> {"CVLL" -> ..., ...}: the new-physics Wilson
   coefficients of the Delta F = 2 operators in the flavio basis (GeV^-2,
   entries of the observable, see delta_f2.cpp.in); the key with the
   generation indices of the model file (1-based) *)
PutObservable[obs:FlexibleSUSYObservable`DeltaF2[qf_[iIn_] -> qf_[iOut_], contr_, loopN_], type_, link_String, heads_:{}] :=
    PutCoefficientsOfObservable[obs, link,
       FlexibleSUSYObservable`DeltaF2[qf[iIn + 1] -> qf[iOut + 1], contr, loopN],
       {{"CVLL", 0}, {"CVRR", 1}, {"CVLR", 2}, {"CSLL", 3},
        {"CSRR", 4}, {"CSLR", 5}, {"CTLL", 6}, {"CTRR", 7}}
    ];

End[];
