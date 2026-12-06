Begin@"FSMathLink`Private`";

(* rule BrLToLP[...] -> BR(l -> l' pi0), the key with the generation indices
   of the model file (1-based) *)
PutObservable[obs:FlexibleSUSYObservable`BrLToLP[lf_[iIn_] -> lf_[iOut_], contr_, loopN_], type_, link_String, heads_:{}] :=
    PutFirstEntryOfObservable[obs, link,
       FlexibleSUSYObservable`BrLToLP[lf[iIn + 1] -> lf[iOut + 1], contr, loopN]];

End[];
