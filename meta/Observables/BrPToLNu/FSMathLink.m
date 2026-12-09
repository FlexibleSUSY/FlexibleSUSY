Begin@"FSMathLink`Private`";

(* rule BrPToLNu[...] -> BR(P -> l nu), the key with the generation indices
   of the model file (1-based) *)
PutObservable[obs:FlexibleSUSYObservable`BrPToLNu[{qu_[iu_], qd_[id_]}, lep_[il_], contr_], type_, link_String, heads_:{}] :=
    PutFirstEntryOfObservable[obs, link,
       FlexibleSUSYObservable`BrPToLNu[{qu[iu + 1], qd[id + 1]}, lep[il + 1], contr]];

End[];
