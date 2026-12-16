(* BR(P -> l nu) of the pseudoscalar meson P with the quarks qd (down-type,
   generation id) and qu (up-type, generation iu), summed over the neutrino
   flavours, at tree level with the contributions contr (Vectors, Scalars),
   e.g. BrPToLNu[{Fu[1], Fd[3]}, Fe[3], {Vectors, Scalars}] for B -> tau nu *)
Observables`DefineObservable[
FlexibleSUSYObservable`BrPToLNu[{qu_[iu_], qd_[id_]}, lep_[il_], contr_],
   GetObservableType        -> {17},
   GetObservableName        -> "qdidquiu_to_lepil_nu_contr",
   GetObservableDescription -> "BR($(If[iu < 2 && id < 3, {{\"pi-\", \"K-\", \"B-\"}, {\"D-\", \"Ds-\", \"Bc-\"}}[[iu+1, id+1]], \"P\"]) -> lep$(il+1) nu)",
   CalculateObservable      -> "calculate_qdqu_to_lep_nu_contr(id, iu, il, model, qedqcd, physical_input, wet)",
   GetObservablePrototype   -> "calculate_qdqu_to_lep_nu_contr(int id, int iu, int il, auto model, auto qedqcd, const Physical_input& physical_input = Physical_input(), wcxf::Coefficients* wet = nullptr)"
];
