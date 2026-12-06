Begin@"FSMathLink`Private`";

(* rule BrDLToDL[...] -> {"C7" -> ..., ...}: the new-physics Wilson
   coefficients in the flavio basis (entries of the observable, see
   br_d_l_to_d_l.cpp.in), for neutrinos in the final state C_L and C_R of
   flavio; the key with the generation indices of the model file (1-based) *)
PutObservable[obs:FlexibleSUSYObservable`BrDLToDL[{qd_[qI_], lep_[lI_]} -> {qd_[qO_], lep_[lO_]}, contr_, loopN_], type_, link_String, heads_:{}] :=
    PutCoefficientsOfObservable[obs, link,
       FlexibleSUSYObservable`BrDLToDL[{qd[qI + 1], lep[lI + 1]} -> {qd[qO + 1], lep[lO + 1]}, contr, loopN],
       If[TreeMasses`IsElectricallyCharged[lep],
          {{"C7", 1}, {"C7p", 2}, {"C8", 3}, {"C8p", 4}, {"C9", 5}, {"C9p", 6},
           {"C10", 7}, {"C10p", 8}, {"CS", 9}, {"CSp", 10}, {"CP", 11}, {"CPp", 12}},
          {{"CL", 11}, {"CR", 12}}
       ]
    ];

End[];
