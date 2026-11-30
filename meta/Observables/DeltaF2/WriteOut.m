(* Entries of the observable (see delta_f2.cpp.in): C_VLL, C_VRR, C_VLR,
   C_SLL, C_SRR, C_SLR, C_TLL, C_TRR in GeV^-2 in the flavio basis,
   L = sum_i C_i O_i with O = (qbar_out Gamma q_in)(qbar_out Gamma' q_in).
   The fermion codes are those of the barred and the unbarred field of each
   current, e.g. 03050305 for (sbar ... b)(sbar ... b); the operator codes
   are those of the two currents (31/32: P_L/P_R, 41/42: gamma^mu P_L/R,
   43/44: sigma^munu P_L/R). *)
WriteOut`WriteObservable[
   blockName_,
   obs:FlexibleSUSYObservable`DeltaF2[q_[qI_] -> _[qO_], contr_, loopN_]
] :=
Switch[blockName,
   "FWCOEF"|"IMFWCOEF",
      Module[{codes, qq, type, contrName, level},
         codes = If[q === SARAH`UpQuark, {"02", "04", "06"}, {"01", "03", "05"}];
         qq = StringJoin[codes[[qO + 1]], codes[[qI + 1]]];
         type = blockName /. {"FWCOEF" -> "Re", "IMFWCOEF" -> "Im"};
         contrName = StringRiffle[SymbolName /@ Flatten@{contr}, "+"];
         level = If[Flatten@{loopN} === {0, 1}, "LO", ToString[loopN] <> " loop"];
         Map[
            StringReplace["qqqq, code, 0, 0, 1, obs, \"name contr level\"",
               {
                  "qqqq" -> qq <> qq, "code" -> #1[[1]], "name" -> #1[[2]],
                  "contr" -> contrName, "level" -> level,
                  "obs" -> type <> "(observables." <> Observables`GetObservableName@obs <> ")"
               }
            ]&,
            {
               {"4141", "CVLL"}, {"4242", "CVRR"}, {"4142", "CVLR"},
               {"3131", "CSLL"}, {"3232", "CSRR"}, {"3132", "CSLR"},
               {"4343", "CTLL"}, {"4444", "CTRR"}
            }
         ]
      ]
];
