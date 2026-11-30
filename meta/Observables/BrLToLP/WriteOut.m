(* Entries of the observable (see br_l_to_l_p.cpp.in): 0 BR(l -> l' pi0),
   then for q = u, d, s the coefficients C_XY (GeV^-2) of
   L = sum C_XY (lbar' Gamma_X l)(qbar Gamma_Y q) with the projectors P_X, P_Y
   acting on l and q: S_LL, S_LR, S_RL, S_RR, V_LL, V_LR, V_RL, V_RR, T_LL,
   T_RR (V: gamma^mu P, T: sigma^munu P).  The fermion codes in the FLHA
   blocks are those of the barred and the unbarred field of each current,
   lepton current first, e.g. 13150202 for (mubar ... tau)(ubar ... u). *)
WriteOut`WriteObservable[
   blockName_,
   obs:FlexibleSUSYObservable`BrLToLP[_[iIn_] -> _[iOut_], contr_, loopN_]
] :=
Switch[blockName,
   "FlexibleSUSYLowEnergy",
      "Re(observables." <> Observables`GetObservableName@obs <> "(0))",
   "FWCOEF"|"IMFWCOEF",
      Module[{ll, type, contrName, level},
         ll = StringJoin[{iOut, iIn} /. {0 -> "11", 1 -> "13", 2 -> "15"}];
         type = blockName /. {"FWCOEF" -> "Re", "IMFWCOEF" -> "Im"};
         contrName = StringRiffle[SymbolName /@ Flatten@{contr}, "+"];
         level = If[Flatten@{loopN} === {0, 1}, "LO", ToString[loopN] <> " loop"];
         Flatten@Table[
            StringReplace["llqq, code, 0, 0, 1, obs, \"name_q contr level\"",
               {
                  "llqq" -> ll <> q[[2]], "code" -> op[[1]], "name" -> op[[2]], "_q" -> " " <> q[[1]],
                  "contr" -> contrName, "level" -> level,
                  "obs" -> type <> "(observables." <> Observables`GetObservableName@obs <> ")"
               }
            ],
            {q, {{"u", "0202"}, {"d", "0101"}, {"s", "0303"}}},
            {op, {
               {"3131", "S_LL"}, {"3132", "S_LR"}, {"3231", "S_RL"}, {"3232", "S_RR"},
               {"4141", "V_LL"}, {"4142", "V_LR"}, {"4241", "V_RL"}, {"4242", "V_RR"},
               {"4343", "T_LL"}, {"4444", "T_RR"}}}
         ]
      ]
];
