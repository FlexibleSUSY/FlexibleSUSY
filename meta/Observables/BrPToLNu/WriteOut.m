(* Entries of the observable (see br_p_to_l_nu.cpp.in): 0 BR(P -> l nu),
   1 BR/BR_SM, then for each neutrino flavour (e, mu, tau) C_VL, C_VR, C_SL,
   C_SR, C_T in the flavio basis, -4 G_F/sqrt(2) V_ud' sum_i C_i O_i, with the
   operators (ubar Gamma d)(lbar Gamma nu_L).  In the FLHA blocks the fermion
   codes are those of the barred and the unbarred field of each current,
   e.g. 02051516 for (ubar ... b)(taubar ... nu_tau). *)
WriteOut`WriteObservable[
   blockName_,
   obs:FlexibleSUSYObservable`BrPToLNu[{_[iu_], _[id_]}, _[il_], _]
] :=
Switch[blockName,
   "FlexibleSUSYLowEnergy",
      "Re(observables." <> Observables`GetObservableName@obs <> "(0))",
   "FWCOEF"|"IMFWCOEF",
      Module[{qq, lep, type},
         qq = StringJoin[{iu /. {0 -> "02", 1 -> "04", 2 -> "06"}, id /. {0 -> "01", 1 -> "03", 2 -> "05"}}];
         lep = il /. {0 -> "11", 1 -> "13", 2 -> "15"};
         type = blockName /. {"FWCOEF" -> "Re", "IMFWCOEF" -> "Im"};
         Flatten@Table[
            StringReplace[
               {
                  "qqlnu, 4141, 0, 0, 1, obs, \"CVL tree\"",
                  "qqlnu, 4241, 0, 0, 1, obs, \"CVR tree\"",
                  "qqlnu, 3131, 0, 0, 1, obs, \"CSL tree\"",
                  "qqlnu, 3231, 0, 0, 1, obs, \"CSR tree\"",
                  "qqlnu, 4343, 0, 0, 1, obs, \"CT tree\""
               },
               {
                  "qq" -> qq, "l" -> lep, "nu" -> {"12", "14", "16"}[[j]],
                  "obs" -> type <> "(observables." <> Observables`GetObservableName@obs <> ")"
               }
            ],
            {j, 3}
         ]
      ]
];
