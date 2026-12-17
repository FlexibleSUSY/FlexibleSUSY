DefineObservable[
   FlexibleSUSYObservable`LToLConversion[lep_, iI_ -> iO_, nucl_, contr_, loopN_],
   GetObservableType        -> {13},
   GetObservableName        -> "lepiIlepiOinnucl_contr_loopNloop",
   CalculateObservable      ->
      "calculate_leplep_forcontr_loopNloop($(iI-1), $(iO-1), context::Nucleus::nucl, lfv_model, ltolconversion_settings, qedqcd, lfv_run_to_msusy)",
   GetObservablePrototype   ->
      "calculate_leplep_forcontr_loopNloop(int in, int out, const context::Nucleus n, auto model, const LToLConversion_settings& parameters, auto qedqcd, bool run_to_msusy = true)",
   GetObservableDescription -> "CR(lep(iI)->lep(iO)) in nucl for contr at loopN loop"
];

(* nuclei with overlap integrals and capture rates of muonic atoms in
   l_to_l_conversion.cpp.in *)
CheckObservableArguments[
   FlexibleSUSYObservable`LToLConversion[lep_, iI_ -> iO_, nucl_, contr_, loopN_]] :=
   Join[
      Replace[GenerationProblems[lep, {iI, iO}],
         {} :> If[AllTrue[{iI, iO}, IntegerQ] && {iI, iO} =!= {2, 1},
                  {"LToLConversion works only for muon -> electron conversion (2 -> 1)"}, {}]],
      If[MatchQ[nucl, _Symbol] && MemberQ[{"Al", "Au", "Ti"}, SymbolName[nucl]], {},
         {"unknown nucleus " <> ToString[nucl] <> ", supported nuclei: Al, Au, Ti"}],
      ContributionProblems[contr, loopN]
   ];
