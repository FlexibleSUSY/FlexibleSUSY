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

(* MuToEConversion (issue #1076) is the front end of this observable.  The
   conversion in a nucleus is only defined for mu- -> e-: the overlap integrals
   and capture rates of l_to_l_conversion.cpp.in are those of muonic atoms, and
   there are no bound taus.  So MuToEConversion takes no generations: they are
   found by PDG code, which holds also in models with extra charged leptons.
   ResolveObservableAliases replaces it by LToLConversion, which implements it
   and keeps the C++ names and the SLHA output.  LToLConversion in the model
   file is deprecated, and only allowed for mu -> e. *)
AppendTo[FlexibleSUSYObservable`FSObservables, FlexibleSUSYObservable`MuToEConversion];

(* the generation of the lepton with PDG code pdg in the field lep, or
   Missing[] *)
leptonGenerationOfPDG[lep_, pdg_Integer] :=
   If[TreeMasses`IsParticle[lep],
      First@FirstPosition[Abs[Parameters`GetPDGCodesForParticle[lep]], pdg, {Missing[]}, {1}],
      Missing[]
   ];

muToEAsLToL[FlexibleSUSYObservable`MuToEConversion[nucl_, contr_, loopN_]] :=
   muToEAsLToL[FlexibleSUSYObservable`MuToEConversion[
      TreeMasses`GetSMElectronLeptonMultiplet[], nucl, contr, loopN]];

muToEAsLToL[FlexibleSUSYObservable`MuToEConversion[lep_, nucl_, contr_, loopN_]] :=
   FlexibleSUSYObservable`LToLConversion[lep,
      leptonGenerationOfPDG[lep, 13] -> leptonGenerationOfPDG[lep, 11],
      nucl, contr, loopN];

(* LToLConversion[...] as MuToEConversion[...], without the lepton field if
   it is the default one *)
lToLAsMuToE[FlexibleSUSYObservable`LToLConversion[lep_, _, nucl_, contr_, loopN_]] :=
   If[lep === TreeMasses`GetSMElectronLeptonMultiplet[],
      FlexibleSUSYObservable`MuToEConversion[nucl, contr, loopN],
      FlexibleSUSYObservable`MuToEConversion[lep, nucl, contr, loopN]
   ];

GetObservableName[obs:FlexibleSUSYObservable`MuToEConversion[Repeated[_, {3, 4}]]] :=
   GetObservableName[muToEAsLToL[obs]];

AppendTo[$observableAliasPatterns,
   FlexibleSUSYObservable`MuToEConversion[___] | FlexibleSUSYObservable`LToLConversion[___]];

ResolveObservableAlias[obs:FlexibleSUSYObservable`MuToEConversion[__]] := muToEAsLToL[obs];

ResolveObservableAlias[obs:FlexibleSUSYObservable`LToLConversion[__]] := (
   Utils`FSFancyWarning[
      ToString[obs, InputForm] <> " is deprecated, write " <>
      ToString[lToLAsMuToE[obs], InputForm] <> " instead. " <>
      "The conversion in a nucleus is only defined for mu -> e."];
   obs
);

CheckObservableArguments[
   obs:FlexibleSUSYObservable`MuToEConversion[Repeated[_, {3, 4}]]] :=
   Module[{lToL = muToEAsLToL[obs], lep},
      lep = First[lToL];
      Which[
         !TreeMasses`IsParticle[lep],
            {ToString[lep] <> " is not a field of the model"},
         !FreeQ[lToL[[2]], _Missing],
            {ToString[lep] <> " contains no muon and electron (PDG codes 13 and 11)"},
         True,
            CheckObservableArguments[lToL]
      ]
   ];

(* nuclei with overlap integrals and capture rates in l_to_l_conversion.cpp.in *)
CheckObservableArguments[
   obs:FlexibleSUSYObservable`LToLConversion[lep_, iI_ -> iO_, nucl_, contr_, loopN_]] :=
   Join[
      Module[{problems = GenerationProblems[lep, {iI, iO}]},
         If[problems === {} &&
            {iI, iO} =!= {leptonGenerationOfPDG[lep, 13], leptonGenerationOfPDG[lep, 11]},
            problems = {"the conversion in a nucleus is only defined for mu -> e, " <>
               ToString[lep] <> ": " <> ToString[leptonGenerationOfPDG[lep, 13]] <> " -> " <>
               ToString[leptonGenerationOfPDG[lep, 11]] <>
               " (the nuclear data are those of muonic atoms); " <>
               "LToLConversion is deprecated, write " <>
               ToString[lToLAsMuToE[obs], InputForm] <> " instead"}];
         problems
      ],
      If[MatchQ[nucl, _Symbol] && MemberQ[{"Al", "Au", "Ti"}, SymbolName[nucl]], {},
         {"unknown nucleus " <> ToString[nucl] <> ", supported nuclei: Al, Au, Ti"}],
      ContributionProblems[contr, loopN]
   ];
