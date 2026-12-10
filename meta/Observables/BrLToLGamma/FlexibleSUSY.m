Begin@"FlexibleSUSY`Private`";

WriteClass[obs:FlexibleSUSYObservable`BrLToLGamma, slha_, files_] :=
Module[{
      observables = DeleteDuplicates@Cases[Observables`GetRequestedObservables@slha, _obs],
      LToLGammaFields,
      prototypes = "", definitions = "", includes = ""
   },

   LToLGammaFields = DeleteDuplicates[observables /.
      {
         Rule[i_[_], {o_[_], v_}] :> Rule[i, {o, v}],
         obs -> Sequence
      }
   ];

   (* the fields are checked by Observables`CheckObservables *)
   If[LToLGammaFields =!= {},
      Utils`PrintHeadline["Creating " <> SymbolName@obs <> " class ..."];

      {prototypes, definitions} =
         StringJoin@@@(Riffle[#, "\n\n"] &/@ Transpose[createBrLToLGamma[slha, #]&/@ LToLGammaFields]);
      If[AnyTrue[LToLGammaFields, runLeptonicCoefficientsQ[slha, #]&],
         includes = "#include \"" <> FlexibleSUSY`FSModelName <> "_" <>
            Observables`GetObservableFileName@FlexibleSUSYObservable`BrLTo3L <> ".hpp\"\n"
      ];
   ];

   WriteOut`ReplaceInFiles[
      files,
      {
         "@calculate_prototypes@" -> prototypes,
         "@lfv_includes@" -> includes,
         "@calculate_definitions@" -> definitions,
         "@include_guard@" -> SymbolName@obs,
         "@namespace@" -> Observables`GetObservableNamespace@obs,
         "@filename@" -> Observables`GetObservableFileName@obs,
         "@get_MSUSY@" -> TextFormatting`IndentText@TextFormatting`WrapLines@AMM`AMMGetMLCP[],
         Sequence@@GeneralReplacementRules[]
      }
   ];

   {
      "FFV fields" -> DeleteDuplicates@LToLGammaFields
   }
];

(* whether the dipoles are run together with the four-lepton coefficients of
   BrLTo3L, which mix into them; otherwise only the leading QED logarithm *)
runLeptonicCoefficientsQ[slha_, inFermion_ -> {outFermion_, spectator_}] :=
   inFermion === outFermion && spectator === SARAH`Photon &&
   TreeMasses`GetDimension[inFermion] =!= 1 &&
   LeptonicCoefficientsObservable[slha, inFermion] =!= None;

createBrLToLGamma[slha_, inFermion_ -> {outFermion_, spectator_}] :=
    Module[{prototype, definition, qedLog, running, runningCode,
            numberOfIndices1 = CXXDiagrams`NumberOfFieldIndices[inFermion],
            numberOfIndices2 = CXXDiagrams`NumberOfFieldIndices[outFermion],
            numberOfIndices3 = CXXDiagrams`NumberOfFieldIndices[spectator],
            (* don't remove potential SM contributions to l -> l gamma *)
            discardSMcontributions = CConversion`CreateCBoolValue[False]},

        running = runLeptonicCoefficientsQ[slha, inFermion -> {outFermion, spectator}];

        qedLog =
            (* same leading logarithm as in the 2-loop QED correction to a_l, see calculate_qed_1l_log in amm.cpp.in *)
            "// leading-logarithmic QED correction to the dipole operator between the mass of the\n" <>
            "// lightest charged BSM particle and the decaying lepton, 1 - 4 alpha/pi log(M/m_l)\n" <>
            "const double alpha_em = Sqr(unit_charge(context))/(4*Pi);\n" <>
            "const double qed_log_factor = 1 + alpha_em/(4*Pi) * 16 * FiniteLog(leptonInMassOS/Abs(get_MSUSY(model)));\n\n" <>
            "// eq. 51 of arXiv:hep-ph/9510309 (note that we include 'e' in the definition of form_factor)\n" <>
            "partial_width = pow(leptonInMassOS,5)/(16.0*Pi) * Sqr(qed_log_factor) * (std::norm(form_factors[2]) + std::norm(form_factors[3]));\n";

        runningCode = If[running,
            "// the dipoles are run with the four-lepton coefficients of BrLTo3L, which mix\n" <>
            "// into them through lepton loops, down to the mass of the decaying lepton\n" <>
            "const auto sector = lfv_running::get_sector(generationIndex1, generationIndex2);\n" <>
            "const auto coeffs_low = lfv_running::run_to_lepton_mass(\n" <>
            "   sector,\n" <>
            "   " <> Observables`GetObservableNamespace@FlexibleSUSYObservable`BrLTo3L <> "::" <>
               LeptonicCoefficientsFunction[inFermion] <> "(generationIndex1, generationIndex2, model, qedqcd),\n" <>
            "   model.get_scale(), leptonInMassOS, qedqcd);\n" <>
            "// normalized as the form factors, by the pole mass (form factor = -2 dipole)\n" <>
            "const auto dipoles = lfv_running::jms_to_dipoles(sector, coeffs_low, leptonInMassOS);\n\n" <>
            "// eq. 51 of arXiv:hep-ph/9510309 (note that we include 'e' in the definition of form_factor)\n" <>
            "partial_width = pow(leptonInMassOS,5)/(16.0*Pi) * 4 * (std::norm(dipoles[0]) + std::norm(dipoles[1]));\n",
            ""
        ];

        prototype =
            "double calculate_" <> CXXNameOfField[inFermion] <> "_to_" <>
            CXXNameOfField[outFermion] <> "_" <> CXXNameOfField[spectator] <> "(\n" <>
            If[TreeMasses`GetDimension[inFermion] =!= 1,
               "int generationIndex1, ",
               ""
            ] <>
            If[TreeMasses`GetDimension[outFermion] =!= 1,
               "int generationIndex2, \n",
               ""
            ] <>
            "const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates& model, const softsusy::QedQcd& qedqcd, const Physical_input& physical_input, bool run_to_msusy = true);";

      definition =
            (* calculate observable using form factors *)
            "double calculate_" <> CXXNameOfField[inFermion] <> "_to_" <> CXXNameOfField[outFermion] <> "_" <> CXXNameOfField[spectator] <> " (\n" <>
               IndentText[
                  If[TreeMasses`GetDimension[inFermion] =!= 1, "int generationIndex1, ", ""] <>
                  If[TreeMasses`GetDimension[outFermion] =!= 1, "int generationIndex2, ", ""] <> "\n" <>
                  "const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates& model_, const softsusy::QedQcd& qedqcd, const Physical_input& physical_input, bool run_to_msusy) {\n\n"
               ] <>
               (* write routine for mu to e gamma *)
               IndentText[
                  FlexibleSUSY`FSModelName<>"_mass_eigenstates model(model_);\n"<>
                  "if (run_to_msusy) {\n"<>
                  IndentText[
                  "try {\n"<>
                  IndentText[
                     "run_to_MSUSY(model);\n"<>
                     "model.get_physical().clear();\n"
                  ]<>
                  "} catch (const Error& e) {\n"<>
                  IndentText[
                     "ERROR(\""<>FlexibleSUSY`FSModelName<>
                        "_l_to_lgamma:\" << e.what_detailed());\n"<>
                     "return std::numeric_limits<double>::quiet_NaN();\n"
                  ]<>
                  "}\n"
                  ]<>
                  "}\n"<>
                  "context_base context {model};\n" <>
                  "std::array<int, " <> ToString @ numberOfIndices1 <>
                     "> indices1 = {" <>
                     (* generation index of the lepton, 0 for any other index *)
                       If[TreeMasses`GetDimension[inFermion] =!= 1,
                          " generationIndex1" <>
                          If[numberOfIndices1 =!= 1,
                             StringJoin @ Table[", 0", {numberOfIndices1-1}],
                             ""] <> " ",
                          If[numberOfIndices1 =!= 0,
                             StringRiffle[Table[" 0", {numberOfIndices1}], ","] <> " ",
                             ""]
                         ] <> "};\n" <>
                   "std::array<int, " <> ToString @ numberOfIndices2 <>
                     "> indices2 = {" <>
                       If[TreeMasses`GetDimension[outFermion] =!= 1,
                          " generationIndex2" <>
                          If[numberOfIndices2 =!= 1,
                             StringJoin @ Table[", 0", {numberOfIndices2-1}],
                             ""] <> " ",
                          If[numberOfIndices2 =!= 0,
                             StringRiffle[Table[" 0", {numberOfIndices2}], ","] <> " ",
                             ""]
                         ] <> "};\n\n" <>
                  (* pole masses: in the phase space, and where the leptons flip the chirality on the external lines *)
                  "double leptonInMassOS;\n" <>
                  "switch (generationIndex1) {\n" <>
                  IndentText[
                     "case 0: leptonInMassOS = qedqcd.displayMass(softsusy::mElectron); break;\n" <>
                     "case 1: leptonInMassOS = qedqcd.displayMass(softsusy::mMuon);     break;\n" <>
                     "case 2: leptonInMassOS = qedqcd.displayMass(softsusy::mTau);      break;\n" <>
                     "default: throw std::invalid_argument(\"Unrecognized lepton\");\n"
                  ] <>
                  "}\n" <>
                  "\n" <>
                  "double leptonOutMassOS;\n" <>
                  "switch (generationIndex2) {\n" <>
                  IndentText[
                     "case 0: leptonOutMassOS = qedqcd.displayMass(softsusy::mElectron); break;\n" <>
                     "case 1: leptonOutMassOS = qedqcd.displayMass(softsusy::mMuon);     break;\n" <>
                     "case 2: leptonOutMassOS = qedqcd.displayMass(softsusy::mTau);      break;\n" <>
                     "default: throw std::invalid_argument(\"Unrecognized lepton\");\n"
                  ] <>
                  "}\n" <>
                  "\n" <>
                    "const auto form_factors = calculate_" <> CXXNameOfField[inFermion] <> "_"
                   <> CXXNameOfField[outFermion] <> "_" <> CXXNameOfField[spectator] <> "_form_factors "<>
                   "(" <> If[TreeMasses`GetDimension[inFermion] =!= 1,
                            "generationIndex1, ",
                            ""] <>
                         If[TreeMasses`GetDimension[outFermion] =!= 1,
                            "generationIndex2, ",
                            ""] <>
                  "model, " <> discardSMcontributions <> ", leptonInMassOS, leptonOutMassOS);\n" <>
                  "\n" <>
                  "double partial_width = 0;\n" <>
                  If[running,
                     "if (generationIndex1 > generationIndex2 && generationIndex1 < 3) {\n" <>
                     IndentText[runningCode] <> "} else {\n" <> IndentText[qedLog] <> "}\n",
                     qedLog
                  ] <>

                  "const double total_width = lepton_total_decay_width<" <>
                     CXXNameOfField[inFermion] <> ", " <> CXXNameOfField[outFermion] <>
                     ">(indices1, indices2, model, qedqcd);\n" <>
                  "\nreturn partial_width/total_width;\n"
               ] <> "}";

        {prototype, definition}
    ];

End[];
