Begin@"FlexibleSUSY`Private`";

WriteClass::obliqueArg = "ObliqueParameters needs S, T or U as argument, \
not `1`.";
WriteClass::obliqueField = "ObliqueParameters: could not identify the `1` \
of the model.";

WriteClass[obs:FlexibleSUSYObservable`ObliqueParameters, slha_, files_] :=
Module[{observables, prototypes = "", definitions = "", vertices = {}},
   observables = DeleteDuplicates@Cases[Observables`GetRequestedObservables@slha, _obs];

   Utils`AssertOrQuit[
      MatchQ[#, obs[s_Symbol /; MemberQ[{"S", "T", "U"}, SymbolName[s]]]],
      WriteClass::obliqueArg, InputForm[#]
   ]& /@ observables;

   If[observables =!= {},
      Utils`PrintHeadline["Creating " <> SymbolName@obs <> " class ..."];
      {prototypes, definitions, vertices} = obliqueCreateFunction[];
   ];

   WriteOut`ReplaceInFiles[
      files,
      {
         "@calculate_prototypes@" -> prototypes,
         "@calculate_definitions@" -> definitions,
         "@include_guard@" -> SymbolName@obs,
         "@namespace@" -> Observables`GetObservableNamespace@obs,
         "@filename@" -> Observables`GetObservableFileName@obs,
         Sequence@@GeneralReplacementRules[]
      }
   ];

   {
      "C++ vertices" -> vertices
   }
];

(* C++ expression for the mass of a field, f or f[i] with 0-based i *)
obliqueMass[f_Symbol] := "model.get_M" <> CConversion`ToValidCSymbolString[f] <> "()";
obliqueMass[f_Symbol[i_Integer]] :=
   "model.get_M" <> CConversion`ToValidCSymbolString[f] <> "(" <> ToString[i] <> ")";
obliqueMass[f_] := (Utils`AssertOrQuit[False, WriteClass::obliqueField, f]; "");

(* C++ initializer of the indices of a field with the 0-based generation
   index gen (a C++ expression); further indices (colour) are set to 0 *)
obliqueIndices[f_, gen_String] :=
   Module[{n = CXXDiagrams`NumberOfFieldIndices[f]},
      If[TreeMasses`GetDimension[f] =!= 1,
         Join[{gen}, Table["0", {n - 1}]],
         Table["0", {n}]
      ]
   ];

obliqueVertexIndices[fieldsAndGens_List] :=
   "{" <> StringRiffle[Join @@ (obliqueIndices @@@ fieldsAndGens), ", "] <> "}";

(* masses of the SM fermions, sorted by generation *)
obliqueFermionMasses[getter_] :=
   Module[{fields = getter[#, True]& /@ {1, 2, 3}},
      Utils`AssertOrQuit[FreeQ[fields, Null], WriteClass::obliqueField, "SM fermions"];
      "{" <> StringRiffle[obliqueMass /@ fields, ", "] <> "}"
   ];

(* |V_CKM|^2 of the model, if the quark mixing matrices are known *)
obliqueCKM[] :=
   If[MemberQ[Parameters`GetOutputParameters[], SARAH`UpMatrixL] &&
      MemberQ[Parameters`GetOutputParameters[], SARAH`DownMatrixL] &&
      SARAH`getDimParameters[SARAH`UpMatrixL] === {3,3} &&
      SARAH`getDimParameters[SARAH`DownMatrixL] === {3,3},
      "sm.ckm2 = (model.get_" <> CConversion`ToValidCSymbolString[SARAH`UpMatrixL] <>
         "().template cast<std::complex<double>>() * model.get_" <>
         CConversion`ToValidCSymbolString[SARAH`DownMatrixL] <>
         "().template cast<std::complex<double>>().adjoint()).cwiseAbs2();\n",
      ""
   ];

obliqueCreateFunction[] :=
Module[{photon = TreeMasses`GetPhoton[], zBoson = TreeMasses`GetZBoson[],
        wBoson = TreeMasses`GetWBoson[], higgs = TreeMasses`GetHiggsBoson[],
        electron = TreeMasses`GetSMElectronLepton[], electronGen = "0",
        name, seName, prototype, higgsCode, signCode, vertices = {},
        rMS = SelectRenormalizationScheme[FlexibleSUSY`FSRenormalizationScheme]},

   Utils`AssertOrQuit[MatchQ[#, _Symbol], WriteClass::obliqueField, #]& /@
      {photon, zBoson, wBoson, higgs};

   If[MatchQ[electron, _[_Integer]],
      electronGen = ToString[First[electron] - 1];
      electron = Head[electron];
   ];

   name = CConversion`ToValidCSymbolString;
   seName[v__] := "model.self_energy_" <> StringJoin[name /@ {v}] <> "_1loop";

   prototype =
      "/// SM reference of the model (with the masses of the model as they are)\n" <>
      "oblique_parameters::SM_reference make_sm_reference(const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates&);\n\n" <>
      "/// sign of the product of the photon and Z couplings to the electron\n" <>
      "/// relative to the SM reference (+1 or -1)\n" <>
      "double photon_z_sign(const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates&);\n\n" <>
      "/// gauge boson self-energies of the model at p = 0, mz_ext and mw_ext\n" <>
      "/// (with the photon-Z self-energy in the sign convention of the SM reference)\n" <>
      "oblique_parameters::Gauge_self_energies calculate_gauge_self_energies(\n" <>
      "   const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates&, double mz_ext, double mw_ext);\n\n" <>
      "/// oblique parameters S, T, U at one loop\n" <>
      "oblique_parameters::Oblique_parameters calculate_oblique_parameters(\n" <>
      "   const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates&, const softsusy::QedQcd&);";

   If[TreeMasses`GetDimension[higgs] === 1,
      higgsCode = "sm.mh = " <> obliqueMass[higgs] <> ";\n";
      ,
      AppendTo[vertices, {higgs, zBoson, zBoson}];
      higgsCode =
         "int ih = 0;\n" <>
         "double ghzz_max = -1.;\n" <>
         "for (int i = 0; i < " <> ToString[TreeMasses`GetDimension[higgs]] <> "; ++i) {\n" <>
         "   const double ghzz = std::abs(" <> CXXDiagrams`CXXNameOfVertex[{higgs, zBoson, zBoson}] <>
         "::evaluate(" <> obliqueVertexIndices[{{higgs, "i"}, {zBoson, "0"}, {zBoson, "0"}}] <>
         ", context).value());\n" <>
         "   if (ghzz > ghzz_max) {\n" <>
         "      ghzz_max = ghzz;\n" <>
         "      ih = i;\n" <>
         "   }\n" <>
         "}\n" <>
         "sm.mh = model.get_M" <> name[higgs] <> "(ih);\n";
   ];

   (* sign of the product of the photon and Z couplings to the electron,
      which is positive in the SM reference *)
   AppendTo[vertices, {SARAH`bar[electron], electron, photon}];
   AppendTo[vertices, {SARAH`bar[electron], electron, zBoson}];
   signCode =
      "const auto ee_photon = " <> CXXDiagrams`CXXNameOfVertex[{SARAH`bar[electron], electron, photon}] <>
      "::evaluate(" <> obliqueVertexIndices[{{electron, electronGen}, {electron, electronGen}, {photon, "0"}}] <>
      ", context);\n" <>
      "const auto ee_z = " <> CXXDiagrams`CXXNameOfVertex[{SARAH`bar[electron], electron, zBoson}] <>
      "::evaluate(" <> obliqueVertexIndices[{{electron, electronGen}, {electron, electronGen}, {zBoson, "0"}}] <>
      ", context);\n" <>
      "return std::real(std::conj(ee_photon.left()) * ee_z.left()) < 0. ? -1. : 1.;\n";

   {
      prototype,
      "oblique_parameters::SM_reference make_sm_reference(const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates& model)\n{\n" <>
      TextFormatting`IndentText[
         "const context_base context{model};\n\n" <>
         "oblique_parameters::SM_reference sm;\n" <>
         "sm.e = std::abs(unit_charge(context));\n" <>
         "sm.mw = " <> obliqueMass[wBoson] <> ";\n" <>
         "sm.mz = " <> obliqueMass[zBoson] <> ";\n" <>
         "sm.mu = " <> obliqueFermionMasses[TreeMasses`GetUpQuark] <> ";\n" <>
         "sm.md = " <> obliqueFermionMasses[TreeMasses`GetDownQuark] <> ";\n" <>
         "sm.me = " <> obliqueFermionMasses[TreeMasses`GetDownLepton] <> ";\n" <>
         obliqueCKM[] <>
         "sm.scale = model.get_scale();\n" <>
         "sm.rMS = " <> ToString[rMS] <> ".;\n\n" <>
         "// reference Higgs boson: the CP-even scalar with the largest coupling to Z bosons\n" <>
         higgsCode <> "\n" <>
         "return sm;\n"
      ] <>
      "}\n\n" <>
      "double photon_z_sign(const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates& model)\n{\n" <>
      TextFormatting`IndentText[
         "const context_base context{model};\n" <>
         signCode
      ] <>
      "}\n\n" <>
      "oblique_parameters::Gauge_self_energies calculate_gauge_self_energies(\n" <>
      "   const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates& model, double mz_ext, double mw_ext)\n{\n" <>
      TextFormatting`IndentText[
         "oblique_parameters::Gauge_self_energies se;\n" <>
         "se.zz_0 = Re(" <> seName[zBoson] <> "(0.));\n" <>
         "se.zz_mz = Re(" <> seName[zBoson] <> "(mz_ext));\n" <>
         "se.ww_0 = Re(" <> seName[wBoson] <> "(0.));\n" <>
         "se.ww_mw = Re(" <> seName[wBoson] <> "(mw_ext));\n" <>
         "se.az_mz = photon_z_sign(model) * Re(" <> seName[photon, zBoson] <> "(mz_ext));\n" <>
         "se.aa_mz = Re(" <> seName[photon] <> "(mz_ext));\n" <>
         "return se;\n"
      ] <>
      "}\n\n" <>
      "/**\n" <>
      " * Calculates the oblique parameters S, T, U at one loop from the\n" <>
      " * gauge boson self-energies of the model minus those of a Standard\n" <>
      " * Model reference with the same gauge couplings, W and Z masses,\n" <>
      " * fermion masses and quark mixing, and the mass of the CP-even Higgs\n" <>
      " * boson with the largest coupling to Z bosons.  Masses and\n" <>
      " * couplings are those at the scale of the model.\n" <>
      " */\n" <>
      "oblique_parameters::Oblique_parameters calculate_oblique_parameters(\n" <>
      "   const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates& model_, const softsusy::QedQcd& qedqcd)\n{\n" <>
      TextFormatting`IndentText[
         FlexibleSUSY`FSModelName <> "_mass_eigenstates model(model_);\n" <>
         "// masses and mixings consistent with the parameters at the current scale\n" <>
         "model.calculate_DRbar_masses();\n\n" <>
         "const double mz_ext = qedqcd.displayPoleMZ();\n" <>
         "const double mw_ext = qedqcd.displayPoleMW();\n\n" <>
         "return oblique_parameters::calculate_oblique_parameters(\n" <>
         "   calculate_gauge_self_energies(model, mz_ext, mw_ext), make_sm_reference(model), mz_ext, mw_ext);\n"
      ] <>
      "}",
      vertices
   }
];

End[];
