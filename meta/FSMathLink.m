(* :Copyright:

   ====================================================================
   This file is part of FlexibleSUSY.

   FlexibleSUSY is free software: you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published
   by the Free Software Foundation, either version 3 of the License,
   or (at your option) any later version.

   FlexibleSUSY is distributed in the hope that it will be useful, but
   WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
   General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with FlexibleSUSY.  If not, see
   <http://www.gnu.org/licenses/>.
   ====================================================================

*)

BeginPackage["FSMathLink`", {"CConversion`", "Parameters`", "Utils`", "TreeMasses`", "TextFormatting`"}];

GetNumberOfInputParameterRules::usage = "";
GetNumberOfSpectrumEntries::usage = "";
PutInputParameters::usage = "";
SetInputParametersFromArguments::usage = "";
SetInputParameterDefaultArguments::usage = "";
SetInputParameterArguments::usage = "";
PutSpectrum::usage = "";
PutObservables::usage = "";
CreateSpectrumDecaysGetterInterface::usage="";
CreateSpectrumDecaysGetter::usage="";
CreateSpectrumDecaysInterface::usage="";
CreateSpectrumDecaysCalculation::usage="";
CreateSpectrumDecaysEffCCalculation::usage="";
CreateModelDecaysCalculation::usage="";
CreateSpectrumDecaysEffCInterface::usage="";
CreateModelDecaysEffCCalculation::usage = "";
CreateMathLinkDecaysCalculation::usage="";
FillDecaysSLHAData::usage="";
PutDecays::usage="";
PutEffCouplings::usage="";
CalculateNormalizedEffectiveCouplings::usage = "";

Begin["`Private`"];

GetNumberOfInputParameterRules[inputPars_List] :=
    Length[inputPars];

PutInputParameter[{par_, _}, linkName_String] :=
    Module[{parStr = CConversion`ToValidCSymbolString[par]},
           "MLPutRuleTo(" <> linkName <> ", " <>
           "INPUTPARAMETER(" <> parStr <> "), \"" <> parStr <> "\");\n"
          ];

PutInputParameters[inputPars_List, linkName_String] :=
    StringJoin[PutInputParameter[#, linkName]& /@ inputPars];

(* pars is a Parameter_reader, see templates/librarylink.cpp.in *)
CreateComponent[CConversion`realScalarCType | CConversion`integerScalarCType, pars_String:"pars"] :=
    pars <> ".next();\n";
CreateComponent[CConversion`complexScalarCType, pars_String:"pars"] :=
    pars <> ".next_complex();\n";
Utils`MakeUnknownInputDefinition[CreateComponent];

SetInputParameterFromArguments[{par_, CConversion`ScalarType[st_]}] :=
    Module[{parStr = CConversion`ToValidCSymbolString[par]},
           "INPUTPARAMETER(" <> parStr <> ") = " <> CreateComponent[st]
          ];

SetInputParameterFromArguments[{par_, (CConversion`ArrayType | CConversion`VectorType)[st_,dim_]}] :=
    Module[{parStr = CConversion`ToValidCSymbolString[par]},
           StringJoin[("INPUTPARAMETER(" <> parStr <> "(" <> # <> ")) = " <>
                       CreateComponent[st])& /@ Table[ToString[i], {i, 0, dim-1}]]
          ];

SetInputParameterFromArguments[{par_, CConversion`MatrixType[st_,dim1_,dim2_]}] :=
    Module[{parStr = CConversion`ToValidCSymbolString[par]},
           StringJoin[Flatten[Outer[("INPUTPARAMETER(" <> parStr <> "(" <> #1 <> "," <> #2 <> ")) = " <>
                                     CreateComponent[st])&,
                                    Table[ToString[i], {i, 0, dim1-1}],
                                    Table[ToString[j], {j, 0, dim2-1}]], 1]]
          ];

SetInputParameterFromArguments[{par_, CConversion`TensorType[st_,dim1_,dim2_,dim3_]}] :=
    Module[{parStr = CConversion`ToValidCSymbolString[par]},
           StringJoin[Flatten[Outer[("INPUTPARAMETER(" <> parStr <> "(" <> #1 <> "," <> #2 <> "," <> #3 <> ")) = " <>
                                     CreateComponent[st])&,
                                    Table[ToString[i], {i, 0, dim1-1}],
                                    Table[ToString[j], {j, 0, dim2-1}],
                                    Table[ToString[k], {k, 0, dim3-1}]], 2]]
          ];

SetInputParameterFromArguments[{par_, CConversion`TensorType[st_,dim1_,dim2_,dim3_,dim4_]}] :=
    Module[{parStr = CConversion`ToValidCSymbolString[par]},
           StringJoin[Flatten[Outer[("INPUTPARAMETER(" <> parStr <> "(" <> #1 <> "," <> #2 <> "," <> #3 <> "," <> #4 <> ")) = " <>
                                     CreateComponent[st])&,
                                    Table[ToString[i], {i, 0, dim1-1}],
                                    Table[ToString[j], {j, 0, dim2-1}],
                                    Table[ToString[k], {k, 0, dim3-1}],
                                    Table[ToString[l], {l, 0, dim4-1}]], 3]]
          ];

SetInputParametersFromArguments[inputPars_List] :=
    StringJoin[SetInputParameterFromArguments /@ inputPars];

SetInputParameterDefaultArgument[{par_, _[_,dims___]}] :=
    CConversion`ToValidCSymbol[par] -> Array[0&, {dims}];

SetInputParameterDefaultArguments[inputPars_List] :=
    Utils`StringJoinWithSeparator[ToString[SetInputParameterDefaultArgument[#]]& /@ inputPars, ",\n"];

ConcatIndices[idx__] := StringJoin[ToString /@ {idx}];

ParAndType[par_, CConversion`realScalarCType   ] := {HoldForm[OptionValue[par]], Real};
ParAndType[par_, CConversion`complexScalarCType] := Sequence[{HoldForm[Re[OptionValue[par]]], Real},
                                                             {HoldForm[Im[OptionValue[par]]], Real}];
ParAndType[par_, CConversion`integerScalarCType] := {HoldForm[OptionValue[par]], Integer};

ParAndType[par_, CConversion`realScalarCType, idx__   ] := {HoldForm[OptionValue[par][[idx]]], Real};
ParAndType[par_, CConversion`complexScalarCType, idx__] := Sequence[{HoldForm[Re[OptionValue[par][[idx]]]], Real},
                                                                    {HoldForm[Im[OptionValue[par][[idx]]]], Real}];
ParAndType[par_, CConversion`integerScalarCType, idx__] := {HoldForm[OptionValue[par][[idx]]], Integer};

SetInputParameterArgumentsAndType[{par_, CConversion`ScalarType[st_]}] :=
    {ParAndType[CConversion`ToValidCSymbol[par], st]};

SetInputParameterArgumentsAndType[{par_, (CConversion`ArrayType | CConversion`VectorType)[st_, dim_]}] :=
    Table[ParAndType[CConversion`ToValidCSymbol[par], st, i], {i, 1, dim}];

SetInputParameterArgumentsAndType[{par_, CConversion`MatrixType[st_, dim1_, dim2_]}] :=
    Flatten[Outer[ParAndType[CConversion`ToValidCSymbol[par], st, #1, #2] &,
                  Table[i, {i, 1, dim1}],
                  Table[j, {j, 1, dim2}]], 1];

SetInputParameterArgumentsAndType[{par_, CConversion`TensorType[st_, dim1_, dim2_, dim3_]}] :=
    Flatten[Outer[ParAndType[CConversion`ToValidCSymbol[par], st, #1, #2, #] &,
                  Table[i, {i, 1, dim1}],
                  Table[j, {j, 1, dim2}],
                  Table[k, {k, 1, dim3}]], 2];

SetInputParameterArgumentsAndType[{par_, CConversion`TensorType[st_, dim1_, dim2_, dim3_, dim4_]}] :=
    Flatten[Outer[ParAndType[CConversion`ToValidCSymbol[par], st, #1, #2, #3, #4] &,
                  Table[i, {i, 1, dim1}],
                  Table[j, {j, 1, dim2}],
                  Table[k, {k, 1, dim3}],
                  Table[l, {l, 1, dim4}]], 3];

SetInputParameterArgumentsAndTypes[inputPars_List] :=
    Join @@ SetInputParameterArgumentsAndType /@ inputPars;

SetInputParameterArguments[{}] := "";

SetInputParameterArguments[inputPars_List] :=
    ",\n" <> Utils`StringJoinWithSeparator[ToString[#[[1]]]& /@ SetInputParameterArgumentsAndTypes[inputPars], ",\n"];

GetNumberOfSpectrumEntries[pars_List] :=
    Length[pars];

(* returns all heads of a nested expression of the form f[g[h[x]]] -> {f,g,h} *)
GetHeads[h_[p___]] := Join[{h}, GetHeads[p]];
GetHeads[p___] := {};

RemoveNamespaces[strs_] :=
    StringReplace[strs, __ ~~ "`" .. -> ""];

HeadStr[par_] :=
    Module[{heads = RemoveNamespaces[ToString /@ GetHeads[par]]},
           If[heads === {}, "",
              ", {\"" <> Utils`StringJoinWithSeparator[heads, "\", \""] <> "\"}"
             ]
          ];

ToUTF8String[s_] :=
    StringJoin[("\\u" <> Utils`FSStringPadLeft[IntegerString[#,16], 4, "0"])& /@ ToCharacterCode[ToString[s]]];

ToValidWolframSymbolString[par_?CConversion`GreekQ] := ToUTF8String[par];
ToValidWolframSymbolString[par_] := ToString[par];

ToValidOutputParStr[FlexibleSUSY`Pole[par_]] := ToValidOutputParStr[par]; (* Pole[x] is not a valid parameter name *)
ToValidOutputParStr[p:FlexibleSUSY`M[_]] := CConversion`ToValidCSymbolString[p];
ToValidOutputParStr[FlexibleSUSY`SCALE] := "scale";
ToValidOutputParStr[par_] := CConversion`ToValidCSymbolString[par];

WithoutHeads[_[par_]] := WithoutHeads[par];
WithoutHeads[par_] := par;

GetMacroFor[FlexibleSUSY`Pole[par_]] := "PHYSICALPARAMETER";
GetMacroFor[par_] := "MODELPARAMETER";

PutParameter[par_, _, link_String] :=
    Module[{parStr = ToValidOutputParStr[par],
            parWithoutHeads = ToValidWolframSymbolString[WithoutHeads[par]]},
           "MLPutRuleTo(" <> link <> ", " <> GetMacroFor[par] <> "(" <> parStr <>
           "), \"" <> parWithoutHeads <> "\"" <> HeadStr[par] <> ");\n"
          ];

PutParameter[par_, link_String] :=
    PutParameter[par, Parameters`GetType[par /. FlexibleSUSY`Pole -> Identity], link];

PutSpectrum[pars_List, link_String] :=
    StringJoin[PutParameter[#,link]& /@ pars];

ObsToStr[obs_?NumericQ] := ToString[obs + 1]; (* +1 to convert to Mathematica's index convention *)
ObsToStr[obs_] := "\"" <> ToString[obs] <> "\"";

HeadToStr[sym_]    := "\"" <> ToString[sym] <> "\"";
HeadsToStr[{}]     := "";
HeadsToStr[l_List] := ", {" <> StringRiffle[HeadToStr /@ l, ", "] <> "}";

(* name of a symbol as it is put on the link: FlexibleSUSYObservable` and
   SARAH` symbols with their context, all others (fields, nuclei, System`
   symbols) without, as a user writes them *)
LinkSymbolName[sym_Symbol] :=
    If[MemberQ[{"FlexibleSUSYObservable`", "SARAH`"}, Context[sym]],
       Context[sym] <> SymbolName[sym],
       SymbolName[sym]
    ];

(* C++ code that puts the expression expr as it is (indices are not shifted) *)
PutExpression[expr_Integer, link_String] :=
    "MLPutInteger(" <> link <> ", " <> ToString[expr] <> ");\n";
PutExpression[expr_Symbol, link_String] :=
    "MLPutSymbol(" <> link <> ", \"" <> LinkSymbolName[expr] <> "\");\n";
PutExpression[expr:h_Symbol[args___], link_String] :=
    "MLPutFunction(" <> link <> ", \"" <> LinkSymbolName[h] <> "\", " <>
    ToString[Length[expr]] <> ");\n" <>
    StringJoin[PutExpression[#, link]& /@ {args}];
Utils`MakeUnknownInputDefinition[PutExpression];

(* rule key -> Re(observable(0)), the key as written in the model file
   (by default the observable itself);
   for observables whose first entry is the real observable and the
   others are Wilson coefficients (BrLTo3L, LToLConversion, BrPToLNu,
   BrLToLP) *)
PutFirstEntryOfObservable[obs_, link_String, key_:Automatic] :=
    "MLPutFunction(" <> link <> ", \"Rule\", 2);\n" <>
    PutExpression[If[key === Automatic, obs, key], link] <>
    "MLPutReal(" <> link <> ", Re(OBSERVABLE(" <>
    Observables`GetObservableName[obs] <> ")(0)));\n";

(* rule key -> {"name" -> observable(index), ...} with complex entries, for
   observables whose entries are Wilson coefficients (DLToDLCoefficients, DeltaF2);
   names is a list of {name, index} with the 0-based indices of the entries *)
PutCoefficientsOfObservable[obs_, link_String, key_, names:{{_String, _Integer}..}] :=
    "MLPutFunction(" <> link <> ", \"Rule\", 2);\n" <>
    PutExpression[key, link] <>
    "MLPutFunction(" <> link <> ", \"List\", " <> ToString[Length[names]] <> ");\n" <>
    StringJoin[
       ("MLPutFunction(" <> link <> ", \"Rule\", 2);\n" <>
        "MLPutString(" <> link <> ", \"" <> #[[1]] <> "\");\n" <>
        "MLPut(" <> link <> ", OBSERVABLE(" <> Observables`GetObservableName[obs] <>
        ")(" <> ToString[#[[2]]] <> "));\n")& /@ names
    ];

PutObservable[obs_[sub_], type_, link_String, heads_:{}] :=
    PutObservable[sub, type, link, Join[heads, {obs}]];

PutObservable[obs_, type_, link_String, heads_:{}] :=
    "MLPutRuleTo(" <> link <> ", OBSERVABLE(" <>
    Observables`GetObservableName[Composition[Sequence @@ heads][obs]] <>
    "), " <> ObsToStr[obs] <> HeadsToStr[heads] <> ");\n";

PutObservables[obs_List, link_String] := (
   If[FlexibleSUSY`FSFeynArtsAvailable && FlexibleSUSY`FSFormCalcAvailable,
      Utils`DynamicInclude@FlexibleSUSY`$observablesWildcard@"FSMathLink.m";
   ];
   StringJoin[PutObservable[#, Observables`GetObservableType@#, link]& /@ obs]
);

CreateSeparatorLine[len_:66] := Module[{i}, "/" <> StringJoin[Table["*", {i, 1, len}]] <> "/"];

CreateSpectrumDecaysGetterName[] := "get_decays";

CreateSpectrumDecaysGetterInterface[modelName_] :=
    "virtual const " <> modelName <> "_decays& " <> CreateSpectrumDecaysGetterName[] <> "() const = 0;\n";

CreateSpectrumDecaysGetter[modelName_] :=
    "virtual const " <> modelName <> "_decays& " <> CreateSpectrumDecaysGetterName[] <>
    "() const override { return decays; }\n";

CreateSpectrumDecaysCalculationName[] := "calculate_model_decays";

CreateModelDecaysCalculationName[] := CreateSpectrumDecaysCalculationName[];

CreateSpectrumDecaysInterface[modelName_] :=
    "virtual void " <> CreateSpectrumDecaysCalculationName[] <> "(const softsusy::QedQcd&, const Physical_input&, const FlexibleDecay_settings&) = 0;";

CreateSpectrumDecaysEffCInterface[modelName_] :=
    "virtual void calculate_normalized_effc(const Physical_input&, const softsusy::QedQcd&, const Spectrum_generator_settings&, const FlexibleDecay_settings&) = 0;";

CreateSpectrumDecaysCalculation[modelName_] :=
    Module[{prototype = "", args = "", body = "", function = ""},
           prototype = "virtual void " <> CreateSpectrumDecaysCalculationName[] <>
                       "(const softsusy::QedQcd&, const Physical_input&, const FlexibleDecay_settings&) override;";
           args = "const softsusy::QedQcd& qedqcd, const Physical_input& physical_input, const FlexibleDecay_settings& flexibledecay_settings";
           body = "decays = " <> modelName <> "_decays(std::get<0>(models), qedqcd, physical_input, flexibledecay_settings);\n" <>
                  "decays.calculate_decays();\n";
           function = "template <typename Solver_type>\n" <>
                      "void " <> modelName <> "_spectrum_impl<Solver_type>::" <>
                      CreateSpectrumDecaysCalculationName[] <> "(\n" <>
                      TextFormatting`IndentText[args <> ")\n"] <> "{\n" <>
                      TextFormatting`IndentText[body] <> "}\n";
           function = "\n" <> CreateSeparatorLine[] <> "\n\n" <> function;
           {prototype, function}
          ];

CreateSpectrumDecaysEffCCalculation[modelName_] :=
    Module[{prototype = "", args = "", body = "", function = ""},
           prototype = "virtual void calculate_normalized_effc(const Physical_input&, const softsusy::QedQcd&, const Spectrum_generator_settings&, const FlexibleDecay_settings&) override;";
           args = "const Physical_input& physical_input, const softsusy::QedQcd& qedqcd, const Spectrum_generator_settings& settings, const FlexibleDecay_settings& flexibledecay_settings";
           body = "normalized_higgs_effc = get_normalized_effective_couplings(decays.get_neutral_higgs_effc(), physical_input, qedqcd, settings, flexibledecay_settings);\n" <>
                  "// HiggsTools and Lilith results of the previous couplings are outdated\n" <>
                  "higgssignals.reset();\n" <>
                  "higgsbounds.clear();\n" <>
                  "lilith.reset();\n";
           function = "template <typename Solver_type>\n" <>
                      "void " <> modelName <> "_spectrum_impl<Solver_type>::calculate_normalized_effc(\n" <>
                      TextFormatting`IndentText[args <> ")\n"] <> "{\n" <>
                      TextFormatting`IndentText[body] <> "}\n";
           function = "\n" <> CreateSeparatorLine[] <> "\n\n" <> function;
           {prototype, function}
          ];

CreateModelDecaysCalculation[modelName_] :=
    Module[{prototype = "", body = "", function = ""},
           prototype = "void " <> CreateModelDecaysCalculationName[] <> "();";
           body = "check_spectrum_pointer();\n" <>
                  "const bool loop_library_for_decays =\n" <>
                  TextFormatting`IndentText[
                     "(Loop_library::get_type() == Loop_library::Library::Collier) ||\n" <>
                     "(Loop_library::get_type() == Loop_library::Library::Looptools);\n"
                  ] <>
                  "if (flexibledecay_settings.get(FlexibleDecay_settings::calculate_decays)) {\n" <>
                     TextFormatting`IndentText[
                        "if (loop_library_for_decays) {\n" <>
                  TextFormatting`IndentText["spectrum->" <> CreateSpectrumDecaysCalculationName[] <>
                                            "(qedqcd, physical_input, flexibledecay_settings);\n"] <> "}\n" <>
                        "else if (!loop_library_for_decays) {\n" <>
                           TextFormatting`IndentText[
         "WARNING(\"Decay module requires a dedicated loop library. Configure FlexibleSUSY with Collier or LoopTools and set appropriately flag 31 in Block FlexibleSUSY of the LesHouches input.\");\n"
                           ] <> "}\n"
                        ] <> "}\n";
           function = "\n" <> CreateSeparatorLine[] <> "\n\n" <>
                      "void Model_data::" <> CreateModelDecaysCalculationName[] <> "()\n{\n" <>
                      TextFormatting`IndentText[body] <> "}\n";
           {prototype, function}
          ];

CreateModelDecaysEffCCalculation[modelName_] :=
    Module[{prototype = "", body = "", function = ""},
           prototype = "void calculate_normalized_effc();";
           body = "check_spectrum_pointer();\n" <>
                  "const bool loop_library_for_decays =\n" <>
                  TextFormatting`IndentText[
                     "(Loop_library::get_type() == Loop_library::Library::Collier) ||\n" <>
                     "(Loop_library::get_type() == Loop_library::Library::Looptools);\n"
                  ] <>
                  "if (flexibledecay_settings.get(FlexibleDecay_settings::calculate_decays)) {\n" <>
                     TextFormatting`IndentText[
                        "if (loop_library_for_decays) {\n" <>
                  TextFormatting`IndentText["spectrum->calculate_normalized_effc(physical_input, qedqcd, settings, flexibledecay_settings);\n"] <> "}\n" <>
                        "else if (!loop_library_for_decays) {\n" <>
                           TextFormatting`IndentText[
         "WARNING(\"Decay module requires a dedicated loop library. Configure FlexibleSUSY with Collier or LoopTools and set appropriately flag 31 in Block FlexibleSUSY of the LesHouches input.\");\n"
                           ] <> "}\n"
                        ] <> "}\n";
           function = "\n" <> CreateSeparatorLine[] <> "\n\n" <>
                      "void Model_data::calculate_normalized_effc()\n{\n" <>
                      TextFormatting`IndentText[body] <> "}\n";
           {prototype, function}
          ];

FillDecaysSLHAData[] :=
    "const auto& decays_problems = decays.get_problems();\n" <>
    "const bool loop_library_for_decays =\n" <>
    TextFormatting`IndentText[
      "(Loop_library::get_type() == Loop_library::Library::Collier) ||\n" <>
      "(Loop_library::get_type() == Loop_library::Library::Looptools);\n"
    ] <>
    "if (loop_library_for_decays || force_output) {\n" <>
    TextFormatting`IndentText["slha_io.set_dcinfo(decays_problems);\n"] <>
    "}\n" <>
    "// an error in the decay calculation leaves the decay table incomplete\n" <>
    "if ((!decays_problems.have_problem() && loop_library_for_decays) || force_output) {\n" <>
    TextFormatting`IndentText[
       "slha_io.set_decays(decays.get_decay_table(), flexibledecay_settings);\n" <>
       "if (flexibledecay_settings.get(FlexibleDecay_settings::print_effc_block)) {\n" <>
          TextFormatting`IndentText["slha_io.set_effectivecouplings_block(decays.get_effhiggscouplings_block_input());\n"] <>
       "}\n" <>
       "if (flexibledecay_settings.get(FlexibleDecay_settings::calculate_normalized_effc)) {\n" <>
          TextFormatting`IndentText[
             "slha_io.set_normalized_effectivecouplings_block(get_normalized_higgs_effc());\n" <>
             "slha_io.set_imnormalized_effectivecouplings_block(get_normalized_higgs_effc());\n"
          ] <>
       "}\n" <>
       "// results of FS<M>CallHiggsTools and FS<M>CallLilith, if called\n" <>
       "if (higgssignals.has_value()) {\n" <>
          TextFormatting`IndentText[
             "const SignalResult& hs = higgssignals.value();\n" <>
             "slha_io.set_hs_or_lilith(\"HIGGSSIGNALS\", hs.ndof, hs.chi2BSM, hs.chi2SM, hs.mhRef, hs.pval1d, hs.pval2d);\n"
          ] <>
       "}\n" <>
       "if (!higgsbounds.empty()) {\n" <>
          TextFormatting`IndentText["slha_io.set_higgsbounds(higgsbounds);\n"] <>
       "}\n" <>
       "if (lilith.has_value()) {\n" <>
          TextFormatting`IndentText[
             "const SignalResult& ll = lilith.value();\n" <>
             "slha_io.set_hs_or_lilith(\"LILITH\", ll.ndof, ll.chi2BSM, ll.chi2SM, ll.mhRef, ll.pval1d, ll.pval2d);\n"
          ] <>
       "}\n"
    ] <>
    "}";

PutDecaysFunctionName[] := "put_decays";

PutDecayTableEntry[pidName_, decayName_] :=
    "const auto& final_states = " <> decayName <> ".get_final_state_particle_ids();\n" <>
    "MLPutFunction(link, \"List\", 3);\n" <>
    "MLPut(link, " <> pidName <> ");\n" <>
    "MLPutFunction(link, \"List\", final_states.size());\n" <>
    "for (const auto id : final_states) {\n" <>
    TextFormatting`IndentText["MLPut(link, id);\n"] <> "}\n" <>
    "MLPut(link, " <> decayName <> ".get_width());\n";

PutEffCTableEntries[modelName_] :=
    Module[{body = "", particleList = {}},
       body = "for (const auto& d : effc) {\n" <>
       IndentText[
          "const auto multiplet_and_index_pair = " <> modelName <> "_info::get_multiplet_and_index_from_pdg(d.pdgid);\n" <>
                  "if (multiplet_and_index_pair.second) {\n" <>
                     TextFormatting`IndentText[
                        "MLPutFunction(link, \"Rule\", 2);\n" <>
                        "MLPutFunction(link, multiplet_and_index_pair.first.c_str(), 1);\n" <>
                        "MLPutInteger(link, multiplet_and_index_pair.second.value());\n"
                     ] <>
                  "}\n" <>
                  "else {\n" <>
                     TextFormatting`IndentText["MLPutRule(link, multiplet_and_index_pair.first.c_str());\n"] <>
                  "}\n" <>
                  "MLPutFunction(link, \"List\", 2);\n" <>
                  "MLPut(link, d.pdgid);\n" <>
                  "MLPutFunction(link, \"List\", 14);\n\n" <>
                  "std::array<std::pair<std::pair<int, int>, double>, 5> bosonChannel {\n" <>
                  IndentText[
                     StringRiffle[
                        ("std::pair<std::pair<int, int>, double> {" <> #[[1]] <> ", d." <> #[[2]] <> ".second}")& /@ { {"{-24, 24}", "WW"}, {"{23, 23}", "ZZ"}, {"{22, 23}", "Zgam"}, {"{21, 21}", "gg"}, {"{22, 22}", "gamgam"} },
                        ",\n"
                     ]
                  ] <> "\n};\n" <>
                  "for (const auto& el : bosonChannel) {\n" <>
                  IndentText[
                     "MLPutFunction(link, \"List\", 3);\n" <>
                     "MLPut(link, d.pdgid);\n" <>
                     "MLPutFunction(link, \"List\", 2);\n" <>
                     "MLPut(link, el.first.first);\n" <>
                     "MLPut(link, el.first.second);\n" <>
                     "MLPut(link, el.second);\n"
                  ] <> "}\n" <>
                  "std::array<std::pair<int, std::complex<double>>, 9> fermionChannel {\n" <>
                  IndentText[
                     StringRiffle[
                        ("std::pair<int, std::complex<double>> {" <> ToString[#[[1]]] <> ", d." <> #[[2]] <> ".second}")& /@ {
                           {1, "dd"}, {2, "uu"}, {3, "ss"}, {4, "cc"}, {5, "bb"}, {6, "tt"},
                           {11, "ee"}, {13, "mumu"}, {15, "tautau"}
                        },
                        ",\n"
                     ]
                  ] <> "\n};\n" <>
                  "for (const auto& el : fermionChannel) {\n" <>
                  IndentText[
                     "MLPutFunction(link, \"List\", 3);\n" <>
                     "MLPut(link, d.pdgid);\n" <>
                     "MLPutFunction(link, \"List\", 2);\n" <>
                     "MLPut(link, -el.first);\n" <>
                     "MLPut(link, el.first);\n" <>
                     "MLPut(link, el.second);"
                  ] <> "\n}\n"
       ] <>
       "}\n";

       body
    ];

PutDecayTableEntries[modelName_] :=
    Module[{body = ""},
           body = "const auto pid = decays_list.get_particle_id();\n" <>
                  "int n_decays = 0;\n" <>
                  "for (const auto& decay : decays_list) {\n" <>
                  TextFormatting`IndentText[
                     "if (is_invalid_decay(decays_list, decay)) {\n" <>
                        TextFormatting`IndentText["continue;\n"] <>
                     "}\n" <>
                     "n_decays++;\n"
                  ] <>
                  "}\n" <>
                  "const auto multiplet_and_index_pair = " <> modelName <> "_info::get_multiplet_and_index_from_pdg(pid);\n" <>
                  "if (multiplet_and_index_pair.second) {\n" <>
                     TextFormatting`IndentText[
                        "MLPutFunction(link, \"Rule\", 2);\n" <>
                        "MLPutFunction(link, multiplet_and_index_pair.first.c_str(), 1);\n" <>
                        "MLPutInteger(link, multiplet_and_index_pair.second.value());\n"
                     ] <>
                  "}\n" <>
                  "else {\n" <>
                     TextFormatting`IndentText["MLPutRule(link, multiplet_and_index_pair.first.c_str());\n"] <>
                  "}\n" <>
                  "MLPutFunction(link, \"List\", 3);\n" <>
                  "MLPut(link, pid);\n" <>
                  "MLPut(link, decays_list.get_total_width());\n" <>
                  "MLPutFunction(link, \"List\", n_decays);\n\n" <>
                  "for (const auto& decay : decays_list) {\n" <>
                  TextFormatting`IndentText[
                     "if (is_invalid_decay(decays_list, decay)) {\n" <>
                        TextFormatting`IndentText["continue;\n"] <>
                     "}\n" <>
                     PutDecayTableEntry["pid", "decay.second"]
                  ] <> "}\n";

            "auto is_invalid_decay = [&] (const auto& decays_list, const auto& decay) {\n" <>
                  TextFormatting`IndentText[
                     "return !(decays_list.get_total_width() > 0.)\n" <>
                     TextFormatting`IndentText@TextFormatting`IndentText[" || this->get_fd_settings().get(FlexibleDecay_settings::min_br_to_print) > decay.second.get_width()/decays_list.get_total_width();\n"]
                  ] <>
            "};\n\n" <>
            "for (const auto& decays_list : decay_table) {\n" <>
               TextFormatting`IndentText[body] <>
            "}\n"
          ];


PutEffCouplings[modelName_] :=
    Module[{prototype = "", body = "", function = ""},
           prototype = "void put_eff_couplings(MLINK link) const;\n";

           body = "check_spectrum_pointer();\n" <>
                  "auto const& effc = get_normalized_higgs_effc();\n\n" <>
                  "const auto number_of_states = effc.size();\n" <>
                  "MLPutFunction(link, \"List\", 1);\n" <>
                  "MLPutRule(link, " <> modelName <> "_info::model_name);\n" <>
                  "MLPutFunction(link, \"List\", number_of_states);\n\n" <>
                  PutEffCTableEntries[modelName] <> "\n" <>
                  "MLEndPacket(link);\n";

           function = "\n" <> CreateSeparatorLine[] <> "\n\n" <>
                      "void Model_data::put_eff_couplings(MLINK link) const\n{\n" <>
                      TextFormatting`IndentText[body] <> "}\n";
           {prototype, function}
          ];

PutDecays[modelName_] :=
    Module[{prototype = "", body = "", function = ""},
           prototype = "void " <> PutDecaysFunctionName[] <> "(MLINK link) const;\n";

           body = "check_spectrum_pointer();\n" <>
                  "const auto& decays = spectrum->get_decays();\n" <>
                  "const auto& decays_problems = decays.get_problems();\n" <>
                  "for (const auto& s: decays_problems.get_problem_strings()) {\n" <>
                  TextFormatting`IndentText[
                     "put_message(link, \"FS" <> modelName <> "CalculateDecays\", \"error\", s);\n"
                  ] <>
                  "}\n" <>
                  "// an error in the decay calculation leaves the decay table incomplete\n" <>
                  "if (decays_problems.have_problem() &&\n" <>
                  "    !settings.get(Spectrum_generator_settings::force_output)) {\n" <>
                  TextFormatting`IndentText["put_error_output(link);\nreturn;\n"] <>
                  "}\n" <>
                  "const auto& decay_table = decays.get_decay_table();\n" <>
                  "const auto number_of_decays = decay_table.size();\n\n" <>
                  "MLPutFunction(link, \"List\", 1);\n" <>
                  "MLPutRule(link, " <> modelName <> "_info::model_name);\n" <>
                  "MLPutFunction(link, \"List\", number_of_decays);\n\n" <>
                  PutDecayTableEntries[modelName] <> "\n" <>
                  "MLEndPacket(link);\n";

           function = "\n" <> CreateSeparatorLine[] <> "\n\n" <>
                      "void Model_data::" <> PutDecaysFunctionName[] <> "(MLINK link) const\n{\n" <>
                      TextFormatting`IndentText[body] <> "}\n";
           {prototype, function}
          ];

CreateMathLinkDecaysCalculation[modelName_] :=
    "\n" <> CreateSeparatorLine[] <> "\n\n" <> "\
DLLEXPORT int FS" <> modelName <> "CalculateDecays(
   WolframLibraryData /* libData */, MLINK link)
{
   using namespace flexiblesusy::" <> modelName <> "_librarylink;

   if (!check_number_of_args(link, 1, \"FS" <> modelName <> "CalculateDecays\"))
      return LIBRARY_TYPE_ERROR;

   const auto hid = get_handle_from(link);

   try {
      auto& data = find_data(hid);

      if (data.get_model_scale() == 0.) {
         put_message(link,
            \"FS" <> modelName <> "CalculateDecays\", \"warning\",
            \"Renormalization scale is 0.  Did you run \"
            \"FS" <> modelName <> "CalculateSpectrum[]?\");
      }

      {
         Redirect_output crd(link);
         auto settings = data.get_settings();
         auto fdSettings = data.get_fd_settings();
         if (settings.get(flexiblesusy::Spectrum_generator_settings::calculate_sm_masses) == 0 ||
            settings.get(flexiblesusy::Spectrum_generator_settings::calculate_bsm_masses) == 0) {
            put_message(link,
               \"FS" <> modelName <> "CalculateDecays\", \"warning\", \"Need SM and BSM masses. Setting flags FlexibleSUSY[3] = FlexibleSUSY[23] = 1.\");
            settings.set(flexiblesusy::Spectrum_generator_settings::calculate_sm_masses, 1.0);
            settings.set(flexiblesusy::Spectrum_generator_settings::calculate_bsm_masses, 1.0);
            data.set_settings(settings);
            fdSettings.set(flexiblesusy::FlexibleDecay_settings::calculate_normalized_effc, 1.0);
            data.set_fd_settings(fdSettings);
            data.calculate_spectrum();
         }
         data.calculate_model_decays();
      }

      data.put_decays(link);
   } catch (const flexiblesusy::Error& e) {
      put_message(link, \"FS" <> modelName <> "CalculateDecays\", \"error\", e.what());
      put_error_output(link);
   }

   return LIBRARY_NO_ERROR;
}\n";

CalculateNormalizedEffectiveCouplings[modelName_] :=
    "\n" <> CreateSeparatorLine[] <> "\n\n" <> "\
DLLEXPORT int FS" <> modelName <> "CalculateNormalizedEffectiveCouplings(
   WolframLibraryData /* libData */, MLINK link)
{
   using namespace flexiblesusy::" <> modelName <> "_librarylink;

   if (!check_number_of_args(link, 1, \"FS" <> modelName <> "CalculateNormalizedEffectiveCouplings\"))
      return LIBRARY_TYPE_ERROR;

   const auto hid = get_handle_from(link);

   try {
      auto& data = find_data(hid);
      data.calculate_normalized_effc();
      data.put_eff_couplings(link);
   } catch (const flexiblesusy::Error& e) {
      put_message(link, \"FS" <> modelName <> "CalculateNormalizedEffectiveCouplings\", \"error\", e.what());
      put_error_output(link);
   }

   return LIBRARY_NO_ERROR;
}\n";

End[];

EndPackage[];
