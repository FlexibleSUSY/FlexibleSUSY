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

BeginPackage["WriteOut`", {"SARAH`", "TextFormatting`", "CConversion`",
                           "Parameters`", "TreeMasses`",
                           "Utils`"}];

WriteObservable::usage="Prepares SLHA or FLHA output for NPointFunctions observable";
ReplaceInFiles::usage="Replaces tokens in files.";
PrintParameters::usage="Creates parameter printout statements";
PrintInputParameters::usage="Creates input parameter printout statements";
PrintExtraParameters::usage="Creates extra parameter printout statements";
WriteSLHAExtparBlock::usage="";
WriteSLHAImMinparBlock::usage="";
WriteSLHAImExtparBlock::usage="";
WriteSLHAMassBlock::usage="";
WriteSLHAMixingMatricesBlocks::usage="";
WriteSLHAModelParametersBlocks::usage="";
WriteSLHAPhasesBlocks::usage="";
WriteSLHAMinparBlock::usage="";
WriteSLHAInputParameterBlocks::usage="";
WriteExtraSLHAOutputBlock::usage="";
CreateSLHAMassBlockStream::usage="creates ostringstream with masses";
ReadLesHouchesInputParameters::usage="";
ReadLesHouchesOutputParameters::usage="";
ReadLesHouchesPhysicalParameters::usage="";
ConvertMixingsToSLHAConvention::usage="";
ConvertMixingsToHKConvention::usage="";
FixMixingPhasesForSLHA::usage="fixes the arbitrary phases of complex scalar mixing matrices for the SLHA output";
GetDRbarBlockNames::usage="";
GetNumberOfDRbarBlocks::usage="";
ParseCmdLineOptions::usage="";
PrintCmdLineOptions::usage="";
GetGaugeCouplingNormalizationsDecls::usage="";
GetGaugeCouplingNormalizationsDefs::usage="";

CreateSetDecaysInfoBlockPrototypes::usage="";
CreateSetDecaysInfoBlockFunctions::usage="";
CreateSetDecaysPrototypes::usage="";
CreateSetDecaysFunctions::usage="";
CreateFillDecaysDataPrototypes::usage="";
CreateFillDecaysDataFunctions::usage="";

CreateSLHAYukawaDefinition::usage="";
CreateSLHAYukawaGetters::usage="";
ConvertYukawaCouplingsToSLHA::usage="";
CreateSLHAFermionMixingMatricesDef::usage="";
CreateSLHAFermionMixingMatricesGetters::usage=""
CreateSLHATrilinearCouplingDefinition::usage="";
CreateSLHATrilinearCouplingGetters::usage="";
ConvertTrilinearCouplingsToSLHA::usage="";
CreateSLHASoftSquaredMassesDefinition::usage="";
CreateSLHASoftSquaredMassesGetters::usage="";
ConvertSoftSquaredMassesToSLHA::usage="";
ConvertSfermionMixingsToSLHA::usage="converts the sfermion mixing matrices to the super-CKM/PMNS basis of the SLHA output";
GetSLHAFlavourParameters::usage="GetSLHAFlavourParameters[] returns
{{par, {rot1, ...}}, ...}: the model parameters other than the
Yukawa couplings, trilinear couplings and soft-breaking squared masses
of ConvertYukawaCouplingsToSLHA[] etc. whose generation indices are
rotated to the super-CKM/PMNS basis in the SLHA output; rot_k is None
(index not rotated) or {mixing matrix, conjugated?}";
CreateSLHAFlavourParametersDefinition::usage="";
CreateSLHAFlavourParametersGetters::usage="";
ConvertFlavourParametersToSLHA::usage="ConvertFlavourParametersToSLHA[]
returns C++ code that converts the parameters of
GetSLHAFlavourParameters[] to the super-CKM/PMNS basis";
ConvertParametersFromSLHA::usage="ConvertParametersFromSLHA[] returns
C++ code that rotates the parameters with an index in the basis of the
left-handed up-type quarks (Yukawa and trilinear couplings) read from
the super-CKM basis of an SLHA output to the interaction basis in which
the down-type quarks are mass eigenstates (u_L -> V_CKM u_L)";
ConvertSfermionMixingsFromSLHA::usage="ConvertSfermionMixingsFromSLHA[]
returns C++ code that rotates the up-type squark mixing matrix read from
an SLHA output to the basis of ConvertParametersFromSLHA[]";

CalculateCKMMatrix::usage="";
CalculatePMNSMatrix::usage="CalculatePMNSMatrix[massMatrices] returns
C++ code that calculates the PMNS matrix and the SLHA neutrino and
charged lepton mixing matrices in the super-PMNS basis";
HasSLHANeutrinoMixing::usage="True if the model has a 3x3 neutrino
mixing matrix, of which the SLHA output contains the PMNS matrix";
GetSLHARightNeutrinoMixing::usage="{vR}, the 3x3 mixing matrix of the
right-handed Dirac neutrinos in the super-PMNS basis, or {}";

CreateInputBlockName::usage="Creates an SLHA input block name for a
 given SLHA block name";

CreateFormattedSLHABlocks::usage = "";

Begin["`Private`"];

(*
 * @brief Replaces tokens in files.
 *
 * @param files list of two-element lists.  The first entry is the
 * input file and the second entry is the output file.
 *
 * Example:
 *    files = {{"input.hpp", "output.hpp"},
 *             {"input.cpp", "output.cpp"}}
 *
 * @param replacementList list of string replacement rules
 *
 * Example:
 *    replacementList = { "@token@" -> "1+2", "@bar@" -> "2+3" }
 *)
ReplaceInFiles[files_List, replacementList_List] :=
    Module[{cppFileName, cppTemplateFileName, cppFile, modifiedCppFile, f},
          For[f = 1, f <= Length[files], f++,
              cppFileName         = files[[f,1]];
              cppTemplateFileName = files[[f,2]];
              cppFile             = Import[cppFileName, "String"];
              modifiedCppFile     = StringReplace[cppFile, replacementList];
              FSDebugPrint["WriteOut", "writing file ", cppTemplateFileName];
              Export[cppTemplateFileName, modifiedCppFile, "String"];
             ];
          ];

TransposeIfVector[parameter_, CConversion`ArrayType[__]] :=
    SARAH`Tp[parameter];

TransposeIfVector[parameter_, CConversion`VectorType[__]] :=
    SARAH`Tp[parameter];

TransposeIfVector[p:Sign[parameter_], _] :=
    CConversion`ToValidCSymbolString[p];

TransposeIfVector[p:FlexibleSUSY`Phase[parameter_], _] :=
    CConversion`ToValidCSymbolString[p];

TransposeIfVector[parameter_, _] := parameter;

TransposeIfVector[parameter_, CConversion`ArrayType[__], macro_] :=
    SARAH`Tp[macro[parameter]];

TransposeIfVector[parameter_, CConversion`VectorType[__], macro_] :=
    SARAH`Tp[macro[parameter]];

TransposeIfVector[p:Sign[parameter_], type_, macro_] :=
    CConversion`ToValidCSymbolString[macro[p]];

TransposeIfVector[p:FlexibleSUSY`Phase[parameter_], type_, macro_] :=
    CConversion`ToValidCSymbolString[macro[p]];

TransposeIfVector[parameter_, type_, macro_] := macro[parameter];

PrintParameter[Null, streamName_String] := "";

PrintParameter[parameter_, streamName_String] :=
    Module[{parameterName, parameterNameWithoutIndices, expr, type},
           parameterNameWithoutIndices = parameter /.
                                         a_[Susyno`LieGroups`i1,SARAH`i2] :> a;
           parameterName = CConversion`ToValidCSymbolString[parameterNameWithoutIndices];
           type = Parameters`GetType[parameterNameWithoutIndices];
           expr = TransposeIfVector[parameterNameWithoutIndices, type];
           Return[streamName <> " << \"" <> parameterName <> " = \" << " <>
                  CConversion`RValueToCFormString[expr] <> " << '\\n';\n"];
          ];

PrintParameters[parameters_List, streamName_String] :=
    StringJoin[PrintParameter[#, streamName]& /@ parameters];

PrintInputParameter[Null, _] := "";

PrintInputParameter[{parameter_, type_}, streamName_String] :=
    Module[{parameterStr, expr},
           parameterStr = CConversion`ToValidCSymbolString[parameter];
           expr = TransposeIfVector[parameter, type];
           Return[streamName <> " << \"" <> parameterStr <> " = \" << " <>
                  "INPUT(" <> CConversion`RValueToCFormString[expr] <> ") << \", \";\n"];
          ];

PrintInputParameters[parameters_List, streamName_String] :=
    Module[{result = ""},
           (result = result <> PrintInputParameter[#,streamName])& /@ parameters;
           Return[result];
          ];

PrintExtraParameter[{parameter_, type_}, streamName_String, macro_:Global`EXTRAPARAMETER] :=
    Module[{parameterName, parameterNameWithoutIndices, expr},
           parameterNameWithoutIndices = parameter /.
                                         a_[Susyno`LieGroups`i1,SARAH`i2] :> a;
           parameterName = CConversion`ToValidCSymbolString[parameterNameWithoutIndices];
           expr = TransposeIfVector[parameterNameWithoutIndices, type, macro];
           Return[streamName <> " << \"" <> parameterName <> " = \" << " <>
                  CConversion`RValueToCFormString[expr] <> " << '\\n';\n"];
          ];

PrintExtraParameters[parameters_List, streamName_String, macro_:Global`EXTRAPARAMETER] :=
    Module[{result = ""},
           (result = result <> PrintExtraParameter[#,streamName,macro])& /@ parameters;
           Return[result];
          ];

WriteSLHAMass[p:TreeMasses`FSMassMatrix[_,massESSymbols_List,_]] :=
    Module[{massMatrices},
           massMatrices = DeleteDuplicates[TreeMasses`FSMassMatrix[0, #, Null]& /@ massESSymbols];
           StringJoin[WriteSLHAMass /@ massMatrices]
          ];

WriteSLHAMass[massMatrix_TreeMasses`FSMassMatrix] :=
    Module[{result = "", eigenstateName, eigenstateNameStr, massNameStr,
            pdgList, pdg, dim, i},
           eigenstateName = TreeMasses`GetMassEigenstate[massMatrix];
           dim = TreeMasses`GetDimension[eigenstateName];
           pdgList = SARAH`getPDGList[eigenstateName];
           If[Length[pdgList] != dim,
              Print["Error: length of PDG number list != dimension of particle ", eigenstateName];
              Print["       PDG number list = ", pdgList];
              Print["       dimension of particle ", eigenstateName, " = ", dim];
             ];
           If[Length[pdgList] < dim,
              Return[""];
             ];
           If[dim == 1,
              pdg = Abs[pdgList[[1]]];
              If[pdg != 0,
                 eigenstateNameStr = CConversion`RValueToCFormString[eigenstateName];
                 massNameStr = CConversion`RValueToCFormString[FlexibleSUSY`M[eigenstateName]];
                 result = "<< FORMAT_MASS(" <> ToString[pdg] <>
                          ", LOCALPHYSICAL(" <> massNameStr <> "), \"" <> eigenstateNameStr <> "\")\n";
                ];
              ,
              For[i = 1, i <= dim, i++,
                  pdg = Abs[pdgList[[i]]];
                  If[pdg != 0,
                     eigenstateNameStr = CConversion`RValueToCFormString[eigenstateName] <> "(" <> ToString[i] <> ")";
                     massNameStr = CConversion`RValueToCFormString[FlexibleSUSY`M[eigenstateName[i-1]]];
                     result = result <> "<< FORMAT_MASS(" <> ToString[pdg] <>
                              ", LOCALPHYSICAL(" <> massNameStr <> "), \"" <> eigenstateNameStr <> "\")\n";
                    ];
                 ];
             ];
           Return[result];
          ];

CreateSLHAMassBlockStream[massMatrices_List, blockName_String:"MASS", streamName_String:"mass"] :=
    Module[{smMasses, susyMasses,
            smMassesStr = "", susyMassesStr = ""},
           smMasses = Select[massMatrices, (IsSMParticle[TreeMasses`GetMassEigenstate[#]])&];
           (* filter out MW, because MW should always appear in the output *)
           smMasses = Select[smMasses, (TreeMasses`GetMassEigenstate[#] =!= SARAH`VectorW)&];
           susyMasses = Complement[massMatrices, smMasses];
           (smMassesStr = smMassesStr <> WriteSLHAMass[#])& /@ smMasses;
           (susyMassesStr = susyMassesStr <> WriteSLHAMass[#])& /@ susyMasses;
           susyMassesStr = streamName <> " << \"Block " <> blockName <> "\\n\"\n" <>
                           TextFormatting`IndentText[susyMassesStr] <> ";\n\n";
           smMassesStr = "if (write_sm_masses) {\n" <>
                         TextFormatting`IndentText[streamName <> "\n" <>
                             TextFormatting`IndentText[smMassesStr] <> ";"] <>
                         "\n}\n\n";
           "std::ostringstream " <> streamName <> ";\n\n" <> susyMassesStr <> smMassesStr
          ];

WriteSLHAMassBlock[massMatrices_List, blockName_String:"MASS", streamName_String:"mass"] :=
    CreateSLHAMassBlockStream[massMatrices, blockName, streamName] <>
    "slha_io.set_block(" <> streamName <> ");\n";

ConvertToRealInputParameter[parameter_, struct_String] :=
    struct <> CConversion`ToValidCSymbolString[parameter];

ConvertToRealInputParameter[FlexibleSUSY`Phase[parameter_], struct_String] :=
    "Re(" <> struct <> CConversion`ToValidCSymbolString[FlexibleSUSY`Phase[parameter]] <> ")";

WriteParameterTuple[{key_?NumberQ, parameter_}, streamName_String] :=
    Module[{parameterStr},
           parameterStr = CConversion`ToValidCSymbolString[parameter];
           streamName <> " << FORMAT_ELEMENT(" <> ToString[key] <> ", " <>
           ConvertToRealInputParameter[parameter,"input."] <>
           ", \"" <> parameterStr <> "\");\n"
          ];

WriteParameterTuple[expr_, _] :=
    Block[{},
          Print["Error: not a valid {key,parameter} tuple: ", expr];
          ""
         ];

WriteSLHAExtparBlock[{}] := "";

WriteSLHAExtparBlock[extpar_List] :=
    "std::ostringstream extpar;\n\n" <>
    "extpar << \"Block EXTPAR\\n\";\n" <>
    StringJoin[WriteParameterTuple[#, "extpar"]& /@ extpar] <>
    "slha_io.set_block(extpar);\n";

WriteSLHAImMinparBlock[{}] := "";

WriteSLHAImMinparBlock[imminpar_List] :=
    "std::ostringstream imminpar;\n\n" <>
    "imminpar << \"Block IMMINPAR\\n\";\n" <>
    StringJoin[WriteParameterTuple[#, "imminpar"]& /@ imminpar] <>
    "slha_io.set_block(imminpar);\n";

WriteSLHAImExtparBlock[{}] := "";

WriteSLHAImExtparBlock[imextpar_List] :=
    "std::ostringstream imextpar;\n\n" <>
    "imextpar << \"Block IMEXTPAR\\n\";\n" <>
    StringJoin[WriteParameterTuple[#, "imextpar"]& /@ imextpar] <>
    "slha_io.set_block(imextpar);\n";

WriteSLHAMinparBlock[{}] := "";

WriteSLHAMinparBlock[minpar_List] :=
    "std::ostringstream minpar;\n\n" <>
    "minpar << \"Block MINPAR\\n\";\n" <>
    StringJoin[WriteParameterTuple[#, "minpar"]& /@ minpar] <>
    "slha_io.set_block(minpar);\n";

WriteSLHAInputParameterBlocks[{}] := "";

WriteSLHAInputParameterBlocks[pars_List] :=
    Module[{blocks},
           blocks = SortBlocks[pars];
           StringJoin[WriteSLHABlock[#, ""]& /@ blocks]
          ];

GetSLHAMixingMatrices[lesHouchesParameters_List] :=
    DeleteCases[Select[lesHouchesParameters,
                       MemberQ[Parameters`GetOutputParameters[],#[[1]]]&],
                {_,None}];

GetSLHAModelParameters[lesHouchesParameters_List] :=
    DeleteCases[Select[lesHouchesParameters,
                       MemberQ[Parameters`GetModelParameters[],#[[1]]]&],
                {_,None}];

GetSLHAInputParameters[lesHouchesParameters_List] :=
    DeleteCases[Select[lesHouchesParameters,
                       MemberQ[Parameters`GetInputParameters[],#[[1]]]&],
                {_,None}];

GetSLHAPhases[lesHouchesParameters_List] :=
    DeleteCases[Select[lesHouchesParameters,
                       MemberQ[Parameters`GetPhases[],#[[1]]]&],
                {_,None}];

WriteSLHAMatrix[{mixingMatrix_, lesHouchesName_}, head_String, scale_String, setter_String:"set_block"] :=
    Module[{str, strSLHA, lhs, wrapper},
           If[SARAH`getDimParameters[mixingMatrix] === {} ||
              SARAH`getDimParameters[mixingMatrix] === {1},
              Utils`FSFancyWarning[
                 "You are trying to create a SLHA matrix block for ",
                 mixingMatrix, ", which is not a matrix! Please specify ",
                 "a Les Houches index in the SARAH model file."
              ];
           ];
           str = CConversion`ToValidCSymbolString[mixingMatrix];
           (* use SLHA compliant yukawas, trilinears, soft-squared masses *)
           strSLHA = If[mixingMatrix === SARAH`UpYukawa ||
                        mixingMatrix === SARAH`DownYukawa ||
                        mixingMatrix === SARAH`ElectronYukawa ||
                        mixingMatrix === SARAH`TrilinearUp ||
                        mixingMatrix === SARAH`TrilinearDown ||
                        mixingMatrix === SARAH`TrilinearLepton ||
                        mixingMatrix === SARAH`SoftSquark ||
                        mixingMatrix === SARAH`SoftUp ||
                        mixingMatrix === SARAH`SoftDown ||
                        mixingMatrix === SARAH`SoftLeftLepton ||
                        mixingMatrix === SARAH`SoftRightLepton ||
                        MemberQ[First /@ GetSLHAFlavourParameters[], mixingMatrix],
                        str <> "_slha",
                        str
                       ];
           lhs = ToString[lesHouchesName];
           wrapper = If[head == "", strSLHA, head <> "(" <> strSLHA <> ")"];
           (* convert SLHA yukawa vectors to matrix *)
           wrapper = If[mixingMatrix === SARAH`UpYukawa ||
                        mixingMatrix === SARAH`DownYukawa ||
                        mixingMatrix === SARAH`ElectronYukawa,
                        "ToMatrix(" <> wrapper <> ")",
                        wrapper
                       ];
           "slha_io." <> setter <> "(\"" <> lhs <> "\", " <> wrapper <> ", \"" <> str <>
           "\"" <> If[scale != "", ", " <> scale, ""] <> ");\n"
          ];

(* symbols of the mixing matrices with complex elements *)
GetComplexMixingMatrices[massMatrices_List] :=
    Flatten[{TreeMasses`GetMixingMatrixSymbol[#]}& /@
            Select[massMatrices,
                   (TreeMasses`GetMixingMatrixSymbol[#] =!= Null &&
                    !CConversion`IsRealType[TreeMasses`GetMixingMatrixType[#]])&]];

(* imaginary part of a complex mixing matrix, if it can't be made real *)
WriteSLHAMatrixImagPart[{mixingMatrix_, lesHouchesName_}] :=
    "if (has_imaginary_part(LOCALPHYSICAL(" <>
    CConversion`ToValidCSymbolString[mixingMatrix] <> "))) {\n" <>
    TextFormatting`IndentText[
        WriteSLHAMatrix[{mixingMatrix, Symbol["IM" <> ToString[lesHouchesName]]},
                        "LOCALPHYSICAL", "", "set_block_imag"]] <>
    "}\n";

WriteSLHAMixingMatricesBlocks[lesHouchesParameters_List, massMatrices_List:{}] :=
    Module[{result, mixingMatrices, smMix, susyMix, majoranaMix, complexMix,
            smMixStr = "", susyMixStr = "", majoranaMixStr = ""},
           mixingMatrices = GetSLHAMixingMatrices[lesHouchesParameters];
           smMix = Flatten[TreeMasses`FindMixingMatrixSymbolFor /@ SARAH`SMParticles];
           smMix = Select[mixingMatrices, MemberQ[smMix,#[[1]]]&];
           majoranaMix = Flatten[TreeMasses`FindMixingMatrixSymbolFor /@
                                 Select[TreeMasses`GetParticles[], TreeMasses`IsMajoranaFermion]];
           majoranaMix = Select[mixingMatrices, MemberQ[majoranaMix,#[[1]]]&];
           majoranaMix = {#[[1]], Symbol["IM" <> ToString[#[[2]]]]}& /@ majoranaMix;
           susyMix = Complement[mixingMatrices, smMix];
           (smMixStr = smMixStr <> WriteSLHAMatrix[#,"LOCALPHYSICAL",""])& /@ smMix;
           (susyMixStr = susyMixStr <> WriteSLHAMatrix[#,"LOCALPHYSICAL",""])& /@ susyMix;
           (* imaginary parts of the other complex mixing matrices (SLHA2
              IMUSQMIX, IMUMIX, ...), written if they can't be made real *)
           complexMix = GetComplexMixingMatrices[massMatrices];
           (smMixStr = smMixStr <> WriteSLHAMatrixImagPart[#])& /@
               Select[smMix, MemberQ[complexMix, #[[1]]]&];
           (susyMixStr = susyMixStr <> WriteSLHAMatrixImagPart[#])& /@
               Select[susyMix, (MemberQ[complexMix, #[[1]]] &&
                                FreeQ[majoranaMix, #[[1]]])&];
           (* imaginary parts: always with positive masses, otherwise if the
              mixing matrix can't be made real (CP violation) *)
           (majoranaMixStr = majoranaMixStr <>
               "if (print_imaginary_parts_of_majorana_mixings || has_imaginary_part(LOCALPHYSICAL(" <>
               CConversion`ToValidCSymbolString[#[[1]]] <> "))) {\n" <>
               TextFormatting`IndentText[WriteSLHAMatrix[#,"LOCALPHYSICAL","","set_block_imag"]] <>
               "}\n")& /@ majoranaMix;
           result = susyMixStr <> "\n" <>
                    "if (write_sm_mixing_matrics) {\n" <>
                    TextFormatting`IndentText[smMixStr] <> "}\n\n" <>
                    majoranaMixStr;
           Return[result];
          ];

LesHouchesNameToFront[{parameter_, {lh_,idx_}, ___}] :=
    {lh, {parameter, idx}};

LesHouchesNameToFront[{parameter_, lh_, ___}] :=
    {lh, parameter};

SplitRealAndImagPartBlocks[{block_, parameter_?Parameters`IsRealParameter}] := {{block, parameter}};

SplitRealAndImagPartBlocks[{block_, parameter_}] :=
    {{block, Re[parameter]}, {CreateImaginaryPartBlockName[block], Im[parameter]}};

SplitRealAndImagPartBlocks[{block_, tuples_List}] :=
    Module[{complexPars, realPars, result},
           complexPars = Select[tuples, Parameters`IsComplexParameter[#[[1]]]&];
           If[complexPars =!= {},
              realPars = (If[Parameters`IsRealParameter[#[[1]]],
                             {#[[1]], #[[2]]},
                             {Re[#[[1]]], #[[2]]}])& /@ tuples;
              complexPars = {Im[#[[1]]], #[[2]]}& /@ complexPars;
              result = {{block, realPars},
                        {CreateImaginaryPartBlockName[block], complexPars}};,
              result = {{block, tuples}};
             ];
           result
          ];

SplitRealAndImagPartBlocks[{block_, {parameter_ /; Head[parameter] =!= List}}] :=
    If[Parameters`IsRealParameter[parameter],
       {{block, {parameter}}},
       {{block, {Re[parameter]}}, {CreateImaginaryPartBlockName[block], {Im[parameter]}}}
      ];

SortBlocks[{}] := {};

SortBlocks[modelParameters_List] :=
    Module[{reformed, allBlocks, collected},
           reformed = LesHouchesNameToFront /@ modelParameters;
           allBlocks = DeleteDuplicates[Transpose[reformed][[1]]];
           collected = {#, Cases[reformed, {#, a_} :> a]}& /@ allBlocks;
           Flatten[SplitRealAndImagPartBlocks /@ collected, 1]
          ];

SetAttributes[WriteSLHABlockEntry, HoldFirst];

WriteSLHABlockEntry[blockName_, {Hold[par_], idx___}, comment_String:""] :=
    Module[{parStr, commentStr},
           parStr = ToString[Unevaluated[par]];
           commentStr = If[comment == "", parStr, comment];
           parStr = StringReplace[parStr,
                                  {RegularExpression["\\bSUSYScale\\b"] -> "SCALES(SUSYScale)",
                                   RegularExpression["\\bHighScale\\b"] -> "SCALES(HighScale)",
                                   RegularExpression["\\bLowScale\\b"]  -> "SCALES(LowScale)"}
                                 ];
           WriteSLHABlockEntry[blockName, {parStr, idx}, commentStr]
          ];

ClearAttributes[WriteSLHABlockEntry, HoldFirst];

$writeSLHACurrentObservable;

Module[{npfFiles, npfObservables, npfPattern, executedAlready},
WriteSLHABlockEntry[blockName_, {par_?Observables`IsObservable, idx___}, comment_String:""] :=
Module[{},
   If[executedAlready =!= True,
      npfFiles = Utils`DynamicInclude@FlexibleSUSY`$observablesWildcard@"WriteOut.m";
      npfObservables = StringSplit[npfFiles, $PathnameSeparator][[All, -2]];
      npfPattern = Alternatives@@(ToExpression["_FlexibleSUSYObservable`"<>#]&/@npfObservables);
      executedAlready = True;
   ];
   $writeSLHACurrentObservable = par;
   Switch[par,
         FlexibleSUSYObservable`AMM[_],
             WriteSLHABlockEntry[blockName,
                                 {"OBSERVABLES." <> Observables`GetObservableName[par], idx},
                                 Observables`GetObservableDescription@par],
         FlexibleSUSYObservable`AMMUncertainty[_],
             WriteSLHABlockEntry[blockName,
                                 {"OBSERVABLES." <> Observables`GetObservableName[par], idx},
                                 Observables`GetObservableDescription@par],
         FlexibleSUSYObservable`aMuonGM2Calc,
             WriteSLHABlockEntry[blockName,
                                 {"OBSERVABLES.a_muon_gm2calc", idx},
                                 "Delta(g-2)_muon/2 GM2Calc"],
         FlexibleSUSYObservable`aMuonGM2CalcUncertainty,
             WriteSLHABlockEntry[blockName,
                                 {"OBSERVABLES.a_muon_gm2calc_uncertainty", idx},
                                 "Delta(g-2)_muon/2 GM2Calc uncertainty"],
         FlexibleSUSYObservable`EDM[_],
             WriteSLHABlockEntry[blockName,
                                 {"OBSERVABLES." <> Observables`GetObservableName[par], idx},
                                 Observables`GetObservableDescription@par],
         FlexibleSUSYObservable`bsgamma,
             WriteSLHABlockEntry[blockName,
                                 {"OBSERVABLES.b_to_s_gamma", idx},
                                 "Re(C7) for b -> s gamma"],
         npfPattern,
             WriteSLHABlockEntry[blockName,
                                 {WriteObservable[blockName, par], idx},
                                 Observables`GetObservableDescription@par],
         _,
             WriteSLHABlockEntry[blockName, {"", idx}, ""]
   ]
];];

WriteSLHABlockEntry::errType = "Currently type `1` is not supported.";
WriteSLHABlockEntry["FWCOEF"|"IMFWCOEF", {flha_List, _}, _] :=
Module[{obstype, maxlength, numbered},
   obstype = Observables`GetObservableType@$writeSLHACurrentObservable;
   Switch[obstype,
      _CConversion`ArrayType,
         maxlength = obstype[[2]],
      _,
         Utils`AssertOrQuit[False, WriteSLHABlockEntry::errType, obstype]
   ];
   numbered = MapIndexed[
      StringReplace["      << FORMAT_WILSON_COEFFICIENTS(" <> #1 <> ")\n",
      ")," -> "(" <> ToString[maxlength - Length@flha + First@#2 - 1] <> ")),"]&,
      flha
   ];
   numbered = StringReplace[numbered,
      "COEFFICIENTS(" ~~ Shortest[x__] ~~ "," :> "COEFFICIENTS(\"" <> StringTrim@x <> "\","
   ];
   numbered = StringReplace[numbered,
      "\"," ~~ Shortest[x__] ~~ "," :> "\", \"" <> StringTrim@x <> "\","
   ];
   numbered
];

WriteSLHABlockEntry[blockName_, {par_, idx1_?NumberQ, idx2_?NumberQ, idx3_?NumberQ}, comment_String:""] :=
    Module[{parStr, parVal, idx1Str, idx2Str, idx3Str, commentStr},
           parStr = CConversion`RValueToCFormString[Parameters`IncreaseIndexLiterals[par]];
           parVal = CConversion`RValueToCFormString[Parameters`WrapPreprocessorMacroAround[par]];
           idx1Str = ToString[idx1];
           idx2Str = ToString[idx2];
           idx3Str = ToString[idx3];
           commentStr = If[comment == "", parStr, comment];
           (* result *)
           "      << FORMAT_RANK_THREE_TENSOR(" <> idx1Str <> ", " <> idx2Str <> ", "
           <> idx3Str <> ", (" <> parVal <> "), \"" <> commentStr <> "\")" <> "\n"
          ];

WriteSLHABlockEntry[blockName_, {par_, idx1_?NumberQ, idx2_?NumberQ}, comment_String:""] :=
    Module[{parStr, parVal, idx1Str, idx2Str, commentStr},
           parStr = CConversion`RValueToCFormString[Parameters`IncreaseIndexLiterals[par]];
           parVal = CConversion`RValueToCFormString[Parameters`WrapPreprocessorMacroAround[par]];
           idx1Str = ToString[idx1];
           idx2Str = ToString[idx2];
           commentStr = If[comment == "", parStr, comment];
           (* result *)
           "      << FORMAT_MIXING_MATRIX(" <> idx1Str <> ", " <> idx2Str <>
           ", (" <> parVal <> "), \"" <> commentStr <> "\")" <> "\n"
          ];

WriteSLHABlockEntry[blockName_, {par_, pdg_?NumberQ}, comment_String:""] :=
    Module[{parStr, parVal, pdgStr, commentStr},
           parStr = CConversion`RValueToCFormString[Parameters`IncreaseIndexLiterals[par]];
           parVal = CConversion`RValueToCFormString[Parameters`WrapPreprocessorMacroAround[par]];
           (* print unnormalized gauge couplings *)
           If[ToUpperCase[blockName] == "GAUGE" &&
              Parameters`IsGaugeCoupling[par] &&
              Parameters`GetGUTNormalization[par] =!= 1,
              parVal = parVal <> " * " <>
                       CConversion`RValueToCFormString[
                           Parameters`GetGUTNormalization[par]];
              parStr = CConversion`RValueToCFormString[par] <> " * " <>
                       CConversion`RValueToCFormString[
                           Parameters`GetGUTNormalization[par]];
             ];
           pdgStr = ToString[pdg];
           commentStr = If[comment == "", parStr, comment];
           (* result *)
           "      << FORMAT_ELEMENT(" <> pdgStr <> ", (" <> parVal <>
           "), \"" <> commentStr <> "\")" <> "\n"
          ];

WriteSLHABlockEntry[_, {par_}, comment_String:""] :=
    Module[{parStr, parVal, commentStr},
           parStr = CConversion`RValueToCFormString[Parameters`IncreaseIndexLiterals[par]];
           parVal = CConversion`RValueToCFormString[Parameters`WrapPreprocessorMacroAround[par]];
           commentStr = If[comment == "", parStr, comment];
           (* result *)
           "      << FORMAT_NUMBER((" <> parVal <> "), \"" <> commentStr <> "\")\n"
          ];

WriteSLHABlockEntry[tuple___] :=
    Block[{},
          Print["WriteSLHABlockEntry: Error: malformed entry ", tuple];
          ""
         ];

WriteSLHABlock[{blockName_, tuples_List}, scale_String:"model.get_scale()"] :=
    Module[{blockNameStr},
           blockNameStr = ToString[blockName];
           "{\n" <>
           TextFormatting`IndentText[
               "std::ostringstream block;\n" <>
               "block << \"Block " <> blockNameStr <>
               If[scale != "",
                  " Q= \" << FORMAT_SCALE(" <> scale <> ")",
                  "\""
                 ] <>
               " << '\\n'\n" <>
               StringJoin[WriteSLHABlockEntry[blockNameStr, #]& /@ tuples] <> ";\n" <>
               "slha_io.set_block(block);\n"
           ] <>
           "}\n"
          ];

WriteSLHABlock[{blockName_, Re[parameter_]}, scale_String:"model.get_scale()"] :=
    WriteSLHABlock[{blockName, parameter}, scale];

WriteSLHABlock[{blockName_, Im[parameter_]}, scale_String:"model.get_scale()"] :=
    WriteSLHAMatrix[{parameter, blockName}, ToString[Parameters`FindMacro[parameter]], scale, "set_block_imag"];

WriteSLHABlock[{blockName_, parameter_}, scale_String:"model.get_scale()"] :=
    WriteSLHAMatrix[{parameter, blockName}, ToString[Parameters`FindMacro[parameter]], scale];

WriteSLHABlock[{blockName_, {parameter_ /; Head[parameter] =!= List}}, scale_String:"model.get_scale()"] :=
    WriteSLHABlock[{blockName, parameter}, scale];

WriteSLHAModelParametersBlocks[lesHouchesParameters_List] :=
    Module[{modelParameters, blocks},
           modelParameters = GetSLHAModelParameters[lesHouchesParameters];
           blocks = SortBlocks[modelParameters];
           StringJoin[WriteSLHABlock /@ blocks]
          ];

WriteSLHAPhasesBlocks[lesHouchesParameters_List] :=
    Module[{phases, blocks},
           phases = GetSLHAPhases[lesHouchesParameters];
           blocks = SortBlocks[phases];
           StringJoin[WriteSLHABlock /@ blocks]
          ];

GetExtraSLHAOutputBlockScale[scale_ /; scale === FlexibleSUSY`NoScale] := "";

GetExtraSLHAOutputBlockScale[scale_ /; scale === FlexibleSUSY`CurrentScale] := "model.get_scale()";

GetExtraSLHAOutputBlockScale[scale_?NumericQ] := ToString[scale];

GetExtraSLHAOutputBlockScale[scale_] :=
    Module[{result, scaleStr},
           scaleStr = CConversion`RValueToCFormString[
               Parameters`WrapPreprocessorMacroAround[Parameters`DecreaseIndexLiterals[scale]]];
           StringReplace[scaleStr, "CurrentScale" -> "model.get_scale()"]
          ];

WriteExtraSLHAOutputBlock[outputBlocks_List] :=
    Module[{result = "", reformed, ReformeBlocks},
           ReformeBlocks[{block_, tuples_List}] := {{block, ReformeBlocks /@ tuples}, "model.get_scale()"};
           ReformeBlocks[{block_, scale_, tuples_List}] := {{block, ReformeBlocks /@ tuples},
                                                            GetExtraSLHAOutputBlockScale[scale]};
           ReformeBlocks[{expr_}]               := {expr};
           ReformeBlocks[{idx_, expr_}]         := {expr, idx};
           ReformeBlocks[{idx1_, idx2_, expr_}] := {expr, idx1, idx2};
           reformed = ReformeBlocks /@ outputBlocks;
           (
              result = result
                 <> If[Or[First[#[[1]]] === FlexibleSUSY`FlexibleSUSYLowEnergy,
                          First[#[[1]]] === FlexibleSUSY`FWCOEF,
                          First[#[[1]]] === FlexibleSUSY`IMFWCOEF],
                       "if (spectrum_generator_settings.get(Spectrum_generator_settings::calculate_observables)) {\n"
                       <> TextFormatting`IndentText[WriteSLHABlock[#[[1]], #[[2]]]]
                       <> "}\n",
                       WriteSLHABlock[#[[1]], #[[2]]]
                    ]
           )& /@ reformed;
           result
          ];

ReadSLHAInputBlock[{parameter_, {blockName_, pdg_?NumberQ}}] :=
    Module[{result, blockNameStr, parmStr, pdgStr},
           blockNameStr = ToString[blockName];
           parmStr = CConversion`ToValidCSymbolString[parameter];
           pdgStr = ToString[pdg];
           result = "input." <> parmStr <>
                    " = slha_io.read_entry(\"" <> blockNameStr <> "\", " <>
                    pdgStr <> ");\n";
           Return[result];
          ];

ReadSLHAInputBlock[{parameter_, blockName_}] :=
    Module[{paramStr, blockNameStr},
           paramStr = CConversion`ToValidCSymbolString[parameter];
           blockNameStr = ToString[blockName];
           "slha_io.read_block(\"" <> blockNameStr <> "\", input." <>
           paramStr <> ");\n"
          ];

CreateInputBlockName[{blockName_, pdg_?NumberQ}] :=
    {ToString[blockName] <> "IN", pdg};

CreateInputBlockName[blockName_] :=
    ToString[blockName] <> "IN";

CreateImaginaryPartBlockName[blockName_] :=
    "IM" <> ToString[blockName];

ReadLesHouchesInputParameters[slhaInputParameters_List] :=
    Module[{result = ""},
           (result = result <> ReadSLHAInputBlock[#])& /@ slhaInputParameters;
           Return[result];
          ];

ReadSLHAOutputBlock[{parameter_, {blockName_String, pdg_?NumberQ}}] :=
    Module[{result, parmStr, pdgStr, gutNorm = ""},
           parmStr = CConversion`ToValidCSymbolString[parameter];
           pdgStr = ToString[pdg];
           If[ToUpperCase[blockName] == "GAUGE" &&
              Parameters`IsGaugeCoupling[parameter] &&
              Parameters`GetGUTNormalization[parameter] =!= 1,
              gutNorm = " * " <> CConversion`RValueToCFormString[
                  1/Parameters`GetGUTNormalization[parameter]];
             ];
           (* complex parameter: real part from the block, imaginary part
              from IM<block>, as written by WriteSLHAModelParametersBlocks *)
           result = If[Parameters`IsRealParameter[parameter],
                       "model.set_" <> parmStr <>
                       "(slha_io.read_entry(\"" <> blockName <> "\", " <>
                       pdgStr <> ")" <> gutNorm <> ");\n",
                       "model.set_" <> parmStr <>
                       "(slha_io.read_complex_entry(\"" <> blockName <> "\", \"" <>
                       CreateImaginaryPartBlockName[blockName] <> "\", " <>
                       pdgStr <> ")" <> gutNorm <> ");\n"
                      ];
           Return[result];
          ];

ReadSLHAOutputBlock[{parameter_, {blockName_Symbol, pdg_?NumberQ}}] :=
    ReadSLHAOutputBlock[{parameter, {ToString[blockName], pdg}}];

ReadSLHAOutputBlock[{parameter_, {blockName_, pdg_?NumberQ}}] :=
    Block[{},
          Utils`FSFancyWarning[
             "SLHA block name is not a symbol: ", blockName,
             " I'm using: ", CConversion`RValueToCFormString[blockName]
          ];
          ReadSLHAOutputBlock[{parameter, {CConversion`RValueToCFormString[blockName], pdg}}]
         ];

ReadSLHAOutputBlock[{parameter_, blockName_Symbol}] :=
    Module[{type, typeStr, paramStr, blockNameStr, imBlockNameStr},
           type = Parameters`GetType[parameter];
           typeStr = CConversion`CreateCType[type];
           paramStr = CConversion`ToValidCSymbolString[parameter];
           blockNameStr = ToString[blockName];
           imBlockNameStr = CreateImaginaryPartBlockName[blockName];
           Which[
               Parameters`IsRealParameter[parameter],
               "{\n" <> IndentText[
                   typeStr <> " " <> paramStr <> ";\n" <>
                   "slha_io.read_block(\"" <> blockNameStr <> "\", " <>
                   paramStr <> ");\n" <>
                   "model.set_" <> paramStr <> "(" <> paramStr <> ");"] <> "\n" <>
               "}\n",
               (* complex scalar: real and imaginary part in the two blocks *)
               MatchQ[type, CConversion`ScalarType[_]],
               "{\n" <> IndentText[
                   "double re_" <> paramStr <> " = 0., im_" <> paramStr <> " = 0.;\n" <>
                   "slha_io.read_block(\"" <> blockNameStr <> "\", re_" <>
                   paramStr <> ");\n" <>
                   "slha_io.read_block(\"" <> imBlockNameStr <> "\", im_" <>
                   paramStr <> ");\n" <>
                   "model.set_" <> paramStr <> "(std::complex<double>(re_" <>
                   paramStr <> ", im_" <> paramStr <> "));"] <> "\n" <>
               "}\n",
               True,
               "{\n" <> IndentText[
                   typeStr <> " " <> paramStr <> ";\n" <>
                   "slha_io.read_block(\"" <> blockNameStr <> "\", " <>
                   paramStr <> ");\n" <>
                   "slha_io.read_block_imag(\"" <> imBlockNameStr <> "\", " <>
                   paramStr <> ");\n" <>
                   "model.set_" <> paramStr <> "(" <> paramStr <> ");"] <> "\n" <>
               "}\n"
           ]
          ];

ReadSLHAPhysicalMixingMatrixBlock[{parameter_, blockName_}, struct_String:"PHYSICAL", defMacro_String:"DEFINE_PHYSICAL_PARAMETER", complexMixingMatrices_List:{}] :=
    Module[{paramStr, blockNameStr, readImagPart = ""},
           paramStr = CConversion`ToValidCSymbolString[parameter];
           blockNameStr = ToString[blockName];
           (* imaginary part of a complex mixing matrix, as written by
              WriteSLHAMixingMatricesBlocks (missing if it is real) *)
           If[MemberQ[complexMixingMatrices, parameter],
              readImagPart = "slha_io.read_block_imag(\"" <>
                             CreateImaginaryPartBlockName[blockName] <> "\", " <>
                             paramStr <> ");\n";
             ];
           "{\n" <> IndentText[
               defMacro <> "(" <> paramStr <> ");\n" <>
               "slha_io.read_block(\"" <> blockNameStr <> "\", " <>
               paramStr <> ");\n" <> readImagPart <>
               struct <> "(" <> paramStr <> ") = " <> paramStr <> ";"] <> "\n" <>
           "}\n"
          ];

ReadSLHAPhysicalMass[particle_,struct_String:"PHYSICAL"] :=
    Module[{result = "", mass, massStr, dim, pdgList, pdg, pdgStr, i},
           mass = FlexibleSUSY`M[particle];
           massStr = CConversion`ToValidCSymbolString[mass];
           dim = TreeMasses`GetDimension[particle];
           pdgList = SARAH`getPDGList[particle];
           If[Head[pdgList] =!= List || Length[pdgList] < dim,
              Return[""];
             ];
           If[dim == 1,
              pdg = Abs[pdgList[[1]]];
              pdgStr = ToString[pdg];
              If[pdg != 0,
                 result = struct <> "(" <> massStr <>
                          ") = slha_io.read_entry(\"MASS\", " <> pdgStr <> ");\n";
                ];
              ,
              For[i = 1, i <= dim, i++,
                  pdg = Abs[pdgList[[i]]];
                  pdgStr = ToString[pdg];
                  If[pdg != 0,
                     result = result <>
                              struct <> "(" <> massStr <> ")(" <> ToString[i-1] <>
                              ") = slha_io.read_entry(\"MASS\", " <> pdgStr <> ");\n";
                    ];
                 ];
             ];
           Return[result];
          ];

ReadSLHAPhysicalMassBlock[struct_String:"PHYSICAL"] :=
    Module[{result = "", particles},
           particles = TreeMasses`GetParticles[];
           (result = result <> ReadSLHAPhysicalMass[#,struct])& /@ particles;
           Return[result];
          ];

ReadLesHouchesOutputParameters[lesHouchesParameters_List] :=
    Module[{result = "", modelParameters},
           modelParameters = GetSLHAModelParameters[lesHouchesParameters];
           (result = result <> ReadSLHAOutputBlock[#])& /@ modelParameters;
           Return[result];
          ];

ReadLesHouchesPhysicalParameters[lesHouchesParameters_List, struct_String:"PHYSICAL", defMacro_String:"DEFINE_PHYSICAL_PARAMETER", massMatrices_List:{}] :=
    Module[{result = "", physicalParameters, complexMix},
           physicalParameters = GetSLHAMixingMatrices[lesHouchesParameters];
           complexMix = GetComplexMixingMatrices[massMatrices];
           (result = result <> ReadSLHAPhysicalMixingMatrixBlock[#,struct,defMacro,complexMix])& /@ physicalParameters;
           result = result <> "\n" <> ReadSLHAPhysicalMassBlock[struct];
           Return[result];
          ];

GetDRbarBlocks[lesHouchesParameters_List] :=
    Module[{modelParameters},
           modelParameters = GetSLHAModelParameters[lesHouchesParameters];
           DeleteDuplicates[Cases[modelParameters, {_, blockName_Symbol} | {_, {blockName_Symbol, _?NumberQ}} :> blockName]]
          ];

GetDRbarBlockNames[lesHouchesParameters_List] :=
    Module[{blocks, transformer},
           blocks = GetDRbarBlocks[lesHouchesParameters];
           transformer = ("\"" <> ToString[#] <> "\"")&;
           "{ " <> Utils`StringJoinWithSeparator[blocks, ", ", transformer] <> " }"
          ];

GetNumberOfDRbarBlocks[lesHouchesParameters_List] := Length[GetDRbarBlocks[lesHouchesParameters]];

ConvertMixingsToSLHAConvention[massMatrices_List] :=
    ConvertMixingsToConvention[massMatrices, "slha"];

ConvertMixingsToHKConvention[massMatrices_List] :=
    ConvertMixingsToConvention[massMatrices, "hk"];

ConvertMixingsToConvention[massMatrices_List, convention_String] :=
    Module[{result = "", i,
            eigenstateName, mixingMatrixSym,
            eigenstateNameStr, mixingMatrixSymStr},
           For[i = 1, i <= Length[massMatrices], i++,
               eigenstateName = TreeMasses`GetMassEigenstate[massMatrices[[i]]];
               mixingMatrixSym = TreeMasses`GetMixingMatrixSymbol[massMatrices[[i]]];
               If[IsMajoranaFermion[eigenstateName] && mixingMatrixSym =!= Null,
                  eigenstateNameStr  = CConversion`ToValidCSymbolString[FlexibleSUSY`M[eigenstateName]];
                  mixingMatrixSymStr = CConversion`ToValidCSymbolString[mixingMatrixSym];
                  result = result <>
                           "convert_symmetric_fermion_mixings_to_" <> convention <> "(LOCALPHYSICAL(" <>
                           eigenstateNameStr <> "), LOCALPHYSICAL(" <>
                           mixingMatrixSymStr <> "));\n";
                 ];
              ];
           Return[result];
          ];

(* fixes the arbitrary phases of the complex scalar mixing matrices for
   the SLHA output, independent of the sign convention of the Majorana
   fermion masses.  The Dirac fermion mixings need no rephasing: the SVD
   gives real matrices without CP violation. *)
FixMixingPhasesForSLHA[massMatrices_List] :=
    StringJoin[FixMixingPhaseForSLHA /@ massMatrices];

FixMixingPhaseForSLHA[massMatrix_] :=
    Module[{eigenstate, mix},
           eigenstate = TreeMasses`GetMassEigenstate[massMatrix];
           mix = TreeMasses`GetMixingMatrixSymbol[massMatrix];
           Which[
               mix === Null || CConversion`IsRealType[TreeMasses`GetMixingMatrixType[massMatrix]],
               "",
               TreeMasses`IsScalar[eigenstate] && Head[mix] === Symbol,
               "convert_scalar_mixings_to_slha(LOCALPHYSICAL(" <>
               CConversion`ToValidCSymbolString[mix] <> "));\n",
               True,
               ""
           ]
          ];

ParseCmdLineOption[{parameter_, CConversion`ScalarType[CConversion`realScalarCType | CConversion`integerScalarCType]}] :=
    Module[{parameterStr},
           parameterStr = CConversion`ToValidCSymbolString[parameter];
           "\
if(Command_line_options::get_parameter_value(option, \"--" <> parameterStr <> "=\", input." <> parameterStr <>"))
   continue;

"
          ];

ParseCmdLineOption[_] := "";

ParseCmdLineOptions[inputParameters_List] :=
    StringJoin[ParseCmdLineOption /@ inputParameters];

PrintCmdLineOption[{parameter_, CConversion`ScalarType[CConversion`realScalarCType | CConversion`integerScalarCType]}] :=
    "\"  --" <> ToValidCSymbolString[parameter] <> "=<value>\\n\"\n";

PrintCmdLineOption[_] := "";

PrintCmdLineOptions[inputParameters_List] :=
    StringJoin[PrintCmdLineOption /@ inputParameters];

(* SLHA CKM conversion *)

GetYukawas[] :=
    Select[{SARAH`UpYukawa, SARAH`DownYukawa, SARAH`ElectronYukawa},
           MemberQ[Parameters`GetModelParameters[],#]&];

GetFermionMixingMatrices[] :=
    Join[
        Select[{SARAH`DownMatrixL, SARAH`UpMatrixL,
                SARAH`DownMatrixR, SARAH`UpMatrixR,
                SARAH`ElectronMatrixL, SARAH`ElectronMatrixR,
                SARAH`NeutrinoMM},
               MemberQ[Parameters`GetOutputParameters[],#]&],
        GetSLHARightNeutrinoMixing[]];

GetMixingMatricesFor[yuk_] :=
    Switch[yuk,
           SARAH`UpYukawa       , {SARAH`UpMatrixL      , SARAH`UpMatrixR      },
           SARAH`DownYukawa     , {SARAH`DownMatrixL    , SARAH`DownMatrixR    },
           SARAH`ElectronYukawa , {SARAH`ElectronMatrixL, SARAH`ElectronMatrixR},
           SARAH`TrilinearUp    , {SARAH`UpMatrixL      , SARAH`UpMatrixR      },
           SARAH`TrilinearDown  , {SARAH`DownMatrixL    , SARAH`DownMatrixR    },
           SARAH`TrilinearLepton, {SARAH`ElectronMatrixL, SARAH`ElectronMatrixR},
           SARAH`SoftSquark     , {SARAH`DownMatrixL    , SARAH`DownMatrixR    },
           SARAH`SoftUp         , {SARAH`UpMatrixL      , SARAH`UpMatrixR      },
           SARAH`SoftDown       , {SARAH`DownMatrixL    , SARAH`DownMatrixR    },
           SARAH`SoftLeftLepton , {SARAH`ElectronMatrixL, SARAH`ElectronMatrixR},
           SARAH`SoftRightLepton, {SARAH`ElectronMatrixL, SARAH`ElectronMatrixR}
          ];

IsLeftHanded[c_] :=
    Switch[c,
           SARAH`SoftSquark     , True,
           SARAH`SoftUp         , False,
           SARAH`SoftDown       , False,
           SARAH`SoftLeftLepton , True,
           SARAH`SoftRightLepton, False
          ];

GetTrilinearCouplings[] :=
    Select[{SARAH`TrilinearUp, SARAH`TrilinearDown, SARAH`TrilinearLepton},
           MemberQ[Parameters`GetModelParameters[],#]&];

GetSoftSquaredMasses[] :=
    Select[{SARAH`SoftSquark, SARAH`SoftUp, SARAH`SoftDown,
            SARAH`SoftLeftLepton, SARAH`SoftRightLepton},
           MemberQ[Parameters`GetModelParameters[],#]&];

(* SLHA Yukawa couplings *)

CreateSLHAYukawaName[yuk_] :=
    CConversion`ToValidCSymbolString[yuk] <> "_slha";

GetSLHAYukawaType[yuk_] :=
    CConversion`ArrayType[CConversion`realScalarCType,
                          SARAH`getDimParameters[yuk][[1]]];

CreateSLHAFermionMixingMatrixName[m_] :=
    CConversion`ToValidCSymbolString[m] <> "_slha";

GetSLHAFermionMixingMatrixType[m_] :=
    CConversion`MatrixType[CConversion`complexScalarCType,
                           SARAH`getDimParameters[m][[1]],
                           SARAH`getDimParameters[m][[2]]];

CreateSLHATrilinearCouplingName[c_] :=
    CConversion`ToValidCSymbolString[c] <> "_slha";

GetSLHATrilinearCouplingType[c_] :=
    Parameters`GetType[c];

CreateSLHASoftSquaredMassName[c_] :=
    CConversion`ToValidCSymbolString[c] <> "_slha";

GetSLHASoftSquaredMassType[c_] :=
    Parameters`GetType[c];

CreateSLHAYukawaDefinition[] :=
    StringJoin[Parameters`CreateParameterDefinitionAndDefaultInitialize[
        {CreateSLHAYukawaName[#], GetSLHAYukawaType[#]}
    ]& /@ GetYukawas[]];

CreateSLHAYukawaGetters[] :=
    Module[{result = "", yuks},
           yuks = GetYukawas[];
           Block[{},
              result = result <>
                       CConversion`CreateInlineGetters[
                           CreateSLHAYukawaName[#], CreateSLHAYukawaName[#], GetSLHAYukawaType[#]
                       ];
           ]& /@ yuks;
           result
          ];

ParametersHaveSameDimension[pars_List] :=
    CConversion`HaveSameDimension[Parameters`GetType /@ pars];

ConvertYukawaCouplingsToSLHA[] :=
    Module[{result = "", yuks},
           yuks = GetYukawas[];
           Module[{dim, vL, vR},
                  dim = SARAH`getDimParameters[#][[1]];
                  {vL, vR} = GetMixingMatricesFor[#];
                  If[Parameters`IsOutputParameter[{vL, vR}] &&
                     ParametersHaveSameDimension[{vL, vR, #}],
                     result = result <>
                              "fs_svd(MODELPARAMETER(" <> CConversion`ToValidCSymbolString[#] <> "), " <>
                                      CreateSLHAYukawaName[#] <> ", " <>
                                      CreateSLHAFermionMixingMatrixName[vR] <> ", " <>
                                      CreateSLHAFermionMixingMatrixName[vL] <> ");\n";
                     ,
                     Utils`FSFancyWarning[
                        "Cannot convert Yukawa coupling ", #,
                        " to SLHA, because ", {vL,vR}, " are not",
                        " defined or have incompatible dimension."
                     ];
                     result = result <>
                              CreateSLHAYukawaName[#] <> " = MODELPARAMETER(" <>
                              CConversion`ToValidCSymbolString[#] <> ").diagonal().real();\n";
                    ];
           ]& /@ yuks;
           result
          ];

(* SLHA fermion mixing matrices *)

CreateSLHAFermionMixingMatricesDef[] :=
    StringJoin[Parameters`CreateParameterDefinitionAndDefaultInitialize[
        {CreateSLHAFermionMixingMatrixName[#], GetSLHAFermionMixingMatrixType[#]}
    ]& /@ GetFermionMixingMatrices[]];

CreateSLHATrilinearCouplingDefinition[] :=
    StringJoin[Parameters`CreateParameterDefinitionAndDefaultInitialize[
        {CreateSLHATrilinearCouplingName[#], GetSLHATrilinearCouplingType[#]}
    ]& /@ GetTrilinearCouplings[]];

CreateSLHATrilinearCouplingGetters[] :=
    Module[{result = "", tril},
           tril = GetTrilinearCouplings[];
           Block[{},
              result = result <>
                       CConversion`CreateInlineGetters[
                           CreateSLHATrilinearCouplingName[#], CreateSLHATrilinearCouplingName[#], GetSLHATrilinearCouplingType[#]
                       ];
           ]& /@ tril;
           result
          ];

ConvertTrilinearCouplingsToSLHA[] :=
    Module[{result = "", tril},
           tril = GetTrilinearCouplings[];
           Module[{vL, vR},
                  {vL, vR} = GetMixingMatricesFor[#];
                  If[Parameters`IsOutputParameter[{vL, vR}] &&
                     ParametersHaveSameDimension[{vL, vR, #}],
                     result = result <>
                              CreateSLHATrilinearCouplingName[#] <> " = " <>
                              CConversion`CastTo[
                                  CreateSLHAFermionMixingMatrixName[vR] <> ".conjugate() * " <>
                                  "MODELPARAMETER(" <>
                                  CConversion`ToValidCSymbolString[#] <> ") * " <>
                                  CreateSLHAFermionMixingMatrixName[vL] <> ".adjoint()",
                                  GetSLHATrilinearCouplingType[#]
                              ] <> ";\n";
                     ,
                     Utils`FSFancyWarning[
                        "Cannot convert Trilinear coupling ", #,
                        " to SLHA, because ", {vL,vR}, " are not",
                        " defined or have incompatible dimension."
                     ];
                     result = result <>
                              CreateSLHATrilinearCouplingName[#] <> " = " <>
                              CConversion`CastTo[
                                  "MODELPARAMETER(" <> CConversion`ToValidCSymbolString[#] <> ")",
                                  GetSLHATrilinearCouplingType[#]
                              ] <> ";\n";
                    ];
           ]& /@ tril;
           result
          ];

CreateSLHAFermionMixingMatricesGetters[] :=
    Module[{result = "", mix},
           mix = GetFermionMixingMatrices[];
           Block[{},
              result = result <>
                       CConversion`CreateInlineGetters[
                           CreateSLHAFermionMixingMatrixName[#], CreateSLHAFermionMixingMatrixName[#], GetSLHAFermionMixingMatrixType[#]
                       ];
           ]& /@ mix;
           result
          ];

CreateSLHASoftSquaredMassesDefinition[] :=
    StringJoin[Parameters`CreateParameterDefinitionAndDefaultInitialize[
        {CreateSLHASoftSquaredMassName[#], GetSLHASoftSquaredMassType[#]}
    ]& /@ GetSoftSquaredMasses[]];

CreateSLHASoftSquaredMassesGetters[] :=
    Module[{result = "", massSq},
           massSq = GetSoftSquaredMasses[];
           Block[{},
              result = result <>
                       CConversion`CreateInlineGetters[
                           CreateSLHASoftSquaredMassName[#], CreateSLHASoftSquaredMassName[#], GetSLHASoftSquaredMassType[#]
                       ];
           ]& /@ massSq;
           result
          ];

ConvertSoftSquaredMassesToSLHA[] :=
    Module[{result = "", massSq},
           massSq = GetSoftSquaredMasses[];
           Module[{vL, vR},
                  {vL, vR} = GetMixingMatricesFor[#];
                  If[Parameters`IsOutputParameter[{vL, vR}] &&
                     ParametersHaveSameDimension[{vL, vR, #}],
                     If[IsLeftHanded[#],
                        result = result <>
                                 CreateSLHASoftSquaredMassName[#] <> " = " <>
                                 CConversion`CastTo[
                                     CreateSLHAFermionMixingMatrixName[vL] <> " * " <>
                                     "MODELPARAMETER(" <>
                                     CConversion`ToValidCSymbolString[#] <> ") * " <>
                                     CreateSLHAFermionMixingMatrixName[vL] <> ".adjoint()",
                                     GetSLHASoftSquaredMassType[#]
                                 ] <> ";\n";
                        ,
                        result = result <>
                                 CreateSLHASoftSquaredMassName[#] <> " = " <>
                                 CConversion`CastTo[
                                     CreateSLHAFermionMixingMatrixName[vR] <> ".conjugate() * " <>
                                     "MODELPARAMETER(" <>
                                     CConversion`ToValidCSymbolString[#] <> ") * " <>
                                     CreateSLHAFermionMixingMatrixName[vR] <> ".transpose()",
                                     GetSLHASoftSquaredMassType[#]
                                 ] <> ";\n";
                       ];
                     ,
                     Utils`FSFancyWarning[
                        "Cannot convert soft squared mass ", #,
                        " to SLHA, because ", {vL,vR}, " are not",
                        " defined or have incompatible dimension."
                     ];
                     result = result <>
                              CreateSLHASoftSquaredMassName[#] <> " = " <>
                              CConversion`CastTo[
                                  "MODELPARAMETER(" <> CConversion`ToValidCSymbolString[#] <> ")",
                                  GetSLHASoftSquaredMassType[#]
                              ] <> ";\n";
                    ];
           ]& /@ massSq;
           result
          ];

(* SLHA basis of the other parameters with generation indices

   The output writes every flavour index in the super-CKM/PMNS basis
   of the Yukawa couplings (SLHA2).  Each generation index of a model
   parameter is rotated with the SLHA mixing matrix of the SM fermion
   multiplet that carries it in SARAH's Lagrangian of gauge eigenstates:

     quark doublet  -> vL(d), as m_Q^2; vL(u) if another index of the
                       parameter is carried by u_R, as in Y_u
     u_R, d_R       -> vR(u), vR(d)
     lepton doublet -> vL(e), as m_L^2
     e_R            -> vR(e)
     nu_R           -> vR(nu), only for Dirac neutrinos with a 3x3
                       super-PMNS mixing (GetSLHARightNeutrinoMixing[])

   Indices of other fields (Majorana right-handed neutrinos,
   vector-like fermions, ...) aren't rotated.  Whether an index is
   rotated with the matrix or with its complex conjugate is calibrated
   with the Yukawa couplings, Y -> vR^* Y vL^dagger (for nu_R with the
   coupling in the neutrino mass matrix).  This reproduces the conversion of
   the trilinear couplings and soft-breaking squared masses above.

   SARAH drops conj[] of parameters declared real, so for them the
   conjugation is ambiguous; they're rotated as unconjugated
   parameters, which is exact for real mixing matrices. *)

(* terms of the Lagrangian of gauge eigenstates *)
SLHAFlavourGaugeTerms[] := SLHAFlavourGaugeTerms[] =
    Module[{lag = Expand[SARAH`LagrangianComplete[First[SARAH`NameOfStates]]]},
           (* remove spinor/SU(2) component indices: f[{i,c}][1] -> f[{i,c}] *)
           lag = lag /. (h_Symbol[l_List][_Integer]) :> h[l];
           If[Head[lag] === Plus, List @@ lag, {lag}]
          ];

(* {k, field, effective conjugation} if exactly one field carries the
   generation index i (k-th index of a parameter instance) in the term t *)
SLHAFlavourFieldsWithIndex[t_, i_Symbol, k_Integer, conjPar:(True|False)] :=
    Module[{conjugated, plain},
           conjugated = Cases[{t},
                              HoldPattern[Susyno`LieGroups`conj[h_Symbol[{i, ___}]]] :> {k, h, !conjPar},
                              Infinity];
           plain = Cases[{t /. HoldPattern[Susyno`LieGroups`conj[_Symbol[{i, ___}]]] -> 1},
                         h_Symbol[{i, ___}] :> {k, h, conjPar}, Infinity];
           If[Length[conjugated] + Length[plain] === 1, Join[conjugated, plain], {}]
          ];

SLHAFlavourFieldsWithIndex[__] := {};

(* fields carrying the generation indices of par in the term t *)
SLHAFlavourIndexOccurrences[t_, par_] :=
    Module[{instances, rest},
           instances = Join[
               Cases[{t}, HoldPattern[Susyno`LieGroups`conj[par[idx__]]] :> {True, {idx}}, Infinity],
               Cases[{t /. HoldPattern[Susyno`LieGroups`conj[par[__]]] -> 1},
                     par[idx__] :> {False, {idx}}, Infinity]];
           rest = t /. {HoldPattern[Susyno`LieGroups`conj[par[__]]] -> 1, par[__] -> 1};
           Join @@ (Function[{inst},
                       Join @@ MapIndexed[SLHAFlavourFieldsWithIndex[rest, #1, First[#2], First[inst]]&,
                                          Last[inst]]] /@ instances)
          ];

SLHAFlavourIndexOccurrences[par_] :=
    Union[Join @@ (SLHAFlavourIndexOccurrences[#, par]& /@
                   Select[SLHAFlavourGaugeTerms[], !FreeQ[#, par]&])];

IsSLHAConvertibleYukawa[yuk_] :=
    MemberQ[Parameters`GetModelParameters[], yuk] &&
    Module[{vL, vR},
           {vL, vR} = GetMixingMatricesFor[yuk];
           Parameters`IsOutputParameter[{vL, vR}] &&
           ParametersHaveSameDimension[{vL, vR, yuk}]
          ];

(* {field, effective conjugation} -> {multiplet, conjugated matrix?},
   from the fields of the Yukawa couplings that can be converted *)
SLHAFlavourReference[] := SLHAFlavourReference[] =
    Module[{ref = {}, add, conflicts},
           add[yuk_, k_, multiplet_] :=
               If[IsSLHAConvertibleYukawa[yuk],
                  ref = Join[ref,
                             Join @@ ({{#[[2]], #[[3]]} -> {multiplet, True},
                                       {#[[2]], !#[[3]]} -> {multiplet, False}}& /@
                                      Select[SLHAFlavourIndexOccurrences[yuk], #[[1]] === k&])];
                 ];
           add[SARAH`UpYukawa      , 1, "uR"];
           add[SARAH`UpYukawa      , 2, "Q"];
           add[SARAH`DownYukawa    , 1, "dR"];
           add[SARAH`DownYukawa    , 2, "Q"];
           add[SARAH`ElectronYukawa, 1, "eR"];
           add[SARAH`ElectronYukawa, 2, "L"];
           ref = Join[ref, SLHAFlavourRightNeutrinoReference[]];
           ref = Union[ref];
           conflicts = Select[GatherBy[ref, First], Length[#] > 1&];
           If[conflicts =!= {},
              Utils`FSFancyWarning[
                  "The fields of the Yukawa couplings can't be assigned to ",
                  "SM fermion multiplets uniquely: ", conflicts, ". ",
                  "Parameters other than the Yukawa couplings, trilinear couplings ",
                  "and soft-breaking squared masses are written to the SLHA output ",
                  "in the interaction basis."];
              ref = {};
             ];
           ref
          ];

(* Dirac neutrinos with a super-PMNS mixing of the right-handed
   neutrinos (GetSLHARightNeutrinoMixing[] = {vR}): {par, k, conj}, the
   parameter whose k-th index belongs to the right-handed neutrinos in
   the neutrino mass matrix M (rows: left-handed, columns: right-handed
   neutrinos, vL^* M vR^dagger diagonal), and whether M contains its
   complex conjugate; or {} *)
SLHAFlavourRightNeutrinoYukawa[] :=
    Module[{neutrinos = TreeMasses`GetSMNeutralLeptons[], mm, cands},
           If[GetSLHARightNeutrinoMixing[] === {} || Length[neutrinos] =!= 1, Return[{}]];
           mm = SARAH`MassMatrix[First[neutrinos]];
           If[!MatrixQ[mm] || Dimensions[mm] =!= {3,3}, Return[{}]];
           (* element (1,2): left-handed index 1, right-handed index 2 *)
           cands = Union[Join[
               Cases[{mm[[1,2]]}, HoldPattern[Susyno`LieGroups`conj[p_[1, 2]]] :> {p, 2, True}, Infinity],
               Cases[{mm[[1,2]]}, HoldPattern[Susyno`LieGroups`conj[p_[2, 1]]] :> {p, 1, True}, Infinity],
               Cases[{mm[[1,2]] /. HoldPattern[Susyno`LieGroups`conj[_]] -> 1}, p_[1, 2] :> {p, 2, False}, Infinity],
               Cases[{mm[[1,2]] /. HoldPattern[Susyno`LieGroups`conj[_]] -> 1}, p_[2, 1] :> {p, 1, False}, Infinity]]];
           cands = Select[cands, (MemberQ[Parameters`GetModelParameters[], First[#]] &&
                                  SARAH`getDimParameters[First[#]] === {3,3})&];
           If[Length[cands] === 1, First[cands], {}]
          ];

(* reference of the fields of the right-handed Dirac neutrinos, as in
   SLHAFlavourReference[]: vL^* Y vR^dagger diagonal for M ~ Y *)
SLHAFlavourRightNeutrinoReference[] :=
    Module[{yuk = SLHAFlavourRightNeutrinoYukawa[], occ},
           If[yuk === {}, Return[{}]];
           occ = Select[SLHAFlavourIndexOccurrences[yuk[[1]]], #[[1]] === yuk[[2]]&];
           Join @@ ({{#[[2]], #[[3]]} -> {"vR", !yuk[[3]]},
                     {#[[2]], !#[[3]]} -> {"vR", yuk[[3]]}}& /@ occ)
          ];

SLHAFlavourMixingMatrix["vR", _    ] := First[GetSLHARightNeutrinoMixing[]];
SLHAFlavourMixingMatrix["Q" , True ] := SARAH`UpMatrixL;
SLHAFlavourMixingMatrix["Q" , False] := SARAH`DownMatrixL;
SLHAFlavourMixingMatrix["uR", _    ] := SARAH`UpMatrixR;
SLHAFlavourMixingMatrix["dR", _    ] := SARAH`DownMatrixR;
SLHAFlavourMixingMatrix["L" , _    ] := SARAH`ElectronMatrixL;
SLHAFlavourMixingMatrix["eR", _    ] := SARAH`ElectronMatrixR;

(* rotations of the generation indices of par: None (not rotated) or
   {mixing matrix, conjugated?} for each index, or $Failed *)
GetSLHAFlavourRotations[par_] :=
    Module[{dims = SARAH`getDimParameters[par], occ, ref = SLHAFlavourReference[],
            multiplets, upType, rots},
           If[ref === {} || !MatchQ[dims, {_Integer} | {_Integer, _Integer}],
              Return[$Failed]];
           occ = SLHAFlavourIndexOccurrences[par];
           multiplets = Table[
               Module[{m = Union[Replace[{#[[2]], #[[3]]}, Append[ref, _ -> None]]& /@
                                 Select[occ, #[[1]] === k&]]},
                      (* SARAH drops conj[] of real parameters *)
                      If[Parameters`IsRealParameter[par] &&
                         MatchQ[m, {{s_, False}, {s_, True}}],
                         m = {{m[[1,1]], True}}];
                      Which[m === {} || m === {None}, None,
                            Length[m] === 1, First[m],
                            True,
                            Utils`FSFancyWarning[
                                "The generation index ", k, " of ", par,
                                " is carried by different fields (", Select[occ, #[[1]] === k&],
                                "). It is written to the SLHA output in the interaction basis."];
                            $Failed
                           ]
               ], {k, Length[dims]}];
           If[MemberQ[multiplets, $Failed], Return[$Failed]];
           upType = MemberQ[multiplets, {"uR", _}];
           rots = Replace[multiplets,
                          {m_String, c_} :> {SLHAFlavourMixingMatrix[m, upType], c}, {1}];
           If[!And @@ MapThread[
                  (#1 === None ||
                   (MemberQ[Parameters`GetOutputParameters[], First[#1]] &&
                    SARAH`getDimParameters[First[#1]] === {#2, #2}))&,
                  {rots, dims}],
              Utils`FSFancyWarning[
                  "The generation indices of ", par, " (", dims, ") don't match the ",
                  "SLHA fermion mixing matrices ", DeleteCases[rots, None], ". ",
                  "It is written to the SLHA output in the interaction basis."];
              Return[$Failed]
             ];
           rots
          ];

GetSLHAFlavourParameters[] := GetSLHAFlavourParameters[] =
    Module[{pars},
           pars = Complement[Parameters`GetModelParameters[],
                             GetYukawas[], GetTrilinearCouplings[], GetSoftSquaredMasses[]];
           pars = Select[pars, MatchQ[SARAH`getDimParameters[#], {_Integer} | {_Integer, _Integer}]&];
           Select[{#, GetSLHAFlavourRotations[#]}& /@ pars,
                  (ListQ[#[[2]]] && !MatchQ[#[[2]], {None..}])&]
          ];

CreateSLHAFlavourParameterName[par_] :=
    CConversion`ToValidCSymbolString[par] <> "_slha";

CreateSLHAFlavourParametersDefinition[] :=
    StringJoin[Parameters`CreateParameterDefinitionAndDefaultInitialize[
        {CreateSLHAFlavourParameterName[#], Parameters`GetType[#]}
    ]& /@ (First /@ GetSLHAFlavourParameters[])];

CreateSLHAFlavourParametersGetters[] :=
    StringJoin[CConversion`CreateInlineGetters[
        CreateSLHAFlavourParameterName[#], CreateSLHAFlavourParameterName[#], Parameters`GetType[#]
    ]& /@ (First /@ GetSLHAFlavourParameters[])];

(* factor that rotates the first index (from the left) *)
SLHAFlavourLeftFactor[{mat_, True}]  := CreateSLHAFermionMixingMatrixName[mat] <> ".conjugate()";
SLHAFlavourLeftFactor[{mat_, False}] := CreateSLHAFermionMixingMatrixName[mat];

(* factor that rotates the second index (from the right) *)
SLHAFlavourRightFactor[{mat_, True}]  := CreateSLHAFermionMixingMatrixName[mat] <> ".adjoint()";
SLHAFlavourRightFactor[{mat_, False}] := CreateSLHAFermionMixingMatrixName[mat] <> ".transpose()";

ConvertFlavourParameterToSLHA[{par_, rots_List}] :=
    Module[{factors},
           factors = Join[
               If[First[rots] === None, {}, {SLHAFlavourLeftFactor[First[rots]]}],
               {"MODELPARAMETER(" <> CConversion`ToValidCSymbolString[par] <> ")"},
               If[Length[rots] === 2 && Last[rots] =!= None, {SLHAFlavourRightFactor[Last[rots]]}, {}]];
           CreateSLHAFlavourParameterName[par] <> " = " <>
           CConversion`CastTo[Utils`StringJoinWithSeparator[factors, " * "],
                              Parameters`GetType[par]] <> ";\n"
          ];

ConvertFlavourParametersToSLHA[] :=
    StringJoin[ConvertFlavourParameterToSLHA /@ GetSLHAFlavourParameters[]];

(* interaction basis of a mixing matrix, e.g. {SdL, SdR} for ZD *)
GetSfermionMixingBasis[mix_] :=
    Module[{sector},
           sector = SARAH`DEFINITION[FlexibleSUSY`FSEigenstates][SARAH`MatterSector];
           If[Head[sector] =!= List, Return[{}]];
           Replace[Cases[sector, {basis_List, {_, mix}} :> basis], {{b_List} :> b, _ -> {}}]
          ];

(* sfermion mixing matrix that is defined in the model, has the given
   dimension and mixes the given number of complex scalar fields with
   dimension/number generations each *)
IsConvertibleSfermionMixing[mix_, dim_Integer, numberOfFields_Integer] :=
    MemberQ[Parameters`GetOutputParameters[], mix] &&
    SARAH`getDimParameters[mix] === {dim, dim} &&
    Length[GetSfermionMixingBasis[mix]] === numberOfFields &&
    FreeQ[GetSfermionMixingBasis[mix], Susyno`LieGroups`conj] &&
    And @@ (!TreeMasses`IsRealScalar[#]& /@ GetSfermionMixingBasis[mix]);

IsConvertibleFermionMixing[vs_List, dim_Integer] :=
    And @@ (MemberQ[Parameters`GetOutputParameters[], #] &&
            SARAH`getDimParameters[#] === {dim, dim}& /@ vs);

ConvertSfermionMixingToSLHA[mix_, vs_List] :=
    "flexiblesusy::convert_sfermion_mixings_to_slha(PHYSICAL_SLHA(" <>
    CConversion`ToValidCSymbolString[mix] <> "), " <>
    Utils`StringJoinWithSeparator[CreateSLHAFermionMixingMatrixName /@ vs, ", "] <>
    ");\n";

ConvertSfermionMixingsToSLHA[] :=
    Module[{result = "", sfermions},
           (* squarks and charged sleptons: interaction basis {f_L, f_R} *)
           sfermions = {
               {SARAH`DownSquarkMM, {SARAH`DownMatrixL, SARAH`DownMatrixR}},
               {SARAH`UpSquarkMM, {SARAH`UpMatrixL, SARAH`UpMatrixR}},
               {SARAH`SleptonMM, {SARAH`ElectronMatrixL, SARAH`ElectronMatrixR}}
           };
           Scan[
               If[IsConvertibleSfermionMixing[#[[1]], 6, 2] &&
                  IsConvertibleFermionMixing[#[[2]], 3],
                  result = result <> ConvertSfermionMixingToSLHA[#[[1]], #[[2]]];
                 ]&,
               sfermions];
           (* left-handed sneutrinos, rotated as the left-handed charged
              leptons (as the soft-breaking mass m_L^2) *)
           If[IsConvertibleSfermionMixing[SARAH`SneutrinoMM, 3, 1] &&
              IsConvertibleFermionMixing[{SARAH`ElectronMatrixL}, 3],
              result = result <> ConvertSfermionMixingToSLHA[SARAH`SneutrinoMM, {SARAH`ElectronMatrixL}];
             ];
           result
          ];

(* True if the SLHA output contains the CKM matrix in the PDG convention *)
HasSLHACKMMatrix[] :=
    And @@ (MemberQ[Parameters`GetOutputParameters[], #] &&
            SARAH`getDimParameters[#] === {3,3}& /@
            {SARAH`DownMatrixL, SARAH`UpMatrixL, SARAH`DownMatrixR, SARAH`UpMatrixR});

(* parameters converted to SLHA with the left-handed up-quark mixing,
   i.e. rotated as u_L *)
GetSLHAParametersRotatedWithUpMatrixL[] :=
    Select[Join[GetYukawas[], GetTrilinearCouplings[]],
           Module[{vL, vR},
                  {vL, vR} = GetMixingMatricesFor[#];
                  vL === SARAH`UpMatrixL &&
                  Parameters`IsOutputParameter[{vL, vR}] &&
                  ParametersHaveSameDimension[{vL, vR, #}]
           ]&];

(* parameters read from an SLHA output with an index rotated with vL(u):
   {par, {rot1, ...}} as in GetSLHAFlavourParameters[] *)
GetSLHAParametersReadWithCKM[] :=
    Join[{#, {{SARAH`UpMatrixR, True}, {SARAH`UpMatrixL, True}}}& /@
         GetSLHAParametersRotatedWithUpMatrixL[],
         Select[GetSLHAFlavourParameters[], MemberQ[#[[2]], {SARAH`UpMatrixL, _}]&]];

(* undoes the rotation of the indices rotated with vL(u) = V *)
(* SARAH`UpMatrixL gets its value (e.g. ZUL) when the model is loaded *)
SLHAReadLeftFactor[{m_, True}] /; m === SARAH`UpMatrixL   := "ckm.transpose() * ";
SLHAReadLeftFactor[{m_, False}] /; m === SARAH`UpMatrixL  := "ckm.adjoint() * ";
SLHAReadLeftFactor[_]                                     := "";
SLHAReadRightFactor[{m_, True}] /; m === SARAH`UpMatrixL  := " * ckm";
SLHAReadRightFactor[{m_, False}] /; m === SARAH`UpMatrixL := " * ckm.conjugate()";
SLHAReadRightFactor[_]                                    := "";

ConvertParameterFromSLHA[{par_, rots_List}] :=
    Module[{parStr = CConversion`ToValidCSymbolString[par], expr},
           expr = "model.get_" <> parStr <> "()" <>
                  If[Parameters`IsRealParameter[par], ".template cast<std::complex<double> >()", ""];
           expr = SLHAReadLeftFactor[First[rots]] <> expr <>
                  If[Length[rots] === 2, SLHAReadRightFactor[Last[rots]], ""];
           "model.set_" <> parStr <> "(" <>
           If[Parameters`IsRealParameter[par],
              CConversion`CastTo[expr, Parameters`GetType[par]],
              expr] <> ");\n"
          ];

(* The Yukawa couplings, trilinear couplings, soft-breaking squared
   masses and the parameters of GetSLHAFlavourParameters[] are written
   in the super-CKM basis (Y -> vR^* Y vL^dagger, diagonal Yukawa
   couplings).  The rotations vL, vR aren't written, only the CKM
   matrix V = vL(u) vL(d)^dagger.  On reading, choose the interaction
   basis vL(d) = vR(d) = vR(u) = 1, vL(u) = V: the down-type Yukawa
   couplings stay diagonal, Yu -> Yu V and TYu -> TYu V, the
   soft-breaking squared masses stay as they are (m_Q^2 is written in
   the basis of the down-type quarks), and so do the other parameters,
   except for indices rotated with vL(u). *)
ConvertParametersFromSLHA[] :=
    Module[{pars, body},
           pars = GetSLHAParametersReadWithCKM[];
           If[!HasSLHACKMMatrix[] || pars === {}, Return[""]];
           body = StringJoin[ConvertParameterFromSLHA /@ pars];
           "// super-CKM basis -> interaction basis with diagonal down-type\n" <>
           "// Yukawa couplings: u_L -> V_CKM u_L\n" <>
           "if (slha_io.block_exists(\"VCKM\")) {\n" <>
           TextFormatting`IndentText[
               "const Eigen::Matrix<std::complex<double>,3,3> ckm = read_ckm();\n" <> body] <>
           "}\n"
          ];

ConvertSfermionMixingsFromSLHA[] :=
    Module[{zu = SARAH`UpSquarkMM},
           If[!HasSLHACKMMatrix[] ||
              GetSLHAParametersRotatedWithUpMatrixL[] === {} ||
              !IsConvertibleSfermionMixing[zu, 6, 2],
              Return[""]];
           "// super-CKM basis -> basis of fill_drbar_parameters(): u_L -> V_CKM u_L\n" <>
           "if (slha_io.block_exists(\"VCKM\")) {\n" <>
           TextFormatting`IndentText[
               "flexiblesusy::convert_sfermion_mixings_from_slha(physical_hk." <>
               CConversion`ToValidCSymbolString[zu] <> ", read_ckm(), " <>
               "Eigen::Matrix<std::complex<double>,3,3>::Identity());\n"] <>
           "}\n"
          ];

CalculateCKMMatrix[] :=
    Module[{result = ""},
           If[MemberQ[Parameters`GetOutputParameters[], SARAH`DownMatrixL] &&
              MemberQ[Parameters`GetOutputParameters[], SARAH`UpMatrixL] &&
              SARAH`getDimParameters[SARAH`DownMatrixL] === {3,3} &&
              SARAH`getDimParameters[SARAH`UpMatrixL] === {3,3}
              ,
              result = result <> "ckm = " <>
              CreateSLHAFermionMixingMatrixName[SARAH`UpMatrixL  ] <> " * " <>
              CreateSLHAFermionMixingMatrixName[SARAH`DownMatrixL] <> ".adjoint();\n";
             ];
           (* convert CKM matrix to PDG convention *)
           If[MemberQ[Parameters`GetOutputParameters[], SARAH`DownMatrixL] &&
              MemberQ[Parameters`GetOutputParameters[], SARAH`UpMatrixL  ] &&
              MemberQ[Parameters`GetOutputParameters[], SARAH`DownMatrixR] &&
              MemberQ[Parameters`GetOutputParameters[], SARAH`UpMatrixR  ] &&
              SARAH`getDimParameters[SARAH`DownMatrixL] === {3,3} &&
              SARAH`getDimParameters[SARAH`UpMatrixL] === {3,3} &&
              SARAH`getDimParameters[SARAH`DownMatrixR] === {3,3} &&
              SARAH`getDimParameters[SARAH`UpMatrixR] === {3,3}
              ,
              result = result <> "CKM_parameters::to_pdg_convention(ckm, " <>
              CreateSLHAFermionMixingMatrixName[SARAH`UpMatrixL  ] <> ", " <>
              CreateSLHAFermionMixingMatrixName[SARAH`DownMatrixL] <> ", " <>
              CreateSLHAFermionMixingMatrixName[SARAH`UpMatrixR  ] <> ", " <>
              CreateSLHAFermionMixingMatrixName[SARAH`DownMatrixR] <> ");\n";
             ];
           result
          ];

(* True if mm is the left-handed mixing matrix {mm, right} of Dirac neutrinos *)
IsDiracNeutrinoMixing[mm_] :=
    Module[{neutrinos = TreeMasses`GetSMNeutralLeptons[]},
           Length[neutrinos] === 1 &&
           TreeMasses`IsDiracFermion[First[neutrinos]] &&
           MatchQ[TreeMasses`FindMixingMatrixSymbolFor[First[neutrinos]], {mm, _}]
          ];

(* True if mm is the mixing matrix of Majorana neutrinos *)
IsMajoranaNeutrinoMixing[mm_] :=
    Module[{neutrinos = TreeMasses`GetSMNeutralLeptons[]},
           Length[neutrinos] === 1 &&
           TreeMasses`IsMajoranaFermion[First[neutrinos]] &&
           TreeMasses`FindMixingMatrixSymbolFor[First[neutrinos]] === mm
          ];

(* True if the model has a 3x3 neutrino mixing matrix, of which the
   SLHA output contains the PMNS matrix *)
HasSLHANeutrinoMixing[] :=
    MemberQ[Parameters`GetOutputParameters[], SARAH`ElectronMatrixL] &&
    MemberQ[Parameters`GetOutputParameters[], SARAH`NeutrinoMM] &&
    SARAH`getDimParameters[SARAH`ElectronMatrixL] === {3,3} &&
    SARAH`getDimParameters[SARAH`ElectronMatrixL] === SARAH`getDimParameters[SARAH`NeutrinoMM];

(* C++ code that sets the SLHA neutrino mixing matrix to the mixing of
   the neutrino mass matrix of the current model parameters (not of the
   last calculate_DRbar_masses(), which can be at another scale), so
   that SLHA[ZVL] and SLHA[ZEL] in the constraints are in the
   super-PMNS basis of the current parameters *)
CalculateSLHANeutrinoMixing[massMatrices_List] :=
    Module[{mm = SARAH`NeutrinoMM, nuMassMatrix, particle, mixings, vars, getter},
           nuMassMatrix = Select[massMatrices, MatchQ[TreeMasses`GetMixingMatrixSymbol[#], mm | {mm, _}]&];
           getter[s_] := "get_" <> CConversion`ToValidCSymbolString[s] <> "()";
           If[Length[nuMassMatrix] =!= 1,
              (* fall-back: mixing of the DR-bar mass eigenstates *)
              Return[CreateSLHAFermionMixingMatrixName[mm] <> " = " <> getter[mm] <>
                     If[Parameters`IsRealParameter[mm], ".cast<std::complex<double> >()", ""] <> ";\n"];
             ];
           nuMassMatrix = First[nuMassMatrix];
           particle = CConversion`GetHead[TreeMasses`GetMassEigenstate[nuMassMatrix]];
           mixings = Flatten[{TreeMasses`GetMixingMatrixSymbol[nuMassMatrix]}];
           vars = ("mix_" <> CConversion`ToValidCSymbolString[#])& /@ mixings;
           "{\n" <> TextFormatting`IndentText[
               "// mixing of the neutrinos of the current model parameters\n" <>
               "std::remove_cvref_t<decltype(" <> getter[FlexibleSUSY`M[particle]] <> ")> mass_" <>
               CConversion`ToValidCSymbolString[particle] <> ";\n" <>
               StringJoin[
                   "std::remove_cvref_t<decltype(" <> getter[#[[1]]] <> ")> " <> #[[2]] <> ";\n"& /@
                   Transpose[{mixings, vars}]] <>
               TreeMasses`DiagonalizeMassMatrixQuietly[
                   nuMassMatrix, "mass_" <> CConversion`ToValidCSymbolString[particle], vars] <>
               CreateSLHAFermionMixingMatrixName[mm] <> " = " <> First[vars] <>
               If[Parameters`IsRealParameter[mm], ".cast<std::complex<double> >()", ""] <> ";\n" <>
               StringJoin[
                   CreateSLHAFermionMixingMatrixName[#] <> " = " <> vars[[2]] <>
                   If[Parameters`IsRealParameter[#], ".cast<std::complex<double> >()", ""] <> ";\n"& /@
                   If[Length[vars] === 2, GetSLHARightNeutrinoMixing[], {}]]
           ] <> "}\n"
          ];

(* {vR}: the 3x3 mixing matrix of the right-handed Dirac neutrinos,
   {vL, vR} = SVD mixing of the neutrinos, if the model has Dirac
   neutrinos with a 3x3 mixing matrix vL (NeutrinoMM), otherwise {} *)
GetSLHARightNeutrinoMixing[] :=
    Module[{neutrinos = TreeMasses`GetSMNeutralLeptons[], mix},
           If[!HasSLHANeutrinoMixing[] || !IsDiracNeutrinoMixing[SARAH`NeutrinoMM], Return[{}]];
           mix = TreeMasses`FindMixingMatrixSymbolFor[First[neutrinos]];
           If[MatchQ[mix, {_, _}] &&
              MemberQ[Parameters`GetOutputParameters[], mix[[2]]] &&
              SARAH`getDimParameters[mix[[2]]] === {3,3},
              {mix[[2]]},
              {}
             ]
          ];

CalculatePMNSMatrix[massMatrices_List] :=
    Module[{result = ""},
           If[HasSLHANeutrinoMixing[]
              ,
              result = CalculateSLHANeutrinoMixing[massMatrices];
              result = result <> "pmns = " <>
              CreateSLHAFermionMixingMatrixName[SARAH`ElectronMatrixL] <> " * " <>
              CreateSLHAFermionMixingMatrixName[SARAH`NeutrinoMM] <> ".adjoint();\n";
              (* convert PMNS matrix to PDG convention *)
              If[MemberQ[Parameters`GetOutputParameters[], SARAH`ElectronMatrixL] &&
                 MemberQ[Parameters`GetOutputParameters[], SARAH`ElectronMatrixR] &&
                 MemberQ[Parameters`GetOutputParameters[], SARAH`NeutrinoMM] &&
                 SARAH`getDimParameters[SARAH`ElectronMatrixL] === {3,3} &&
                 SARAH`getDimParameters[SARAH`ElectronMatrixR] === {3,3} &&
                 SARAH`getDimParameters[SARAH`ElectronMatrixL] === SARAH`getDimParameters[SARAH`NeutrinoMM],
                 (* keep the neutrino mixing before its rephasing, to rephase
                    the right-handed neutrinos in the same way *)
                 If[GetSLHARightNeutrinoMixing[] =!= {},
                    result = result <> "const auto " <> CreateSLHAFermionMixingMatrixName[SARAH`NeutrinoMM] <>
                             "_unphased = " <> CreateSLHAFermionMixingMatrixName[SARAH`NeutrinoMM] <> ";\n";
                   ];
                 result = result <> "PMNS_parameters::to_pdg_convention(pmns, " <>
                 CreateSLHAFermionMixingMatrixName[SARAH`NeutrinoMM] <> ", " <>
                 CreateSLHAFermionMixingMatrixName[SARAH`ElectronMatrixL] <> ", " <>
                 CreateSLHAFermionMixingMatrixName[SARAH`ElectronMatrixR] <> ");\n";
                 (* Dirac neutrinos can be rephased: the Majorana phases aren't physical *)
                 Which[IsDiracNeutrinoMixing[SARAH`NeutrinoMM],
                       result = result <> "PMNS_parameters::remove_majorana_phases(pmns, " <>
                       CreateSLHAFermionMixingMatrixName[SARAH`NeutrinoMM] <> ");\n" <>
                       (* vL -> P vL with a diagonal phase matrix P: vR -> P^* vR
                          keeps the neutrino masses (M = vL^T diag(m) vR) real
                          and positive *)
                       StringJoin[
                           "// rephase the right-handed neutrinos as the left-handed ones\n" <>
                           CreateSLHAFermionMixingMatrixName[#] <> " = (" <>
                           CreateSLHAFermionMixingMatrixName[SARAH`NeutrinoMM] <> " * " <>
                           CreateSLHAFermionMixingMatrixName[SARAH`NeutrinoMM] <> "_unphased.adjoint())" <>
                           ".diagonal().conjugate().asDiagonal() * " <>
                           CreateSLHAFermionMixingMatrixName[#] <> ";\n"& /@ GetSLHARightNeutrinoMixing[]],
                       (* the signs of Majorana neutrinos aren't physical *)
                       IsMajoranaNeutrinoMixing[SARAH`NeutrinoMM],
                       result = result <> "PMNS_parameters::restrict_majorana_phases(pmns, " <>
                       CreateSLHAFermionMixingMatrixName[SARAH`NeutrinoMM] <> ");\n"
                      ];
                ];
              ,
              result = "pmns << 1, 0, 0, 0, 1, 0, 0, 0, 1;\n";
             ];
           result
          ];

GetGaugeCouplingNormalizationsDecls[gauge_List] :=
    StringJoin[
        CConversion`CreateConstExternDecl[
            "normalization_" <> CConversion`ToValidCSymbolString[#[[4]]],
            CConversion`ScalarType[realScalarCType]
        ]& /@ gauge
    ];

GetGaugeCouplingNormalizationsDefs[gauge_List] :=
    StringJoin[
        CConversion`CreateConstDef[
            "normalization_" <> CConversion`ToValidCSymbolString[#[[4]]],
            CConversion`ScalarType[realScalarCType],
            Parameters`GetGUTNormalization[#[[4]]]
        ]& /@ gauge
    ];

CreateFormattedSLHABlockEntry[{par_, CConversion`ScalarType[_]}] :=
    "   0   # " <> CConversion`RValueToCFormString[par] <> "\n";

CreateFormattedSLHABlockEntry[{par_, (CConversion`ArrayType | CConversion`VectorType)[_,n_]}] :=
    Module[{i, result = ""},
           For[i = 1, i <= n, i++,
               result = result <>
                        "   " <> ToString[i] <> "   0   # " <>
                        CConversion`RValueToCFormString[par[i]] <> "\n";
              ];
           result
          ];

CreateFormattedSLHABlockEntry[{par_, CConversion`MatrixType[_,m_,n_]}] :=
    Module[{i, k, result = ""},
           For[i = 1, i <= m, i++,
               For[k = 1, k <= n, k++,
                   result = result <>
                            "   " <> ToString[i] <> "   " <> ToString[k] <>
                            "   0   # " <>
                            CConversion`RValueToCFormString[par[i,k]] <> "\n";
                  ];
              ];
           result
          ];

CreateFormattedSLHABlockEntry[{par_, CConversion`TensorType[_,m_,n_,o_]}] :=
    Module[{i, k, l, result = ""},
           For[i = 1, i <= m, i++,
               For[k = 1, k <= n, k++,
                   For[l = 1, l <= o, l++,
                       result = result <>
                                "   " <> ToString[i] <> "   " <> ToString[k] <>
                                "   " <> ToString[l] <> "   0   # " <>
                                CConversion`RValueToCFormString[par[i,k,l]] <> "\n";
                      ];
                  ];
              ];
           result
          ];

CreateFormattedSLHABlockEntry[{par_, CConversion`TensorType[_,__]}] := "\n";

CreateFormattedSLHABlockEntry[{par_, _, idx_}] :=
    "   " <> ToString[idx] <> "   0   # " <> CConversion`RValueToCFormString[par] <> "\n";

CreateFormattedSLHABlock[{block_, parameters_List}] :=
    Module[{head = "Block " <> ToString[block] <> "\n", body},
           body = StringJoin[CreateFormattedSLHABlockEntry /@ parameters];
           head <> body
          ];

FindParametersInBlock[inputParameters_List, block_] :=
    Join[Cases[inputParameters, {p_, block, t_} :> {p, t}],
         Cases[inputParameters, {p_, {block, idx_}, t_} :> {p, t, idx}]];

CreateFormattedSLHABlocks[inputPars_List] :=
    Module[{blocks, sortForBlocks},
           blocks = DeleteDuplicates @ Cases[inputPars, {_, {block_, _} | block_, ___} :> block];
           sortForBlocks = {#, FindParametersInBlock[inputPars, #]}& /@ blocks;
           StringJoin[CreateFormattedSLHABlock /@ sortForBlocks]
          ];

CreateSetDecaysPrototypes[modelName_String] := "\
void set_decays(const " <> modelName <> "_decay_table&, FlexibleDecay_settings const&);";

CreateSetDecaysFunctions[modelName_String] := "\
/**
 * Stores the particle decay branching ratios in the SLHA object.
 *
 * @param decays struct containing decays data
 */
void " <> modelName <> "_slha_io::set_decays(const " <> modelName <> "_decay_table& decay_table, FlexibleDecay_settings const& flexibledecay_settings)
{
   for (const auto& particle : decay_table) {
      set_decay_block(particle, flexibledecay_settings);
   }
}";

CreateFillDecaysDataPrototypes[modelName_String] := "\
void fill_decays_data(const " <> modelName <> "_decays&, FlexibleDecay_settings const&);";

CreateFillDecaysDataFunctions[modelName_String] := "\
void " <> modelName <> "_slha_io::fill_decays_data(const " <> modelName <> "_decays& decays, FlexibleDecay_settings const& flexibledecay_settings)
{
   const auto& decays_problems = decays.get_problems();
   const bool decays_error = decays_problems.have_problem();

   set_dcinfo(decays_problems);

   if (!decays_error) {
      set_decays(decays.get_decay_table(), flexibledecay_settings);
   }
}";

End[];

EndPackage[];
