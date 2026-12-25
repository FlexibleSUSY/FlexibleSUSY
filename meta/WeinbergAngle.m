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

BeginPackage["WeinbergAngle`", {"SARAH`", "CConversion`", "Parameters`", "SelfEnergies`",
                                "TextFormatting`", "ThresholdCorrections`", "TreeMasses`",
                                "Utils`", "Vertices`"}];

CheckMuonDecayRunning::usage="";
GetMuonDecayProblems::usage="Returns the reasons why the weak mixing
angle can't be calculated from the Fermi constant (muon decay)";
InitMuonDecay::usage="";

DefSMhyperCoupling::usage="";
DefSMleftCoupling::usage="";
GetBottomMass::usage="";
GetTopMass::usage="";
DefVZSelfEnergy::usage="";
DefVWSelfEnergy::usage="";
YukawaMatching::usage="";
DefVZVWSelfEnergies::usage="";
DeltaAlphaHatBSM::usage="";

DeltaRhoHat2LoopSM::usage="";
DeltaRHat2LoopSM::usage="";
RhoHatTree::usage="";
DeltaVBwave::usage="";
DeltaVBvertex::usage="";
DeltaVBbox::usage="";
CreateDeltaVBContributions::usage="";
GetNeutrinoIndex::usage="";
CreateDeltaVBCalculation::usage="";
DeltaVBtree::usage="Returns the squared W couplings of the charged
leptons and neutrinos, |g_L|^2 + |g_R|^2, as a DeltaVB entry, in models with
more than 3 charged leptons or neutrinos ({} otherwise)";
HasExtraLeptons::usage="True if the SM charged leptons or neutrinos are
one multiplet with more than 3 generations (e.g. vector-like leptons)";
TreeLevelCouplingRatio::usage="Returns the C++ body of the function that
calculates the ratio G_mu^2/G_0^2 of the tree-level muon decay amplitude
to the one with SM couplings";
UseNPointFunctionsForDeltaVB::usage="True if the BSM vertex, box and
wave-function corrections of the muon decay are calculated with
NPointFunctions (see FlexibleSUSY`FSDeltaVBNPointFunctions), after
InitMuonDecay[]";
CreateDeltaVBNPointFunctions::usage="Returns {vertices, headers, code} of
the NPointFunctions amplitudes of the muon decay and of the C++ function
delta_vb_npointfunctions(model) that calculates delta_VB^BSM from them
({{}, \"\", \"\"} if they aren't used)";

Begin["`Private`"];

MuonDecayWorks = True;
muonDecayProblems = {};
extraLeptons = False;
useNPointFunctions = False;

CheckMuonDecayRunning[] := MuonDecayWorks;

GetMuonDecayProblems[] := DeleteDuplicates[muonDecayProblems];

(* switches off the calculation of the weak mixing angle from the Fermi
   constant and records the reason, for the warning in FlexibleSUSY.m *)
DisableMuonDecay[reason__] :=
    Module[{msg = StringJoin[ToString /@ {reason}]},
           MuonDecayWorks = False;
           AppendTo[muonDecayProblems, msg];
           FSDebugPrint["WeinbergAngle", "Error: ", msg];
          ];

CheckMuonDecayInputRequirements[] :=
    Module[{requiredSymbols, availPars, areDefined},
           requiredSymbols = {SARAH`VectorP, SARAH`VectorW, SARAH`VectorZ,
                              SARAH`hyperchargeCoupling, SARAH`leftCoupling, SARAH`strongCoupling,
                              SARAH`UpYukawa, SARAH`DownYukawa, SARAH`ElectronYukawa};
           availPars = Join[TreeMasses`GetParticles[],
                            Parameters`GetInputParameters[],
                            Parameters`GetModelParameters[],
                            Parameters`GetOutputParameters[]];
           areDefined = MemberQ[availPars, #]& /@ requiredSymbols;
           DisableMuonDecay["the SM field or parameter ", #, " is unknown"]& /@
              Cases[Utils`Zip[areDefined, requiredSymbols], {False, p_} :> p];
           And @@ areDefined
          ];

(*prepare usage of muon decay method*)
InitMuonDecay[eigenstates_:FlexibleSUSY`FSEigenstates] :=
    Module[{},
           MuonDecayWorks = True;
           muonDecayProblems = {};
           CheckMuonDecayInputRequirements[];
           extraLeptons = FindExtraLeptons[];
           useNPointFunctions = DecideDeltaVBNPointFunctions[FlexibleSUSY`FSDeltaVBNPointFunctions];
           If[extraLeptons && !useNPointFunctions &&
              FlexibleSUSY`FSWeakMixingAngleInput =!= FlexibleSUSY`FSMassW,
              Utils`FSFancyWarning[
                 "There are more than 3 charged leptons or neutrinos: the muon decay (Delta r) ",
                 "includes the tree-level change of the W couplings of e and mu by their mixing, ",
                 "but not the BSM vertex, box and wave-function corrections, which need ",
                 "FeynArts and FormCalc (NPointFunctions)."]];
           (*enable usage of routine SARAH`InsFields*)
           SA`CurrentStates = eigenstates;
           SARAH`InitVertexCalculation[eigenstates, False];
           SARAH`ReadVertexList[eigenstates, False, False, True];
           SARAH`MakeCouplingLists;
          ];

(* True if the SM charged leptons or neutrinos are a single multiplet with
   more than 3 generations, e.g. with vector-like leptons that mix with
   them.  The e and mu are then the two lightest charged leptons. *)
FindExtraLeptons[] :=
    Module[{nu = TreeMasses`GetSMNeutralLeptons[], ch = TreeMasses`GetSMChargedLeptons[]},
           Length[nu] == 1 && Length[ch] == 1 &&
           TreeMasses`GetDimension[nu[[1]]] >= 3 && TreeMasses`GetDimension[ch[[1]]] >= 3 &&
           (TreeMasses`GetDimension[nu[[1]]] > 3 || TreeMasses`GetDimension[ch[[1]]] > 3)
          ];

HasExtraLeptons[] := extraLeptons;

UseNPointFunctionsForDeltaVB[] := useNPointFunctions;

(* whether delta_VB^BSM is calculated with NPointFunctions: by default
   (Automatic) where the analytic calculation below doesn't apply, i.e. with
   more than 3 charged leptons or neutrinos, if FeynArts and FormCalc are
   available and the model doesn't take the W mass as input *)
DecideDeltaVBNPointFunctions[False] := False;

DecideDeltaVBNPointFunctions[Automatic] :=
    extraLeptons && FlexibleSUSY`FSFeynArtsAvailable === True &&
    FlexibleSUSY`FSFormCalcAvailable === True &&
    FlexibleSUSY`FSWeakMixingAngleInput =!= FlexibleSUSY`FSMassW;

DecideDeltaVBNPointFunctions[True] :=
    Module[{nu = TreeMasses`GetSMNeutralLeptons[], ch = TreeMasses`GetSMChargedLeptons[]},
           Utils`AssertOrQuit[
              FlexibleSUSY`FSFeynArtsAvailable === True && FlexibleSUSY`FSFormCalcAvailable === True,
              WeinbergAngle::npf, "they need FeynArts and FormCalc"];
           Utils`AssertOrQuit[
              Length[nu] == 1 && Length[ch] == 1 &&
              TreeMasses`GetDimension[nu[[1]]] >= 3 && TreeMasses`GetDimension[ch[[1]]] >= 3,
              WeinbergAngle::npf,
              "the charged leptons and the neutrinos must each be one field with at least 3 generations"];
           True
          ];

DecideDeltaVBNPointFunctions[x_] :=
    Utils`AssertOrQuit[False, WeinbergAngle::npf,
                       "FSDeltaVBNPointFunctions must be Automatic, True or False, not " <> ToString[x]];

WeinbergAngle::npf = "The BSM corrections to the muon decay can't be calculated with NPointFunctions: `1`.";

DefSMhyperCoupling[] :=
    Module[{result},
           result = "const auto gY = ";
           If[!MuonDecayWorks,
              Return[result <> "1.;"]];
           result = result <> ThresholdCorrections`GetParameter[SARAH`hyperchargeCoupling] <> " * ";
           result = result <> FlexibleSUSY`FSModelName <> "_info::normalization_";
           result = result <> CConversion`ToValidCSymbolString[SARAH`hyperchargeCoupling] <> ";";
           result
          ];

DefSMleftCoupling[] :=
    Module[{result},
           result = "const auto g2 = ";
           If[!MuonDecayWorks,
              Return[result <> "1.;"]];
           result = result <> ThresholdCorrections`GetParameter[SARAH`leftCoupling] <> " * ";
           result = result <> FlexibleSUSY`FSModelName <> "_info::normalization_";
           result = result <> CConversion`ToValidCSymbolString[SARAH`leftCoupling] <> ";";
           result
          ];

GetWPlusBoson[] :=
    Switch[TreeMasses`GetElectricCharge[SARAH`VectorW],
            1, SARAH`VectorW,
           -1, Susyno`LieGroups`conj[SARAH`VectorW],
            _, Print["Error: W Boson has charge of neither +1 nor -1"]; Null
          ];

GetBottomMass[] := ThresholdCorrections`GetParameter[TreeMasses`GetMass[TreeMasses`GetDownQuark[3,True]]];

GetTopMass[] := ThresholdCorrections`GetParameter[TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]]];

DefVZSelfEnergy[] :=
    Module[{result},
           result = "const auto pizzt   = ";
           If[!MuonDecayWorks,
              Return[result <> "0.;"]];
           result <> "Re(model->" <> SelfEnergies`CreateSelfEnergyFunctionName[{SARAH`VectorZ, SARAH`VectorZ}, 1] <> "(p));"
          ];

DefVWSelfEnergy[] :=
    Module[{result},
           result = "const auto piwwt   = ";
           If[!MuonDecayWorks,
              Return[result <> "0.;"]];
           result <> "Re(model->" <> SelfEnergies`CreateSelfEnergyFunctionName[{SARAH`VectorW, SARAH`VectorW}, 1] <> "(p));"
          ];

(* prefactor c of the Yukawa coupling y in the mass matrix entries that
   contain it, c y, e.g. v/Sqrt[2] *)
YukawaToMassPrefactorFromEntries[fermion_, yukawa_] :=
    Module[{entries, polynom},
           entries = Select[Flatten[{SARAH`MassMatrix[fermion]}], !FreeQ[#, yukawa]&];
           polynom = Factor[Plus @@ entries];
           If[Head[polynom] === Times,
              Times @@ Select[List @@ polynom, FreeQ[#, yukawa]&],
              1]
          ];

YukawaMatching[] :=
    Module[{fermion, yukawa, result, prefactor},
           fermion = {TreeMasses`GetSMTopQuarkMultiplet[],
                      TreeMasses`GetSMBottomQuarkMultiplet[],
                      TreeMasses`GetSMTauLeptonMultiplet[]};
           yukawa = {SARAH`UpYukawa, SARAH`DownYukawa, SARAH`ElectronYukawa};
           If[(Parameters`GetParameterDimensions /@ yukawa) != {{3, 3}, {3, 3}, {3, 3}},
              DisableMuonDecay["Not all SM Yukawas are 3x3 matrices"];];
           prefactor = Table[ThresholdCorrections`YukawaToMassPrefactor[fermion[[i]], yukawa[[i]]], {i, 3}];
           (* with extra charged leptons the mass matrix has entries without
              the SM Yukawa: take the prefactor from those with it *)
           If[extraLeptons,
              prefactor[[3]] = YukawaToMassPrefactorFromEntries[fermion[[3]], yukawa[[3]]]];
           If[!(And @@ Not /@ NumericQ /@ prefactor),
              DisableMuonDecay["Prefactors of SM Yukawas cannot be determined"];];
           If[!MuonDecayWorks,
              Return[""]];
           result = Parameters`CreateLocalConstRefs[prefactor] <> "\n";
           result = result <> "sm.set_Yu(Re(model->get_";
           result = result <> CConversion`ToValidCSymbolString[yukawa[[1]]] <> "()*";
           result = result <> CConversion`RValueToCFormString[prefactor[[1]]/(Global`SMvev/Sqrt[2])] <> "));\n";
           result = result <> "sm.set_Yd(Re(model->get_";
           result = result <> CConversion`ToValidCSymbolString[yukawa[[2]]] <> "()*";
           result = result <> CConversion`RValueToCFormString[prefactor[[2]]/(Global`SMvev/Sqrt[2])] <> "));\n";
           result = result <> "sm.set_Ye(Re(model->get_";
           result = result <> CConversion`ToValidCSymbolString[yukawa[[3]]] <> "()*";
           result <> CConversion`RValueToCFormString[prefactor[[3]]/(Global`SMvev/Sqrt[2])] <> "));"
          ];

DefVZVWSelfEnergies[] :=
    Module[{result},
           result = "const double sigma_Z_MZ_Model = Re(model->";
           result = result <> SelfEnergies`CreateSelfEnergyFunctionName[{SARAH`VectorZ, SARAH`VectorZ}, 1] <> "(MZ));\n";
           result = result <> "const double sigma_W_MW_Model = Re(model->";
           result <> SelfEnergies`CreateSelfEnergyFunctionName[{SARAH`VectorW, SARAH`VectorW}, 1] <> "(MW));"
          ];

DeltaAlphaHatBSM[scheme_] :=
    Module[{dahatbsm, result},
           dahatbsm = ThresholdCorrections`CalculateElectromagneticCoupling[scheme];
           result = Parameters`CreateLocalConstRefs[dahatbsm] <> "\n";
           result = result <> "delta_alpha_hat_bsm += alpha_em/(2.*Pi)*(";
           result <> CConversion`RValueToCFormString[dahatbsm] <> ");"
          ];

FindMassZ2[masses_List] := FindMass2[masses, SARAH`VectorZ];

FindMass2[masses_List, particle_] :=
    Module[{massExpr},
           massExpr = Cases[masses, TreeMasses`FSMassMatrix[{mass_}, particle, ___] :> mass];
           If[Head[massExpr] =!= List || massExpr === {},
              DisableMuonDecay["Could not find mass of ", particle, " in masses list"];
              Return[1]];
           TreeMasses`ReplaceDependenciesReverse[massExpr[[1]]]
          ];

(*extracts squared tree-level mass of Z boson before mixing with additional Z`*)
UnmixedZMass2[] :=
    Module[{ZMassMatrix, extraGaugeCouplings, submatrixList, submatrix, mass2Eigenvalues},
           ZMassMatrix = SARAH`MassMatrix[SARAH`VectorZ];
           Assert[MatrixQ[ZMassMatrix]];
           extraGaugeCouplings = Cases[SARAH`Gauge, x_ /; FreeQ[x, SARAH`hypercharge] &&
                                          FreeQ[x, SARAH`left] && FreeQ[x, SARAH`color] :> x[[4]]];
           submatrixList = ZMassMatrix[[#, #]] & /@
                              Flatten[Table[{i, j}, {i, 1, Length[ZMassMatrix]},
                                            {j, i + 1, Length[ZMassMatrix]}], 1];
           submatrix = Cases[submatrixList, x_ /; And @@ (FreeQ[x, #] & /@ extraGaugeCouplings)];
           If[Length[submatrix] != 1,
              DisableMuonDecay["Photon-Z mass matrix could not be identified"];
              Return[1]];
           mass2Eigenvalues = Eigenvalues[submatrix];
           If[Length[mass2Eigenvalues] != 2 || !MemberQ[mass2Eigenvalues, 0],
              DisableMuonDecay["Determination of UnmixedZMass2 failed"];
              Return[1]];
           Select[mass2Eigenvalues, # =!= 0 &][[1]] /. Parameters`ApplyGUTNormalization[]
          ];

(*extracts squared tree-level mass of W boson before mixing with additional W`*)
UnmixedWMass2[] :=
    Module[{WMassMatrix, extraGaugeCouplings, submatrixList, submatrix, mass2Eigenvalues},
           WMassMatrix = SARAH`MassMatrix[SARAH`VectorW];
           Assert[MatrixQ[WMassMatrix]];
           extraGaugeCouplings = Cases[SARAH`Gauge, x_ /; FreeQ[x, SARAH`hypercharge] &&
                                          FreeQ[x, SARAH`left] && FreeQ[x, SARAH`color] :> x[[4]]];
           submatrixList = WMassMatrix[[#, #]] & /@
                              Flatten[Table[{i, j}, {i, 1, Length[WMassMatrix]},
                                            {j, i + 1, Length[WMassMatrix]}], 1];
           submatrix = Cases[submatrixList, x_ /; And @@ (FreeQ[x, #] & /@ extraGaugeCouplings)];
           If[Length[submatrix] != 1,
              DisableMuonDecay["W mass matrix could not be identified"];
              Return[0]];
           mass2Eigenvalues = Eigenvalues[submatrix];
           If[Length[DeleteDuplicates[mass2Eigenvalues]] != 1,
              DisableMuonDecay["Determination of UnmixedWMass2 failed"];
              Return[0]];
           mass2Eigenvalues[[1]] /. Parameters`ApplyGUTNormalization[]
          ];

(*checks whether the Gell-Mann-Nishijima relation is valid*)
GellMannNishijimaRelationHolds[] :=
    Module[{photonMassMatrix, extraGaugeCouplings, submatrixIndices,
            BW3pos, photonEigenSystem, photonVector},
           If[FreeQ[SARAH`Gauge, SARAH`hypercharge] || FreeQ[SARAH`Gauge, SARAH`left],
              FSDebugPrint["WeinbergAngle", "Error: hypercharge or left gauge group does not exist"];
              Return[False]];
           photonMassMatrix = SARAH`MassMatrix[SARAH`VectorP];
           Assert[MatrixQ[photonMassMatrix]];
           If[Length[photonMassMatrix] > 4,
              FSDebugPrint["WeinbergAngle", "Error: neutral vector boson mass matrix is too large to be diagonalized"];
              Return[False]];
           extraGaugeCouplings = Cases[SARAH`Gauge, x_ /; FreeQ[x, SARAH`hypercharge] &&
                                          FreeQ[x, SARAH`left] && FreeQ[x, SARAH`color] :> x[[4]]];
           submatrixIndices = Flatten[Table[{i, j}, {i, 1, Length[photonMassMatrix]},
                                            {j, i + 1, Length[photonMassMatrix]}], 1];
           BW3pos = Flatten[Extract[submatrixIndices,
                                    Position[photonMassMatrix[[#, #]] & /@ submatrixIndices,
                                             x_ /; And @@ (FreeQ[x, #] & /@ extraGaugeCouplings),
                                             {1}, Heads -> False]]];
           If[Length[BW3pos] != 2,
              FSDebugPrint["WeinbergAngle", "Error: Photon-Z mass matrix could not be identified"];
              Return[False]];
           photonEigenSystem = Eigensystem[photonMassMatrix];
           photonVector = Extract[photonEigenSystem[[2]], Position[photonEigenSystem[[1]], 0]];
           If[!MemberQ[Total[Abs[Part[#, Complement[Range[Length[photonMassMatrix]],
                                                    BW3pos]] & /@ photonVector], {2}], 0],
              FSDebugPrint["WeinbergAngle", "Error: SM-like photon could not be identified"];
              Return[False]];
           True
          ];

(*calculates rho_0 from SU(2)_L representations of the Higgs multiplets as in (16) from 0801.1345[hep-ph]*)
RhoZero[] :=
    Module[{hyperchargePos, leftPos, vevlist},
           If[!GellMannNishijimaRelationHolds[],
              DisableMuonDecay["the Gell-Mann-Nishijima relation does not hold"];
              Return[1]];
           hyperchargePos = Position[SARAH`Gauge, x_ /; !FreeQ[x, SARAH`hypercharge], {1}][[1, 1]];
           leftPos = Position[SARAH`Gauge, x_ /; !FreeQ[x, SARAH`left], {1}][[1, 1]];
           vevlist = SARAH`DEFINITION[SARAH`EWSB][SARAH`VEVs];
           (*extract isospin from SU(2)_left representation and its third component from
                Gell-Mann-Nishijima formula with given hypercharge and electric charge = 0*)
           vevlist = vevlist /. {fieldname_Symbol, vevinfo_List, comp1_List, __} :>
                        Flatten[{vevinfo Boole[ReleaseHold[TreeMasses`GetElectricCharge[comp1[[1]]]] == 0],
                                 (SA`DimensionGG[fieldname, leftPos] - 1) / 2,
                                 -SA`ChargeGG[fieldname, hyperchargePos]}];
           If[!FreeQ[vevlist, None],
              DisableMuonDecay["determination of electric charge did not work"];
              Return[1]];
           Simplify[Plus @@ ((#[[3]]^2 - #[[4]]^2 + #[[3]]) Abs[#[[1]] #[[2]] Sqrt[2]]^2 & /@ vevlist) /
                       Plus @@ (2 #[[4]]^2 Abs[#[[1]] #[[2]] Sqrt[2]]^2 & /@ vevlist),
                    Element[Alternatives @@ Cases[SARAH`DEFINITION[SARAH`EWSB][SARAH`VEVs][[All, 2, 1]],
                                                  x_ /; Parameters`IsRealParameter[x]], Reals]]
          ];

ExpressWeinbergAngleInTermsOfGaugeCouplings[] :=
    Simplify[ArcCos[Sqrt[UnmixedWMass2[] / UnmixedZMass2[] / RhoZero[]]]];

(*parameters and functions transferred directly to and defined on the C++ level*)
extPars = {SINTHETAW, RHOHATRATIO, GFERMI, MW, MZ, MT, ALPHAS, RHO2, DELTARHAT1LOOP, PIZZTMZ};
Do[Format[extPars[[i]], CForm] = Format[ToString[extPars[[i]]], OutputForm], {i, Length[extPars]}];

(*returns coefficients of 1 and gamma5 in Higgs-top-top vertices*)
HiggsTopVertices[higgsName_] :=
    Module[{indexRange, indexList, topQuark, higgsVertices},
           If[FreeQ[TreeMasses`GetParticles[], higgsName] ||
                 TreeMasses`GetDimensionWithoutGoldstones[higgsName] == 0,
              Return[{}]];
           indexRange = TreeMasses`GetParticleIndices[higgsName][[All, 2]];
           If[indexRange === {},
              indexRange = {1}];
           indexList = Flatten[Table @@ {Table[ToExpression["i" <> ToString[k]], {k, Length[indexRange]}],
                                         Sequence @@ Table[{ToExpression["i" <> ToString[k]], 1,
                                                            indexRange[[k]]}, {k, Length[indexRange]}]},
                               Length[indexRange] - 1];
           topQuark = Level[TreeMasses`GetUpQuark[{3}], {Boole[ListQ[TreeMasses`GetUpQuark[{3}]]]}][[1]];
           higgsVertices =
              Vertices`StripGroupStructure[SARAH`Vertex[{bar[topQuark], topQuark, higgsName[#]}] & /@
                                              indexList, SARAH`ctNr /@ Range[4]];
           higgsVertices = Cases[higgsVertices,
                                 {{__, higgsField_}, {coeffPL_, SARAH`PL}, {coeffPR_, SARAH`PR}} /;
                                    !TreeMasses`IsGoldstone[higgsField] :>
                                 {higgsField /. List -> Sequence,
                                  Simplify[(coeffPR + coeffPL)/2], Simplify[(coeffPR - coeffPL)/2]}];
           higgsVertices
          ];

(*generalizes Higgs dependent part of (C.5) and (C.6) in hep-ph/9606211 analogous to (C.9) and (C.10)*)
HiggsContributions2LoopSM[] :=
    Module[{higgsVEV = TreeMasses`GetSMVEVExpr[Undefined], higgsDep},
           If[higgsVEV === Undefined,
              DisableMuonDecay["the SM-like VEV (SARAH's VEVSM, the parameter with ",
                               "Description -> \"EW-VEV\") is not defined through the VEVs of the model; ",
                               "with several VEVs it needs e.g. DependenceSPheno -> Sqrt[v1^2 + v2^2]"];
              Return[0]];
           higgsDep = (Abs[#[[2]]]^2 - Abs[#[[3]]]^2) RHO2[FlexibleSUSY`M[#[[1]]]/MT] &;
           Simplify[3 (GFERMI MT higgsVEV / (8 Pi^2 Sqrt[2]))^2 *
                    (Plus @@ (higgsDep /@ Join[HiggsTopVertices[SARAH`HiggsBoson],
                                               HiggsTopVertices[SARAH`PseudoScalar]]))]
          ];

(*formula according to (C.6) from hep-ph/9606211*)
DeltaRhoHat2LoopSM[]:=
    Module[{gY, alphaDRbar, expr, result},
           If[!MuonDecayWorks,
              Return[""]];
           gY = SARAH`hyperchargeCoupling FlexibleSUSY`GUTNormalization[SARAH`hyperchargeCoupling];
           alphaDRbar = gY^2 SARAH`leftCoupling^2 / (4 Pi (gY^2 + SARAH`leftCoupling^2));
           expr = (alphaDRbar ALPHAS / (4 Pi^2 SINTHETAW^2) *
                      (-2.145 MT^2/MW^2 + 1.262 Log[MT/MZ] - 2.24 - 0.85 MZ^2/MT^2) +
                   HiggsContributions2LoopSM[]) /
                  (1 + PIZZTMZ/MZ^2);
           result = Parameters`CreateLocalConstRefs[expr] <> "\n";
           result = result <> "deltaRhoHat2LoopSM = " <> Parameters`ExpressionToString[expr] <> ";";
           result
          ];

(*formula according to (C.5) from hep-ph/9606211*)
DeltaRHat2LoopSM[]:=
    Module[{gY, alphaDRbar, expr, result},
           If[!MuonDecayWorks,
              Return[""]];
           gY = SARAH`hyperchargeCoupling FlexibleSUSY`GUTNormalization[SARAH`hyperchargeCoupling];
           alphaDRbar = gY^2 SARAH`leftCoupling^2 / (4 Pi (gY^2 + SARAH`leftCoupling^2));
           expr = alphaDRbar ALPHAS / (4 Pi^2 SINTHETAW^2 (1 - SINTHETAW^2)) *
                     (2.145 MT^2/MZ^2 + 0.575 Log[MT/MZ] - 0.224 - 0.144 MZ^2/MT^2) -
                  HiggsContributions2LoopSM[] (1 - DELTARHAT1LOOP) RHOHATRATIO;
           result = Parameters`CreateLocalConstRefs[expr] <> "\n";
           result = result <> "deltaRHat2LoopSM = " <> Parameters`ExpressionToString[expr] <> ";";
           result
          ];

(*calculates tree-level value of rhohat parameter from umixed and mixed Z mass as well as RhoZero*)
RhoHatTree[]:=
    Module[{Zmass2unmixed, Zmass2mixed, expr, result},
           If[!MuonDecayWorks,
              Return[""]];
           Zmass2unmixed = UnmixedZMass2[];
           Zmass2mixed = FindMassZ2[TreeMasses`GetUnmixedParticleMasses[] /.
                                       Parameters`ApplyGUTNormalization[]];
           expr = Simplify[RhoZero[] Zmass2unmixed / Zmass2mixed /.
                              SARAH`Weinberg -> ExpressWeinbergAngleInTermsOfGaugeCouplings[],
                           SARAH`hyperchargeCoupling > 0 && SARAH`leftCoupling > 0];
           result = Parameters`CreateLocalConstRefs[expr] <> "\n";
           result = result <> "rhohat_tree = ";
           result = result <> CConversion`RValueToCFormString[expr] <> ";";
           result
          ];


(*functions for creation of wave-function renormalization, vertex and box corrections:*)

(*excludes diagrams in which an internal particle fulfills the condition excludeif*)
ExcludeDiagrams[diagrs_List, excludeif_:(False &)] :=
    Select[diagrs, !Or @@ (excludeif /@ (Cases[#, Rule[Internal[_], x_] :> x, Infinity])) &];

(*generates wave-function renormalization diagrams for given particle*)
GenerateDiagramsWave[particle_] :=
    Module[{couplings, insertrules, diagrs},
           couplings = {C[SARAH`External[1], SARAH`Internal[1], SARAH`AntiField[SARAH`Internal[2]]]};
           insertrules = {SARAH`External[1] -> particle, SARAH`Internal[1] -> SARAH`FieldToInsert[1],
                          SARAH`Internal[2] -> SARAH`FieldToInsert[2]};
           diagrs = SARAH`InsFields[{couplings /. insertrules, insertrules}];
           (*add indices for later summation*)
           diagrs = diagrs /. (Rule[SARAH`Internal[i_], x_] /; TreeMasses`GetDimension[x] > 1) :>
                                 Rule[SARAH`Internal[i], x[{ToExpression["SARAH`gI" <> ToString[i]]}]];
           diagrs = diagrs /. (Rule[SARAH`External[i_], x_] /; TreeMasses`GetDimension[x] > 1) :>
                                 Rule[SARAH`External[i], x[{ToExpression["SARAH`gO" <> ToString[i]]}]];
           diagrs = ({couplings /. #[[2]], #[[2]]}) & /@ diagrs;
           diagrs
          ];

(*colour factor of a 1-loop diagram with colourless external fields: the colour
  flows in one closed loop through all internal fields, which therefore are in the same
  colour representation (up to conjugation); the factor is its dimension*)
ColourDimension[field_] :=
    Times @@ Cases[SARAH`getIndizesWI[SARAH`getBlank[field]], {SARAH`color, n_} :> n];

ColourLoopFactor[intparticles_List] :=
    Module[{dims = DeleteCases[ColourDimension /@ intparticles, 1]},
           Which[dims === {}, 1,
                 Equal @@ dims, First[dims],
                 True, Utils`FSFancyWarning["Internal fields of a delta_VB diagram in different colour representations: ",
                                            intparticles]; 1]
          ];

(*calculates contribution from given wave-function renormalization diagram*)
WaveResult[diagr_List, includeGoldstones_] :=
    Module[{coupl, intparticles, intfermion, intscalar, result, intpartwithindex},
           coupl = (diagr[[1, 1]] /. C[a__] -> SARAH`Cp[a])[SARAH`PL];
           intparticles = ({SARAH`Internal[1], SARAH`Internal[2]} /. diagr[[2]]) /.
                             {SARAH`bar[p_] :> p, Susyno`LieGroups`conj[p_] :> p};
           If[Select[intparticles, TreeMasses`IsFermion] === {},
              Utils`FSFancyWarning["No internal fermion in wave function diagram"];
              Return[0]];
           intfermion = Select[intparticles, TreeMasses`IsFermion][[1]];
           If[Select[intparticles, TreeMasses`IsScalar] === {},
              Utils`FSFancyWarning["No internal scalar in wave function diagram"];
              Return[0]];
           intscalar = Select[intparticles, TreeMasses`IsScalar][[1]];
           result = -ColourLoopFactor[intparticles] coupl Susyno`LieGroups`conj[coupl] *
                    SARAH`B1[0, SARAH`Mass2[intfermion], SARAH`Mass2[intscalar]];
           (*add sums over internal particles*)
           intpartwithindex = Reverse[Cases[intparticles, _[{_}]]];
           Do[result = FlexibleSUSY`SUM[
                          intpartwithindex[[i, 1, 1]],
                          If[includeGoldstones, 0,
                             TreeMasses`GetDimensionStartSkippingGoldstones[intpartwithindex[[i]]] - 1],
                          TreeMasses`GetDimension[intpartwithindex[[i]]] - 1,
                          result],
              {i, Length[intpartwithindex]}];
           result
          ];

(*combines generation of diagrams and calculation of their contributions*)
CompleteWaveResult[particle_, includeGoldstones_] :=
    Plus @@ (WaveResult[#, includeGoldstones] &) /@
       ExcludeDiagrams[GenerateDiagramsWave[particle],
		       (TreeMasses`IsSMHiggs[#] ||
                       If[includeGoldstones, TreeMasses`IsVector[#],
                          TreeMasses`IsVector[#] || TreeMasses`IsGoldstone[#]])&];

(*returns the complete wave-function renormalization part of deltaVB*)
DeltaVBwave[includeGoldstones_:False] :=
    Module[{neutrinofields, neutrinoresult, chargedleptonfields, chargedleptonresult},
           If[!MuonDecayWorks || extraLeptons || useNPointFunctions,
              Return[{}]];
           neutrinofields = TreeMasses`GetSMNeutralLeptons[];
           If[Length[neutrinofields] == 1,
              If[TreeMasses`GetDimension[neutrinofields[[1]]] != 3,
                 DisableMuonDecay["DeltaVBwave does not work since there are not 3 neutrinos (but ", TreeMasses`GetDimension[neutrinofields[[1]]], ")"];
                 Return[{}]];
              neutrinoresult =
                 {WeinbergAngle`DeltaVB[{WeinbergAngle`fswave, {SARAH`gO1}, neutrinofields[[1]]},
                                        CompleteWaveResult[neutrinofields[[1]], includeGoldstones]]},
              If[Length[neutrinofields] != 3,
                 DisableMuonDecay["DeltaVBwave does not work since there are ",
                            "neither 1 nor 3 neutrino fields"];
                 Return[{}]];
              If[TreeMasses`GetDimension[neutrinofields[[1]]] != 1 ||
                    TreeMasses`GetDimension[neutrinofields[[2]]] != 1,
                 DisableMuonDecay["definition of neutrino fields not supported"];
                 Return[{}]];
              neutrinoresult =
                 {WeinbergAngle`DeltaVB[{WeinbergAngle`fswave, {}, neutrinofields[[1]]},
                                        CompleteWaveResult[neutrinofields[[1]], includeGoldstones]],
                  WeinbergAngle`DeltaVB[{WeinbergAngle`fswave, {}, neutrinofields[[2]]},
                                        CompleteWaveResult[neutrinofields[[2]], includeGoldstones]]}];
           chargedleptonfields = TreeMasses`GetSMChargedLeptons[];
           If[Length[chargedleptonfields] == 1,
              If[TreeMasses`GetDimension[chargedleptonfields[[1]]] != 3,
                 DisableMuonDecay["DeltaVBwave does not work since there are not 3 charged leptons"];
                 Return[{}]];
              chargedleptonresult =
                 {WeinbergAngle`DeltaVB[{WeinbergAngle`fswave, {SARAH`gO1}, chargedleptonfields[[1]]},
                                        CompleteWaveResult[chargedleptonfields[[1]], includeGoldstones]]},
              If[Length[chargedleptonfields] != 3,
                 DisableMuonDecay["DeltaVBwave does not work since there are ",
                            "neither 1 nor 3 charged lepton fields"];
                 Return[{}]];
              If[TreeMasses`GetDimension[chargedleptonfields[[1]]] != 1 ||
                    TreeMasses`GetDimension[chargedleptonfields[[2]]] != 1,
                 DisableMuonDecay["definition of charged lepton fields not supported"];
                 Return[{}]];
              chargedleptonresult =
                 {WeinbergAngle`DeltaVB[{WeinbergAngle`fswave, {}, chargedleptonfields[[1]]},
                                        CompleteWaveResult[chargedleptonfields[[1]], includeGoldstones]],
                  WeinbergAngle`DeltaVB[{WeinbergAngle`fswave, {}, chargedleptonfields[[2]]},
                                        CompleteWaveResult[chargedleptonfields[[2]], includeGoldstones]]}];
           Join[neutrinoresult, chargedleptonresult]
          ];

(*generates vertex diagrams for given external particles*)
GenerateDiagramsVertex[part1_, part2_, part3_] :=
    Module[{couplings, insertrules, diagrs},
           couplings = {C[SARAH`External[1], SARAH`AntiField[SARAH`Internal[2]], SARAH`Internal[3]],
                        C[SARAH`External[2], SARAH`Internal[1], SARAH`AntiField[SARAH`Internal[3]]],
                        C[SARAH`External[3], SARAH`AntiField[SARAH`Internal[1]], SARAH`Internal[2]]};
           insertrules =
              {SARAH`External[1] -> part1, SARAH`External[2] -> part2, SARAH`External[3] -> part3,
               SARAH`Internal[1] -> SARAH`FieldToInsert[1], SARAH`Internal[2] -> SARAH`FieldToInsert[2],
               SARAH`Internal[3] -> SARAH`FieldToInsert[3]};
           diagrs = SARAH`InsFields[{couplings /. insertrules, insertrules}];
           (*add indices for later summation*)
           diagrs = diagrs /. (Rule[SARAH`Internal[i_], x_] /; TreeMasses`GetDimension[x] > 1) :>
                                 Rule[SARAH`Internal[i], x[{ToExpression["SARAH`gI" <> ToString[i]]}]];
           diagrs = diagrs /. (Rule[SARAH`External[i_], x_] /; TreeMasses`GetDimension[x] > 1) :>
                                 Rule[SARAH`External[i], x[{ToExpression["SARAH`gO" <> ToString[i]]}]];
           diagrs = ({couplings /. #[[2]], #[[2]]}) & /@ diagrs;
           diagrs
          ];

(*True for Majorana fermions and outgoing Dirac fermions*)
IsOutgoingFermion[particle_] := TreeMasses`IsFermion[particle] &&
                                   (!FreeQ[particle, SARAH`bar] || SARAH`AntiField[particle] === particle);

(*True for Majorana Fermions and incoming Dirac fermions*)
IsIncomingFermion[particle_] := TreeMasses`IsFermion[particle] && FreeQ[particle, SARAH`bar];

(*calculates contribution from given vertex diagram with 1 internal fermion and 2 internal scalars*)
VertexResultFSS[diagr_List, includeGoldstones_] :=
    Module[{extparticles, extvectorindex, extoutindex, extinindex, inscalar, outscalar, couplSSV,
            scalarsoutin, factor, couplFFSout, couplFFSin, intparticles, intfermion, intscalars,
            result, intpartwithindex},
           extparticles = {SARAH`External[1], SARAH`External[2], SARAH`External[3]} /. diagr[[2]];
           extvectorindex = Position[extparticles, x_ /; TreeMasses`IsVector[x],
                                     {1}, Heads -> False][[1, 1]];
           extoutindex = Position[extparticles, x_ /; IsOutgoingFermion[x], {1}, Heads -> False][[1, 1]];
           extinindex = Complement[{1, 2, 3}, {extvectorindex, extoutindex}][[1]];
           (*scalars with incoming and outgoing momentum at SSV vertex*)
           inscalar = SARAH`AntiField[Select[List @@ diagr[[1, extinindex]], TreeMasses`IsScalar][[1]]];
           outscalar = SARAH`AntiField[Select[List @@ diagr[[1, extoutindex]], TreeMasses`IsScalar][[1]]];
           couplSSV = diagr[[1, extvectorindex]] /. C[a__] -> SARAH`Cp[a];
           scalarsoutin = List @@ Take[Vertices`SortCp[couplSSV], 2];
           (*momentum direction at SSV vertex has to be correct*)
           (*coupling convention assumes first scalar to be outgoing and second one to be incoming*)
           If[scalarsoutin === {outscalar, inscalar},
              factor = 1,
              If[scalarsoutin === {inscalar, outscalar},
                 factor = -1,
                 Utils`FSFancyWarning["Scalar direction could not be determined"];
                 Return[0]]];
           couplSSV = factor couplSSV;
           couplFFSout = (diagr[[1, extoutindex]] /. C[a__] -> SARAH`Cp[a])[SARAH`PR];
           couplFFSin = (diagr[[1, extinindex]] /. C[a__] -> SARAH`Cp[a])[SARAH`PL];
           intparticles = ({SARAH`Internal[1], SARAH`Internal[2], SARAH`Internal[3]} /. diagr[[2]]) /.
                             {SARAH`bar[p_] :> p, Susyno`LieGroups`conj[p_] :> p};
           intfermion = Select[intparticles, TreeMasses`IsFermion][[1]];
           intscalars = Select[intparticles, TreeMasses`IsScalar];
           result = 1/2 ColourLoopFactor[intparticles] couplSSV couplFFSout couplFFSin *
                    (1/2 + SARAH`B0[0, SARAH`Mass2[intscalars[[1]]], SARAH`Mass2[intscalars[[2]]]] +
                     SARAH`Mass2[intfermion] SARAH`C0[SARAH`Mass2[intfermion], SARAH`Mass2[intscalars[[1]]],
                                                      SARAH`Mass2[intscalars[[2]]]]);
           (*add sums over internal particles*)
           intpartwithindex = Reverse[Cases[intparticles, _[{_}]]];
           Do[result = FlexibleSUSY`SUM[
                          intpartwithindex[[i, 1, 1]],
                          If[includeGoldstones, 0,
                             TreeMasses`GetDimensionStartSkippingGoldstones[intpartwithindex[[i]]] - 1],
                          TreeMasses`GetDimension[intpartwithindex[[i]]] - 1,
                          result],
              {i, Length[intpartwithindex]}];
           result
          ];

(*calculates contribution from given vertex diagram with 2 internal fermions and 1 internal scalar*)
VertexResultFFS[diagr_List, includeGoldstones_] :=
    Module[{extparticles, extvectorindex, extoutindex, extinindex, fermiondirectok1, fermiondirectok2,
            needfermionflip, innaturalorder, orderedparticles, couplFFVPL, couplFFVPR,
            couplFFSout, couplFFSin, intparticles, intfermions, intscalar, result, intpartwithindex},
           extparticles = {SARAH`External[1], SARAH`External[2], SARAH`External[3]} /. diagr[[2]];
           extvectorindex = Position[extparticles, x_ /; TreeMasses`IsVector[x],
                                     {1}, Heads -> False][[1, 1]];
           extoutindex = Position[extparticles, x_ /; IsOutgoingFermion[x], {1}, Heads -> False][[1, 1]];
           extinindex = Complement[{1, 2, 3}, {extvectorindex, extoutindex}][[1]];
           (*is fermion flip necessary?*)
           fermiondirectok1 =
              Or @@ IsIncomingFermion /@
                 Complement[List @@ diagr[[1, extoutindex]], {SARAH`External[extoutindex]} /. diagr[[2]]];
           fermiondirectok2 =
              Or @@ IsOutgoingFermion /@
                 Complement[List @@ diagr[[1, extinindex]], {SARAH`External[extinindex]} /. diagr[[2]]];
           needfermionflip = !(fermiondirectok1 && fermiondirectok2);
           (*are fermions in natural order (outgoing before incoming)?*)
           innaturalorder = (IsOutgoingFermion[#[[1]]] && IsIncomingFermion[#[[2]]]) & @
                               Select[List @@ diagr[[1, extvectorindex]], TreeMasses`IsFermion];
           orderedparticles = If[innaturalorder,
                                 List @@ diagr[[1, extvectorindex]],
                                 Reverse[List @@ diagr[[1, extvectorindex]]]];
           (*use non-flipped or flipped FFV vertex appropriately*)
           couplFFVPL = (SARAH`Cp @@ If[needfermionflip,
                                        Reverse[orderedparticles],
                                        orderedparticles])[SARAH`PL];
           couplFFVPR = (SARAH`Cp @@ If[needfermionflip,
                                        Reverse[orderedparticles],
                                        orderedparticles])[SARAH`PR];
           couplFFSout = (diagr[[1, extoutindex]] /. C[a__] -> SARAH`Cp[a])[SARAH`PR];
           couplFFSin = (diagr[[1, extinindex]] /. C[a__] -> SARAH`Cp[a])[SARAH`PL];
           intparticles = ({SARAH`Internal[1], SARAH`Internal[2], SARAH`Internal[3]} /. diagr[[2]]) /.
                             {SARAH`bar[p_] :> p, Susyno`LieGroups`conj[p_] :> p};
           intfermions = Select[intparticles, TreeMasses`IsFermion];
           intscalar = Select[intparticles, TreeMasses`IsScalar][[1]];
           result = ColourLoopFactor[intparticles] couplFFSout couplFFSin *
                    (-couplFFVPL FlexibleSUSY`M[intfermions[[1]]] FlexibleSUSY`M[intfermions[[2]]] *
                        SARAH`C0[SARAH`Mass2[intscalar], SARAH`Mass2[intfermions[[1]]],
                                 SARAH`Mass2[intfermions[[2]]]] +
                     1/2 couplFFVPR *
                        (-1/2 + SARAH`B0[0, SARAH`Mass2[intfermions[[1]]], SARAH`Mass2[intfermions[[2]]]] +
                         SARAH`Mass2[intscalar] SARAH`C0[SARAH`Mass2[intscalar],
                                                         SARAH`Mass2[intfermions[[1]]],
                                                         SARAH`Mass2[intfermions[[2]]]]));
           (*add sums over internal particles*)
           intpartwithindex = Reverse[Cases[intparticles, _[{_}]]];
           Do[result = FlexibleSUSY`SUM[
                          intpartwithindex[[i, 1, 1]],
                          If[includeGoldstones, 0,
                             TreeMasses`GetDimensionStartSkippingGoldstones[intpartwithindex[[i]]] - 1],
                          TreeMasses`GetDimension[intpartwithindex[[i]]] - 1,
                          result],
              {i, Length[intpartwithindex]}];
           result
          ];

(*calculates contribution from given vertex diagram*)
VertexResult[diagr_List, includeGoldstones_] :=
    Module[{intparticles, nFermions, nScalars},
           intparticles = {SARAH`Internal[1], SARAH`Internal[2], SARAH`Internal[3]} /. diagr[[2]];
           nFermions = Count[TreeMasses`IsFermion /@ intparticles, True];
           nScalars = Count[TreeMasses`IsScalar /@ intparticles, True];
           Switch[{nFermions, nScalars},
                  {1, 2}, VertexResultFSS[diagr, includeGoldstones],
                  {2, 1}, VertexResultFFS[diagr, includeGoldstones],
                  _, Utils`FSFancyWarning["Vertex diagram type not supported"];
                     0]
          ];

(*calculates tree-level vertex result for normalization of one-loop results*)
VertexTreeResult[part1_, part2_] :=
    Module[{part1withindex, part2withindex},
           If[TreeMasses`GetDimension[part1] > 1,
              part1withindex = part1[{SARAH`gO1}],
              part1withindex = part1];
           If[TreeMasses`GetDimension[part2] > 1,
              part2withindex = part2[{SARAH`gO2}],
              part2withindex = part2];
           If[TreeMasses`GetDimension[SARAH`VectorW] != 1,
              DisableMuonDecay["W boson is not defined uniquely or at all"];
              Return[1]];
           SARAH`Cp[part2withindex, part1withindex, GetWPlusBoson[]][SARAH`PL]
          ];

(*combines generation of diagrams and calculation of their contributions*)
CompleteVertexResult[part1_, part2_, includeGoldstones_] :=
    HoldForm[Evaluate[
       (Plus @@ (VertexResult[#, includeGoldstones] &) /@
          ExcludeDiagrams[GenerateDiagramsVertex[part1, part2, GetWPlusBoson[]],
                          If[includeGoldstones, TreeMasses`IsVector,
                             TreeMasses`IsVector[#] || TreeMasses`IsGoldstone[#] &]])]] /
    VertexTreeResult[part1, part2];

(*returns the complete vertex part of deltaVB*)
DeltaVBvertex[includeGoldstones_:False] :=
    Module[{neutrinofields, chargedleptonfields, result},
           If[!MuonDecayWorks || extraLeptons || useNPointFunctions,
              Return[{}]];
           neutrinofields = TreeMasses`GetSMNeutralLeptons[];
           chargedleptonfields = TreeMasses`GetSMChargedLeptons[];
           If[Length[neutrinofields] != Length[chargedleptonfields],
              DisableMuonDecay["DeltaVBvertex does not work since the numbers of ",
                         "neutrino and charged lepton fields are different"];
              Return[{}]];
           If[Length[neutrinofields] == 1,
              If[TreeMasses`GetDimension[neutrinofields[[1]]] != 3 ||
                    TreeMasses`GetDimension[chargedleptonfields[[1]]] != 3,
                 DisableMuonDecay["DeltaVBvertex does not work since there are ",
                            "not 3 neutrinos and 3 charged leptons"];
                 Return[{}]];
              result = {WeinbergAngle`DeltaVB[{WeinbergAngle`fsvertex, {SARAH`gO1, SARAH`gO2}},
                                              CompleteVertexResult[chargedleptonfields[[1]],
                                                                   SARAH`bar[neutrinofields[[1]]],
                                                                   includeGoldstones]]},
              If[Length[neutrinofields] != 3,
                 DisableMuonDecay["DeltaVBvertex does not work since there are ",
                            "neither 1 nor 3 neutrino fields"];
                 Return[{}]];
              If[Or @@ ((TreeMasses`GetDimension[#] != 1) & /@
                           {neutrinofields[[1]], neutrinofields[[2]],
                            chargedleptonfields[[1]], chargedleptonfields[[2]]}),
                 DisableMuonDecay["definition of neutrino or charged lepton fields not supported"];
                 Return[{}]];
              result = {WeinbergAngle`DeltaVB[{WeinbergAngle`fsvertex, {}, chargedleptonfields[[1]],
                                               neutrinofields[[1]]},
                                              CompleteVertexResult[chargedleptonfields[[1]],
                                                                   SARAH`bar[neutrinofields[[1]]],
                                                                   includeGoldstones]],
                        WeinbergAngle`DeltaVB[{WeinbergAngle`fsvertex, {}, chargedleptonfields[[2]],
                                               neutrinofields[[2]]},
                                              CompleteVertexResult[chargedleptonfields[[2]],
                                                                   SARAH`bar[neutrinofields[[2]]],
                                                                   includeGoldstones]]}];
           result
          ];

(*generates box diagrams for given external particles*)
GenerateDiagramsBox[part1_, part2_, part3_, part4_] :=
    Module[{couplings1, couplings2, couplings3, insertrules, diagrs1, diagrs2, diagrs3},
           couplings1 = {C[SARAH`External[1], SARAH`Internal[4], SARAH`AntiField[SARAH`Internal[1]]],
                         C[SARAH`External[2], SARAH`Internal[1], SARAH`AntiField[SARAH`Internal[2]]],
                         C[SARAH`External[3], SARAH`Internal[2], SARAH`AntiField[SARAH`Internal[3]]],
                         C[SARAH`External[4], SARAH`Internal[3], SARAH`AntiField[SARAH`Internal[4]]]};
           couplings2 = {C[SARAH`External[1], SARAH`Internal[4], SARAH`AntiField[SARAH`Internal[1]]],
                         C[SARAH`External[2], SARAH`Internal[1], SARAH`AntiField[SARAH`Internal[2]]],
                         C[SARAH`External[3], SARAH`Internal[3], SARAH`AntiField[SARAH`Internal[4]]],
                         C[SARAH`External[4], SARAH`Internal[2], SARAH`AntiField[SARAH`Internal[3]]]};
           couplings3 = {C[SARAH`External[1], SARAH`Internal[4], SARAH`AntiField[SARAH`Internal[1]]],
                         C[SARAH`External[2], SARAH`Internal[2], SARAH`AntiField[SARAH`Internal[3]]],
                         C[SARAH`External[3], SARAH`Internal[1], SARAH`AntiField[SARAH`Internal[2]]],
                         C[SARAH`External[4], SARAH`Internal[3], SARAH`AntiField[SARAH`Internal[4]]]};
           insertrules =
              {SARAH`External[1] -> part1, SARAH`External[2] -> part2,
               SARAH`External[3] -> part3, SARAH`External[4] -> part4,
               SARAH`Internal[1] -> SARAH`FieldToInsert[1], SARAH`Internal[2] -> SARAH`FieldToInsert[2],
               SARAH`Internal[3] -> SARAH`FieldToInsert[3], SARAH`Internal[4] -> SARAH`FieldToInsert[4]};
           diagrs1 = SARAH`InsFields[{couplings1 /. insertrules, insertrules}];
           diagrs2 = SARAH`InsFields[{couplings2 /. insertrules, insertrules}];
           diagrs3 = SARAH`InsFields[{couplings3 /. insertrules, insertrules}];
           (*add indices for later summation*)
           {diagrs1, diagrs2, diagrs3} =
              {diagrs1, diagrs2, diagrs3} /.
              (Rule[SARAH`Internal[i_], x_] /; TreeMasses`GetDimension[x] > 1) :>
                 Rule[SARAH`Internal[i], x[{ToExpression["SARAH`gI" <> ToString[i]]}]];
           {diagrs1, diagrs2, diagrs3} =
              {diagrs1, diagrs2, diagrs3} /.
              (Rule[SARAH`External[i_], x_] /; TreeMasses`GetDimension[x] > 1) :>
                 Rule[SARAH`External[i], x[{ToExpression["SARAH`gO" <> ToString[i]]}]];
           (*add topoNr to distinguish different topologies -> appropriate result can later be calculated*)
           diagrs1 = ({couplings1 /. #[[2]], Append[#[[2]], WeinbergAngle`topoNr -> 1]}) & /@ diagrs1;
           diagrs2 = ({couplings2 /. #[[2]], Append[#[[2]], WeinbergAngle`topoNr -> 2]}) & /@ diagrs2;
           diagrs3 = ({couplings3 /. #[[2]], Append[#[[2]], WeinbergAngle`topoNr -> 3]}) & /@ diagrs3;
           Join[diagrs1, diagrs2, diagrs3]
          ];

(*calculates contribution from given box diagram*)
BoxResult[diagr_List, includeGoldstones_] :=
    Module[{couplMu, couplMuNeutr, couplElNeutr, couplEl,
            intparticles, intfermions, toponr, result, intpartwithindex},
           couplMu = (diagr[[1, 1]] /. C[a__] -> SARAH`Cp[a])[SARAH`PL];
           couplMuNeutr = (diagr[[1, 2]] /. C[a__] -> SARAH`Cp[a])[SARAH`PR];
           couplElNeutr = (diagr[[1, 3]] /. C[a__] -> SARAH`Cp[a])[SARAH`PL];
           couplEl = (diagr[[1, 4]] /. C[a__] -> SARAH`Cp[a])[SARAH`PR];
           intparticles = ({SARAH`Internal[1], SARAH`Internal[2],
                            SARAH`Internal[3], SARAH`Internal[4]} /. diagr[[2]]) /.
                             {SARAH`bar[p_] :> p, Susyno`LieGroups`conj[p_] :> p};
           If[Length[Select[intparticles, TreeMasses`IsFermion]] != 2,
              Utils`FSFancyWarning["Not 2 internal fermions in box diagram"];
              Return[0]];
           If[Length[Select[intparticles, TreeMasses`IsScalar]] != 2,
              Utils`FSFancyWarning["Not 2 internal scalars in box diagram"];
              Return[0]];
           intfermions = Select[intparticles, TreeMasses`IsFermion];
           toponr = WeinbergAngle`topoNr /. diagr[[2]];
           result = ColourLoopFactor[intparticles] couplMu couplMuNeutr couplElNeutr couplEl;
           If[toponr == 1,
              result = result * SARAH`D27[Sequence @@ SARAH`Mass2 /@ intparticles]];
           If[toponr == 2 && TreeMasses`IsFermion[intparticles[[1]]],
              result = result * (-1) * SARAH`D27[Sequence @@ SARAH`Mass2 /@ intparticles]];
           If[toponr == 2 && TreeMasses`IsScalar[intparticles[[1]]],
              result = result * 1/2 * FlexibleSUSY`M[intfermions[[1]]] FlexibleSUSY`M[intfermions[[2]]] *
                       SARAH`D0[Sequence @@ SARAH`Mass2 /@ intparticles]];
           If[toponr == 3 && TreeMasses`IsFermion[intparticles[[1]]],
              result = result * 1/2 * FlexibleSUSY`M[intfermions[[1]]] FlexibleSUSY`M[intfermions[[2]]] *
                       SARAH`D0[Sequence @@ SARAH`Mass2 /@ intparticles]];
           If[toponr == 3 && TreeMasses`IsScalar[intparticles[[1]]],
              result = result * (-1) * SARAH`D27[Sequence @@ SARAH`Mass2 /@ intparticles]];
           (*add sums over internal particles*)
           intpartwithindex = Reverse[Cases[intparticles, _[{_}]]];
           Do[result = FlexibleSUSY`SUM[
                          intpartwithindex[[i, 1, 1]],
                          If[includeGoldstones, 0,
                             TreeMasses`GetDimensionStartSkippingGoldstones[intpartwithindex[[i]]] - 1],
                          TreeMasses`GetDimension[intpartwithindex[[i]]] - 1,
                          result],
              {i, Length[intpartwithindex]}];
           result
          ];

(*combines generation of diagrams and calculation of their contributions*)
CompleteBoxResult[part1_, part2_, part3_, part4_, includeGoldstones_] :=
    Plus @@ (BoxResult[#, includeGoldstones] &) /@
       ExcludeDiagrams[GenerateDiagramsBox[part1, part2, part3, part4],
                       If[includeGoldstones, TreeMasses`IsVector,
                          TreeMasses`IsVector[#] || TreeMasses`IsGoldstone[#] &]];

(*returns the complete box part of deltaVB*)
DeltaVBbox[includeGoldstones_:False] :=
    Module[{neutrinofields, chargedleptonfields, result},
           If[!MuonDecayWorks || extraLeptons || useNPointFunctions,
              Return[{}]];
           neutrinofields = TreeMasses`GetSMNeutralLeptons[];
           chargedleptonfields = TreeMasses`GetSMChargedLeptons[];
           If[Length[neutrinofields] != Length[chargedleptonfields],
              DisableMuonDecay["DeltaVBbox does not work since the numbers of ",
                         "neutrino and charged lepton fields are different"];
              Return[{}]];
           If[Length[neutrinofields] == 1,
              If[TreeMasses`GetDimension[neutrinofields[[1]]] != 3 ||
                    TreeMasses`GetDimension[chargedleptonfields[[1]]] != 3,
                 DisableMuonDecay["DeltaVBbox does not work since there are ",
                            "not 3 neutrinos and 3 charged leptons"];
                 Return[{}]];
              result = {WeinbergAngle`DeltaVB[{WeinbergAngle`fsbox, {SARAH`gO1, SARAH`gO2,
                                                                     SARAH`gO3, SARAH`gO4}},
                                              CompleteBoxResult[chargedleptonfields[[1]],
                                                                SARAH`bar[neutrinofields[[1]]],
                                                                neutrinofields[[1]],
                                                                SARAH`bar[chargedleptonfields[[1]]],
                                                                includeGoldstones]]},
              If[Length[neutrinofields] != 3,
                 DisableMuonDecay["DeltaVBbox does not work since there are ",
                            "neither 1 nor 3 neutrino fields"];
                 Return[{}]];
              If[Or @@ ((TreeMasses`GetDimension[#] != 1) & /@
                           {neutrinofields[[1]], neutrinofields[[2]],
                            chargedleptonfields[[1]], chargedleptonfields[[2]]}),
                 DisableMuonDecay["definition of neutrino or charged lepton fields not supported"];
                 Return[{}]];
              result = {WeinbergAngle`DeltaVB[{WeinbergAngle`fsbox, {}},
                                              CompleteBoxResult[chargedleptonfields[[2]],
                                                                SARAH`bar[neutrinofields[[2]]],
                                                                neutrinofields[[1]],
                                                                SARAH`bar[chargedleptonfields[[1]]],
                                                                includeGoldstones]]}];
           result
          ];

indextype = CConversion`CreateCType[CConversion`ScalarType[CConversion`integerScalarCType]];

AddIndices[{}] := "";

AddIndices[{ind_}] := indextype <> " " <> CConversion`ToValidCSymbolString[ind];

AddIndices[{ind1_, ind2_}] :=
    indextype <> " " <> CConversion`ToValidCSymbolString[ind1] <> ", " <>
    indextype <> " " <> CConversion`ToValidCSymbolString[ind2];

AddIndices[{ind1_, ind2_, ind3_, ind4_}] :=
    indextype <> " " <> CConversion`ToValidCSymbolString[ind1] <> ", " <>
    indextype <> " " <> CConversion`ToValidCSymbolString[ind2] <> ", " <>
    indextype <> " " <> CConversion`ToValidCSymbolString[ind3] <> ", " <>
    indextype <> " " <> CConversion`ToValidCSymbolString[ind4];

CreateContributionName[WeinbergAngle`DeltaVB[{type_, {___}}, _]] :=
    "delta_vb_" <> StringReplace[CConversion`ToValidCSymbolString[type],
                                 StartOfString ~~ "fs" ~~ rest_ :> rest];

CreateContributionName[WeinbergAngle`DeltaVB[{type_, {___}, spec_}, _]] :=
    "delta_vb_" <> StringReplace[CConversion`ToValidCSymbolString[type],
                                 StartOfString ~~ "fs" ~~ rest_ :> rest] <>
    "_" <> CConversion`ToValidCSymbolString[spec];

CreateContributionName[WeinbergAngle`DeltaVB[{type_, {___}, spec1_, spec2_}, _]] :=
    "delta_vb_" <> StringReplace[CConversion`ToValidCSymbolString[type],
                                 StartOfString ~~ "fs" ~~ rest_ :> rest] <>
    "_" <> CConversion`ToValidCSymbolString[spec1] <> "_" <> CConversion`ToValidCSymbolString[spec2];

CreateContributionPrototype[deltaVBcontri_WeinbergAngle`DeltaVB] :=
    CreateContributionName[deltaVBcontri] <> "(" <> AddIndices[deltaVBcontri[[1, 2]]] <> ") const";

(*creates C++ code for given part of deltaVB*)
(*based on CreateNPointFunction from SelfEnergies.m*)
(* The loop functions and couplings are calculated once and stored in
   tables (see SelfEnergies`TabulateCalls), instead of once in each
   iteration of the innermost sum.  The terms of the sum are added one
   by one, in the same order as in the expression, so that the result
   doesn't change to the last bit. *)
CreateDeltaVBContribution[deltaVBcontri_WeinbergAngle`DeltaVB, vertexRules_List, couplingHeads_List] :=
    Module[{expr, simp, terms, fixed, tableDefs, termStrs, functionName, type, prototype, decl, body},
           expr = ReleaseHold[deltaVBcontri[[2]]];
           functionName = CreateContributionPrototype[deltaVBcontri];
           type = CConversion`CreateCType[CConversion`ScalarType[CConversion`complexScalarCType]];
           prototype = type <> " " <> functionName <> ";\n";
           decl = "\n" <> type <> " CLASSNAME::" <> functionName <> "\n{\n";
           simp = Parameters`SimplifyForCConversion[expr /. vertexRules /. a_[List[i__]] :> a[i]];
           terms = If[Head[simp] === Plus, List @@ simp, {simp}];
           (* the external indices are function arguments *)
           fixed = CConversion`ToValidCSymbolString /@ deltaVBcontri[[1, 2]];
           {tableDefs, termStrs} = SelfEnergies`TabulateCalls[terms, couplingHeads, {}, fixed];
           body = Parameters`CreateLocalConstRefs[expr] <> "\n";
           body = body <> tableDefs <> If[tableDefs =!= "", "\n", ""];
           body = body <> type <> " result;\n\n" <>
                  If[Head[simp] === Plus,
                     StringJoin[("result += " <> # <> ";\n")& /@ termStrs],
                     "result = " <> First[termStrs] <> ";\n"];
           body = body <> "\nreturn result;\n";
           body = TextFormatting`IndentText[TextFormatting`WrapLines[body]];
           decl = decl <> body <> "}\n";
           {prototype, decl}
          ];

PrintDeltaVBContributionName[WeinbergAngle`DeltaVB[{WeinbergAngle`fswave, {}, part_}, _]] :=
    "deltaVB wave-function contribution for field " <> CConversion`ToValidCSymbolString[part];

PrintDeltaVBContributionName[WeinbergAngle`DeltaVB[{WeinbergAngle`fswave, {idx_}, part_}, _]] :=
    "deltaVB wave-function contribution for field " <> CConversion`ToValidCSymbolString[part] <>
    "[" <> CConversion`ToValidCSymbolString[idx] <> "]";

PrintDeltaVBContributionName[WeinbergAngle`DeltaVB[{WeinbergAngle`fsvertex, {}, part1_, part2_}, _]] :=
    "deltaVB vertex contribution for fields " <> CConversion`ToValidCSymbolString[part1] <>
    ", " <> CConversion`ToValidCSymbolString[part2];

PrintDeltaVBContributionName[WeinbergAngle`DeltaVB[{WeinbergAngle`fsvertex, {__}}, _]] :=
    "deltaVB vertex contribution";

PrintDeltaVBContributionName[WeinbergAngle`DeltaVB[{WeinbergAngle`fsbox, {___}}, _]] :=
    "deltaVB box contribution";

PrintDeltaVBContributionName[WeinbergAngle`DeltaVB[{WeinbergAngle`fstree, {___}}, _]] :=
    "squared tree-level W couplings of the leptons";

(*creates C++ code for needed couplings and all parts of deltaVB*)
(*based on CreateNPointFunctions from SelfEnergies.m*)
CreateDeltaVBContributions[deltaVBcontris_List, vertexRules_List] :=
    Module[{k, relevantVertexRules, prototypes = "", defs = "", vertexFunctionNames = {}, couplingHeads, p, d},
           Print["Converting vertex functions ..."];
           relevantVertexRules = Cases[vertexRules, r:(Rule[a_, b_] /; !FreeQ[deltaVBcontris, a])];
           {prototypes, defs, vertexFunctionNames} =
              SelfEnergies`CreateVertexExpressions[relevantVertexRules, False];
           couplingHeads = DeleteDuplicates @ Cases[vertexFunctionNames, (Rule | RuleDelayed)[_, h_Symbol[___]] :> h];
           Print["Generating C++ code for deltaVB ..."];
           For[k = 1, k <= Length[deltaVBcontris], k++,
               FSDebugPrint["WeinbergAngle", "   ", PrintDeltaVBContributionName[deltaVBcontris[[k]]]];
               {p, d} = CreateDeltaVBContribution[deltaVBcontris[[k]], vertexFunctionNames, couplingHeads];
               prototypes = prototypes <> p;
               defs = defs <> d];
           {prototypes, defs}
          ];

GetNeutrinoIndex[] :=
    Module[{k, neutrinofield, chargedleptonfield, coupl, result = ""},
           If[!MuonDecayWorks || extraLeptons || useNPointFunctions,
              Return["return 0;"]];
           neutrinofield = TreeMasses`GetSMNeutralLeptons[];
           If[Length[neutrinofield] == 3,
              Return["return 0;"]];
           neutrinofield = neutrinofield[[1]];
           chargedleptonfield = TreeMasses`GetSMChargedLeptons[][[1]];
           coupl = SARAH`Cp[SARAH`bar[neutrinofield][{SARAH`gO2}], chargedleptonfield[{Global`FeIdx}],
                            GetWPlusBoson[]][SARAH`PL];
           (*follow vertex conventions:*)
           coupl = Vertices`SortCp[coupl];
           (*omit a possible minus sign:*)
           If[MatchQ[coupl, Times[-1, _]], coupl = -coupl];
           coupl = SelfEnergies`CreateCouplingSymbol[coupl];
           For[k = 0, k <= 2, k++,
               result = result <> "const auto Cp" <> ToString[k] <> " = Abs(";
               result = result <> CConversion`RValueToCFormString[coupl /. SARAH`gO2 -> k] <> ");\n"];
           For[k = 0, k <= 2, k++,
               result = result <> "\nif (Cp" <> ToString[k] <> " >= std::max(";
               result = result <> Utils`StringJoinWithSeparator[
                                      ("Cp" <> ToString[#])& /@ Complement[{0,1,2},{k}], ","];
               result = result <> "))\n   return " <> ToString[k] <> ";"];
           result = result <> "\n\nthrow NonPerturbativeSinThetaW();";
           result
          ];

CreateContributionCall[deltaVBcontri_ /; MatchQ[deltaVBcontri,
       WeinbergAngle`DeltaVB[{_, {}, ___}, _]]] :=
    CreateContributionName[deltaVBcontri] <> "()";

CreateContributionCall[deltaVBcontri_ /; MatchQ[deltaVBcontri,
       WeinbergAngle`DeltaVB[{WeinbergAngle`fswave, {SARAH`gO1},
                              TreeMasses`GetSMChargedLeptons[][[1]]}, _]]] :=
    CreateContributionName[deltaVBcontri] <> "(0) + " <>
    CreateContributionName[deltaVBcontri] <> "(1)";

CreateContributionCall[deltaVBcontri_ /; MatchQ[deltaVBcontri,
       WeinbergAngle`DeltaVB[{WeinbergAngle`fswave, {SARAH`gO1},
                              TreeMasses`GetSMNeutralLeptons[][[1]]}, _]]] :=
    CreateContributionName[deltaVBcontri] <> "(FveIdx) + " <>
    CreateContributionName[deltaVBcontri] <> "(FvmIdx)";

CreateContributionCall[deltaVBcontri_ /; MatchQ[deltaVBcontri,
       WeinbergAngle`DeltaVB[{WeinbergAngle`fsvertex, {SARAH`gO1, SARAH`gO2}}, _]]] :=
    CreateContributionName[deltaVBcontri] <> "(0, FveIdx) + " <>
    CreateContributionName[deltaVBcontri] <> "(1, FvmIdx)";

CreateContributionCall[deltaVBcontri_ /; MatchQ[deltaVBcontri,
       WeinbergAngle`DeltaVB[{WeinbergAngle`fsbox, {SARAH`gO1, SARAH`gO2, SARAH`gO3, SARAH`gO4}}, _]]] :=
    CreateContributionName[deltaVBcontri] <> "(1, FvmIdx, FveIdx, 0)";

CreateContributionCall[0] := "0."; (*needed in case of an error*)

(* squared W coupling |g_L|^2 + |g_R|^2 of the charged lepton gO1 and the
   neutrino gO2, for the tree-level muon decay amplitude in models with
   more than 3 charged leptons or neutrinos *)
DeltaVBtree[] :=
    Module[{nu, ch, cp},
           If[!MuonDecayWorks || !extraLeptons,
              Return[{}]];
           nu = TreeMasses`GetSMNeutralLeptons[][[1]];
           ch = TreeMasses`GetSMChargedLeptons[][[1]];
           cp = SARAH`Cp[SARAH`bar[nu][{SARAH`gO2}], ch[{SARAH`gO1}], GetWPlusBoson[]];
           {WeinbergAngle`DeltaVB[{WeinbergAngle`fstree, {SARAH`gO1, SARAH`gO2}},
                                  Abs[cp[SARAH`PL]]^2 + Abs[cp[SARAH`PR]]^2]}
          ];

(* body of calculate_tree_level_coupling_ratio(): G_mu^2/G_0^2, the
   squared tree-level muon decay amplitude relative to the one with SM
   couplings g2/Sqrt[2], summed over the neutrinos lighter than the muon.
   e and mu are the two lightest charged leptons. *)
TreeLevelCouplingRatio[] :=
    Module[{nu, ch, mnu, mch},
           If[!MuonDecayWorks || !extraLeptons,
              Return["return 1.;"]];
           nu = TreeMasses`GetSMNeutralLeptons[][[1]];
           ch = TreeMasses`GetSMChargedLeptons[][[1]];
           mnu = "model->get_" <> CConversion`ToValidCSymbolString[FlexibleSUSY`M[nu]];
           mch = "model->get_" <> CConversion`ToValidCSymbolString[FlexibleSUSY`M[ch]];
           DefSMleftCoupling[] <> "\n" <>
           "const double m_mu = " <> mch <> "(1);\n" <>
           "double sum_e = 0., sum_mu = 0.;\n\n" <>
           "for (int i = 0; i < " <> ToString[TreeMasses`GetDimension[nu]] <> "; i++) {\n" <>
           "   if (" <> mnu <> "(i) < m_mu) {\n" <>
           "      sum_e += Re(delta_vb_tree(0, i));\n" <>
           "      sum_mu += Re(delta_vb_tree(1, i));\n" <>
           "   }\n" <>
           "}\n\n" <>
           "return sum_e * sum_mu / Sqr(0.5 * Sqr(g2));"
          ];

(*creates C++ code for calling the different functions contributing to deltaVB*)
CreateDeltaVBCalculation[_List] /; useNPointFunctions && MuonDecayWorks :=
    "const std::complex<double> a1 = 0.;\n" <>
    "const std::complex<double> deltaV = 0.;\n" <>
    "const std::complex<double> deltaZ = 0.;\n" <>
    "const auto npf = delta_vb_npointfunctions(*model);\n" <>
    "const double delta = npf.other;\n" <>
    "const double delta_box = npf.box;";

CreateDeltaVBCalculation[deltaVBcontris_List] :=
    Module[{k, type, result = "", boxcontri, vertexcontris, wavecontris},
           If[!(TreeMasses`FindMixingMatrixSymbolFor[TreeMasses`GetSMNeutralLeptons[][[1]]] === Null),
              Utils`FSFancyWarning["Neutrino mixing is not considered in muon decay"]];
           type = CConversion`CreateCType[CConversion`ScalarType[CConversion`complexScalarCType]];
           result = "const int FveIdx = get_neutrino_index(0);\n" <>
                    "const int FvmIdx = get_neutrino_index(1);\n\n";
           boxcontri = Cases[deltaVBcontris, WeinbergAngle`DeltaVB[{WeinbergAngle`fsbox, __}, _]];
           If[boxcontri === {},
              boxcontri = 0,
              boxcontri = boxcontri[[1]]];
           vertexcontris = Cases[deltaVBcontris, WeinbergAngle`DeltaVB[{WeinbergAngle`fsvertex, __}, _]];
           If[vertexcontris === {},
              vertexcontris = {0}];
           wavecontris = Cases[deltaVBcontris, WeinbergAngle`DeltaVB[{WeinbergAngle`fswave, __}, _]];
           If[wavecontris === {},
              wavecontris = {0}];
           result = result <> "const " <> type <> " a1 = ";
           result = result <> CreateContributionCall[boxcontri] <> ";\n";
           result = result <> "const " <> type <> " deltaV =\n   ";
           For[k = 1, k <= Length[vertexcontris], k++,
               If[k > 1, result = result <> " + "];
               result = result <> CreateContributionCall[vertexcontris[[k]]]];
           result = result <> ";\n";
           result = result <> "const " <> type <> " deltaZ =\n   ";
           For[k = 1, k <= Length[wavecontris], k++,
               If[k > 1, result = result <> " + "];
               result = result <> CreateContributionCall[wavecontris[[k]]]];
           result <> ";\nconst double delta = 0.;\nconst double delta_box = 0.;"
          ];

(* zero external momenta in the loop functions and the vector boson
   propagator at q^2 = 0, as in the observables BrLTo3L etc. *)
muonDecayZeroMomenta = {
   SARAH`sum[__] -> 0,
   LoopTools`B0i[i_, _, mm__] :> LoopTools`B0i[i, 0, mm],
   LoopTools`C0i[i_, Repeated[_, {3}], mm__] :> LoopTools`C0i[i, Sequence @@ Array[0&, 3], mm],
   LoopTools`D0i[i_, Repeated[_, {6}], mm__] :> LoopTools`D0i[i, Sequence @@ Array[0&, 6], mm]
};

muonDecayZeroMomentumPropagator = {
   Plus[Power[m_[_[{_}]], 2], Times[-1, Power[m_[v_NPointFunctions`GenericV], 2]]] :> -m[v]^2
};

(* basis of the 4-fermion operators <3|..|1> <4|..|2> (as in BrLTo3L); the
   amplitude of the muon decay is the coefficient of V_LL *)
MuonDecayBasis[npf_] :=
    Module[{fields, sp, dc},
           fields = Flatten @ NPointFunctions`GetProcess @ npf;
           sp[i_] := SARAH`DiracSpinor[fields[[i]], 0, 0];
           dc[a_, b__, c_] := NPointFunctions`DiracChain[sp @ a, b, sp @ c];
           With[{l = SARAH`Lorentz, R = 6, L = 7},
                {"S_LL" -> dc[3, L, 1] dc[4, L, 2],
                 "S_LR" -> dc[3, L, 1] dc[4, R, 2],
                 "S_RL" -> dc[3, R, 1] dc[4, L, 2],
                 "S_RR" -> dc[3, R, 1] dc[4, R, 2],
                 "V_LL" -> dc[3, R, l @ 1, 1] dc[4, R, l @ 1, 2],
                 "V_LR" -> dc[3, R, l @ 1, 1] dc[4, L, l @ 1, 2],
                 "V_RL" -> dc[3, L, l @ 1, 1] dc[4, R, l @ 1, 2],
                 "V_RR" -> dc[3, L, l @ 1, 1] dc[4, L, l @ 1, 2],
                 "T_LL" -> dc[3, -L, l @ 1, l @ 2, 1] dc[4, -L, l @ 1, l @ 2, 2],
                 "T_RR" -> dc[3, -R, l @ 1, l @ 2, 1] dc[4, -R, l @ 1, l @ 2, 2]}]
          ];

(* basis of the 2-point function from the spinors and the momentum of its
   chains: c0 = P_R, c1 = p-slash P_L (Sigma_L), c2 = P_L, c3 = p-slash P_R *)
SelfEnergyBasis[npf_] :=
    Module[{chains, l, r, p, basis},
           chains = DeleteDuplicates @ Cases[NPointFunctions`GetSubexpressions @ npf,
                                             _NPointFunctions`DiracChain, Infinity];
           Utils`AssertOrQuit[chains =!= {}, WeinbergAngle::npf,
                              "the lepton self-energy has no Dirac chain"];
           l = chains[[1, 1]];
           r = chains[[1, -1]];
           p = FirstCase[chains, NPointFunctions`DiracChain[_, _, m_, _] :> m, SARAH`Mom[1]];
           basis = {"c0" -> NPointFunctions`DiracChain[l, 6, r],
                    "c1" -> NPointFunctions`DiracChain[l, 6, p, r],
                    "c2" -> NPointFunctions`DiracChain[l, 7, r],
                    "c3" -> NPointFunctions`DiracChain[l, 7, p, r]};
           Utils`AssertOrQuit[SubsetQ[basis[[All, 2]], chains], WeinbergAngle::npf,
                              "the lepton self-energy has Dirac chains outside the basis"];
           basis
          ];

(* {vertices, C++ function} of one NPointFunction of the muon decay *)
MuonDecayNPF[in_List, out_List, process_Symbol, loops_Integer, name_String, skip_] :=
    Module[{npf, basis, twoPoint = (Length[in] == 1)},
           Print["Calculating the muon decay amplitude ", name, " with NPointFunctions ..."];
           npf = NPointFunctions`NPointFunction[in, out,
                    NPointFunctions`OnShellFlag -> !twoPoint,
                    NPointFunctions`UseCache -> True,
                    NPointFunctions`ZeroExternalMomenta ->
                       Which[twoPoint, False, process === muonDecayVertex, NPointFunctions`ExceptLoops, True, True],
                    NPointFunctions`KeepProcesses -> {process},
                    NPointFunctions`LoopLevel -> loops,
                    NPointFunctions`Observable -> FlexibleSUSYObservable`MuonDecay[],
                    NPointFunctions`Regularize -> FlexibleSUSY`FSRenormalizationScheme];
           If[twoPoint,
              (* Sigma_L at p^2 = 0: p^2 (SARAH`sum) appears only in the loop
                 functions, p-slash only in the Dirac chains *)
              npf = npf /. muonDecayZeroMomenta;
              basis = SelfEnergyBasis[npf],
              npf = npf /. muonDecayZeroMomenta /. muonDecayZeroMomentumPropagator;
              basis = MuonDecayBasis[npf]];
           npf = WilsonCoeffs`InterfaceToMatching[npf, basis];
           (* delta_VB needs only V_LL and Sigma_L *)
           {npf, basis} = MuonDecayKeepCoefficient[npf, basis, If[twoPoint, "c1", "V_LL"]];
           {NPointFunctions`VerticesForNPointFunction[npf],
            NPointFunctions`CreateCXXFunctions[npf, name, Identity, basis, skip, skip][[2]]}
          ];

(* keeps the coefficient of one basis element in the generic sums and drops
   the sums without it, with their summation rules, combinatorial and colour
   factors, so that the C++ code calculates only what is used *)
MuonDecayKeepCoefficient[npf_, basis_List, name_String] :=
    Module[{k = FirstPosition[basis[[All, 1]], name][[1]], res = npf, sums, pos},
           sums = npf[[2, 1, 1]] /. NPointFunctions`GenericSum[c_List, rest___] :>
                     NPointFunctions`GenericSum[{c[[k]]}, rest];
           pos = Position[sums, NPointFunctions`GenericSum[{0}, ___], {1}];
           (* keep one (zero) sum, if all of them are zero *)
           If[Length[pos] === Length[sums], pos = Rest[pos]];
           res[[2, 1]] = Delete[#, pos]& /@ ReplacePart[npf[[2, 1]], 1 -> sums];
           {res, {basis[[k]]}}
          ];

CreateDeltaVBNPointFunctions[] :=
    Module[{lep, nu, npfs, massLep, massNu, model = FlexibleSUSY`FSModelName, call},
           If[!useNPointFunctions || !MuonDecayWorks,
              Return[{{}, "", ""}]];
           Needs["NPointFunctions`"];
           Needs["WilsonCoeffs`"];
           lep = TreeMasses`GetSMChargedLeptons[][[1]];
           nu = TreeMasses`GetSMNeutralLeptons[][[1]];
           (* the tree level keeps the SM fields, the loops skip those with SM
              fields only (part of delta_VB^SM) and with Goldstone bosons *)
           npfs = {MuonDecayNPF[{lep, nu}, {nu, lep}, muonDecayTree, 0, "muon_decay_tree", False],
                   MuonDecayNPF[{lep, nu}, {nu, lep}, muonDecayBoxes, 1, "muon_decay_boxes", True],
                   MuonDecayNPF[{lep, nu}, {nu, lep}, muonDecayVertex, 1, "muon_decay_vertex", True],
                   MuonDecayNPF[{lep}, {lep}, muonDecaySelfEnergy, 1, "muon_decay_self_energy_lepton", True],
                   MuonDecayNPF[{nu}, {nu}, muonDecaySelfEnergy, 1, "muon_decay_self_energy_neutrino", True]};
           massLep = "model.get_" <> CConversion`ToValidCSymbolString[FlexibleSUSY`M[lep]] <> "()";
           massNu = "model.get_" <> CConversion`ToValidCSymbolString[FlexibleSUSY`M[nu]] <> "()";
           call = "\
/// delta_VB^BSM from the NPointFunctions amplitudes of the muon decay,
/// boxes normalized to the DR-bar tree level, and the rest
muon_decay::Delta_vb delta_vb_npointfunctions(const " <> model <> "_mass_eigenstates& model)
{
   using namespace " <> model <> "_cxx_diagrams::npointfunctions;
   constexpr int V_LL = 0;    // the only coefficient of the 4-fermion amplitudes
   constexpr int Sigma_L = 0; // p-slash P_L, the only one of the self-energies

   return muon_decay::delta_vb(
      " <> massLep <> ", " <> massNu <> ",
      [&](const std::array<int, 4>& i) { return muon_decay_tree(model, i, {}).at(V_LL); },
      [&](const std::array<int, 4>& i) { return muon_decay_boxes(model, i, {}).at(V_LL); },
      [&](const std::array<int, 4>& i) { return muon_decay_vertex(model, i, {}).at(V_LL); },
      [&](const std::array<int, 2>& i) { return muon_decay_self_energy_lepton(model, i, {}).at(Sigma_L); },
      [&](const std::array<int, 2>& i) { return muon_decay_self_energy_neutrino(model, i, {}).at(Sigma_L); });
}
";
           {DeleteDuplicates[Join @@ npfs[[All, 1]]],
            "#include \"cxx_qft/" <> model <> "_qft.hpp\"\n#include \"muon_decay_amplitudes.hpp\"\n" <>
               NPointFunctions`CreateCXXHeaders[],
            "namespace " <> model <> "_cxx_diagrams {\nnamespace npointfunctions {\n\n" <>
               "using cxx_diagrams::bar;\nusing cxx_diagrams::conj;\n\n" <>
               StringRiffle[npfs[[All, 2]], "\n\n"] <>
               "\n\n} // namespace npointfunctions\n} // namespace " <> model <> "_cxx_diagrams\n\n" <>
               "namespace {\n\n" <> call <> "\n} // anonymous namespace\n"}
          ];

End[];

EndPackage[];
