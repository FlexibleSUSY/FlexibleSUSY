FlexibleSUSY`WriteClass[obs:FlexibleSUSYObservable`BrPToLNu, slha_, files_] :=
Module[
   {
      observables = DeleteDuplicates@Cases[Observables`GetRequestedObservables@slha, _obs],
      prototypes = "", definitions = "", npfHeaders = "", npfDefinitions = "",
      additionalVertices = {}
   },

   If[observables =!= {} && FlexibleSUSY`FSFeynArtsAvailable && FlexibleSUSY`FSFormCalcAvailable,
      Utils`PrintHeadline["Creating " <> SymbolName@obs <> " class ..."];
      observables = DeleteDuplicates[observables /. f_@_Integer -> f@_];
      {additionalVertices, npfDefinitions, prototypes, definitions} = Create@observables;
      npfHeaders  = NPointFunctions`CreateCXXHeaders[];
   ];

   WriteOut`ReplaceInFiles[
      files,
      {
         "@calculate_prototypes@"  -> prototypes,
         "@calculate_definitions@" -> definitions,
         "@npf_headers@"           -> npfHeaders,
         "@npf_definitions@"       -> npfDefinitions,
         "@HiggsBoson@"            -> CConversion`ToValidCSymbolString@TreeMasses`GetHiggsBoson[],
         "@include_guard@"         -> SymbolName@obs,
         "@namespace@"             -> Observables`GetObservableNamespace@obs,
         "@filename@"              -> Observables`GetObservableFileName@obs,
         Sequence@@FlexibleSUSY`Private`GeneralReplacementRules[]
      }
   ];

   {
      "C++ vertices" -> DeleteDuplicates@additionalVertices
   }
];

Create[manyObservables:{__FlexibleSUSYObservable`BrPToLNu}] := {
   DeleteDuplicates[Join@@#[[All,1]]],
   StringRiffle[#[[All, 2]], "\n\n"],
   StringRiffle[#[[All, 3]], "\n\n"],
   StringRiffle[#[[All, 4]], "\n\n"]
}&[Create/@DeleteDuplicates[manyObservables]];

BrPToLNu::errNeutrino = "BrPToLNu: no neutrino field found in the model.";

(* The tree-level n-point function of d nu -> u l (operators (ubar ... d)
   (lbar ... nu), see br_p_to_l_nu.cpp.in) is generated once and written as
   two C++ functions: without the Standard Model diagrams (W and Goldstone
   exchange), i.e. the new physics part, and with them, which gives the
   Standard Model amplitude that normalizes the new physics part. *)
Create[obs:FlexibleSUSYObservable`BrPToLNu[{qu_[_], qd_[_]}, lep_[_], contr_]] :=
Module[{npf, fields, sp, dc, basis, nu, npfVertices, npfDefinition,
   calculateDefinition, prototype, className},
   nu = First[TreeMasses`GetSMNeutralLeptons[] /. f_[_Integer] :> f, Null];
   Utils`AssertOrQuit[nu =!= Null, BrPToLNu::errNeutrino];
   npf = NPointFunctions`NPointFunction[
      {qd, nu},
      {qu, lep},
      NPointFunctions`UseCache            -> True,
      NPointFunctions`OnShellFlag         -> True,
      NPointFunctions`ZeroExternalMomenta -> NPointFunctions`ExceptLoops,
      NPointFunctions`LoopLevel           -> 0,
      NPointFunctions`Regularize          -> FlexibleSUSY`FSRenormalizationScheme,
      NPointFunctions`Observable          -> obs,
      NPointFunctions`KeepProcesses       -> If[Head@contr === List, contr, {contr}]
   ];
   fields = Flatten@NPointFunctions`GetProcess@npf;
   sp[i_] := SARAH`DiracSpinor[fields[[i]], 0, 0];
   dc[a_, b__, c_] := NPointFunctions`DiracChain[sp@a, b, sp@c];
   basis = With[{l = SARAH`Lorentz, R = 6, L = 7},
      {
         "S_LL" -> dc[3,L,1] dc[4,L,2],
         "S_LR" -> dc[3,L,1] dc[4,R,2],
         "S_RL" -> dc[3,R,1] dc[4,L,2],
         "S_RR" -> dc[3,R,1] dc[4,R,2],
         "V_LL" -> dc[3,R,l@1,1] dc[4,R,l@1,2],
         "V_LR" -> dc[3,R,l@1,1] dc[4,L,l@1,2],
         "V_RL" -> dc[3,L,l@1,1] dc[4,R,l@1,2],
         "V_RR" -> dc[3,L,l@1,1] dc[4,L,l@1,2],
         "T_LL" -> dc[3,-L,l@1,l@2,1] dc[4,-L,l@1,l@2,2],
         "T_RR" -> dc[3,-R,l@1,l@2,1] dc[4,-R,l@1,l@2,2]
      }
   ];
   npf = WilsonCoeffs`InterfaceToMatching[npf, basis];
   npfVertices = NPointFunctions`VerticesForNPointFunction@npf;
   className = "@Qd@@Nu@_to_@Qu@@Lep@_" <> CConversion`ToValidCSymbolString@contr <> "_tree";
   npfDefinition = StringRiffle[{
      NPointFunctions`CreateCXXFunctions[npf, className <> "_np", SARAH`Delta, basis, True][[2]],
      NPointFunctions`CreateCXXFunctions[npf, className <> "_full", SARAH`Delta, basis, False][[2]]
   }, "\n\n"];
   prototype = CConversion`CreateCType@Observables`GetObservableType@obs <>
      " " <> Observables`GetObservablePrototype@obs;

   {calculateDefinition, npfDefinition} = FixedPoint[
      StringReplace[#,
         {
            "@Qd@"  -> CConversion`ToValidCSymbolString@qd,
            "@Qu@"  -> CConversion`ToValidCSymbolString@qu,
            "@Lep@" -> CConversion`ToValidCSymbolString@lep,
            "@Nu@"  -> CConversion`ToValidCSymbolString@nu
         }
      ]&,
      {
         StringReplace[prototype, {" = Physical_input()" -> "", " = nullptr" -> ""}] <> " {
         return forge<
            fields::@Qu@, fields::@Qd@,
            npointfunctions::" <> className <> "_np,
            npointfunctions::" <> className <> "_full
         >(id, iu, il, model, qedqcd, physical_input, wet);\n}",
         npfDefinition
      }
   ];

   {npfVertices, npfDefinition, prototype <> ";", calculateDefinition}
];
