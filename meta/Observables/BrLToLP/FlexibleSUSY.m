FlexibleSUSY`WriteClass[obs:FlexibleSUSYObservable`BrLToLP, slha_, files_] :=
Module[
   {
      observables = DeleteDuplicates@Cases[Observables`GetRequestedObservables@slha, _obs],
      prototypes = "", definitions = "", npfHeaders = "", npfDefinitions = "",
      fieldsFFV = {}, verticesFFV = {}, additionalVertices = {}
   },

   If[observables =!= {} && FlexibleSUSY`FSFeynArtsAvailable && FlexibleSUSY`FSFormCalcAvailable,
      Utils`PrintHeadline["Creating " <> SymbolName@obs <> " class ..."];
      observables = DeleteDuplicates[observables /. f_@_Integer -> f@_];
      (* the photon penguin from the lepton-photon form factors *)
      fieldsFFV = Cases[observables, Rule[l_[_], _] :> l, Infinity];
      verticesFFV = {SARAH`bar@#, #, TreeMasses`GetPhoton[]}& /@ {SARAH`UpQuark, SARAH`DownQuark};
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
         "@include_guard@"         -> SymbolName@obs,
         "@namespace@"             -> Observables`GetObservableNamespace@obs,
         "@filename@"              -> Observables`GetObservableFileName@obs,
         Sequence@@FlexibleSUSY`Private`GeneralReplacementRules[]
      }
   ];

   {
      "FFV fields" -> DeleteDuplicates[{#, #}& /@ fieldsFFV],
      "C++ vertices" -> DeleteDuplicates@Join[verticesFFV, additionalVertices]
   }
];

Create[manyObservables:{__FlexibleSUSYObservable`BrLToLP}] := {
   DeleteDuplicates[Join@@#[[All,1]]],
   StringRiffle[#[[All, 2]], "\n\n"],
   StringRiffle[#[[All, 3]], "\n\n"],
   StringRiffle[#[[All, 4]], "\n\n"]
}&[Create/@DeleteDuplicates[manyObservables /. Rule[_Integer, _Integer] -> Rule[_, _]]];

BrLToLP::errLoop = "BrLToLP: the loop level must be 0, 1 or {0, 1}, not `1`.";
BrLToLP::errContr = "BrLToLP: no diagrams at loop level `1` for the contributions `2`.";

(* contributions with diagrams at each loop level (see NPointFunctions.m);
   the helpers' names start with BrLToLP or brLToLP, as all observables are
   loaded into the same context *)
brLToLPContributionsAt[0] = {"Vectors", "Scalars"};
brLToLPContributionsAt[1] = {"Vectors", "Scalars", "Boxes"};

(* Generates the n-point function of l q -> l' q at one loop level for the
   quarks q (up- or down-type) and returns {vertices, C++ definition}. *)
BrLToLPCreateNPF[lep_, q_, keep_List, level:(0|1), obs_, name_String] :=
Module[{npf, fields, sp, dc, basis, keepHere},
   keepHere = Select[keep, MemberQ[brLToLPContributionsAt[level], SymbolName@#]&];
   Utils`AssertOrQuit[keepHere =!= {}, BrLToLP::errContr, level, SymbolName /@ keep];
   npf = NPointFunctions`NPointFunction[
      {lep, q},
      {lep, q},
      NPointFunctions`UseCache            -> True,
      NPointFunctions`OnShellFlag         -> True,
      NPointFunctions`ZeroExternalMomenta -> NPointFunctions`ExceptLoops,
      NPointFunctions`LoopLevel           -> level,
      NPointFunctions`Regularize          -> FlexibleSUSY`FSRenormalizationScheme,
      NPointFunctions`Observable          -> obs,
      NPointFunctions`KeepProcesses       -> keepHere
   ];
   npf = npf /. s_Symbol /; StringMatchQ[SymbolName@s, "Pair" ~~ DigitCharacter..] :> 0;
   npf = npf /. {
      SARAH`sum[__] -> 0,
      LoopTools`B0i[i_, _, mm__] :> LoopTools`B0i[i, 0, mm],
      LoopTools`C0i[i_, Repeated[_, {3}], mm__] :> LoopTools`C0i[i, Sequence@@Array[0&, 3], mm],
      LoopTools`D0i[i_, Repeated[_, {6}], mm__] :> LoopTools`D0i[i, Sequence@@Array[0&, 6], mm]
   };
   (* vector boson propagator at q^2 = 0 also in the penguins with a
      self-energy on an external leg (see DLToDLCoefficients) *)
   npf = npf /. Plus[Power[m_[_[{_}]], 2], Times[-1, Power[m_[v_NPointFunctions`GenericV], 2]]] :>
      -m[v]^2;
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
   {
      NPointFunctions`VerticesForNPointFunction@npf,
      NPointFunctions`CreateCXXFunctions[npf, name, SARAH`Delta, basis][[2]]
   }
];

(* The loop level {0, 1} means the leading order of each coefficient (see
   DLToDLCoefficients): tree level where present, otherwise one loop. *)
Create[obs:FlexibleSUSYObservable`BrLToLP[lep_[_] -> _, contr_, loopN_]] :=
Module[{npfVertices, npfDefinition, calculateDefinition, prototype,
   keep, levels, className, parts = {}, names, withTree},
   keep = If[Head@contr === List, contr, {contr}];
   Utils`AssertOrQuit[MatchQ[loopN, 0 | 1 | {0, 1}], BrLToLP::errLoop, loopN];
   levels = Flatten@{loopN};
   Print["Contributions: ", SymbolName/@keep];
   Print["Loop level: ", loopN];
   className = "@Lep@_to_@Lep@_P_@contr@@loopN@";
   withTree = Select[keep, MemberQ[brLToLPContributionsAt[0], SymbolName@#]&] =!= {};
   names = <|"tree_u" -> "no_npf", "tree_d" -> "no_npf", "loop_u" -> "no_npf", "loop_d" -> "no_npf"|>;
   Do[
      If[(lev === 0 && MemberQ[levels, 0] && withTree) || (lev === 1 && MemberQ[levels, 1]),
         Module[{key = If[lev === 0, "tree_", "loop_"] <> qn[[1]], name},
            name = className <> "_" <> key;
            AppendTo[parts, BrLToLPCreateNPF[lep, qn[[2]], keep, lev, obs, name]];
            names[key] = "npointfunctions::" <> name;
         ]
      ],
      {lev, {0, 1}}, {qn, {{"u", SARAH`UpQuark}, {"d", SARAH`DownQuark}}}
   ];
   npfVertices = DeleteDuplicates[Join @@ parts[[All, 1]]];
   npfDefinition = StringRiffle[parts[[All, 2]], "\n\n"];
   prototype = CConversion`CreateCType@Observables`GetObservableType@obs <>
      " " <> Observables`GetObservablePrototype@obs;

   {calculateDefinition, npfDefinition} = FixedPoint[
      StringReplace[#,
         {
            "@Lep@"   -> CConversion`ToValidCSymbolString@lep,
            "@Up@"    -> CConversion`ToValidCSymbolString@SARAH`UpQuark,
            "@Down@"  -> CConversion`ToValidCSymbolString@SARAH`DownQuark,
            "@Ph@"    -> CConversion`ToValidCSymbolString@SARAH`Photon,
            "@loopN@" -> CConversion`ToValidCSymbolString@loopN,
            "@contr@" -> CConversion`ToValidCSymbolString@contr,
            "@photon_penguin@" -> If[MemberQ[levels, 1], "calculate_@Lep@_@Lep@_@Ph@_form_factors", "zero"],
            "@levels@" -> Switch[levels, {0}, "tree_level", {1}, "one_loop", _, "leading_order"],
            (* only the complete leading order goes to the json file *)
            "@wet@" -> If[levels === {0, 1} &&
               SubsetQ[SymbolName /@ keep, brLToLPContributionsAt[1]], "wet", "nullptr"]
         }
      ]&,
      {
         StringReplace[prototype, " = nullptr" -> ""] <> " {
         return forge<
            fields::@Lep@, fields::@Up@, fields::@Down@, fields::@Ph@,
            @photon_penguin@,
            " <> names["tree_u"] <> ", " <> names["tree_d"] <> ",
            " <> names["loop_u"] <> ", " <> names["loop_d"] <> ",
            @levels@
         >(li, lo, model, qedqcd, @wet@);\n}",
         npfDefinition
      }
   ];

   {npfVertices, npfDefinition, prototype <> ";", calculateDefinition}
];
