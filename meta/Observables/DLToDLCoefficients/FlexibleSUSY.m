FlexibleSUSY`WriteClass[obs:FlexibleSUSYObservable`DLToDLCoefficients, slha_, files_] :=
Module[
   {
      observables = DeleteDuplicates@Cases[Observables`GetRequestedObservables@slha, _obs],
      prototypes = "", definitions = "", npfHeaders = "", npfDefinitions = "",
      fieldsFFV = {}, verticesFFV = {}, additionalVertices = {}
   },

   If[observables =!= {} && FlexibleSUSY`FSFeynArtsAvailable && FlexibleSUSY`FSFormCalcAvailable,
      Utils`PrintHeadline["Creating " <> SymbolName@obs <> " class ..."];
      observables = DeleteDuplicates[observables /. f_@_Integer -> f@_];
      fieldsFFV   = Cases[observables, Rule[{q_[_], _}, _] :> q, Infinity];
      (* neutral leptons (neutrinos) don't couple to the photon *)
      verticesFFV = Cases[observables, Rule[{_, l_[_]}, _] /; TreeMasses`IsElectricallyCharged[l] :>
         {SARAH`bar@l, l, TreeMasses`GetPhoton[]}, Infinity];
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
         "@model_ckm@"             -> BtoSGamma`CreateModelCKM["model."],
         "@g3@"                    -> CConversion`ToValidCSymbolString@SARAH`strongCoupling,
         "@HiggsBoson@"            -> CConversion`ToValidCSymbolString@TreeMasses`GetHiggsBoson[],
         "@WBoson@"                -> CConversion`ToValidCSymbolString[TreeMasses`GetWBoson[] /. Susyno`LieGroups`conj -> Identity],
         "@include_guard@"         -> SymbolName@obs,
         "@namespace@"             -> Observables`GetObservableNamespace@obs,
         "@filename@"              -> Observables`GetObservableFileName@obs,
         Sequence@@FlexibleSUSY`Private`GeneralReplacementRules[]
      }
   ];

   {
      "FFV fields" -> DeleteDuplicates@fieldsFFV,
      "C++ vertices" -> DeleteDuplicates@Join[verticesFFV, additionalVertices]
   }
];

Create[manyObservables:{__FlexibleSUSYObservable`DLToDLCoefficients}] := {
   DeleteDuplicates[Join@@#[[All,1]]],
   StringRiffle[#[[All, 2]], "\n\n"],
   StringRiffle[#[[All, 3]], "\n\n"],
   StringRiffle[#[[All, 4]], "\n\n"]
}&[Create/@DeleteDuplicates[manyObservables /. Rule[_Integer, _Integer] -> Rule[_, _]]];

DLToDLCoefficients::errLoop = "DLToDLCoefficients: the loop level must be 0, 1 or {0, 1}, not `1`.";
DLToDLCoefficients::errContr = "DLToDLCoefficients: no diagrams at loop level `1` for the contributions `2`.";

(* contributions with diagrams at each loop level (see NPointFunctions.m) *)
contributionsAt[0] = {"Vectors", "Scalars"};
contributionsAt[1] = {"Vectors", "Scalars", "Boxes"};

(* Generates the n-point function of d l -> d' l' at one loop level and
   returns {vertices, C++ definition}; the C++ function is called name. *)
CreateNPF[qd_, lep_, keep_List, level:(0|1), obs_, name_String] :=
Module[{npf, fields, sp, dc, basis, keepHere},
   keepHere = Select[keep, MemberQ[contributionsAt[level], SymbolName@#]&];
   Utils`AssertOrQuit[keepHere =!= {}, DLToDLCoefficients::errContr, level, SymbolName /@ keep];
   npf = NPointFunctions`NPointFunction[
      {qd, lep},
      {qd, lep},
      NPointFunctions`UseCache            -> True,
      NPointFunctions`OnShellFlag         -> True,
      NPointFunctions`ZeroExternalMomenta -> NPointFunctions`ExceptLoops,
      NPointFunctions`LoopLevel           -> level,
      NPointFunctions`Regularize          -> FlexibleSUSY`FSRenormalizationScheme,
      NPointFunctions`Observable          -> obs,
      NPointFunctions`KeepProcesses       -> keepHere
   ];
   (* Products of external momenta k_i.k_j (FormCalc's abbreviations PairN,
      e.g. from the tensor coefficients of the W-H+ boxes) are of the order
      of the external masses squared and vanish at zero external momenta. *)
   npf = npf /. s_Symbol /; StringMatchQ[SymbolName@s, "Pair" ~~ DigitCharacter..] :> 0;
   npf = npf /. {
      SARAH`sum[__] -> 0,
      LoopTools`B0i[i_, _, mm__] :> LoopTools`B0i[i, 0, mm],
      LoopTools`C0i[i_, Repeated[_, {3}], mm__] :> LoopTools`C0i[i, Sequence@@Array[0&, 3], mm],
      LoopTools`D0i[i_, Repeated[_, {6}], mm__] :> LoopTools`D0i[i, Sequence@@Array[0&, 6], mm]
   };
   (* In the penguins with a self-energy on an external quark leg the quark
      mass is kept (needed for the leg), which also puts it into the vector
      boson propagator, 1/(m_q^2 - m_V^2). Evaluate the propagator at q^2 = 0
      as in the vertex penguins: the UV divergences of the vertex and leg
      diagrams cancel only then, and the result decouples. *)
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
      NPointFunctions`CreateCXXFunctions[npf, name, SARAH`Delta, basis, True][[2]]
   }
];

(* The loop level {0, 1} means the leading order of each coefficient: the
   four-fermion coefficients at tree level where they have a tree-level part,
   otherwise at one loop (decided numerically in the C++ code), and C7, C8 at
   one loop.  At loop level 1 the tree-level n-point function is generated
   too, to warn at run time if a tree-level part is missed. *)
Create[obs:FlexibleSUSYObservable`DLToDLCoefficients[{qd_[_], lep_[_]} -> _, contr_, loopN_]] :=
Module[{npfVertices, npfDefinition, calculateDefinition, prototype,
   keep, levels, className, tree = {{}, ""}, loop = {{}, ""}, treeName, loopName,
   withTree},
   keep = If[Head@contr === List, contr, {contr}];
   Utils`AssertOrQuit[MatchQ[loopN, 0 | 1 | {0, 1}], DLToDLCoefficients::errLoop, loopN];
   levels = Flatten@{loopN};
   Print["Contributions: ", SymbolName/@keep];
   Print["Loop level: ", loopN];
   className = "@Qd@@Lep@_to_@Qd@@Lep@_@contr@@loopN@";
   withTree = Select[keep, MemberQ[contributionsAt[0], SymbolName@#]&] =!= {};
   treeName = "no_npf";
   loopName = "no_npf";
   If[MemberQ[levels, 0] || withTree,
      treeName = className <> "_tree";
      tree = CreateNPF[qd, lep, keep, 0, obs, treeName];
      treeName = "npointfunctions::" <> treeName;
   ];
   If[MemberQ[levels, 1],
      loopName = className <> "_loop";
      loop = CreateNPF[qd, lep, keep, 1, obs, loopName];
      loopName = "npointfunctions::" <> loopName;
   ];
   npfVertices = DeleteDuplicates[Join[tree[[1]], loop[[1]]]];
   npfDefinition = StringRiffle[Select[{tree[[2]], loop[[2]]}, # =!= ""&], "\n\n"];
   prototype = CConversion`CreateCType@Observables`GetObservableType@obs <>
      " " <> Observables`GetObservablePrototype@obs;

   {calculateDefinition, npfDefinition} = FixedPoint[
      StringReplace[#,
         {
            "@Qd@"    -> CConversion`ToValidCSymbolString@qd,
            "@Lep@"   -> CConversion`ToValidCSymbolString@lep,
            "@Ph@"    -> CConversion`ToValidCSymbolString@SARAH`Photon,
            "@G@"     -> CConversion`ToValidCSymbolString@SARAH`Gluon,
            "@loopN@" -> CConversion`ToValidCSymbolString@loopN,
            "@contr@" -> CConversion`ToValidCSymbolString@contr,
            "@photon_penguin@" -> If[MemberQ[levels, 1], "calculate_@Qd@_@Qd@_@Ph@_form_factors", "zero"],
            "@gluon_penguin@" -> If[MemberQ[levels, 1], "calculate_@Qd@_@Qd@_@G@_form_factors", "zero"],
            "@levels@" -> Switch[levels, {0}, "tree_level", {1}, "one_loop", _, "leading_order"],
            (* Only the coefficients at leading order with all contributions
               go to the json file: an observable with a part of the diagrams
               (e.g. {Boxes}) or one loop level would overwrite them with an
               incomplete result. *)
            "@wet@" -> If[levels === {0, 1} &&
               SubsetQ[SymbolName /@ keep, contributionsAt[1]], "wet", "nullptr"]
         }
      ]&,
      {
         StringReplace[prototype, {" = Physical_input()" -> "", " = nullptr" -> ""}] <> " {
         return forge<
            fields::@Qd@, fields::@Lep@, fields::@Ph@,
            @photon_penguin@,
            @gluon_penguin@,
            " <> treeName <> ",
            " <> loopName <> ",
            @levels@
         >(qi, qo, li, lo, model, qedqcd, physical_input, @wet@);\n}",
         npfDefinition
      }
   ];

   {npfVertices, npfDefinition, prototype <> ";", calculateDefinition}
];
