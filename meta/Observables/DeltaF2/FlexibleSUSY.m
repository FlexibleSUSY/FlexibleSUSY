FlexibleSUSY`WriteClass[obs:FlexibleSUSYObservable`DeltaF2, slha_, files_] :=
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
         "@model_ckm@"             -> BtoSGamma`CreateModelCKM["model."],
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

Create[manyObservables:{__FlexibleSUSYObservable`DeltaF2}] := {
   DeleteDuplicates[Join@@#[[All,1]]],
   StringRiffle[#[[All, 2]], "\n\n"],
   StringRiffle[#[[All, 3]], "\n\n"],
   StringRiffle[#[[All, 4]], "\n\n"]
}&[Create/@DeleteDuplicates[manyObservables /. Rule[_Integer, _Integer] -> Rule[_, _]]];

(* for validation only: keep the Standard Model diagrams (W, Goldstone
   bosons, up-type quarks), e.g. to compare the W boxes with Inami-Lim *)
deltaF2KeepSM = False;

DeltaF2::errLoop = "DeltaF2: the loop level must be 0, 1 or {0, 1}, not `1`.";
DeltaF2::errContr = "DeltaF2: no diagrams at loop level `1` for the contributions `2`.";
DeltaF2::errQuark = "DeltaF2: `1` is not a quark with three generations.";

(* contributions with diagrams at each loop level (see NPointFunctions.m);
   the names of the helpers start with DeltaF2 or deltaF2, as all observables
   are loaded into the same context *)
deltaF2ContributionsAt[0] = {"Vectors", "Scalars"};
deltaF2ContributionsAt[1] = {"Boxes"};

(* Colour projectors: the coefficient of one colour structure of the
   colour factor of a diagram, d31 d42 (direct: the colours of the incoming
   quark 1 and the outgoing quark 3 are connected) or d32 d41 (crossed). *)
deltaF2ColourStructure[i_, j_] := SARAH`Delta @@ Sort[NPointFunctions`ExternalColour /@ {i, j}];
DeltaF2::errColour = "DeltaF2: the colour factor `1` isn't a combination of d31 d42 and d32 d41.";
deltaF2ColourProjector[which:1|2] := Function[cf,
   Module[{expanded, direct, crossed, a, b},
      expanded = Expand[cf /. SARAH`Delta[x_, y_] :> SARAH`Delta @@ Sort[{x, y}]];
      direct = deltaF2ColourStructure[3, 1] deltaF2ColourStructure[4, 2];
      crossed = deltaF2ColourStructure[3, 2] deltaF2ColourStructure[4, 1];
      a = Coefficient[expanded, direct];
      b = Coefficient[expanded, crossed];
      Utils`AssertOrQuit[Expand[expanded - a direct - b crossed] === 0 && NumericQ[a] && NumericQ[b],
         DeltaF2::errColour, cf];
      {a, b}[[which]]
   ]
];

(* Generates the n-point function of q q -> q' q' at one loop level and
   returns {vertices, C++ definitions}: two functions name_direct and
   name_crossed with the coefficients of the colour structures d31 d42 and
   d32 d41. *)
DeltaF2CreateNPF[q_, keep_List, level:(0|1), obs_, name_String] :=
Module[{npf, fields, sp, dc, basis, keepHere},
   keepHere = Select[keep, MemberQ[deltaF2ContributionsAt[level], SymbolName@#]&];
   Utils`AssertOrQuit[keepHere =!= {}, DeltaF2::errContr, level, SymbolName /@ keep];
   npf = NPointFunctions`NPointFunction[
      {q, q},
      {q, q},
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
   fields = Flatten@NPointFunctions`GetProcess@npf;
   sp[i_] := SARAH`DiracSpinor[fields[[i]], 0, 0];
   dc[a_, b__, c_] := NPointFunctions`DiracChain[sp@a, b, sp@c];
   (* the same basis as in DLToDLCoefficients: S_XY, V_XY, T_XX of [3 ... 1][4 ... 2]
      with P_X acting on 1 and P_Y on 2; the tensor chains are FormCalc's
      antisymmetrized gamma^[mu gamma^nu] = -I sigma^munu *)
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
      If[deltaF2KeepSM,
         StringRiffle[{
            NPointFunctions`CreateCXXFunctions[npf, name <> "_direct_sm", deltaF2ColourProjector[1], basis, False][[2]],
            NPointFunctions`CreateCXXFunctions[npf, name <> "_crossed_sm", deltaF2ColourProjector[2], basis, False][[2]],
            Sequence @@ (StringReplace["
std::array<std::complex<double>, 10> NAME(const @ModelName@_mass_eigenstates& model,
   const std::array<int, 4>& indices, const std::array<Eigen::Vector4d, 0>& momenta, int)
{
   return NAME_sm(model, indices, momenta);
}", {"NAME" -> name <> #, "@ModelName@" -> FlexibleSUSY`FSModelName}]& /@ {"_direct", "_crossed"})
         }, "\n\n"],
         StringRiffle[{
            NPointFunctions`CreateCXXFunctions[npf, name <> "_direct", deltaF2ColourProjector[1], basis, True][[2]],
            NPointFunctions`CreateCXXFunctions[npf, name <> "_crossed", deltaF2ColourProjector[2], basis, True][[2]]
         }, "\n\n"]
      ]
   }
];

(* The loop level {0, 1} means the leading order of each coefficient: tree
   level where it is present (exchange of a boson with flavour-changing
   neutral couplings), otherwise the boxes at one loop. *)
Create[obs:FlexibleSUSYObservable`DeltaF2[q_[_] -> _, contr_, loopN_]] :=
Module[{npfVertices, npfDefinition, calculateDefinition, prototype,
   keep, levels, className, tree = {{}, ""}, loop = {{}, ""}, treeName, loopName,
   withTree, upType},
   Utils`AssertOrQuit[MemberQ[{SARAH`UpQuark, SARAH`DownQuark}, q] &&
      TreeMasses`GetDimension[q] === 3, DeltaF2::errQuark, q];
   upType = q === SARAH`UpQuark;
   keep = If[Head@contr === List, contr, {contr}];
   Utils`AssertOrQuit[MatchQ[loopN, 0 | 1 | {0, 1}], DeltaF2::errLoop, loopN];
   levels = Flatten@{loopN};
   Print["Contributions: ", SymbolName/@keep];
   Print["Loop level: ", loopN];
   className = "@Q@@Q@_to_@Q@@Q@_@contr@@loopN@";
   withTree = Select[keep, MemberQ[deltaF2ContributionsAt[0], SymbolName@#]&] =!= {};
   treeName = "no_npf";
   loopName = "no_npf";
   If[MemberQ[levels, 0] && withTree,
      treeName = className <> "_tree";
      tree = DeltaF2CreateNPF[q, keep, 0, obs, treeName];
      treeName = "npointfunctions::" <> treeName;
   ];
   If[MemberQ[levels, 1],
      loopName = className <> "_loop";
      loop = DeltaF2CreateNPF[q, keep, 1, obs, loopName];
      loopName = "npointfunctions::" <> loopName;
   ];
   npfVertices = DeleteDuplicates[Join[tree[[1]], loop[[1]]]];
   npfDefinition = StringRiffle[Select[{tree[[2]], loop[[2]]}, # =!= ""&], "\n\n"];
   prototype = CConversion`CreateCType@Observables`GetObservableType@obs <>
      " " <> Observables`GetObservablePrototype@obs;

   {calculateDefinition, npfDefinition} = FixedPoint[
      StringReplace[#,
         {
            "@Q@"     -> CConversion`ToValidCSymbolString@q,
            "@loopN@" -> CConversion`ToValidCSymbolString@loopN,
            "@contr@" -> CConversion`ToValidCSymbolString@contr,
            "@levels@" -> Switch[levels, {0}, "tree_level", {1}, "one_loop", _, "leading_order"],
            (* only the complete leading order goes to the json file *)
            "@wet@" -> If[levels === {0, 1} &&
               SubsetQ[SymbolName /@ keep, Join[deltaF2ContributionsAt[0], deltaF2ContributionsAt[1]]], "wet", "nullptr"]
         }
      ]&,
      {
         StringReplace[prototype, {" = Physical_input()" -> "", " = nullptr" -> ""}] <> " {
         return forge<
            " <> If[treeName === "no_npf", "no_npf, no_npf", treeName <> "_direct, " <> treeName <> "_crossed"] <> ",
            " <> If[loopName === "no_npf", "no_npf, no_npf", loopName <> "_direct, " <> loopName <> "_crossed"] <> ",
            @levels@,
            " <> If[upType, "true", "false"] <> "
         >(qi, qo, model, qedqcd, physical_input, @wet@);\n}",
         npfDefinition
      }
   ];

   {npfVertices, npfDefinition, prototype <> ";", calculateDefinition}
];
