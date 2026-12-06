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

BeginPackage["Decays`",
   {"SARAH`", "CConversion`", "CXXDiagrams`", "TreeMasses`", "TextFormatting`", "Utils`", "Vertices`"}
];

FSParticleDecay::usage="head used for storing details of an particle decay,
in the format
   FSParticleDecay[decaying particle, {final state particles}, {{loopOrder, {{topology, {diagrams}}, {topology, {diagrams}}}}, ...}]
where the topology is encoded as the relevant adjacency matrix.
";

IsSupportedDecayParticle::usage="returns True if decays for the given particle are supported.";
GetMaxLoopOrderForDecay::usage="returns the maximum loop order of the amplitudes generated for decays
of the given particle: 1 for scalars, 0 (tree level only) otherwise.";

CreateCompleteParticleList::usage="";
GetDecaysForParticle::usage = "Creates 'objects' FSParticleDecay";
GetFinalStatesForParticle::usage = "GetFinalStatesForParticle[particle, n, allowedFinalStateParticles]
returns the possible final states of the decays of particle, ordered as in GetDecaysForParticle
(n as in GetDecaysForParticle).";
CreateParticleDecay::usage = "CreateParticleDecay[particle, finalState] returns {decay} with the
FSParticleDecay of particle -> finalState, or {} if no diagram contributes.  GetDecaysForParticle
calls it for every final state; the code generation calls it in parallel, one task per decay.";
GetVerticesForDecays::usage="gets required vertices for a list of decays";

CreateBSMParticleAliasList::usage="";

ChargedHiggsInputVertices::usage="ChargedHiggsInputVertices[decayParticles] returns the
vertices (sorted with Vertices`SortFieldsInCp) needed to fill the input of HiggsTools for the
charged Higgs boson, or {} if it isn't one of the decayParticles.";
NumberOfChargedHiggsInputs::usage="NumberOfChargedHiggsInputs[decayParticles] returns the
number of charged Higgs bosons (without Goldstones) passed to HiggsTools.";

CallDecaysCalculationFunctions::usage="creates calls to functions calculating
decays of the given particles.";
CreateDecaysCalculationPrototypes::usage="creates prototypes for convenience
functions calculating all decays for each particle.";
CreateDecaysCalculationFunctions::usage="creates definitions for convenience
functions calculating all decays for each particle.";
CreatePartialWidthCalculationPrototypes::usage="create prototypes for
functions computing partial widths of all decays.";
CreatePartialWidthCalculationFunctions::usage="creates definitions for
functions computing partial widths of all decays.";
CreateDecaysGetterFunctions::usage="create getters for specific particle decays";
CreateDecayTableGetterPrototypes::usage="create getter prototypes for C++ decay table.";
CreateDecayTableGetterFunctions::usage="create getter definitions for C++ decay table.";
CreateDecayTableInitialization::usage="create C++ initializer for decay table.";
CreateTotalAmplitudeSpecializations::usage="creates specialized functions for higher-order decays.
Returns {declarations, definitions}: the declarations as one string, and
the definitions as a list of strings, one for each decay, so that they can
be distributed over several files.";
CreatePartialWidthSpecializations::usage="creates specialized functions for particular decays.";

Begin["`Private`"];

FieldPositionInVertex[field_, vertex_] := Module[{pos},

   pos = Position[vertex, field, {1}];
   Utils`AssertWithMessage[MatchQ[pos, {{_Integer}}],
      "Error! Could't find the location of field " <> ToString@field <> " in vertex " <> ToString@vertex <>
         ". Got " <> ToString@pos <> "."
   ];

   pos /. {{n_}} :> n
];

GetInitialState[FSParticleDecay[particle_, finalState_List, diagrams_List]] := particle;

GetFinalState[FSParticleDecay[particle_, finalState_List, diagrams_List]] := finalState;

(*
  Returns a list of the form

     {{integer loop order, {{topology one, {diagram one, diagram two, ...}}, ...}},
      {integer loop order, {{topology one, {diagram one, diagram two, ...}}, ...}}}

  where each sublist contains the topologies and corresponding diagrams contributing
  to the decay at that particular loop order.
*)
GetDecayTopologiesAndDiagrams[FSParticleDecay[particle_, finalState_List, diagrams_List]] := diagrams;

(*
  Returns a list of the form

     {{integer loop order, {diagram one, diagram two, ...}},
      {integer loop order, {diagram one, diagram two, ...}}, ...}

  where each sublist contains the diagrams contributing to the decay at that
  particular loop-order.
*)
GetDecayDiagramsOnly[FSParticleDecay[particle_, finalState_List, diagrams_List]] :=
    {#[[1]], Flatten[Last /@ #[[2]], 1]}& /@ diagrams;

(*
   Returns a list of the form

      {{topology one, {diagram one, diagram two, ...}},
       {topology two, {diagram one, diagram two, ...}}, ...}

   containing all topologies and diagrams contributing to the decay
   at the given loop order.
*)
GetDecayTopologiesAndDiagramsAtLoopOrder[decay_FSParticleDecay, loopOrder_Integer] :=
    Module[{toposAndDiags},
           toposAndDiags = Select[GetDecayTopologiesAndDiagrams[decay], (First[#] == loopOrder)&];
           If[toposAndDiags =!= {},
              toposAndDiags = Last[Flatten[toposAndDiags, 1]];
             ];
           toposAndDiags
          ];

(*
  Returns a list of the form

     {diagram one, diagram two, ...}

  containing all diagrams contributing to the decay at the given loop order.
*)
GetDecayDiagramsOnlyAtLoopOrder[decay_FSParticleDecay, loopOrder_Integer] :=
    Module[{diags},
           diags = Select[GetDecayDiagramsOnly[decay], (First[#] == loopOrder)&];
           If[diags =!= {},
              diags = Last[Flatten[diags, 1]];
             ];
           diags
          ];

GetPossibleDecayTopologies[nProducts_, nLoops_] :=
    (
     Print["Error: decay topology with ", nProducts, " particles and ", nLoops, " loops not supported"];
     Quit[1]
    );

(* tree-level two-body decay, with
   vertex 1 = incoming state
   vertex 2 = outgoing state
   vertex 3 = outgoing state
   vertex 4 = internal vertex *)
GetPossibleDecayTopologies[2, 0] := {
   {{0,0,0,1},
    {0,0,0,1},
    {0,0,0,1},
    {1,1,1,0}}
};

$translationFile = Once[Get["meta/generic_loop_decay_diagram_classes.m"]];

(* get topologies as generated by FeynArts
   Some diagrams are 0 because of spin algebra yet they exist in the file - we filter them out *)
GetPossibleDecayTopologies[2, 1] :=
    DeleteDuplicates[#[[2]] & /@ Select[$translationFile, (#[[-3]] =!= {})&]];

IsTreeLevelDecayTopology[t_] := MemberQ[GetPossibleDecayTopologies[2, 0], t];
IsTreeLevelTwoBodyDecayTopology[t_] := IsTreeLevelDecayTopology[t];

IsOneLoopDecayTopology[t_] := MemberQ[GetPossibleDecayTopologies[2, 1], t];
IsOneLoopTwoBodyDecayTopology[t_] := IsOneLoopDecayTopology[t];

GetPossibleDecayTopologies[nProducts_] := Join @@ (GetPossibleDecayTopologies[nProducts, #]& /@ {0, 1});

GetTreeLevelDecayTopologyName[nFinalParticles_Integer] := "e" <> ToString[nFinalParticles + 1] <> "_l0_t1";

GetOneLoopDecayTopologyName[nFinalParticles_Integer, topology_] :=
    Module[{pos},
           pos = Position[GetPossibleDecayTopologies[nFinalParticles, 1], topology];
           If[pos === {},
              Print["Error: unknown one-loop topology."];
              Quit[1];
             ];
           pos = First[First[pos]];
           "e" <> ToString[nFinalParticles + 1] <> "_l1_t" <> ToString[pos]
          ];

GetDecayTopologyName[t_] :=
    Which[MemberQ[GetPossibleDecayTopologies[2, 0], t],
          GetTreeLevelDecayTopologyName[2],
          MemberQ[GetPossibleDecayTopologies[2, 1], t],
          GetOneLoopDecayTopologyName[2, t],
          True,
          Print["Error: unknown decay topology provided"];
          Quit[1];
         ];

CreateCompleteParticleList[particles_List] := DeleteDuplicates[Join[particles, TreeMasses`FSAntiField /@ particles]];

GenericScalarName[] := "scalar";
GenericVectorName[] := "vector";
GenericFermionName[] := "fermion";
GenericGhostName[] := "ghost";

SimplifiedName[particle_ /; TreeMasses`IsSMLepton[particle] && Head[particle] =!= SARAH`bar] := "l";
SimplifiedName[particle_ /; TreeMasses`IsSMLepton[particle] && Head[particle] === SARAH`bar] := "lbar";
SimplifiedName[particle_ /; TreeMasses`IsSMDownQuark[particle] && Head[particle] =!= SARAH`bar] := "d";
SimplifiedName[particle_ /; TreeMasses`IsSMDownQuark[particle] && Head[particle] === SARAH`bar] := "dbar";
SimplifiedName[particle_ /; TreeMasses`IsSMUpQuark[particle] && Head[particle] =!= SARAH`bar] := "u";
SimplifiedName[particle_ /; TreeMasses`IsSMUpQuark[particle] && Head[particle] === SARAH`bar] := "ubar";
SimplifiedName[particle_ /; TreeMasses`GetHiggsBoson[] =!= Null && particle === TreeMasses`GetHiggsBoson[]] := "H";
SimplifiedName[particle_ /; TreeMasses`GetPseudoscalarHiggsBoson[] =!= Null && particle === TreeMasses`GetPseudoscalarHiggsBoson[]] := "Ah";
SimplifiedName[particle_ /; TreeMasses`GetWBoson[] =!= Null && particle === If[GetElectricCharge[TreeMasses`GetWBoson[]] < 0, TreeMasses`GetWBoson[], Susyno`LieGroups`conj[TreeMasses`GetWBoson[]]]] := "Wm";
SimplifiedName[particle_ /; TreeMasses`GetWBoson[] =!= Null && particle === If[GetElectricCharge[TreeMasses`GetWBoson[]] < 0, Susyno`LieGroups`conj[TreeMasses`GetWBoson[]], TreeMasses`GetWBoson[]]] := "Wp";
SimplifiedName[particle_ /; TreeMasses`GetZBoson[] =!= Null && particle === TreeMasses`GetZBoson[]] := "Z";
SimplifiedName[particle_ /; TreeMasses`GetPhoton[] =!= Null && particle === TreeMasses`GetPhoton[]] := "A";
SimplifiedName[particle_ /; TreeMasses`GetGluon[] =!= Null && particle === TreeMasses`GetGluon[]] := "g";
SimplifiedName[particle_ /; TreeMasses`GetChargedHiggsBoson[] =!= Null && particle === If[GetElectricCharge[TreeMasses`GetChargedHiggsBoson[]] < 0, TreeMasses`GetChargedHiggsBoson[], Susyno`LieGroups`conj[TreeMasses`GetChargedHiggsBoson[]]]] := "Hm";
SimplifiedName[particle_ /; TreeMasses`GetChargedHiggsBoson[] =!= Null && particle === If[GetElectricCharge[TreeMasses`GetChargedHiggsBoson[]] < 0, Susyno`LieGroups`conj[TreeMasses`GetChargedHiggsBoson[]], TreeMasses`GetChargedHiggsBoson[]]] := "Hp";
SimplifiedName[particle_] := particle;

CreateBSMParticleAliasList[namespace_:""] :=
   Module[{bsmForZdecay, bsmForWdecay},
      bsmForZdecay =
         Select[
            Prepend[#, TreeMasses`GetZBoson[]]& /@
               DeleteDuplicates@Sort@Tuples[Join[TreeMasses`GetSusyParticles[], SARAH`AntiField /@ TreeMasses`GetSusyParticles[]], 2],
            IsPossibleNonZeroVertex[#, True]&
         ];
      bsmForZdecay =
         Join[
            bsmForZdecay,
            Select[
               Prepend[#, TreeMasses`GetZBoson[]]& /@
                  DeleteDuplicates@Sort@Tuples[{
                     Join[TreeMasses`GetSusyParticles[], TreeMasses`FSAntiField /@ TreeMasses`GetSusyParticles[]],
                     Join[TreeMasses`GetSMParticles[], TreeMasses`FSAntiField /@ TreeMasses`GetSMParticles[]]
                  }],
               IsPossibleNonZeroVertex[#, True]&
            ]
         ];
      bsmForWdecay =
         Select[Prepend[#, If[GetElectricCharge[TreeMasses`GetWBoson[]] < 0, Susyno`LieGroups`conj[TreeMasses`GetWBoson[]], TreeMasses`GetWBoson[]]] & /@
            DeleteDuplicates@Sort@Tuples[Join[TreeMasses`GetSusyParticles[], SARAH`AntiField /@ TreeMasses`GetSusyParticles[]], 2],
            IsPossibleNonZeroVertex[#, True]&
         ];
      bsmForWdecay =
         Join[
            bsmForWdecay,
            Select[
               Prepend[#, If[GetElectricCharge[TreeMasses`GetWBoson[]] < 0, Susyno`LieGroups`conj[TreeMasses`GetWBoson[]], TreeMasses`GetWBoson[]]]& /@
                  DeleteDuplicates@Sort@Tuples[{
                     Join[TreeMasses`GetSusyParticles[], SARAH`AntiField /@ TreeMasses`GetSusyParticles[]],
                     Join[TreeMasses`GetSMParticles[], SARAH`AntiField /@ TreeMasses`GetSMParticles[]]
                  }],
               IsPossibleNonZeroVertex[#, True]&
            ]
         ];

      {
         Join[bsmForZdecay, bsmForWdecay],
         "// List of potential Z boson decay products excluding pure SM decays\n" <>
         "using BSMForZdecay = type_list<\n" <>
         TextFormatting`IndentText@StringRiffle[
            ("type_list<" <> CXXDiagrams`CXXNameOfField[#1, prefixNamespace -> namespace] <> ", " <> CXXDiagrams`CXXNameOfField[#2, prefixNamespace -> namespace] <> ">")& @@@ (Drop[#, {1}]& /@ bsmForZdecay), ",\n"
         ] <> If[Length@bsmForZdecay > 0, "\n", ""] <> ">;\n\n" <>
         "// List of potential W boson decay products excluding pure SM decays\n" <>
         "using BSMForWdecay = type_list<\n" <>
         TextFormatting`IndentText@StringRiffle[
            ("type_list<" <> CXXDiagrams`CXXNameOfField[#1, prefixNamespace -> namespace] <> ", " <> CXXDiagrams`CXXNameOfField[#2, prefixNamespace -> namespace] <> ">")& @@@ (Drop[#, {1}]& /@ bsmForWdecay), ",\n"
         ] <> If[Length@bsmForWdecay > 0, "\n", ""] <> ">;"
      }
   ];

GetGenericTypeName[p_?TreeMasses`IsScalar] := GenericScalarName[];
GetGenericTypeName[p_?TreeMasses`IsVector] := GenericVectorName[];
GetGenericTypeName[p_?TreeMasses`IsFermion] := GenericFermionName[];
GetGenericTypeName[p_?TreeMasses`IsGhost] := GenericGhostName[];

GetFeynArtsTypeName[p_?TreeMasses`IsScalar] := S;
GetFeynArtsTypeName[p_?TreeMasses`IsVector] := V;
GetFeynArtsTypeName[p_?TreeMasses`IsFermion] := F;
GetFeynArtsTypeName[p_?TreeMasses`IsGhost] := U;

IsSupportedDecayParticle[particle_] :=
    (
     !TreeMasses`IsGhost[particle] &&
     !TreeMasses`IsMassless[particle] &&
     TreeMasses`GetDimensionWithoutGoldstones[particle] > 0
    );

(* returns False if state consists only of Goldstones or ghosts, for any set of generation indices *)
IsPhysicalFinalState[finalState_List] :=
    Module[{goldstones, isAlwaysGoldstone},
           goldstones = Select[finalState, TreeMasses`IsGoldstone];
           isAlwaysGoldstone = (TreeMasses`GetDimensionWithoutGoldstones[#] == 0)& /@ goldstones;
           (Select[finalState, TreeMasses`IsGhost] === {}) && !(Or @@ isAlwaysGoldstone)
          ];

IsElectricChargeConservingDecay[initialParticle_, finalState_List] :=
    Module[{chargeSum},
           chargeSum = Simplify[Plus @@ (Join[{-TreeMasses`GetElectricCharge[initialParticle]}, TreeMasses`GetElectricCharge /@ finalState])];
           PossibleZeroQ[chargeSum]
          ];

(* Handles 2-body final states with the colour representations S, T, -T
   and O; other representations (e.g. sextets, or epsilon_ijk couplings
   T -> -T -T) are treated as colour-violating, so these channels are not
   generated. *)
IsColorInvariantDecay[initialParticle_, finalState_List] :=
    Module[{initialStateRep, finalStateReps, result = True},
           If[Length[finalState] == 2,
              initialStateRep = TreeMasses`GetColorRepresentation[initialParticle];
              finalStateReps = Sort[TreeMasses`GetColorRepresentation /@ finalState];
              Switch[initialStateRep,
                     S, result = ((finalStateReps === {S, S}) ||
                                  (finalStateReps === Sort[{-T, T}]) ||
                                  (finalStateReps === {O, O}));,
                     T|-T, result = ((finalStateReps === Sort[{initialStateRep, S}]) ||
                                     (finalStateReps === Sort[{initialStateRep, O}]));,
                     (* O -> O O' with different octets is only kept if it
                        has a tree-level amplitude, see CreateParticleDecay *)
                     O, result = ((finalStateReps === Sort[{O, S}]) ||
                                  (finalStateReps === Sort[{-T, T}]) ||
                                  (finalStateReps === {O, O}));,
                     _, result = False; (* unhandled case *)
                    ];
             ];
           result
          ];

FinalStateContainsInitialState[initialParticle_, finalState_List] :=
         If[!FreeQ[finalState, initialParticle],
            TreeMasses`GetDimensionWithoutGoldstones[initialParticle] == 1,
            False
         ]

(* Returns True for the decay of a scalar into a scalar and a massless
   vector, such as S -> S' gamma or S -> S' g.  Its width is 0 at every
   order of perturbation theory, for two equivalent reasons:

   - Angular momentum: the initial state has J = 0 and the final
     scalar has no spin, so along the decay axis the vector must have
     helicity 0.  A massless vector has only the helicities +1 and -1.

   - Gauge invariance: for S(p) -> S'(k) V(q) with p = k + q, the
     amplitude is M = eps*_mu(q) M^mu with M^mu = A p^mu + B q^mu.
     Since eps*.q = 0, only M = A eps*.p contributes.  The Ward identity
     q_mu M^mu = 0 with q^2 = 0 gives A p.q = A (m_S^2 - m_S'^2)/2 = 0,
     so A = 0 whenever there is phase space.

   At tree level the photon and gluon couple diagonally (no gamma S S'
   vertex for S != S'), and at 1 loop the diagrams cancel in the sum,
   but not one by one.  Decay_amplitude_SSV::square() returns 0 for a
   massless vector, so these amplitudes would only be dead code.  The
   decay into a massive vector (S -> S' Z, S -> S' W) is allowed through
   its longitudinal polarization, and the decay through a virtual photon
   (S -> S' f fbar) is a 3-body decay. *)
IsScalarToScalarAndMasslessVector[initialParticle_, finalState_List] :=
    TreeMasses`IsScalar[initialParticle] &&
    Length[finalState] === 2 &&
    Count[finalState, _?TreeMasses`IsScalar] === 1 &&
    Count[finalState, _?(TreeMasses`IsVector[#] && TreeMasses`IsMassless[#]&)] === 1;

(* Returns "L" or "R" if the Dirac fermion has only a left- or only a
   right-handed component in SARAH's DiracSpinors definition of the
   eigenstates (e.g. Fv -> {vL, 0} in the SM), None otherwise (both
   components, Majorana fermions, unknown fields). *)
GetSingleChirality[field_] :=
    Module[{base = field //. {HoldPattern[SARAH`bar[f_]] :> f, HoldPattern[Susyno`LieGroups`conj[f_]] :> f}, components},
           components = Cases[SARAH`DEFINITION[FlexibleSUSY`FSEigenstates][SARAH`DiracSpinors],
                              Rule[f_, c_List] /; f === base :> c];
           Which[MatchQ[components, {{Except[0], 0}}], "L",
                 MatchQ[components, {{0, Except[0]}}], "R",
                 True, None]
          ];

(* Returns True for the decay of a scalar into a fermion and an
   antifermion that are both massless and have only one chirality, the
   same one, such as h -> nu nubar in the SM.  Its width is 0 at every
   order: the amplitude is ubar(p1) (A P_L + B P_R) v(p2) (other Lorentz
   structures reduce to it with the Dirac equation, giving terms
   proportional to the masses, which vanish), and each scalar bilinear
   needs both chiralities of one of the fermions.  Equivalently, the
   massless fermion and antifermion have helicities -1/2 and +1/2 (or
   +1/2 and -1/2), so the final state has J_z = +-1 along the decay axis,
   which a spin-0 particle can't decay into.  This holds for any flavour
   structure, also with lepton flavour violation.  (S -> nu nu, without
   the antifermion, isn't forbidden by chirality: nu_L^T C nu_L is a
   valid scalar bilinear.  In the SM it is forbidden by lepton number.)
   Without this filter, the decay is generated as a 1-loop amplitude
   (W and Z loops) that gives 0 for every pair of generations. *)
IsScalarToMasslessChiralFermionPair[initialParticle_, finalState:{f1_, f2_}] :=
    TreeMasses`IsScalar[initialParticle] &&
    TreeMasses`IsFermion[f1] && TreeMasses`IsFermion[f2] &&
    Count[finalState, HoldPattern[SARAH`bar[_]]] === 1 &&
    TreeMasses`IsMassless[f1] && TreeMasses`IsMassless[f2] &&
    GetSingleChirality[f1] =!= None &&
    GetSingleChirality[f1] === GetSingleChirality[f2];

IsScalarToMasslessChiralFermionPair[_, _List] := False;

Utils`MakeUnknownInputDefinition[IsScalarToMasslessChiralFermionPair];

(* CP property of a scalar: 1 (CP-even) or -1 (CP-odd) if all its
   states are CP eigenstates of this CP property, 0 otherwise.  SARAH
   lists the real and imaginary parts of the scalars with a VEV as
   CP-even and CP-odd (SA`ScalarsCPeven, SA`ScalarsCPodd); a mass
   eigenstate that mixes both (CP-violating Higgs sector) is in both
   lists. *)
GetDefiniteCP[particle_] :=
    Which[MemberQ[SA`ScalarsCPeven, particle] && !MemberQ[SA`ScalarsCPodd, particle], 1,
          MemberQ[SA`ScalarsCPodd, particle] && !MemberQ[SA`ScalarsCPeven, particle], -1,
          True, 0];

IsNeutralMassiveVector[particle_] :=
    TreeMasses`IsVector[particle] && !TreeMasses`IsMassless[particle] &&
    TreeMasses`FSAntiField[particle] === particle &&
    PossibleZeroQ[TreeMasses`GetElectricCharge[particle]];

(* Returns True for a decay of a CP-even or CP-odd scalar that violates
   CP, if the model has no tree-level vertex for it:

   - S -> S1 S2 with CP(S) != CP(S1) CP(S2), such as h -> h A or
     A -> A A;

   - S -> S1 V with a neutral massive vector V and CP(S) = CP(S1), such
     as h -> h Z or A -> A Z.  A neutral gauge boson is CP-even, and the
     final state has L = 1, so CP(S1 V) = -CP(S1).

   Splitting the neutral scalars into CP-even and CP-odd fields assumes
   that the model conserves CP, so these decays vanish at every order.
   Their 1-loop amplitudes cancel only numerically (BRs of 1e-17 and
   below), and some loop functions can give NaN in this cancellation.
   A non-zero tree-level vertex means that the model violates CP anyway,
   so then the decay is kept.  (CP phases elsewhere in a model with
   separate CP-even and CP-odd scalars would also induce the mixing of
   the two at 1 loop, which such a model leaves out.) *)
IsCPForbiddenScalarDecay[initialParticle_, finalState:{_, _}] :=
    Module[{cpIn = GetDefiniteCP[initialParticle], cpOut, violatesCP = False},
           If[cpIn =!= 0,
              cpOut = Which[
                 And @@ (TreeMasses`IsScalar /@ finalState),
                    Times @@ (GetDefiniteCP /@ finalState),
                 MatchQ[finalState, {_?TreeMasses`IsScalar, _?IsNeutralMassiveVector} |
                                    {_?IsNeutralMassiveVector, _?TreeMasses`IsScalar}],
                    -GetDefiniteCP[First @ Select[finalState, TreeMasses`IsScalar]],
                 True, 0
              ];
              violatesCP = cpOut =!= 0 && cpOut =!= cpIn;
           ];
           violatesCP &&
              !Vertices`IsNonZeroVertex[Join[{TreeMasses`FSAntiField[initialParticle]}, finalState]]
          ];

IsCPForbiddenScalarDecay[_, _List] := False;

Utils`MakeUnknownInputDefinition[IsCPForbiddenScalarDecay];

IsPossibleNonZeroVertex[fields_List, useDependences_:False] :=
    Vertices`IsNonZeroVertex[fields, useDependences];

IsPossibleNonZeroDiagram[diagram_, useDependences_:False] :=
    Module[{vertices},
           vertices = CXXDiagrams`VerticesForDiagram[diagram];
           And @@ (IsPossibleNonZeroVertex[#, useDependences]& /@ vertices)
          ];

IsPossibleTreeLevelDecay[decay_FSParticleDecay, useDependences_:False] :=
    Module[{treeLevelDiags = GetDecayDiagramsOnlyAtLoopOrder[decay, 0]},
           treeLevelDiags =!= {} && (And @@ (IsPossibleNonZeroDiagram[#, useDependences]& /@ treeLevelDiags))
          ];

IsPossibleOneLoopDecay[decay_FSParticleDecay] :=
    GetDecayDiagramsOnlyAtLoopOrder[decay, 1] =!= {};

(* Returns the vertices of a diagram whose Lorentz (or colour) structure
   CXXDiagrams can't evaluate, such as the four-gluon vertex, whose
   colour structure differs between its Lorentz parts.  Diagrams with
   such vertices are discarded, see WarnAboutDiscardedDiagrams. *)
GetUnsupportedVertices[diagram_] :=
    Select[CXXDiagrams`VerticesForDiagram[diagram],
           !MemberQ[CXXDiagrams`VertexTypes[], CXXDiagrams`VertexTypeForFields[#]]&];

IsSupportedDiagram[diagram_] := GetUnsupportedVertices[diagram] === {};

(* Returns True if every loop of the diagram is a tadpole (a propagator
   that starts and ends at the same vertex) of a massless field.  Such a
   diagram is proportional to A0(0) = 0, whatever its vertices are. *)
IsMasslessTadpoleDiagram[topology_, diagram_] :=
    Module[{loopVertices, loopFields},
           loopVertices = Select[Range[Length[topology]], topology[[#, #]] > 0&];
           loopFields = Flatten[
              Function[v, diagram[[v, First[#]]]& /@
                 CXXDiagrams`ContractionsBetweenVerticesForDiagramFromGraph[v, v, diagram, topology]] /@
                    loopVertices];
           loopFields =!= {} &&
              And @@ (TreeMasses`IsMassless[Vertices`StripFieldIndices[#]]& /@ loopFields)
          ];

(* Warns about the 1-loop diagrams of the decay initialParticle ->
   finalParticles that were discarded because they contain a vertex
   that is not supported, unless they vanish (massless tadpoles).  Call
   it only when the decay is calculated at 1 loop: if it has a
   tree-level amplitude, the 1-loop diagrams are not used.
   oneLoopToposAndDiags is {{topology, {diagrams}}, ...} before the
   unsupported diagrams were removed. *)
WarnAboutDiscardedDiagrams[initialParticle_, finalParticles_List, oneLoopToposAndDiags_List] :=
    Module[{discarded},
           discarded = Flatten[
              Function[{topo, diags},
                 {FeynArtsTopologyName[topo], #, GetUnsupportedVertices[#]}& /@
                    Select[diags, (!IsSupportedDiagram[#] && !IsMasslessTadpoleDiagram[topo, #])&]
              ] @@@ oneLoopToposAndDiags, 1];
           If[discarded =!= {},
              Utils`FSFancyWarning[
                 "The 1-loop decay " <> ToString[initialParticle] <> " -> " <>
                 ToString[finalParticles] <> " is incomplete: " <>
                 ToString[Length[discarded]] <> " diagram(s) with a vertex " <>
                 "that FlexibleDecay can't evaluate were left out, although " <>
                 "they may be non-zero. Unsupported vertices: " <>
                 ToString[DeleteDuplicates[Flatten[discarded[[All, 3]], 1]]] <>
                 ". Diagrams (topology, fields): " <> ToString[discarded[[All, {1, 2}]]]
              ];
             ];
          ];

GetContributingDiagramsForDecayGraph[initialField_, finalFields_List, graph_] :=
   Module[
      {
         externalFields = Join[{1 -> initialField}, MapIndexed[(First[#2] + 1 -> #1)&, finalFields]],
         diagrams
      },
      (* vertices in diagrams are not SortCp'ed *)
      diagrams =
         CXXDiagrams`FeynmanDiagramsOfType[
            graph,
            externalFields,
            (* One loop decay topologies T2, T3 & T5 contain an A0 bubble on external leg.
                  With below argument set to True, charged particles are inserted twice in
               such bubble - once as particle and once as antiparticle. *)
            If[IsOneLoopDecayTopology[graph], !MemberQ[{"T2","T3","T5"}, FeynArtsTopologyName[graph]], True]
         ];
      Select[diagrams, IsPossibleNonZeroDiagram[#, True]&]
   ];

(* returns list of {{number of loops, {{topology, list of insertions}}}, ...},
   including the diagrams with vertices that CXXDiagrams can't evaluate *)
GetAllContributingGraphsForDecay[initialParticle_, finalParticles_List, maxLoops_Integer] :=
    Module[{nFinalParticles = Length[finalParticles], topologies, diagrams, minLoops},
           (* Until we include non-renormalizable operators, existence
              of tree-level amplitude for h->Zgamma or h->gamma gamma
              would violate Ward identity (as at the level of dim 4
              operators there can be only terms proportional to gmunu
              and not to p2mu p1nu). So even if SARAH claims that there
              is such a coupling, it must be 0. So for those processes
              we start generating amplitudes from the 1-loop level. *)
           minLoops =
              If[(MemberQ[{TreeMasses`GetHiggsBoson[], TreeMasses`GetPseudoscalarHiggsBoson[]}, initialParticle] &&
                 (Sort@finalParticles === Sort[{TreeMasses`GetPhoton[], TreeMasses`GetPhoton[]}] ||
                 Sort@finalParticles === Sort[{TreeMasses`GetPhoton[], TreeMasses`GetZBoson[]}]))
                 ||
                 (* a photon or a gluon always couples diagonally at the tree-level - e.g. no γXY coupling when X =! Y *)
                 (MemberQ[finalParticles, TreeMasses`GetPhoton[]] && !MemberQ[finalParticles, initialParticle]) ||
                 (MemberQ[finalParticles, TreeMasses`GetGluon[]] && !MemberQ[finalParticles, initialParticle]),
                 1,
                 0
              ];
           topologies = Join[Table[{i, GetPossibleDecayTopologies[nFinalParticles, i]}, {i, minLoops, maxLoops}]];
           diagrams = {#[[1]], {#, GetContributingDiagramsForDecayGraph[initialParticle, TreeMasses`FSAntiField /@ finalParticles, #]}& /@ #[[2]]}&
                      /@ topologies;
           diagrams = {#[[1]], With[{toposAndDiags = #[[2]]}, Select[toposAndDiags, #[[2]] =!= {}&]]}& /@ diagrams;
           DeleteCases[diagrams, {_Integer, {}}]
          ];

(* returns list of {{number of loops, {{topology, list of insertions}}}, ...},
   without the diagrams with vertices that CXXDiagrams can't evaluate *)
GetContributingGraphsForDecay[initialParticle_, finalParticles_List, maxLoops_Integer] :=
    RemoveUnsupportedDiagrams[GetAllContributingGraphsForDecay[initialParticle, finalParticles, maxLoops]];

RemoveUnsupportedDiagrams[graphs_List] :=
    {#[[1]], With[{toposAndDiags = #[[2]]}, {#[[1]], Select[#[[2]], IsSupportedDiagram]}& /@ toposAndDiags]}& /@ graphs;

(* The generic 1-loop decay diagrams in
   meta/generic_loop_decay_diagram_classes.m exist only for decays of
   scalars (S -> FF, SS, SV, VV).  Decays of other particles (fermions
   and vectors) are therefore calculated at tree level only: their
   channels that exist only at the loop level (e.g. Glu -> Chi VG or
   VZp -> VP hh) are not generated. *)
GetMaxLoopOrderForDecay[initialParticle_] :=
    If[TreeMasses`IsScalar[initialParticle], 1, 0];

GetContributingGraphsForDecay[initialParticle_, finalParticles_List] :=
    GetContributingGraphsForDecay[initialParticle, finalParticles, GetMaxLoopOrderForDecay[initialParticle]];

(* defines a fixed ordering for final state particles: the order of
   Vertices`SortCp, then S V (not V S), bar[F] F and conj[V] V (except
   W+ W-), which is the order the decay amplitudes expect *)
OrderFinalState[initialParticle_?TreeMasses`IsScalar, finalParticles_List] :=
    Module[{orderedFinalState},
           orderedFinalState = First[Vertices`SortCp[SARAH`Cp[Join[{initialParticle}, finalParticles]]]];
           orderedFinalState = Drop[orderedFinalState, First[Position[orderedFinalState, initialParticle]]];
           If[Length[orderedFinalState] === 2,
              (* re-order to SSV *)
              If[TreeMasses`IsVector[orderedFinalState[[1]]] && TreeMasses`IsScalar[orderedFinalState[[2]]],
                 orderedFinalState = Reverse[orderedFinalState]
                ];
              (* re-order to S bar[F] F *)
              If[TreeMasses`IsFermion[orderedFinalState[[1]]] && TreeMasses`IsFermion[orderedFinalState[[2]]],
                 If[Head[orderedFinalState[[2]]] === SARAH`bar && Head[orderedFinalState[[1]]] =!= SARAH`bar,
                    orderedFinalState = Reverse[orderedFinalState];
                   ];
                ];
              (* re-order to conj[V] V, except for W+ W- *)
              If[TreeMasses`IsVector[orderedFinalState[[1]]] && TreeMasses`IsVector[orderedFinalState[[2]]],
                 If[Head[orderedFinalState[[2]]] === Susyno`LieGroups`conj && Head[orderedFinalState[[1]]] =!= Susyno`LieGroups`conj,
                    With[{wPlus = If[GetElectricCharge[TreeMasses`GetWBoson[]] < 0,
                                     Susyno`LieGroups`conj[TreeMasses`GetWBoson[]],
                                     TreeMasses`GetWBoson[]]},
                         If[orderedFinalState =!= {wPlus, Susyno`LieGroups`conj[wPlus]},
                            orderedFinalState = Reverse[orderedFinalState];
                           ];
                        ];
                   ];
                ];
           ];
            orderedFinalState
          ];

OrderFinalState[initialParticle_?TreeMasses`IsFermion, finalParticles_List] :=
   Module[{orderedFinalState},
      orderedFinalState = First[Vertices`SortCp[SARAH`Cp[Join[{initialParticle}, finalParticles]]]];
      orderedFinalState = Drop[orderedFinalState, First[Position[orderedFinalState, initialParticle]]];
      If[Length[orderedFinalState] === 2,
         (* re-order to FFV *)
         If[TreeMasses`IsVector[orderedFinalState[[1]]] && TreeMasses`IsFermion[orderedFinalState[[2]]],
            orderedFinalState = Reverse[orderedFinalState]
         ];
         (* re-order to FFS *)
         If[TreeMasses`IsScalar[orderedFinalState[[1]]] && TreeMasses`IsFermion[orderedFinalState[[2]]],
            orderedFinalState = Reverse[orderedFinalState]
         ];
      ];
      orderedFinalState
   ];

OrderFinalState[initialParticle_, finalParticles_List] :=
    Module[{orderedFinalState},
           orderedFinalState = First[Vertices`SortCp[SARAH`Cp[Join[{initialParticle}, finalParticles]]]];
           Drop[orderedFinalState, First[Position[orderedFinalState, initialParticle]]]
          ];

GetDecaysForParticle[particle_, maxNumberOfProducts_Integer /; maxNumberOfProducts >= 2,
                     allowedFinalStateParticles_List] :=
    GetDecaysForParticle[particle, {2, maxNumberOfProducts}, allowedFinalStateParticles];

(* the condition is on the list: a condition on one element can't refer to another element *)
GetDecaysForParticle[particle_, {minNumberOfProducts_Integer, maxNumberOfProducts_Integer} /;
                                2 <= minNumberOfProducts <= maxNumberOfProducts,
                                allowedFinalStateParticles_List] :=
    Module[{finalStateSizes},
           finalStateSizes = Table[{i}, {i, minNumberOfProducts, maxNumberOfProducts}];
           Flatten[GetDecaysForParticle[particle, #, allowedFinalStateParticles]& /@ finalStateSizes, 1]
          ];

(* Deletes diagrams from FSParticleDecay which are 0 because of color algebra.
   If all diagrams for a given topology are deleted, the topology is also removed *)
DeleteDiagramsVanishingDueToColor[decay_FSParticleDecay /; GetDecayTopologiesAndDiagramsAtLoopOrder[decay, 0] === {} ]  :=
    Module[{i, j, wrong, topoAndinsertions, emptyTopos = {}},

        topoAndinsertions = GetDecayTopologiesAndDiagramsAtLoopOrder[decay, 1];

        For[i = 1, i <= Length@topoAndinsertions, i++,
           wrong = {};

          (* loop over diagrams *)
          For[j=1, j <= Length[topoAndinsertions[[i,2]]], j++,
            If[CXXDiagrams`ColorFactorForDiagram[topoAndinsertions[[i,1]], topoAndinsertions[[i,2, j]]] === 0,
              AppendTo[wrong, {j}];
            ]
          ];

          topoAndinsertions[[i,2]] = Delete[topoAndinsertions[[i,2]], wrong];
          If[Length[topoAndinsertions[[i,2]]]===0, AppendTo[emptyTopos, {i}]];
      ];

      topoAndinsertions = Delete[topoAndinsertions, emptyTopos];

      FSParticleDecay@@MapAt[
          (# /. {{1, x_}} :> {{1, topoAndinsertions}})&,
          List@@(decay),
          {3}
      ]
    ];
DeleteDiagramsVanishingDueToColor[decay_FSParticleDecay/; GetDecayTopologiesAndDiagramsAtLoopOrder[decay, 0] =!= {}] := decay;

GetFinalStatesForParticle[particle_, maxNumberOfProducts_Integer /; maxNumberOfProducts >= 2,
                          allowedFinalStateParticles_List] :=
    GetFinalStatesForParticle[particle, {2, maxNumberOfProducts}, allowedFinalStateParticles];

GetFinalStatesForParticle[particle_, {minNumberOfProducts_Integer, maxNumberOfProducts_Integer} /;
                                     2 <= minNumberOfProducts <= maxNumberOfProducts,
                          allowedFinalStateParticles_List] :=
    Join @@ (GetFinalStatesForParticle[particle, {#}, allowedFinalStateParticles]& /@
                Range[minNumberOfProducts, maxNumberOfProducts]);

GetFinalStatesForParticle[particle_, {exactNumberOfProducts_Integer}, allowedFinalStateParticles_List] :=
    Module[{genericFinalStates, isPossibleDecay, concreteFinalStates},

           Utils`AssertWithMessage[exactNumberOfProducts === 2,
              "decays with " <> ToString@exactNumberOfProducts <>
                    " final particles are not currently supported."
           ];

           (* list with {S, S}, {V,V}, etc *)
           genericFinalStates = GetAllowedGenericFinalStates[particle, exactNumberOfProducts];

           isPossibleDecay[finalState_] := (IsPhysicalFinalState[finalState] &&
                                            IsElectricChargeConservingDecay[particle, finalState] &&
                                            IsColorInvariantDecay[particle, finalState] &&
                                            !FinalStateContainsInitialState[particle, finalState] &&
                                            !IsScalarToScalarAndMasslessVector[particle, finalState] &&
                                            !IsScalarToMasslessChiralFermionPair[particle, finalState] &&
                                            !IsCPForbiddenScalarDecay[particle, finalState] &&
                                            (* e.g. R-parity: skips searching diagrams that can't exist *)
                                            !Vertices`ViolatesGlobalSymmetryQ[Join[{TreeMasses`FSAntiField[particle]}, finalState]]);
           concreteFinalStates = Join @@ (GetParticleCombinationsOfType[#, allowedFinalStateParticles, isPossibleDecay]& /@ genericFinalStates);
           OrderFinalState[particle, #] & /@ concreteFinalStates
    ];

Utils`MakeUnknownInputDefinition[GetFinalStatesForParticle];

(* True for O -> O O' with two different colour octets in the final
   state.  Its amplitude is in general a f^{abc} A + d^{abc} B, with two
   colour structures, while a decay amplitude here has a single overall
   colour factor.  A tree-level vertex of three octets is always
   proportional to f^{abc}, so the tree-level decay is fine (colour factor
   f^2/8 = 3 in squared_color_generator), but a loop-induced one is not
   supported (issue #260).  With identical octets only d^{abc} survives,
   by Bose (or Fermi) symmetry. *)
IsOctetToDifferentOctetsDecay[particle_, finalState:{_, _}] :=
    TreeMasses`GetColorRepresentation[particle] === O &&
    (TreeMasses`GetColorRepresentation /@ finalState) === {O, O} &&
    !SameQ @@ finalState;

IsOctetToDifferentOctetsDecay[_, _List] := False;

CreateParticleDecay[particle_, finalState_List] :=
    Module[{allGraphs, decay, isTreeLevel},
           allGraphs = GetAllContributingGraphsForDecay[particle, finalState, GetMaxLoopOrderForDecay[particle]];
           decay = FSParticleDecay[particle, finalState, RemoveUnsupportedDiagrams[allGraphs]];
           isTreeLevel = IsPossibleTreeLevelDecay[decay, True];
           Which[
              GetDecayTopologiesAndDiagrams[decay] === {},
                 {},
              IsOctetToDifferentOctetsDecay[particle, finalState] && !isTreeLevel,
                 If[IsPossibleOneLoopDecay[decay],
                    Utils`FSFancyWarning[
                       "The loop-induced decay " <> ToString[particle] <> " -> " <>
                       ToString[finalState] <> " into two different colour octets " <>
                       "is not supported and is left out, although it may be non-zero: " <>
                       "its amplitude can have two colour structures (f and d)."
                    ];
                   ];
                 {},
              True,
                 (* The 1-loop diagrams are only used without a tree-level amplitude. *)
                 If[!isTreeLevel,
                    WarnAboutDiscardedDiagrams[particle, finalState,
                       Join @@ Cases[allGraphs, {1, toposAndDiags_} :> toposAndDiags]];
                   ];
                 {DeleteDiagramsVanishingDueToColor[decay]}
           ]
    ];

Utils`MakeUnknownInputDefinition[CreateParticleDecay];

(* width of the "Creating amplitude for ..." lines, as the separator
   lines of the code generation, and of their status part *)
$decayMessageWidth = 70;
$decayStatusWidth = 14;

(* pads str with dots to the width n, without truncating a longer str *)
PadWithDots[str_String, n_Integer] := StringPadRight[str, Max[n, StringLength[str]], "."];

(* Status printed after "Creating amplitude for ...": a final state
   that passes the filters of GetFinalStatesForParticle can still have no
   diagram, e.g. h -> nu nu in the SM, where no vertex violates lepton
   number.  Such a channel gets no amplitude and no C++ code. *)
GetDecayCreationStatus[particle_, finalState_List, decay_List] :=
    Which[
       MatchQ[decay, {__FSParticleDecay}] &&
          AnyTrue[decay, GetDecayTopologiesAndDiagrams[#] =!= {}&],
          "Done.",
       IsOctetToDifferentOctetsDecay[particle, finalState],
          "Left out.",
       True,
          "No diagrams."
    ];

Utils`MakeUnknownInputDefinition[GetDecayCreationStatus];

(* outputs list of FSParticleDecay objects *)
GetDecaysForParticle[particle_, {exactNumberOfProducts_Integer}, allowedFinalStateParticles_List] :=
    Module[{concreteFinalStates, decays},
           concreteFinalStates = GetFinalStatesForParticle[particle, {exactNumberOfProducts}, allowedFinalStateParticles];

           If[!FlexibleSUSY`FSEnableParallelism,
              Print[""];
              Print["Creating amplitudes for ", particle, " decays..."];
           ];
           decays =
              Map[
                 (
                    If[!FlexibleSUSY`FSEnableParallelism,
                       WriteString["stdout", PadWithDots["   - Creating amplitude for " <> ToString@particle <> " -> " <> ToString@#, $decayMessageWidth - $decayStatusWidth]];
                    ];
                    With[{decay = CreateParticleDecay[particle, #]},
                       If[!FlexibleSUSY`FSEnableParallelism,
                          (* right-aligned status, so that the lines end in column $decayMessageWidth *)
                          Print[StringPadLeft[" " <> GetDecayCreationStatus[particle, #, decay], $decayStatusWidth, "."]]];
                       decay
                    ]
                 )&,
                 concreteFinalStates
              ];
           Join @@ decays
    ];

GetDecaysForParticle[particle_, n_, allowedFinalStateParticles_List] :=
    (
     Print["Error: invalid number of final state particles: ", n,
           ". Expected an integer n >= 2, {n} or {min, max} with 2 <= min <= max."];
     Quit[1];
    );

GatherParticlesByType[particles_List] :=
    Module[{areSameType},
           areSameType[p1_, p2_] := Or @@ ((#[p1] && #[p2])& /@ { TreeMasses`IsScalar,
                                                                  TreeMasses`IsVector,
                                                                  TreeMasses`IsFermion,
                                                                  TreeMasses`IsGhost });
           Gather[particles, areSameType]
          ];

(* returns a list of lists of the form {{particle type 1, {particles of type 1}}, {particle type 2, {particles of type 2}}, ...} *)
GetClassifiedParticleLists[particles_List] :=
    Module[{classified, foundTypes},
           classified = {GetGenericTypeName[First[#]], #}& /@ GatherParticlesByType[particles];
           foundTypes = First /@ classified;
           If[Length[Union[foundTypes]] != Length[foundTypes],
              Print["Error: particles incorrectly classified: ", classified];
              Quit[1];
             ];
           classified
          ];

BaseMulticombination[k_] := Table[1, {i, 1, k}];

(* see, e.g., http://www.martinbroadhurst.com/multicombinations.html *)
NextMulticombination[n_, combination_] :=
    Module[{k = Length[combination], incrementable, pos, val},
           incrementable = Position[combination, x_ /; x < n];
           If[Length[incrementable] == 0,
              {},
              pos = First[Last[incrementable]];
              val = combination[[pos]] + 1;
              Join[Take[combination, pos - 1], {val}, Table[val, {i, 1, k - pos}]]
             ]
          ];

NextMulticombinationsList[setSizes_List, combinations_List] :=
    Module[{i, numCombinations = Length[combinations], next, nextCombination},
           next = combinations;
           For[i = numCombinations, i > 0, i--,
               nextCombination = NextMulticombination[setSizes[[i]], combinations[[i]]];
               If[nextCombination =!= {},
                  next[[i]] = nextCombination;
                  Return[next];,
                  next[[i]] = BaseMulticombination[Length[next[[i]]]];
                 ];
              ];
           {}
          ];

GetParticleCombinationsOfType[genericState_List, particles_List, isValidTest_:Function[True]] :=
    Module[{genericTypeCounts, classifiedParticles, indexLists, candidate, combinations},
           genericTypeCounts = {#, Count[genericState, #]}& /@ DeleteDuplicates[genericState];
           classifiedParticles = Select[GetClassifiedParticleLists[particles], MemberQ[genericState, First[#]]&];
           genericTypeCounts = genericTypeCounts[[Flatten[Position[First /@ classifiedParticles, First[#]]& /@ genericTypeCounts]]];
           indexLists = BaseMulticombination[Last[#]]& /@ genericTypeCounts;
           combinations = Reap[
               While[indexLists =!= {},
                     candidate = Flatten[MapIndexed[With[{pos = First[#2], indices = #1},
                                                    Last[classifiedParticles[[pos]]][[#]]& /@ indices]&, indexLists]];
                     If[isValidTest[candidate],
                        Sow[candidate];
                       ];
                     indexLists = NextMulticombinationsList[Length[Last[#]]& /@ classifiedParticles, indexLists];
                    ];
               ];
           Flatten[Last[combinations], 1]
          ];

GetAllowedGenericFinalStates[particle_ /; (TreeMasses`IsScalar[particle] || TreeMasses`IsVector[particle]),
                             n_Integer] :=
    Switch[n,
           2, {{GenericScalarName[], GenericScalarName[]},
               {GenericScalarName[], GenericVectorName[]},
               {GenericVectorName[], GenericVectorName[]},
               {GenericFermionName[], GenericFermionName[]}},
           _, Print["Error: cannot determine allowed generic final states for n = ", n]; Quit[1];
          ];

GetAllowedGenericFinalStates[particle_?TreeMasses`IsFermion, n_Integer] :=
    Switch[n,
           2, {{GenericScalarName[], GenericFermionName[]},
               {GenericVectorName[], GenericFermionName[]}},
           _, Print["Error: cannot determine allowed generic final states for n = ", n]; Quit[1];
          ];

GetVerticesForDecay[decay_FSParticleDecay] :=
    Module[{diagrams = GetDecayDiagramsOnly[decay]},
           DeleteDuplicates[Join @@ (Flatten[(CXXDiagrams`VerticesForDiagram /@ Last[#]), 1]& /@ diagrams)]
          ];

GetVerticesForDecays[particleDecays_List] :=
    DeleteDuplicates[Flatten[GetVerticesForDecay /@ particleDecays, 1]];

LoopOverIndex[loopBody_String, index_, start_, stop_, type_:CConversion`ScalarType[CConversion`integerScalarCType]] :=
    Module[{idxStr, startStr, stopStr},
           idxStr = CConversion`ToValidCSymbolString[index];
           startStr = CConversion`ToValidCSymbolString[start];
           stopStr = CConversion`ToValidCSymbolString[stop];
           "for (" <> CConversion`CreateCType[type] <> " " <> idxStr <>
           " = " <> startStr <> "; " <> idxStr <> " < " <> stopStr <> "; ++" <>
           idxStr <> ") {\n" <> TextFormatting`IndentText[loopBody] <> "\n}"
          ];

(* generates a loop over the given indices, in the form
   {{idx1, start, stop}, {idx2, start, stop}, ...} with
   the first list entry being the innermost loop *)
LoopOverIndexCollection[loopBody_String, indices_List] :=
    "\n" <> Fold[LoopOverIndex[#1, Sequence @@ #2]&, loopBody, indices] <> "\n";

CreateGenericGetPartialWidthFunctionName[] := "get_partial_width";

CreateSpecializedPartialWidthCalculationName[initialState_, finalState_List, fieldsNamespace_] :=
    CreateGenericGetPartialWidthFunctionName[] <> "<" <>
    CXXDiagrams`CXXNameOfField[initialState, prefixNamespace -> fieldsNamespace] <> "," <>
    Utils`StringJoinWithSeparator[CXXDiagrams`CXXNameOfField[#, prefixNamespace -> fieldsNamespace]& /@ finalState, ","] <> " >";
CreateSpecializedPartialWidthCalculationName[initialState_, finalState_List] :=
    CreateGenericGetPartialWidthFunctionName[] <> "<" <>
        CXXDiagrams`CXXNameOfField[initialState] <> ", " <>
        Utils`StringJoinWithSeparator[CXXDiagrams`CXXNameOfField[#]& /@ finalState, ", "] <> ">";

CreatePartialWidthCalculationName[decay_FSParticleDecay, scope_:""] :=
    Module[{initialState, initialStateName,
            finalState, finalStateName},
           initialState = GetInitialState[decay];
           initialStateName = CConversion`ToValidCSymbolString[initialState];
           finalState = GetFinalState[decay];
           finalStateName = StringJoin[CConversion`ToValidCSymbolString /@ finalState];
           scope <> If[scope != "", "::", ""] <> "partial_width_" <> initialStateName <> "_to_" <> finalStateName
          ];

CreatePartialWidthCalculationPrototype[decay_FSParticleDecay] :=
    Module[{returnType = "", functionName = "", functionArgs = "",
            initialStateDim, finalStateDims},
           initialStateDim = TreeMasses`GetDimension[GetInitialState[decay]];
           finalStateDims = TreeMasses`GetDimension /@ GetFinalState[decay];
           functionArgs = FlexibleSUSY`FSModelName <> "_mass_eigenstates_interface*" <>
                          If[initialStateDim > 1, ", int", ""] <>
                          StringJoin[If[# > 1, ", int", ""]& /@ finalStateDims];
           functionName = CreatePartialWidthCalculationName[decay];
           returnType = CConversion`CreateCType[CConversion`ScalarType[CConversion`realScalarCType]];
           returnType <> " " <> functionName <> "(" <> functionArgs <> ");"
          ];

CreatePartialWidthCalculationFunction[decay_FSParticleDecay, fieldsNamespace_] :=
    Module[{returnType = "", functionName = "", functionArgs = "",
            initialState = GetInitialState[decay], initialStateDim,
            finalState = GetFinalState[decay], finalStateDims, setFieldIndices, body = ""},
           initialStateDim = TreeMasses`GetDimension[GetInitialState[decay]];
           finalStateDims = TreeMasses`GetDimension /@ GetFinalState[decay];
           functionArgs = FlexibleSUSY`FSModelName <> "_mass_eigenstates_interface* model" <>
                          If[initialStateDim > 1, ", int gI1", ""] <>
                          StringJoin[MapIndexed[If[#1 > 1, ", int gO" <> ToString[First[#2]], ""]&, finalStateDims]];
           functionName = CreatePartialWidthCalculationName[decay, "CLASSNAME"];
           returnType = CConversion`CreateCType[CConversion`ScalarType[CConversion`realScalarCType]];
           setFieldIndices[field_, indicesName_, indexVal_] :=
               Module[{dim, numIndices, result = ""},
                      dim = TreeMasses`GetDimension[field];
                      numIndices = CXXDiagrams`NumberOfFieldIndices[field];
                      result = "const typename field_indices<" <> CXXDiagrams`CXXNameOfField[field] <> ">::type " <> indicesName;
                      If[numIndices == 0 || dim <= 1,
                         result = result <> " {};\n";,
                         result = result <> " {{" <> ToString[indexVal] <>
                                  StringJoin[ConstantArray[", 0", numIndices - 1]] <> "}};\n";
                        ];
                      result
                     ];
           body = "context_base context {model};\n" <>
                  StringJoin[setFieldIndices[#[[1]], #[[2]], #[[3]]]& /@
                                 Join[{{initialState, "in_indices", If[initialStateDim > 1, "gI1", ""]}},
                                      MapIndexed[{#1, "out_" <> ToString[First[#2]] <> "_indices",
                                                  If[finalStateDims[[First[#2]]] > 1, "gO" <> ToString[First[#2]], ""]}&, finalState]]];
           body = body <> "\nreturn " <> CreateSpecializedPartialWidthCalculationName[initialState, finalState] <>
                  "(context, in_indices" <> StringJoin[Table[", out_" <> ToString[i] <> "_indices", {i, 1, Length[finalState]}]] <> ");\n";
           returnType <> " " <> functionName <> "(" <> functionArgs <> ")\n{\n" <>
                  TextFormatting`IndentText[body] <> "}\n"
          ];

CreatePartialWidthCalculationPrototypes[particleDecays_List] :=
    Module[{allDecays},
           allDecays = Flatten[Last /@ particleDecays];
           Utils`StringJoinWithSeparator[CreatePartialWidthCalculationPrototype /@ allDecays, "\n"]
          ];

CreatePartialWidthCalculationFunctions[particleDecays_List, fieldsNamespace_] :=
    Module[{allDecays},
           allDecays = Flatten[Last /@ particleDecays];
           Utils`StringJoinWithSeparator[CreatePartialWidthCalculationFunction[#, fieldsNamespace]& /@ allDecays, "\n"]
          ];

CallPDGCodeGetter[SARAH`bar[particle_], args__] :=
    "-" <> CallPDGCodeGetter[particle, args];

CallPDGCodeGetter[Susyno`LieGroups`conj[particle_], args__] :=
   "-" <> CallPDGCodeGetter[particle, args];

CallPDGCodeGetter[particle_, idx_String, namespace_] :=
    Module[{dim = TreeMasses`GetDimension[particle], particleStr, result = ""},
           particleStr = namespace <> If[namespace != "", "::", ""] <> CConversion`ToValidCSymbolString[particle];
           result = namespace <> If[namespace != "", "::", ""] <> "get_pdg_code_for_particle(" <>
                    particleStr;
           If[dim > 1,
              result = result <> ", " <> idx;
             ];
           result <> ")"
          ];

CallPartialWidthCalculation[decay_FSParticleDecay] :=
    Module[{initialState = GetInitialState[decay], initialStateDim,
            finalState = GetFinalState[decay], finalStateDims, functionArgs = "",
            pdgsList = "", loopIndices, body = "", finalStateStarts, skip},
           initialStateDim = TreeMasses`GetDimension[initialState];
           finalStateDims = TreeMasses`GetDimension /@ finalState;
           finalStateStarts = TreeMasses`GetDimensionStartSkippingGoldstones /@ finalState;
           functionArgs = "dec_model.get()" <> If[initialStateDim > 1, ", gI1", ""] <>
                          MapIndexed[If[#1 > 1, ", gO" <> ToString[First[#2]], ""]&, finalStateDims];
           pdgsList = MapIndexed[With[{idx = First[#2]},
                                      CallPDGCodeGetter[#1, If[finalStateDims[[idx]] > 1, "gO" <> ToString[idx], ""], FlexibleSUSY`FSModelName <> "_info"]]&,
                                 finalState];
           pdgsList = "{" <> Utils`StringJoinWithSeparator[pdgsList, ", "] <> "}";

           CheckOffShellDecay[x_, y_] := (
           initialState === x && (
                 finalState === {y, TreeMasses`FSAntiField[y]} ||
                     finalState === {TreeMasses`FSAntiField[y], y}

               ));
           (* skip decays of a particle into itself *)
           skip =
              MapIndexed[
                 With[{idx = First[#2]},
                    If[
                       initialState === #1, "if (gI1 == gO" <> ToString[idx] <> ") {\n" <> TextFormatting`IndentText["continue;\n"] <> "}\n", ""
                    ]]&, finalState
              ] <>
              If[
                CheckOffShellDecay[TreeMasses`GetHiggsBoson[], TreeMasses`GetWBoson[]] || CheckOffShellDecay[TreeMasses`GetHiggsBoson[], TreeMasses`GetZBoson[]] || CheckOffShellDecay[TreeMasses`GetHiggsBoson[], First@TreeMasses`GetSMUpQuarks[]] || CheckOffShellDecay[TreeMasses`GetPseudoscalarHiggsBoson[], First@TreeMasses`GetSMUpQuarks[]], "",

              "if (context.physical_mass<" <> CXXNameOfField[initialState] <> ">(std::array<int, " <> If[initialStateDim > 1, "1", "0"] <> ">{" <> If[initialStateDim > 1, "gI1", ""] <> "}) <= " <>
               StringRiffle[
                  MapIndexed[
                     With[{idx = First[#2]},
                        "context.physical_mass<" <> CXXNameOfField[#1] <> ">(" <>
                                      "std::array<int, " <> If[finalStateDims[[idx]] > 1, "1", "0"] <> "> {" <> If[finalStateDims[[idx]] > 1, "gO" <> ToString[idx], ""] <> "})"
                     ]&,
                     finalState
                  ], " + "
              ] <> ") {\n" <> TextFormatting`IndentText["continue;\n"] <> "}\n"
                ];
           (* call decay *)
                      body = "decays.set_decay(" <> CreatePartialWidthCalculationName[decay] <> "(" <> functionArgs <> "), " <> pdgsList <>
               ", create_process_string<" <> CXXNameOfField[initialState] <> ", " <> StringRiffle[CXXNameOfField/@finalState, ", "] <> ">(" <>
                  If[initialStateDim > 1, "{gI1}", "{}"] <> "," <>
                  StringRiffle[
                  MapIndexed[
                     With[{idx = First[#2]},
                        If[finalStateDims[[idx]] > 1, "{gO" <> ToString[idx] <> "}", "{}"]
                     ]&,
                     finalState
                  ], ","] <>
                  ")" <>
           ");\n";

           loopIndices = Reverse[Select[MapIndexed[With[{idx = First[#2]},
                                                        If[#1 > 1,
                                                           {"gO" <> ToString[idx], Utils`MathIndexToCPP@finalStateStarts[[idx]], #1},
                                                           {}
                                                          ]
                                                       ]&, finalStateDims], (# =!= {})&]];
           If[loopIndices =!= {},
              body = LoopOverIndexCollection[skip <> body, loopIndices],
             body = If[
               CheckOffShellDecay[TreeMasses`GetHiggsBoson[], TreeMasses`GetWBoson[]] || CheckOffShellDecay[TreeMasses`GetHiggsBoson[], TreeMasses`GetZBoson[]],
               "",



               "\nif (context.physical_mass<" <> CXXNameOfField[initialState] <>
                 ">(std::array<int, " <> If[initialStateDim > 1, "1", "0"] <> ">{" <> If[initialStateDim > 1, "gI1", ""] <> "}) > " <>
                 StringRiffle[
                    MapIndexed[
                       With[{idx = First[#2]},
                          "context.physical_mass<" <> CXXNameOfField[#1] <> ">(" <>
                             "std::array<int, " <> If[finalStateDims[[idx]] > 1, "1", "0"] <> "> {" <> If[finalStateDims[[idx]] > 1, "gO" <> ToString[idx], ""] <> "})"
                       ]&,
                       finalState
                    ], " + "
                 ] <> ") {\n"] <> TextFormatting`IndentText[body] <>
                 If[CheckOffShellDecay[TreeMasses`GetHiggsBoson[], TreeMasses`GetWBoson[]] || CheckOffShellDecay[TreeMasses`GetHiggsBoson[], TreeMasses`GetZBoson[]],
                   "",

                 "}\n"
                   ]
             ]
          ];

CreateDecaysCalculationFunctionName[particle_, scope_:""] :=
    scope <> If[scope =!= "", "::", ""] <> "calculate_" <> CConversion`ToValidCSymbolString[particle] <> "_decays";

CreateDecaysCalculationPrototype[particle_] :=
    "void " <> CreateDecaysCalculationFunctionName[particle] <> "();";

CreateDecaysCalculationPrototypes[decayLists_List] :=
    Utils`StringJoinWithSeparator[CreateDecaysCalculationPrototype[First[#]]& /@ decayLists, "\n"];

CreateLocalScope[body_] := "{\n" <> TextFormatting`IndentText[body] <> "}\n";

(* ---- input of HiggsTools for the charged Higgs boson ---- *)

(* the negatively charged component of a charged field *)
NegativelyChargedField[field_] :=
   If[TreeMasses`GetElectricCharge[field] < 0, field, Susyno`LieGroups`conj[field]];

(* the charged Higgs boson, if its decays are calculated and it isn't only a Goldstone *)
ChargedHiggsForHiggsTools[decayParticles_List] :=
   Module[{h = TreeMasses`GetChargedHiggsBoson[]},
      If[h =!= Null &&
         MemberQ[decayParticles /. Susyno`LieGroups`conj -> Identity, h /. Susyno`LieGroups`conj -> Identity] &&
         TreeMasses`GetDimensionWithoutGoldstones[h] > 0,
         NegativelyChargedField[h /. Susyno`LieGroups`conj -> Identity],
         Null
      ]
   ];

NumberOfChargedHiggsInputs[decayParticles_List] :=
   With[{h = ChargedHiggsForHiggsTools[decayParticles]},
      If[h === Null, 0, TreeMasses`GetDimensionWithoutGoldstones[h]]
   ];

(* {field, C++ index} of a SM fermion as returned by TreeMasses`GetUpQuark[gen, True] etc.:
   Fu[2] in models with generation indices, Ft without *)
SplitFieldIndex[field_[index_Integer]] := {field, ToString[index]};
SplitFieldIndex[field_] := {field, ""};

ChargedHiggsQuarks[] :=
   {SplitFieldIndex[TreeMasses`GetUpQuark[#, True]]& /@ {1, 2, 3},
    SplitFieldIndex[TreeMasses`GetDownQuark[#, True]]& /@ {1, 2, 3}};

(* neutral Higgs bosons that can be produced together with the charged one *)
ChargedHiggsNeutralPartners[] :=
   Select[DeleteCases[{TreeMasses`GetHiggsBoson[], TreeMasses`GetPseudoscalarHiggsBoson[]}, Null],
          TreeMasses`GetDimensionWithoutGoldstones[#] > 0&];

NegativelyChargedWBoson[] := NegativelyChargedField[TreeMasses`GetWBoson[]];

ChargedHiggsInputVertices[decayParticles_List] :=
   Module[{h = ChargedHiggsForHiggsTools[decayParticles], up, down, e, W},
      If[h === Null, Return[{}]];
      {up, down} = Map[First, ChargedHiggsQuarks[], {2}];
      e = First @ SplitFieldIndex[TreeMasses`GetDownLepton[1, True]];
      W = NegativelyChargedWBoson[];
      Vertices`SortFieldsInCp /@ DeleteDuplicates @ Join[
         Flatten[Table[{SARAH`bar[d], u, h}, {u, up}, {d, down}], 1],
         {{h, Susyno`LieGroups`conj[h], TreeMasses`GetPhoton[]},
          {h, Susyno`LieGroups`conj[h], TreeMasses`GetZBoson[]},
          {SARAH`bar[e], e, TreeMasses`GetPhoton[]},
          {SARAH`bar[e], e, TreeMasses`GetZBoson[]}},
         {#, h, Susyno`LieGroups`conj[W]}& /@ ChargedHiggsNeutralPartners[]
      ]
   ];

(* C++ evaluation of the vertex of fieldsWithIndices = {{field, "C++ index"}, ...}, with the
   fields in the order in which the vertex is generated *)
CXXVertexEvaluation[fieldsWithIndices_List] :=
   Module[{fields = First /@ fieldsWithIndices, sorted, order},
      sorted = Vertices`SortFieldsInCp[fields];
      order = Flatten[Position[fields, #, {1}, 1, Heads -> False]& /@ sorted];
      Utils`AssertWithMessage[Length[order] === Length[fields],
         "Decays`CXXVertexEvaluation: cannot match the sorted fields " <> ToString[sorted] <>
         " to " <> ToString[fields]];
      "Vertex<" <> StringRiffle[CXXDiagrams`CXXNameOfField /@ sorted, ", "] <>
      ">::evaluate(concatenate(" <>
      StringRiffle[("typename cxx_diagrams::field_indices<" <> CXXDiagrams`CXXNameOfField[#[[1]]] <>
                    ">::type {" <> #[[2]] <> "}")& /@ fieldsWithIndices[[order]], ", "] <>
      "), context)"
   ];

(* index of a field in C++ code: the loop index if it has several components *)
CXXIndexOf[field_, index_String] :=
   If[TreeMasses`GetDimension[field] > 1, index, ""];

(* code in the decay function of the charged Higgs boson h (inside the loop over gI1),
   which fills charged_higgs_input with the input of HiggsTools *)
CreateChargedHiggsInputFilling[h_, particleStart_Integer] :=
   Module[{hIdx = CXXIndexOf[h /. Susyno`LieGroups`conj -> Identity, "gI1"], up, down, t, b, e, W, hName, lightPairs, partners},
      {up, down} = ChargedHiggsQuarks[];
      t = up[[3]]; b = down[[3]];
      e = SplitFieldIndex[TreeMasses`GetDownLepton[1, True]];
      W = NegativelyChargedWBoson[];
      (* the field of the decay function, whose decays and mass are those of h *)
      hName = CXXDiagrams`CXXNameOfField[h /. Susyno`LieGroups`conj -> Identity];
      lightPairs = {{"g_ud", up[[1]], down[[1]]}, {"g_us", up[[1]], down[[2]]}, {"g_ub", up[[1]], down[[3]]},
                    {"g_cd", up[[2]], down[[1]]}, {"g_cs", up[[2]], down[[2]]}, {"g_cb", up[[2]], down[[3]]}};
      partners = ChargedHiggsNeutralPartners[];
      "\n// input of HiggsTools for this charged Higgs boson, with the couplings
// normalized to the SM of the decoupling scheme (not filled without it)
if (sm_ref.g2 != 0.) {\n" <>
      TextFormatting`IndentText[
         "const int slot = " <> If[hIdx === "", "0", "gI1 - " <> ToString[Utils`MathIndexToCPP[particleStart]]] <> ";\n" <>
         "ChargedHiggsInput input;\n" <>
         "input.particle = field_as_string<" <> hName <> ">({" <> hIdx <> "});\n" <>
         "input.pdgid = std::abs(" <> hName <> "::pdgids.at(" <> If[hIdx === "", "0", hIdx] <> "));\n" <>
         "input.charge = 1;\n" <>
         "input.mass = context.physical_mass<" <> hName <> ">(std::array<int, " <> If[hIdx === "", "0", "1"] <> ">{" <> hIdx <> "});\n" <>
         "input.decays = decays;\n\n" <>
         "// vertex bbar (c_L P_L + c_R P_R) t H^-, the h.c. of\n" <>
         "// tbar (c_R^* P_L + c_L^* P_R) b H^+; kappa of arXiv:2006.06007\n" <>
         "const auto vertex_tb = " <> CXXVertexEvaluation[{{SARAH`bar[b[[1]]], b[[2]]}, {t[[1]], t[[2]]}, {h, hIdx}}] <> ";\n" <>
         "input.kappa_t = std::abs(vertex_tb.right()) / std::abs(sm_ref.yt);\n" <>
         "input.kappa_b = std::abs(vertex_tb.left()) / std::abs(sm_ref.yb);\n" <>
         "widths_t_to_Hb.at(slot) = width_t_to_Hb(qedqcd.displayPoleMt(), context.physical_mass<" <>
            CXXDiagrams`CXXNameOfField[b[[1]]] <> ">(std::array<int, " <> If[b[[2]] === "", "0", "1"] <> ">{" <> b[[2]] <> "}), input.mass, vertex_tb.left(), vertex_tb.right());\n\n" <>
         "// q qbar' -> H^+-, with -1/sqrt(2) ubar (g_L P_L + g_R P_R) d H^+\n" <>
         "// + h.c. (eq. (2) of arXiv:2109.10366)\n" <>
         "const auto light_quark_coupling = [](auto const& vertex) {\n" <>
         TextFormatting`IndentText[
            "return ChargedHiggsInput::Chiral_coupling{Sqrt(2.) * std::abs(vertex.right()), Sqrt(2.) * std::abs(vertex.left())};\n"
         ] <>
         "};\n" <>
         StringJoin[("input." <> #[[1]] <> " = light_quark_coupling(" <>
                     CXXVertexEvaluation[{{SARAH`bar[#[[3, 1]]], #[[3, 2]]}, {#[[2, 1]], #[[2, 2]]}, {h, hIdx}}] <> ");\n")& /@ lightPairs] <>
         "\n// e+ e- -> H^+ H^- via photon and Z, relative to a 2HDM\n" <>
         "const auto vertex_hhA = " <> CXXVertexEvaluation[{{h, hIdx}, {Susyno`LieGroups`conj[h], hIdx}, {TreeMasses`GetPhoton[], ""}}] <> ";\n" <>
         "const auto vertex_hhZ = " <> CXXVertexEvaluation[{{h, hIdx}, {Susyno`LieGroups`conj[h], hIdx}, {TreeMasses`GetZBoson[], ""}}] <> ";\n" <>
         "const auto vertex_eeA = " <> CXXVertexEvaluation[{{SARAH`bar[e[[1]]], e[[2]]}, {e[[1]], e[[2]]}, {TreeMasses`GetPhoton[], ""}}] <> ";\n" <>
         "const auto vertex_eeZ = " <> CXXVertexEvaluation[{{SARAH`bar[e[[1]]], e[[2]]}, {e[[1]], e[[2]]}, {TreeMasses`GetZBoson[], ""}}] <> ";\n" <>
         "// g(Z H^+ H^-)/g(photon H^+ H^-), both coefficients of the same\n" <>
         "// momentum difference\n" <>
         "const int hh_in = vertex_hhA.incoming_index();\n" <>
         "const int hh_out = vertex_hhA.outgoing_index();\n" <>
         "const double ratio_hh = std::real(vertex_hhZ.value(hh_in, hh_out) / vertex_hhA.value(hh_in, hh_out));\n" <>
         "const double sw2 = Sqr(sm_ref.gY) / (Sqr(sm_ref.gY) + Sqr(sm_ref.g2));\n" <>
         "input.lep_pair_ratio = lep_charged_pair_ratio(\n" <>
         "   std::real(vertex_eeZ.left() / vertex_eeA.left()) * ratio_hh,\n" <>
         "   std::real(vertex_eeZ.right() / vertex_eeA.right()) * ratio_hh,\n" <>
         "   sw2, qedqcd.displayPoleMZ());\n" <>
         If[partners === {}, "",
            "\n// pp -> H^+- phi via W: g(H^+- W^-+ phi)/(g/2)\n" <>
            "// (eqs. (10-11) of arXiv:2103.07484)\n" <>
            StringJoin[
               Function[phi,
                  Module[{body, phiIdx = CXXIndexOf[phi, "gP"]},
                     body = "const auto vertex = " <> CXXVertexEvaluation[{{phi, phiIdx}, {h, hIdx}, {Susyno`LieGroups`conj[W], ""}}] <> ";\n" <>
                            "input.neutral_partners.push_back({field_as_string<" <> CXXDiagrams`CXXNameOfField[phi] <> ">({" <> phiIdx <> "}), " <>
                            "std::abs(vertex.value(vertex.incoming_index(), vertex.outgoing_index())) / (0.5 * sm_ref.g2)});\n";
                     If[phiIdx === "",
                        "{\n" <> TextFormatting`IndentText[body] <> "}\n",
                        "for (int gP = " <> ToString[Utils`MathIndexToCPP[TreeMasses`GetDimensionStartSkippingGoldstones[phi]]] <>
                        "; gP < " <> ToString[TreeMasses`GetDimension[phi]] <> "; ++gP) {\n" <>
                        TextFormatting`IndentText[body] <> "}\n"
                     ]
                  ]
               ] /@ partners
            ]
         ] <>
         "\ncharged_higgs_input.at(slot) = std::move(input);\n"
      ] <>
      "}\n"
   ];

CreateDecaysCalculationFunction[decaysList_] :=
    Module[{particle = First[decaysList], particleDim, particleStart,
            decayChannels = Last[decaysList],
            runToScale = "", body = "", chargedHiggs},

           particleDim = TreeMasses`GetDimension[particle];
           particleStart = TreeMasses`GetDimensionStartSkippingGoldstones[particle];

           (* The decays of each particle use their own copy of the model, run
              from the scale of the spectrum to the decay scale of the particle
              (get_decay_scale: its mass, but not below MZ), so that the result
              doesn't depend on the order of the decaying particles.  The SM
              part and the loop functions use the same scale. *)
           runToScale =
              "auto decay_mass = PHYSICAL(" <>
                 CConversion`ToValidCSymbolString[TreeMasses`GetMass[particle /. SARAH`bar|Susyno`LieGroups`conj->Identity]] <> ");\n" <>
                 "particle_model.run_to(get_decay_scale(decay_mass" <> If[particleDim > 1, "(gI1)", ""] <> "));\n";

           chargedHiggs = ChargedHiggsForHiggsTools[{particle}];
           body = StringJoin[CallPartialWidthCalculation /@ decayChannels];
           body = "\nauto& decays = decay_table.get_" <> CConversion`ToValidCSymbolString[particle] <>
                  "_decays(" <> If[particleDim > 1, "gI1", ""] <> ");\n" <> body <>
                  If[chargedHiggs =!= Null, CreateChargedHiggsInputFilling[chargedHiggs, particleStart], ""];
           body =
              If[chargedHiggs =!= Null,
                 "// SM couplings of the decoupling scheme, set below\nSM_reference_couplings sm_ref{};\n", ""] <>
              "const int flag = 1;\n" <>
              "auto dec_model = [&] () -> std::unique_ptr<" <> FlexibleSUSY`FSModelName <> "_mass_eigenstates_interface> {\n" <>
              TextFormatting`IndentText[
                 "switch (flag) {\n" <> TextFormatting`IndentText[
                 "case 1: {\n" <>
                 TextFormatting`IndentText[
                    "auto dm = std::make_unique<" <> FlexibleSUSY`FSModelName <> "_mass_eigenstates_decoupling_scheme>(particle_model.get_input());\n" <>
                    If[
                       MemberQ[
                          DeleteCases[{TreeMasses`GetHiggsBoson[], TreeMasses`GetPseudoscalarHiggsBoson[], TreeMasses`GetChargedHiggsBoson[] /. Susyno`LieGroups`conj->Identity}, Null],
                          particle /. Susyno`LieGroups`conj->Identity
                       ],
                       "dm->set_use_pole_higgs_mixings(flexibledecay_settings.get(FlexibleDecay_settings::use_pole_higgs_mixings) != 0.0 ? true : false);\n",
                       ""
                    ] <>
                    "// fill_from BSM model has to be called before fill_from SM\n" <>
                    "// both calls are required\n" <>
                    "dm->fill_from(particle_model);\n" <>
                    "standard_model::Standard_model sm = get_initialised_sm();\n" <>
                    "// set loop level for RGE running to match RGE setting\n" <>
                    "// of BSM model\n" <>
                    "sm.set_loops(particle_model.get_loops());\n" <>
                    "if (run_to_decay_particle_scale) {\n" <>
                    TextFormatting`IndentText[
                       "auto decay_mass = PHYSICAL(" <>
                          CConversion`ToValidCSymbolString[TreeMasses`GetMass[particle  /. SARAH`bar|Susyno`LieGroups`conj->Identity]] <> ");\n" <>
                       "sm.run_to(get_decay_scale(decay_mass" <> If[particleDim > 1, "(gI1)", ""] <> "));\n"
                    ] <>
                    "}\n" <>
                    "sm.solve_ewsb_tree_level();\n" <>
                    "sm.calculate_DRbar_masses();\n" <>
                    "dm->fill_from(sm);\n" <>
                    If[chargedHiggs =!= Null,
                       "sm_ref = {sm.get_Yu(2, 2), sm.get_Yd(2, 2), sm.get_g2(), Sqrt(0.6) * sm.get_g1()};\n", ""] <>
                    "return dm;\n" <>
                    "break;\n"
                 ] <>
                 "}\n" <>
                 "case 2: {\n" <>
                 TextFormatting`IndentText[
                    "particle_model.solve_ewsb_tree_level();\n" <>
                    "particle_model.calculate_DRbar_masses();\n" <>
                    "// decoupling scheme automatically reorders Goldstones to first\n" <>
                    "// positions in tree-level mass and mixing matrices. The\n" <>
                    "// non-decoupled model does not.\n" <>
                    "particle_model.reorder_DRbar_masses();\n" <>
                    "return std::make_unique<" <> FlexibleSUSY`FSModelName <> "_mass_eigenstates>(particle_model);\n" <>
                    "break;\n"
                  ] <>
                  "}\ndefault:\n" <>
                  TextFormatting`IndentText[
                     "throw SetupError(\"flag value is not supported\");\n"
                 ]
                 ] <>
                 "}\n"
                 ] <>
                 "}();\n\n" <>
              "context_base context {dec_model.get()};\n" <>
              body;

           body = IndentText["\nauto particle_model = model;\nif (run_to_decay_particle_scale) {\n" <>
                  TextFormatting`IndentText[runToScale] <> "}\n\n" <> body ]<>
                  If[MemberQ[Join[{TreeMasses`GetHiggsBoson[], TreeMasses`GetPseudoscalarHiggsBoson[]}], particle],
                  TextFormatting`IndentText["if (flexibledecay_settings.get(FlexibleDecay_settings::call_higgstools) || flexibledecay_settings.get(FlexibleDecay_settings::call_lilith) || flexibledecay_settings.get(FlexibleDecay_settings::calculate_normalized_effc)) {\n" <>
                  TextFormatting`IndentText[
                  "auto found = std::find_if(std::begin(neutral_higgs_effc), std::end(neutral_higgs_effc), [" <> If[particleDim > 1, "&gI1", ""] <> "](NeutralHiggsEffectiveCouplings const& effC) {return effC.particle == field_as_string<" <> ToString@particle <> ">({" <>
                  If[particleDim > 1, "gI1", ""] <> "});});\n" <>
                  "if (found == std::end(neutral_higgs_effc)) {\n" <>
                  TextFormatting`IndentText[
                     "problems.add_warning(field_as_string<" <> ToString@particle <> ">({" <> If[particleDim > 1, "gI1", ""] <> "}) + \": no effective couplings available\");\n"
                  ] <>
                  "}\n" <>
                  "else {\n" <>
                  TextFormatting`IndentText[
                  "found->width = decays.get_total_width();\n" <>
                  "found->mass = context.physical_mass<" <> ToString@particle <> ">({" <> If[particleDim > 1, "gI1", ""] <> "});\n" <>
                  "found->calculate_undetected_br();\n" <>
                  "found->set_two_body_widths(decays);\n" <>
                  "found->CP = CP_property::" <> If[MemberQ[SA`ScalarsCPeven, particle], If[MemberQ[SA`ScalarsCPodd, particle], "undefined", "even"], "odd"] <> ";\n" <>
                  "found->pdgid = " <> ToString@particle <> "::pdgids.at(" <> If[particleDim > 1, "gI1", "0"] <> ");\n" <>
                  "const auto _indices = concatenate(" <> StringRiffle[Table["typename cxx_diagrams::field_indices<" <> ToString@particle <> ">::type {" <> If[particleDim > 1, "gI1", ""] <> "}", {i, 4}], ", "] <> ");\n" <>
                  "const auto h4vertex = Vertex<" <> StringRiffle[Table[ToString@particle, {i, 4}], ", "] <> ">::evaluate(_indices, context);\n" <>
                  "found->lam = std::real(h4vertex.value());\n"
                  ] <>
                  "}\n"] <>
                  "}\n"],
                  ""
                  ];
           If[particleDim > 1,
              body = LoopOverIndexCollection[body, {{"gI1", Utils`MathIndexToCPP@particleStart, particleDim}}] <> "\n";
             ];
           "void " <> CreateDecaysCalculationFunctionName[particle, "CLASSNAME"] <>
           "()\n{\n"
           <> body <> "\n}\n"
          ];

CreateDecaysCalculationFunctions[particleDecays_List] :=
    Utils`StringJoinWithSeparator[CreateDecaysCalculationFunction /@ particleDecays, "\n"];

CallDecaysFunction[particle_, arg_:"model", obj_:""] :=
    obj <> CreateDecaysCalculationFunctionName[particle] <> "();\n";

CallThreadedDecaysFunction[particle_, ptr_:"this", pool_:"tp"] :=
    pool <> ".run_task([" <> ptr <> "] () { " <>
    If[ptr === "this", "", ptr <> "->"] <>
    CreateDecaysCalculationFunctionName[particle] <> "(); });\n";

CallDecaysCalculationFunctions[particles_List, enableDecaysThreads_] :=
    Module[{result = ""},
           If[enableDecaysThreads,
              result = "Thread_pool tp(std::min(std::thread::hardware_concurrency(), " <>
                       ToString[Length[particles]] <> "u));\n\n" <>
                       StringJoin[CallThreadedDecaysFunction /@ particles];
              ,
              result = StringJoin[CallDecaysFunction /@ particles];
             ];
           result
          ];

GetDecayAmplitudeType[initialParticle_?TreeMasses`IsScalar, finalState_List] :=
    Module[{vertexType},
           vertexType = CXXDiagrams`VertexTypeForFields[Join[{initialParticle}, finalState]];
           Switch[vertexType,
                  ScalarVertex, "Decay_amplitude_SSS",
                  ChiralVertex, "Decay_amplitude_SFF",
                  MomentumDifferenceVertex, "Decay_amplitude_SSV",
                  InverseMetricVertex, "Decay_amplitude_SVV",
                  _, Utils`FSFancyWarning["decay " <> ToString[initialParticle] <> " -> " <> ToString[finalState] <> " is not supported."];
                     "Unknown_amplitude_type"
                 ]
          ];

GetDecayAmplitudeType[initialParticle_?TreeMasses`IsFermion, finalState_List] :=
    Module[{vertexType},
           vertexType = CXXDiagrams`VertexTypeForFields[Join[{initialParticle}, finalState]];
           Switch[{vertexType, GetFeynArtsTypeName@Last@finalState},
                  {ChiralVertex, S}, "Decay_amplitude_FFS",
                  {ChiralVertex, V}, "Decay_amplitude_FFV",
                  _, Utils`FSFancyWarning["decay " <> ToString[initialParticle] <> " -> " <> ToString[finalState] <> " is not supported."];
                     "Unknown_amplitude_type"
                 ]
          ];

GetDecayAmplitudeType[initialParticle_?TreeMasses`IsVector, finalState_List] :=
    Module[{vertexType},
           vertexType = CXXDiagrams`VertexTypeForFields[Join[{initialParticle}, finalState]];
           Switch[{vertexType, Sort[GetFeynArtsTypeName /@ finalState]},
                  {MomentumDifferenceVertex, {S, S}}, "Decay_amplitude_VSS",
                  {ChiralVertex, {F, F}}, "Decay_amplitude_VFF",
                  {InverseMetricVertex, {S, V}}, "Decay_amplitude_VVS",
                  {TripleVectorVertex, {V, V}}, "Decay_amplitude_VVV",
                  _, Utils`FSFancyWarning["decay " <> ToString[initialParticle] <> " -> " <> ToString[finalState] <> " is not supported."];
                     "Unknown_amplitude_type"
                 ]
          ];

GetDecayAmplitudeType[decay_FSParticleDecay] :=
    GetDecayAmplitudeType[GetInitialState[decay], GetFinalState[decay]];

CreateFieldIndices[particle_String] :=
    "typename cxx_diagrams::field_indices<" <> particle <> ">::type";

CreateFieldIndices[particle_, fieldsNamespace_] :=
    CreateFieldIndices[CXXDiagrams`CXXNameOfField[particle, prefixNamespace -> fieldsNamespace]];

CreateTotalAmplitudeFunctionName[] := "calculate_amplitude";

CreateTotalAmplitudeSpecializationDecl[decay_FSParticleDecay, modelName_] :=
    Module[{initialParticle = GetInitialState[decay], finalState = GetFinalState[decay],
            returnType = "", fieldsNamespace, fieldsList, templatePars = "", args = ""},
           returnType = GetDecayAmplitudeType[initialParticle, finalState];
           fieldsNamespace = FlexibleSUSY`FSModelName <> "_cxx_diagrams::fields";
           fieldsList = Join[{initialParticle}, finalState];
           templatePars = "<" <> Utils`StringJoinWithSeparator[CXXDiagrams`CXXNameOfField[#, prefixNamespace -> modelName <> "_cxx_diagrams::fields"]& /@
                                                               fieldsList, ", "] <> ">";
           args = "const " <> modelName <> "_cxx_diagrams::context_base&, " <>
                  Utils`StringJoinWithSeparator[("const " <> CreateFieldIndices[#, fieldsNamespace] <> "&")& /@ fieldsList, ", "];
           "template<>\n" <> returnType <> " " <> modelName <> "_decays::" <>
           CreateTotalAmplitudeFunctionName[] <> templatePars <> "(" <> args <> ") const;\n"
          ];

FillSSSDecayAmplitudeMasses[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{assignments = ""},
           assignments = assignments <> structName <> ".m_decay = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[GetInitialState[decay]] <>
                         ">(idx_1);\n";
           assignments = assignments <> structName <> ".m_scalar_1 = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[First[GetFinalState[decay]]] <>
                         ">(idx_2);\n";
           assignments = assignments <> structName <> ".m_scalar_2 = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[Last[GetFinalState[decay]]] <>
                         ">(idx_3);\n";
           assignments
          ];

FillSFFDecayAmplitudeMasses[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{assignments = ""},
           assignments = assignments <> structName <> ".m_decay = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[GetInitialState[decay]] <>
                         ">(idx_1);\n";
           assignments = assignments <> structName <> ".m_fermion_1 = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[First[GetFinalState[decay]]] <>
                         ">(idx_2);\n";
           assignments = assignments <> structName <> ".m_fermion_2 = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[Last[GetFinalState[decay]]] <>
                         ">(idx_3);\n";
           assignments
          ];

FillSSVDecayAmplitudeMasses[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{finalState, scalar, scalarPos, vector, vectorPos, assignments = ""},
           finalState = GetFinalState[decay];
           scalar = First[Select[finalState, TreeMasses`IsScalar]];
           scalarPos = First[First[Position[finalState, scalar]]];
           vector = First[Select[finalState, TreeMasses`IsVector]];
           vectorPos = First[First[Position[finalState, vector]]];
           assignments = assignments <> structName <> ".m_decay = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[GetInitialState[decay]] <>
                         ">(idx_1);\n";
           assignments = assignments <> structName <> ".m_scalar = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[scalar] <>
                         ">(idx_" <> ToString[scalarPos + 1] <> ");\n";
           assignments = assignments <> structName <> ".m_vector = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[vector] <>
                         ">(idx_" <> ToString[vectorPos + 1] <> ");\n";
           assignments
          ];

(* For tests: replace 'physical_mass' with 'mass' to check Ward identity *)
FillSVVDecayAmplitudeMasses[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{assignments = ""},
           assignments = assignments <> structName <> ".m_decay = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[GetInitialState[decay]] <>
                         ">(idx_1);\n";
           assignments = assignments <> structName <> ".m_vector_1 = " <>
                         CreateVectorMassString[First[GetFinalState[decay]], "idx_2", paramsStruct] <> ";\n";
           assignments = assignments <> structName <> ".m_vector_2 = " <>
                         CreateVectorMassString[Last[GetFinalState[decay]], "idx_3", paramsStruct] <> ";\n";
           assignments
          ];

FillFFSDecayAmplitudeMasses[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{finalState, scalar, scalarPos, fermion, fermionPos, assignments = ""},
           finalState = GetFinalState[decay];
           fermion = First[Select[finalState, TreeMasses`IsFermion]];
           fermionPos = First[First[Position[finalState, fermion]]];
           scalar = First[Select[finalState, TreeMasses`IsScalar]];
           scalarPos = First[First[Position[finalState, scalar]]];
           assignments = assignments <> structName <> ".m_decay = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[GetInitialState[decay]] <>
                         ">(idx_1);\n";
           assignments = assignments <> structName <> ".m_fermion = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[fermion] <>
                         ">(idx_" <> ToString[fermionPos + 1] <> ");\n";
           assignments = assignments <> structName <> ".m_scalar = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[scalar] <>
                         ">(idx_" <> ToString[scalarPos + 1] <> ");\n";
           assignments
          ];

FillFFVDecayAmplitudeMasses[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{finalState, fermion, fermionPos, vector, vectorPos, assignments = ""},
           finalState = GetFinalState[decay];
           fermion = First[Select[finalState, TreeMasses`IsFermion]];
           fermionPos = First[First[Position[finalState, fermion]]];
           vector = First[Select[finalState, TreeMasses`IsVector]];
           vectorPos = First[First[Position[finalState, vector]]];
           assignments = assignments <> structName <> ".m_decay = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[GetInitialState[decay]] <>
                         ">(idx_1);\n";
           assignments = assignments <> structName <> ".m_fermion = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[fermion] <>
                         ">(idx_" <> ToString[fermionPos + 1] <> ");\n";
           assignments = assignments <> structName <> ".m_vector = " <> paramsStruct <> ".physical_mass<" <>
                         CXXDiagrams`CXXNameOfField[vector] <>
                         ">(idx_" <> ToString[vectorPos + 1] <> ");\n";
           assignments
          ];

(* mass of a vector boson in the final state of S -> V V, V -> V S and V -> V V,
   see final_state_vector_mass in src/decays/decay.hpp *)
CreateVectorMassString[vector_, idx_String, paramsStruct_] :=
    "final_state_vector_mass<" <> CXXDiagrams`CXXNameOfField[vector] <> ">(" <>
    paramsStruct <> ", qedqcd.displayPoleMZ(), " <> idx <> ")";

(* decaying vector boson, idx_1; the same mass as in the phase space *)
FillInitialVectorMass[decay_FSParticleDecay, structName_, paramsStruct_] :=
    structName <> ".m_decay = " <> paramsStruct <> ".physical_mass<" <>
    CXXDiagrams`CXXNameOfField[GetInitialState[decay]] <> ">(idx_1);\n";

FillVSSDecayAmplitudeMasses[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    FillInitialVectorMass[decay, structName, paramsStruct] <>
    structName <> ".m_scalar_1 = " <> paramsStruct <> ".physical_mass<" <>
    CXXDiagrams`CXXNameOfField[First[GetFinalState[decay]]] <> ">(idx_2);\n" <>
    structName <> ".m_scalar_2 = " <> paramsStruct <> ".physical_mass<" <>
    CXXDiagrams`CXXNameOfField[Last[GetFinalState[decay]]] <> ">(idx_3);\n";

FillVFFDecayAmplitudeMasses[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    FillInitialVectorMass[decay, structName, paramsStruct] <>
    structName <> ".m_fermion_1 = " <> paramsStruct <> ".physical_mass<" <>
    CXXDiagrams`CXXNameOfField[First[GetFinalState[decay]]] <> ">(idx_2);\n" <>
    structName <> ".m_fermion_2 = " <> paramsStruct <> ".physical_mass<" <>
    CXXDiagrams`CXXNameOfField[Last[GetFinalState[decay]]] <> ">(idx_3);\n";

FillVVSDecayAmplitudeMasses[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{finalState = GetFinalState[decay], scalar, scalarPos, vector, vectorPos},
           scalar = First[Select[finalState, TreeMasses`IsScalar]];
           scalarPos = First[First[Position[finalState, scalar]]];
           vector = First[Select[finalState, TreeMasses`IsVector]];
           vectorPos = First[First[Position[finalState, vector]]];
           FillInitialVectorMass[decay, structName, paramsStruct] <>
           structName <> ".m_vector = " <>
           CreateVectorMassString[vector, "idx_" <> ToString[vectorPos + 1], paramsStruct] <> ";\n" <>
           structName <> ".m_scalar = " <> paramsStruct <> ".physical_mass<" <>
           CXXDiagrams`CXXNameOfField[scalar] <> ">(idx_" <> ToString[scalarPos + 1] <> ");\n"
          ];

FillVVVDecayAmplitudeMasses[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    FillInitialVectorMass[decay, structName, paramsStruct] <>
    structName <> ".m_vector_1 = " <>
    CreateVectorMassString[First[GetFinalState[decay]], "idx_2", paramsStruct] <> ";\n" <>
    structName <> ".m_vector_2 = " <>
    CreateVectorMassString[Last[GetFinalState[decay]], "idx_3", paramsStruct] <> ";\n";

FillDecayAmplitudeMasses[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Switch[GetDecayAmplitudeType[decay],
           "Decay_amplitude_SSS", FillSSSDecayAmplitudeMasses[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_SFF", FillSFFDecayAmplitudeMasses[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_SSV", FillSSVDecayAmplitudeMasses[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_SVV", FillSVVDecayAmplitudeMasses[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_FFS", FillFFSDecayAmplitudeMasses[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_FFV", FillFFVDecayAmplitudeMasses[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_VSS", FillVSSDecayAmplitudeMasses[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_VFF", FillVFFDecayAmplitudeMasses[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_VVS", FillVVSDecayAmplitudeMasses[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_VVV", FillVVVDecayAmplitudeMasses[decay, modelName, structName, paramsStruct],
           _, ""
          ];
FillMasses[decay_FSParticleDecay] :=
   Switch[GetDecayAmplitudeType[decay],
      "Decay_amplitude_SSS", "result.m_decay, result.m_scalar_1, result.m_scalar_2",
      "Decay_amplitude_SFF", "result.m_decay, result.m_fermion_1, result.m_fermion_2",
      "Decay_amplitude_SSV", "result.m_decay, result.m_scalar, result.m_vector",
      "Decay_amplitude_SVV", "result.m_decay, result.m_vector_1, result.m_vector_2",
      "Decay_amplitude_FFS", "result.m_decay, result.m_fermion, result.m_scalar",
      "Decay_amplitude_FFV", "result.m_decay, result.m_fermion, result.m_vector",
      "Decay_amplitude_VSS", "result.m_decay, result.m_scalar_1, result.m_scalar_2",
      "Decay_amplitude_VFF", "result.m_decay, result.m_fermion_1, result.m_fermion_2",
      "Decay_amplitude_VVS", "result.m_decay, result.m_vector, result.m_scalar",
      "Decay_amplitude_VVV", "result.m_decay, result.m_vector_1, result.m_vector_2",
      _, ""
   ];

GetTreeLevelTwoBodyDecayVertex[decay_FSParticleDecay] :=
    Module[{treeLevelDiags, vertices = {}},
           treeLevelDiags = GetDecayDiagramsOnlyAtLoopOrder[decay, 0];
           If[treeLevelDiags =!= {},
              vertices = Flatten[CXXDiagrams`VerticesForDiagram /@ treeLevelDiags, 1];
             ];
           vertices
          ];

EvaluateTreeLevelTwoBodyDecayVertex[decay_FSParticleDecay, modelName_, indicesName_, paramsStruct_, resultName_:"vertex"] :=
    Module[{vertexFields, templatePars, sortedVertexFields},
           vertexFields = GetTreeLevelTwoBodyDecayVertex[decay];
           If[Length[vertexFields] > 1,
              Print["Error: more than a single vertex in tree-level decays."];
              Quit[1];
             ];
           If[vertexFields =!= {},
              vertexFields = First[vertexFields];
              sortedVertexFields = SortFieldsInCp[vertexFields];
              templatePars = "<" <>
                              Utils`StringJoinWithSeparator[CXXDiagrams`CXXNameOfField[#]&
                                                            /@ sortedVertexFields, ", "] <> ">";
              "const auto " <> resultName <> " =  Vertex" <> templatePars <> "::evaluate(" <>
              indicesName <> ", " <> paramsStruct <> ");\n",
              ""
             ]
          ];

FillSSSTreeLevelDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{fieldsList, fieldsNamespace, indices, vertex, assignments, sortedFieldsList},
           fieldsList = Join[{GetInitialState[decay]}, TreeMasses`FSAntiField /@ GetFinalState[decay]];
           sortedFieldsList = SortFieldsInCp@fieldsList;
           fieldsNamespace = modelName <> "_cxx_diagrams::fields";
           indices = "const auto indices = concatenate(" <>
                     Utils`StringJoinWithSeparator[
                        Permute[("idx_" <> ToString[#])& /@ Range[Length[fieldsList]], FindPermutation[fieldsList, sortedFieldsList]],
                        ", "
                     ] <> ");\n";
           vertex = EvaluateTreeLevelTwoBodyDecayVertex[decay, modelName, "indices", paramsStruct];
           assignments = structName <> ".form_factor += vertex.value();\n";
           "// tree-level amplitude\n" <> indices <> vertex <> "\n" <> assignments
          ];

FillSFFTreeLevelDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{fieldsList, fieldsNamespace, indices, vertex, assignments, sortedFieldsList},
           fieldsList = Join[{GetInitialState[decay]}, TreeMasses`FSAntiField /@ GetFinalState[decay]];
           sortedFieldsList = SortFieldsInCp[fieldsList];
           fieldsNamespace = modelName <> "_cxx_diagrams::fields";
           indices = "const auto indices = concatenate(" <>
                     Utils`StringJoinWithSeparator[
                        Permute[("idx_" <> ToString[#])& /@ Range[Length[fieldsList]], FindPermutation[fieldsList, sortedFieldsList]],
                        ", "
                     ] <> ");\n";
           vertex = EvaluateTreeLevelTwoBodyDecayVertex[decay, modelName, "indices", paramsStruct];
           assignments = structName <> ".form_factor_left += vertex.left();\n" <>
                         structName <> ".form_factor_right += vertex.right();\n";
           "// tree-level amplitude\n" <> indices <> vertex <> "\n" <> assignments
          ];

FillSSVTreeLevelDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{fieldsList, fieldsNamespace, indices, vertex, assignments, sortedFieldsList},
           fieldsList = Join[{GetInitialState[decay]}, TreeMasses`FSAntiField /@ GetFinalState[decay]];
           sortedFieldsList = SortFieldsInCp[fieldsList];
           fieldsNamespace = modelName <> "_cxx_diagrams::fields";
           indices = "const auto indices = concatenate(" <>
                     Utils`StringJoinWithSeparator[
                        Permute[("idx_" <> ToString[#])& /@ Range[Length[fieldsList]], FindPermutation[fieldsList, sortedFieldsList]],
                        ", "
                     ] <> ");\n";
           vertex = EvaluateTreeLevelTwoBodyDecayVertex[decay, modelName, "indices", paramsStruct];
           assignments = structName <> ".form_factor += vertex.value(0, 1);\n";
           "// tree-level amplitude\n" <> indices <> vertex <> "\n" <> assignments
          ];

FillSVVTreeLevelDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{fieldsList, fieldsNamespace, indices, vertex, assignments, sortedFieldsList},
           fieldsList = Join[{GetInitialState[decay]}, TreeMasses`FSAntiField /@ GetFinalState[decay]];
           sortedFieldsList = SortFieldsInCp[fieldsList];
           fieldsNamespace = modelName <> "_cxx_diagrams::fields";
           indices = "const auto indices = concatenate(" <>
                     Utils`StringJoinWithSeparator[
                        Permute[("idx_" <> ToString[#])& /@ Range[Length[fieldsList]], FindPermutation[fieldsList, sortedFieldsList]],
                        ", "
                     ] <> ");\n";
           vertex = EvaluateTreeLevelTwoBodyDecayVertex[decay, modelName, "indices", paramsStruct];
           assignments = structName <> ".form_factor_g += vertex.value();\n";
           "// tree-level amplitude\n" <> indices <> vertex <> "\n" <> assignments
          ];

FillFFSTreeLevelDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{fieldsList, fieldsNamespace, indices, vertex, assignments, sortedFieldsList},
           fieldsList = Join[{GetInitialState[decay]}, TreeMasses`FSAntiField /@ GetFinalState[decay]];
           sortedFieldsList = SortFieldsInCp[fieldsList];
           fieldsNamespace = modelName <> "_cxx_diagrams::fields";
           indices = "const auto indices = concatenate(" <>
                     Utils`StringJoinWithSeparator[
                        Permute[("idx_" <> ToString[#])& /@ Range[Length[fieldsList]], FindPermutation[fieldsList, sortedFieldsList]],
                        ", "
                     ] <> ");\n";
           vertex = EvaluateTreeLevelTwoBodyDecayVertex[decay, modelName, "indices", paramsStruct];
           assignments = structName <> ".form_factor_left += vertex.left();\n" <>
                         structName <> ".form_factor_right += vertex.right();\n";
           "// tree-level amplitude\n" <> indices <> vertex <> "\n" <> assignments
          ];

FillFFVTreeLevelDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{fieldsList, fieldsNamespace, indices, vertex, assignments, sortedFieldsList},
           fieldsList = Join[{GetInitialState[decay]}, TreeMasses`FSAntiField /@ GetFinalState[decay]];
           sortedFieldsList = SortFieldsInCp[fieldsList];
           fieldsNamespace = modelName <> "_cxx_diagrams::fields";
           indices = "const auto indices = concatenate(" <>
                     Utils`StringJoinWithSeparator[
                        Permute[("idx_" <> ToString[#])& /@ Range[Length[fieldsList]], FindPermutation[fieldsList, sortedFieldsList]],
                        ", "
                     ] <> ");\n";
           vertex = EvaluateTreeLevelTwoBodyDecayVertex[decay, modelName, "indices", paramsStruct];
           assignments = structName <> ".form_factor_gam_left += vertex.left();\n" <>
                         structName <> ".form_factor_gam_right += vertex.right();\n";
           "// tree-level amplitude\n" <> indices <> vertex <> "\n" <> assignments
          ];

(* Tree-level form factors of decays of vector bosons.  Only the absolute
   value of each coupling enters the squared amplitude, so the momentum
   routing and the orientation of the vertex don't matter. *)
FillVectorTreeLevelDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_, assignments_String] :=
    Module[{fieldsList, indices, vertex, sortedFieldsList},
           fieldsList = Join[{GetInitialState[decay]}, TreeMasses`FSAntiField /@ GetFinalState[decay]];
           sortedFieldsList = SortFieldsInCp[fieldsList];
           indices = "const auto indices = concatenate(" <>
                     Utils`StringJoinWithSeparator[
                        Permute[("idx_" <> ToString[#])& /@ Range[Length[fieldsList]], FindPermutation[fieldsList, sortedFieldsList]],
                        ", "
                     ] <> ");\n";
           vertex = EvaluateTreeLevelTwoBodyDecayVertex[decay, modelName, "indices", paramsStruct];
           "// tree-level amplitude\n" <> indices <> vertex <> "\n" <> assignments
          ];

FillVSSTreeLevelDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    FillVectorTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct,
       structName <> ".form_factor += vertex.value(vertex.incoming_index(), vertex.outgoing_index());\n"];

FillVFFTreeLevelDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    FillVectorTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct,
       structName <> ".form_factor_left += vertex.left();\n" <>
       structName <> ".form_factor_right += vertex.right();\n"];

FillVVSTreeLevelDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    FillVectorTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct,
       structName <> ".form_factor += vertex.value();\n"];

FillVVVTreeLevelDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    FillVectorTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct,
       structName <> ".form_factor += vertex.value(cxx_diagrams::TripleVectorVertex::even_permutation{});\n"];

FillTreeLevelDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Switch[GetDecayAmplitudeType[decay],
           "Decay_amplitude_SSS", FillSSSTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_SFF", FillSFFTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_SSV", FillSSVTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_SVV", FillSVVTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_FFS", FillFFSTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_FFV", FillFFVTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_VSS", FillVSSTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_VFF", FillVFFTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_VVS", FillVVSTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct],
           "Decay_amplitude_VVV", FillVVVTreeLevelDecayAmplitudeFormFactors[decay, modelName, structName, paramsStruct],
           _, ""
          ];

(* the order of lists a and b might be different *)
Compare[aIn_List, bIn_List] := Module[{
  i,
  a = SortBy[aIn, First],
  b = SortBy[bIn, First]
},

  Utils`AssertWithMessage[Length[a] === Length[b], "Compare called with lists of unequal length " <> ToString@a <> ToString@b];
   For[i = 1, i <= Length[a], i++,
     If[(
       (Rule @@ MapAt[Sort, List @@ (a[[i]]), 1]) =!= (Rule @@ MapAt[Sort, List @@(b[[i]]), 1])), Return[False]]
   ];

   True
];

(* returns an element of the list from
   meta/generic_loop_decay_diagram_classes.m
   corresponding to a given insertion of fields *)
GenericTranslationForInsertion[topology_, insertion_] := Module[{
   genericDiagramsWithCorrectTopology,
   genericFieldTypesOnEdges,
   res
},

   If[$translationFile === $Failed,
      Print["Getting translation file failed"];Quit[1]
   ];

   genericDiagramsWithCorrectTopology = Select[$translationFile, MemberQ[#, topology]&];
   Utils`AssertWithMessage[genericDiagramsWithCorrectTopology =!= {},
      "Can't find topology " <> ToString@topology <> " for insertion " <> ToString@insertion
   ];

   genericFieldTypesOnEdges = (#[[1]] -> GetFeynArtsTypeName[#[[2]]])& /@ InsertionsOnEdgesForDiagram[topology, insertion];

   (* find the generic-level diagram in diagramsWithCorrectTopology that corresponds
      to the given generic insertion *)
   res =
      Select[
         genericDiagramsWithCorrectTopology,
         Compare[#[[3]]/.#[[4]], genericFieldTypesOnEdges]&
      ];

   (* there should be one-to-one correspondence *)
   Utils`AssertWithMessage[res =!= {},
      "No generic 1-loop decay diagram found for the insertion " <> ToString[insertion] <>
      " with the field types " <> ToString[genericFieldTypesOnEdges] <>
      " in meta/generic_loop_decay_diagram_classes.m"
   ];
   Utils`AssertWithMessage[Length[res] === 1 || Plus@@Flatten[(Length/@Take[#,{-3}])& /@ res,1] === 0,
      "Couldn't identify the C++ translation for a needed diagram"
   ];

   First@res
];

(* ContractionsBetweenVerticesForDiagramFromGraph returns indices as array,
   even for external particles which are in diagrams not a member of array *)
FieldFromDiagram[diagram_, {i_, j_}] :=
   If[!ListQ[diagram[[i]]],
      diagram[[i]],
      diagram[[i,j]]
   ];

(* Returns a list of particles on edges of a diagram in form of list of elements as
   {vertex1, vertex2} -> concrete particle connecting vertex1 and 2 (e.g. Fe)
   This is the core function that allows matching between diagram at mathematica and C++
   level. *)
(* The orientation (particle or antiparticle) of the fields on the edges
   is fixed together with GetFieldsAssociations.  Checked numerically: all
   decay widths of MSSMCPV (complex couplings) are invariant under a
   rephasing of the fields (to 1e-8), the Ward identity of S -> gamma gamma
   and S -> gamma Z holds there too, and each generated diagram, with its
   charge-flow orientation, exists in FeynArts (PR #705). *)
InsertionsOnEdgesForDiagram[topology_, insertion_] :=
   Module[{sortedVertexCombinations, connectedVertices, res},

      sortedVertexCombinations =
         Select[
            Tuples[
               Range[CXXDiagrams`NumberOfExternalParticlesInTopology[topology] + CXXDiagrams`NumberOfPropagatorsInTopology[topology]],
               2
            ],
            OrderedQ
         ];
      (* remove not connected pairs *)
      connectedVertices = Select[sortedVertexCombinations,
         CXXDiagrams`ContractionsBetweenVerticesForDiagramFromGraph[Sequence@@#, insertion, topology] =!= {}&
      ];

      res = Flatten[
            Switch[Length[CXXDiagrams`ContractionsBetweenVerticesForDiagramFromGraph[#1, #2, insertion, topology]],
               (* vertices connected by 1 particle *)
               1, {{#1, #2} -> FieldFromDiagram[insertion, {#1, CXXDiagrams`ContractionsBetweenVerticesForDiagramFromGraph[#1, #2, insertion, topology][[1,1]]}]},
               (* vertices connected by 2 particle *)
               2, {
                  {#1, #2} -> FieldFromDiagram[insertion, {#1, CXXDiagrams`ContractionsBetweenVerticesForDiagramFromGraph[#1, #2, insertion, topology][[1,1]]}],
                  {#1, #2} -> FieldFromDiagram[insertion, {#1, CXXDiagrams`ContractionsBetweenVerticesForDiagramFromGraph[#1, #2, insertion, topology][[2,1]]}]
               },
               (* error *)
               _, Print["Only 1 or 2 connections between vertices are supported"]; Quit[1];
            ]& @@@ connectedVertices,
         1
      ];

      res
];

(* returns vertex needed by FA generated routines, but in terms of SortCp'ed vertex *)
(* IsParticle builds the list of particles on every call, which takes
   about 1 ms.  ConvertCouplingToCPP asks it for every field of every
   coupling of every diagram (most of the time of writing the decay
   C++ code), and the particles don't change during the decay code
   generation, so remember the result. *)
IsParticleCached[f_] := IsParticleCached[f] = IsParticle[f];

ConvertCouplingToCPP[Decays`Private`FACp[particles__][lor_], fieldAssociation_, vertices_, indices_] :=
   Module[{vertexEdges, res, pos, globalMinus = 1, vertex, lorSorted, temp},

   vertexEdges = (List[particles] /. Index[Generic, n_] :> n);
   pos = First@First@Position[vertices, vertexEdges];
   lorSorted =
      lor /. Index[Generic, n_] :> n;
   (* we use field position in vertex in Mom and not field itself as there
      are vertices like {hh, hh, VZ} in the MSSMCPV which would give
      Mom[hh] - Mom[hh] which is 0 *)
   lorSorted = lorSorted /. Mom[-f_[n_]] :> Mom[First@First@Position[vertexEdges, -f[n]]] /. Mom[f_[n_]] :> Mom[First@First@Position[vertexEdges, f[n]]];
   (* SortCp requires that FFV vertex has only PL|PR as lorent structure,
      not LorentzProduct[gamma[lt], PL|PR] *)
   lorSorted = lorSorted /. LorentzProduct[gamma[_], lr_:PL|PR] :> lr;
   vertex =
      SARAH`Cp[Sequence@@(vertexEdges /. -f_[n_] /; !IsParticleCached[f] :> SARAH`AntiField[Field[n] /. fieldAssociation] /. f_[n_] /; !IsParticleCached[f] && f =!= Susyno`LieGroups`conj && f =!= SARAH`bar :> (Field[n] /. fieldAssociation))][lorSorted];
   temp =
      SortCp[vertex];
   temp = temp /. -SARAH`Cp[y___][x___] :> (globalMinus*=-1;{{y}, x}) /. SARAH`Cp[y___][x___] :> {{y}, x};
   vertex = First@temp;
   lorSorted = Last@temp;

   res =
      Replace[lorSorted, {
         (* pure only scalar vertices *)
         1 -> "value()",

         (* fermion vertices *)
         PL -> "left()",
         PR -> "right()",
         LorentzProduct[_, PL] -> "left()",
         LorentzProduct[_, PR] -> "right()",

         (* The rules below are checked by the Ward identity of the 1-loop
            amplitudes S -> gamma gamma and S -> gamma Z with consistent
            tree-level masses (test_MSSM_FlexibleDecay_ward), which use
            triple- and four-vector, momentum-difference, ghost and
            scalar-scalar-vector-vector vertices in Feynman gauge. *)
         (* momentum difference vertices *)
         Mom[i1_Integer] - Mom[i2_Integer] :>
            "value(" <> ToString[i1-1] <> ", " <> ToString[i2-1] <> ")",

        (* metric tensor vertices *)
        (* there's a global - sign in those expression, that's why permutation with even
           signature is replaced with odd_permutation *)
        g[lt1, lt2] (-Mom[i1_] + Mom[i2_])
            + g[lt1, lt3] (Mom[i1_] - Mom[i3_])
            + g[lt2, lt3] (-Mom[i2_] + Mom[i3_]) :> (
               Switch[Signature[{i1, i2, i3}],
                  1, "value(cxx_diagrams::TripleVectorVertex::odd_permutation {})",
                 -1, "value(cxx_diagrams::TripleVectorVertex::even_permutation {})",
                 _,  (Print["Can't find TripleVectorVertex permutation"]; Quit[1])
               ]

        ),

         g[l1_, l2_] g[l3_, l4_] :>
            Switch[{l1, l2, l3, l4},
               {lt1, lt2, lt3, lt4}, "value1()",
               {lt1, lt3, lt2, lt4}, "value2()",
               {lt1, lt4, lt2, lt3}, "value3()",
               _, (Print["Unknown lorentz index combination " <> ToString@{l1, l2, l3, l4} <> " in 4-vector vertex."]; Quit[1])
            ],

         g[lt1_, lt2_] -> "value()",

         (* momentum vertices *)
         (* apparently FeynArts writes all ghost-ghost-vector vertices as proportional to momentum
            of bared ghost. This is opposite to Sarah where all such vertices are written using
            the momentum of non-bared ghost *)
         Mom[i_Integer] :> (
            globalMinus *= -1;
            With[{unbarredGhosts = Select[Delete[vertex, i], (IsGhost[#] && Head[#]=!=SARAH`bar)&]},
               If[Head[vertex[[i]]]===SARAH`bar && Length@unbarredGhosts =!= 1,
                  Print["Error! Couldn't identify ghost in vertex"];
                  Quit[1],
                  "value(" <> ToString@Utils`MathIndexToCPP@FieldPositionInVertex[If[Head[vertex[[i]]]=!=SARAH`bar, vertex[[i]], First@unbarredGhosts], vertex] <> ")"
               ]
            ]
         ),

        (* error *)
        lorSorted :> (Print["Unhandled lorentz structure " <> ToString@lorSorted]; Quit[1])
      }
   ];

   If[globalMinus === -1, "-", ""] <>
   "1.0i*vertex" <> ToString@indices[[pos]] <> "Val." <> res
];

(*
   GetFieldsAssociations is the core function that matches concrete Feynman diagram generated
   by FS onto a generic diagram from FeynArts/FormCalc.

   concrete fields on edges, e.g.
   {{1, 4} -> hh, {2, 5} -> SRdp, {3, 6} -> VWm, {4, 5} -> SRdp, {4, 6} -> Hpm, {5, 6} -> VZ}
   come from FS

   fieldNumberOnEdgeBetweenVertices, e.g.
   {{1, 4} -> Field[1], {2, 5} -> Field[2], {3, 6} -> Field[3], {4, 5} -> Field[4], {4, 6} -> Field[5], {5, 6} -> Field[6]}
   come from FeynArts/FormCalc translation files

   fieldTypes, e. g.
   {Field[1] -> S, Field[2] -> S, Field[3] -> V, Field[4] -> S, Field[5] -> S, Field[6] -> V}

   GetFieldsAssociations returns translation in the form
   {Field[1] -> hh, Field[2] -> SRdp, Field[3] -> VWm, Field[4] -> SRdp, Field[5] -> Hpm, Field[6] -> VZ}

   Whether Field[n] is the field or its antifield is fixed by the orientation
   of the edge (see InsertionsOnEdgesForDiagram), checked by the rephasing
   invariance of the MSSMCPV decays.
*)
GetFieldsAssociations[concreteFieldOnEdgeBetweenVertices_, fieldNumberOnEdgeBetweenVertices_, fieldTypes_, diagram_, verticesInFieldTypesForFACp_] :=
   Module[{i, temp = {}, concreteFieldOnEdgeBetweenVerticesLocal},

      concreteFieldOnEdgeBetweenVerticesLocal = concreteFieldOnEdgeBetweenVertices;
      temp = SortBy[Reverse /@ fieldNumberOnEdgeBetweenVertices, Last];

      For[i = 1, i <= Length[temp], i++,

         If[GetFeynArtsTypeName[concreteFieldOnEdgeBetweenVerticesLocal[[i,2]]] === (temp[[i,1]] /. fieldTypes),

            temp[[i]] = temp[[i]] /. concreteFieldOnEdgeBetweenVerticesLocal[[i]];
            temp[[i]] = temp[[i]] /. (Reverse@concreteFieldOnEdgeBetweenVerticesLocal[[i,1]] -> TreeMasses`FSAntiField[concreteFieldOnEdgeBetweenVerticesLocal[[i,2]]]),

            concreteFieldOnEdgeBetweenVerticesLocal[[{i, i+1}]] = concreteFieldOnEdgeBetweenVerticesLocal[[{i+1, i}]];
            i=i-1;
          ]
      ];

      temp
];

(* map topology to FeynArts name, see Fig. 1 in FlexibleDecay paper *)
FeynArtsTopologyName[topology_] :=
   Switch[topology,
      {{0, 0, 0, 1, 0, 0}, {0, 0, 0, 0, 1, 0}, {0, 0, 0, 0, 0, 1}, {1, 0, 0,
        0, 1, 1}, {0, 1, 0, 1, 0, 1}, {0, 0, 1, 1, 1, 0}}, "T1",
      {{0, 0, 0, 1, 0}, {0, 0, 0, 1, 0}, {0, 0, 0, 0, 1}, {1, 1, 0, 0,
        1}, {0, 0, 1, 1, 1}}, "T2",
      {{0, 0, 0, 1, 0}, {0, 0, 0, 0, 1}, {0, 0, 0, 1, 0}, {1, 0, 1, 0,
        1}, {0, 1, 0, 1, 1}}, "T3",
      {{0, 0, 0, 1, 0}, {0, 0, 0, 0, 1}, {0, 0, 0, 0, 1}, {1, 0, 0, 0,
        2}, {0, 1, 1, 2, 0}}, "T4",
      {{0, 0, 0, 1, 0}, {0, 0, 0, 0, 1}, {0, 0, 0, 0, 1}, {1, 0, 0, 1,
        1}, {0, 1, 1, 1, 0}}, "T5",
      {{0, 0, 0, 1, 0}, {0, 0, 0, 0, 1}, {0, 0, 0, 1, 0}, {1, 0, 1, 0,
        2}, {0, 1, 0, 2, 0}}, "T6",
      {{0, 0, 0, 1, 0}, {0, 0, 0, 1, 0}, {0, 0, 0, 0, 1}, {1, 1, 0, 0,
        2}, {0, 0, 1, 2, 0}}, "T7",
      {{0, 0, 0, 1, 0, 0}, {0, 0, 0, 1, 0, 0}, {0, 0, 0, 0, 1, 0}, {1, 1, 0,
        0, 0, 1}, {0, 0, 1, 0, 0, 2}, {0, 0, 0, 1, 2, 0}}, "T8",
      {{0, 0, 0, 1, 0, 0}, {0, 0, 0, 0, 1, 0}, {0, 0, 0, 1, 0, 0}, {1, 0, 1,
        0, 0, 1}, {0, 1, 0, 0, 0, 2}, {0, 0, 0, 1, 2, 0}}, "T9",
      {{0, 0, 0, 1, 0, 0}, {0, 0, 0, 0, 1, 0}, {0, 0, 0, 0, 1, 0}, {1, 0, 0,
        0, 0, 2}, {0, 1, 1, 0, 0, 1}, {0, 0, 0, 2, 1, 0}}, "T10",
      _, Print["Error: Cannot map topology to FeynArts name"]; Quit[1]
   ];

(* Evaluates the vertex with the given index in its own loop, after the
   index checks of that loop, and skips the inner loops if it is zero.
   Its value depends only on its own indices, so evaluating it in the
   innermost loop would repeat it for every combination of the inner
   indices (MRSSM2: 22% of the decay run time). *)
EvaluateVertexInLoop[index_String] :=
   "auto const vertex" <> index <> "Val = vertex" <> index <> "::evaluate(index" <> index <> ", context);\n" <>
   "if (vertex" <> index <> "Val.isZero())\n" <>
   TextFormatting`IndentText["continue;\n"];

(* checks[[i]] is placed at the top of the i-th loop, so that it skips all inner loops if it fails *)
WrapCodeInLoop[indices_, checks_, code_] :=
   (
      "\n// loops over vertices' indices\n" <>
      StringJoin@@(MapIndexed[
      Nest[
         TextFormatting`IndentText,
         "for (const auto& index" <> ToString@#1 <> ": index_range<vertex" <> ToString@#1 <> ">()) {\n" <>
            TextFormatting`IndentText[checks[[First@#2]]] <>
            If[First@#2===Length[indices], "\n" <> TextFormatting`IndentText[code], ""],
         First@#2 -1
      ]&,
      indices
   ]) <>
     StringJoin@@ (Nest[
         TextFormatting`IndentText,
         "}\n",
         #-1
         ]& /@ Reverse@Range@Length[indices]));

(* Symmetry factor S_gen/S_class of a diagram with the given internal lines.

   The generic expressions contain 1/S_gen, the symmetry factor of the generic
   diagram, which counts two lines between the same vertices, or a line that
   closes on one vertex, as interchangeable. Whether they are depends on the
   fields: S_class is 2 only if they are identical self-conjugate fields.
   This reproduces RelativeCF of FeynArts.

   edges            - list of {vertex1, vertex2} -> Field[n] of the generic diagram
   fieldAssociation - list of Field[n] -> field rules of the insertion *)
SymmetryFactorForInsertion[edges_List, fieldAssociation_List] :=
   Module[{internal, baseField, selfConjugateQ, selfLoops, bubbles, l1, l2},
      (* vertices 1, 2 and 3 are the external ones *)
      internal = Cases[edges, ({a_, b_} -> f_) /; a > 3 && b > 3 :> {{a, b}, f}];
      baseField[f_] := (f /. fieldAssociation) /. SARAH`bar | Susyno`LieGroups`conj -> Identity;
      (* SARAH`AntiField of a Majorana fermion is conj[f] until SARAH
         defines conj[f] = f in a later step *)
      selfConjugateQ[f_] := TreeMasses`IsMajoranaFermion[baseField[f]] ||
                            SARAH`AntiField[baseField[f]] === baseField[f];
      selfLoops = Cases[internal, {{a_, a_}, f_} :> f];
      bubbles = Select[GatherBy[internal, Sort[First[#]]&], Length[#] === 2&];
      Which[
         selfLoops =!= {},
            If[selfConjugateQ[First[selfLoops]], 1, 2],
         bubbles =!= {},
            l1 = bubbles[[1, 1, 2]];
            l2 = bubbles[[1, 2, 2]];
            Which[
               GetFeynArtsTypeName[baseField[l1]] =!= GetFeynArtsTypeName[baseField[l2]], 1,
               baseField[l1] === baseField[l2] && selfConjugateQ[l1], 1,
               True, 2
            ],
         True, 1
      ]
   ];

WrapCodeInLoopOverInternalVertices[decay_, topology_, diagram_] :=
   Module[{(*vertices, *)indices, cppVertices,
      mass = {}, translation, fieldAssociation,
      externalEdges,
      indexChecks, addIndexCheck, functionBody = "",
      verticesInFieldTypesForFACp, verticesForFACp, colorFac = "colorFac", symmetryFac = "symmetryFac", FinitePart = False,
      verticesForFACp2, verticesInFieldTypesForFACpCpSorted,
      (* colour triplet fermions *)
      quarkLike = Select[GetColoredParticles[], IsFermion[#] && (GetColorRepresentation[#] == T || GetColorRepresentation[#] == -T) &]
   },

      translation = GenericTranslationForInsertion[topology, diagram];
      If[Length[translation]===7 && translation[[-3]] === {},
        Return[{FinitePart, ""}]
      ];

      (* the vertices positions FACp are not ordered according to numbers in element 2 & 3 of translation *)
      (* vertex in terms of field types (S,V,F,...) and indices 1, 2 *)
      (*      verticesInFieldTypes =*)
      (*          Select[translation[[-2]], ListQ] /. Susyno`LieGroups`conj[f_] :> -f /. Field[n_] :> (Field[n]/.translation[[4]])[n];*)
      verticesInFieldTypesForFACp =
         List @@@ (DeleteDuplicates[translation[[-3]] /. Index[Generic, n_Integer] :> n /. Decays`Private`FACp[x__][__] :> FACp[x]]);

      (* {Field[1] -> concrete field, ...} *)
      fieldAssociation =
          GetFieldsAssociations[
            InsertionsOnEdgesForDiagram[topology, diagram],
            translation[[3]],
            translation[[4]],
            diagram,
            verticesInFieldTypesForFACp
          ];

      (* vertices in an orientation as required by Cp *)
      verticesForFACp = verticesInFieldTypesForFACp /. (fieldAssociation /. ((#1 -> #2@@#1)& @@@ translation[[4]])) /. - e_ :> TreeMasses`FSAntiField[e];

      (* extra conjugations to bring verticesForFACp equal (possibly up to order) with vertices in diagram *)
      Module[
         {
            i=1, t,
            whereToConj =
               DeleteCases[
                  Subsets[
                     Select[
                        Range[4, Length[fieldAssociation]],
                        (* this cannot be replaced by FSAntiField *)
                        (fieldAssociation[[#,2]] =!= SARAH`AntiField[fieldAssociation[[#,2]]])&
                     ]
                  ],
                  {}
               ]
         },
         (* We do a double sort because the order of fields in vertices or the order of
            vertices doesn't have to be same. *)
         While[Sort[Sort /@ verticesForFACp] =!= Sort[Sort /@ Drop[diagram, 3]],
            If[i > Length@whereToConj,
               Print["Error! Could not determine field association list"];
               Quit[1]
            ];
            t = {#, 2}& /@ (whereToConj[[i]]);
            (* this cannot be replaced by FSAntiField *)
            fieldAssociation = MapAt[SARAH`AntiField, fieldAssociation, If[Length[t]===1, First@t, t]];
            verticesForFACp = verticesInFieldTypesForFACp /. f_[n_Integer] :> Field[n] /. fieldAssociation /. - e_ :> SARAH`AntiField[e];
            i++;
         ]
      ];

      (* set of unique indices used in names of vertices and indices *)
      indices = Table["Id"<>ToString@i, {i, Length@verticesForFACp}];

      (* create using declarations for SortCp'ed vertices *)
      verticesForFACp2 = (SortCp[Cp[Sequence@@#]])& /@ verticesForFACp;
      verticesForFACp2 = If[Length[#] == 2, List@@Last@#, List@@#]& /@ verticesForFACp2;
      cppVertices =
         "using vertex" <> ToString@#1 <> " = Vertex<" <>
            (StringRiffle[CXXDiagrams`CXXNameOfField /@ #2  ,", "] <> ">;\n")& @@@ Transpose[{indices, verticesForFACp2}];

      (* List of {integer, integer} -> Field[integer] *)
      externalEdges =
         Select[
            translation[[3]],
            (MatchQ[#, ({i_Integer, j_Integer} -> Field[_Integer]) /; (First@Sort[{i,j}] >= 1 && First@Sort[{i,j}] <= 3 && Last@Sort[{i,j}] > 3)])&
         ];

      verticesInFieldTypesForFACpCpSorted = MapIndexed[Permute[#1, FindPermutation[verticesForFACp[[First@#2]], verticesForFACp2[[First@#2]]]]&, verticesInFieldTypesForFACp];
      (* An index check is added to the loop over the last vertex it depends on *)
      indexChecks = ConstantArray["", Length@indices];
      addIndexCheck[vertex_Integer, check_String] :=
         indexChecks[[vertex]] = indexChecks[[vertex]] <> "if (" <> check <> ")\n" <> TextFormatting`IndentText["continue;\n"];

      (* skip indices that don't match external indices *)
      With[{
         positions = Position[verticesInFieldTypesForFACpCpSorted /. -f_[i_] :> f[i], (Field[#] /. translation[[4]])[#]]
        },
        If[Length@positions =!= 1, Quit[1]];
        addIndexCheck[
           positions[[1,1]],
           "vertex" <> ToString@indices[[positions[[1,1]]]] <> "::template indices_of_field<" <>
              ToString@Utils`MathIndexToCPP@positions[[1,2]] <> ">(index" <> ToString@indices[[positions[[1,1]]]] <> ")" <>
              " != idx_" <> ToString[#]
        ]
      ]& /@ Range[3];

      (* NOTE! Position has a weird feature that
         Position[{{x}}, x] = {{1, 1}} and
         Position[{{-x}}, x] = {{1, 1, 2}},
         hence the -field_->field rule *)
      mass =
         StringJoin @@ Map[
            (
               "const double mInternal" <> ToString[#-3] <> " {context.mass<" <>
               CXXNameOfField[
                  verticesForFACp2[[Sequence@@First@Position[verticesInFieldTypesForFACpCpSorted /. -field_ :> field, _[#]]]]
               ] <> ">(" <>
               "vertex" <> ToString@indices[[First@First@Position[verticesInFieldTypesForFACpCpSorted/. -field_:>field, _[#]]]] <>
               "::template indices_of_field<" <>
               ToString@Utils`MathIndexToCPP[
                  Last@First@Position[verticesInFieldTypesForFACpCpSorted /. -field_:>field, _[#]]
               ] <>
               ">(index" <> ToString@indices[[First@First@Position[verticesInFieldTypesForFACpCpSorted /.-field_:>field, _[#]]]] <>
               "))};\n"
            )&,
            Range[4, Length@fieldAssociation]
         ];

      (* connect internal particles in vertices *)
      With[{
        positions = Position[verticesInFieldTypesForFACpCpSorted/. -f_[n_] :> Field[n] /. f_[n_] :> Field[n], Field[#]]
         },
        If[Length@positions =!= 2, Quit[1]];
        addIndexCheck[
           Max[positions[[1,1]], positions[[2,1]]],
           "vertex" <> ToString@indices[[positions[[1,1]]]] <> "::template indices_of_field<" <>
              ToString@Utils`MathIndexToCPP@positions[[1,2]] <> ">(index" <> ToString@indices[[positions[[1,1]]]] <> ")" <>
              " != " <>
              "vertex" <> ToString@indices[[positions[[2,1]]]] <> "::template indices_of_field<" <>
              ToString@Utils`MathIndexToCPP@positions[[2,2]] <> ">(index" <> ToString@indices[[positions[[2,1]]]] <> ")"
        ]
      ]& /@ Range[4, Length@fieldAssociation];

      (* body of nested loops over vertices indices *)
      Block[{ampCall =
                  ToString@symmetryFac <> " * " <> ToString@colorFac <> " * calculate_" <> translation[[1]] <> "(\n" <>
                  TextFormatting`IndentText[
                     (* external masses *)
                     FillMasses[decay] <> ",\n" <>
                     (* internal masses *)
                     StringJoin @@ Riffle[("mInternal" <> ToString@#)& /@ Range@CXXDiagrams`NumberOfPropagatorsInTopology[topology], ", "] <> ", " <> "\n" <>
                     (* couplings *)
                     TextFormatting`WrapLines[
                        StringJoin @@ Riffle[ToString /@ ConvertCouplingToCPP[#, fieldAssociation, verticesInFieldTypesForFACp, indices]& /@ translation[[-3]], ", "] <> ",\n"
                     ] <>
                     (* renormalization scale *)
                     "ren_scale" <>
                     (* if amplitude is UV divergent, take the finite part *)
                     If[!Last@translation === True, FinitePart=True; ",\nFinite", ""] <> ")"
                  ],
            fieldsInLoop = DeleteDuplicates[Map[
            verticesForFACp2[[  Sequence@@First@Position[verticesInFieldTypesForFACpCpSorted /. -field_ :> field, _[#]]    ]]&,
      Range[4, 3+Length@verticesForFACp]
      ] /. SARAH`bar|Susyno`LieGroups`conj -> Identity]

               },
         (* the vertices are evaluated in the index loops, see EvaluateVertexInLoop *)
         functionBody =
                  (
                  "// internal masses\n" <>
                  mass <> "\n" <>
                  (* in some cases, we apply higher order corrections at the amplitude level *)
                  If[
                     (* for Phi -> gamma gamma *)
                     (GetHiggsBoson[] === First@diagram || GetPseudoscalarHiggsBoson[] === First@diagram) && And @@ (TreeMasses`IsPhoton /@ Take[diagram, {2,3}]),
                        If[
                           (* the quark loop amplitude *)
                           Length[fieldsInLoop] === 1 && ContainsAll[quarkLike, fieldsInLoop],
                           "auto temp_result = " <> ampCall <> ";\n" <>
                           "if (flexibledecay_settings.get_decay_corrections().sm > 0 &&\n" <>
                           TextFormatting`IndentText[
                              Module[{pos1, pos2},
                                 StringRiffle[
                                 MapIndexed[
                                 (pos1 = Position[#1, First@fieldsInLoop, 1];
                                 pos2 = Position[#1, SARAH`bar[First@fieldsInLoop], 1];
                                 If[MatchQ[pos1, {{_Integer}}] && MatchQ[pos2, {{_Integer}}],
                                    "vertexId" <> ToString@First@#2 <> "::template indices_of_field<" <> ToString@Utils`MathIndexToCPP@First@First@pos1 <> ">(indexId" <> ToString@First@#2 <> ") == " <>
                                    "vertexId" <> ToString@First@#2 <> "::template indices_of_field<" <> ToString@Utils`MathIndexToCPP@First@First@pos2 <> ">(indexId" <> ToString@First@#2 <> ")"
                                 ])&, verticesForFACp]," &&\n"]
                              ] <>
                              ") {\n" <>
                              (* the CP-even (CP-odd) correction only applies to the
                                 CP-even (CP-odd) form factors, so a pure CP-even
                                 (CP-odd) scalar needs only one of them; this also
                                 avoids the A -> gamma gamma threshold warning in the
                                 decays of CP-even scalars *)
                              With[{initial = GetInitialState[decay] /. Susyno`LieGroups`conj|SARAH`bar -> Identity},
                                 If[MemberQ[SA`ScalarsCPodd, initial] && !MemberQ[SA`ScalarsCPeven, initial], "",
                                    "const auto correction_S = 1. + get_alphas(context)/Pi * delta_hAA_2loopQCD_for_quark_loop(result.m_decay, mInternal1, ren_scale);\n" <>
                                    "temp_result.form_factor_g   = correction_S * temp_result.form_factor_g;\n" <>
                                    "temp_result.form_factor_11  = correction_S * temp_result.form_factor_11;\n" <>
                                    "temp_result.form_factor_12  = correction_S * temp_result.form_factor_12;\n" <>
                                    "temp_result.form_factor_21  = correction_S * temp_result.form_factor_21;\n" <>
                                    "temp_result.form_factor_22  = correction_S * temp_result.form_factor_22;\n"
                                 ] <>
                                 If[MemberQ[SA`ScalarsCPeven, initial] && !MemberQ[SA`ScalarsCPodd, initial], "",
                                    "const auto correction_P = 1. + get_alphas(context)/Pi * delta_AhAA_2loopQCD_for_quark_loop(result.m_decay, mInternal1, ren_scale);\n" <>
                                    "temp_result.form_factor_eps = correction_P * temp_result.form_factor_eps;\n"
                                 ]
                              ]
                           ] <> "}\n" <>
                           "result += temp_result;\n",
                           (* colored scalar loop *)
                           If[!SA`CPViolationHiggsSector && Length[fieldsInLoop] === 1 && And@@Join[TreeMasses`IsScalar /@ fieldsInLoop, TreeMasses`ColorChargedQ /@ fieldsInLoop],
                           "\nif (flexibledecay_settings.get_decay_corrections().bsm > 0 &&\n" <>
                           TextFormatting`IndentText[
                             Module[{pos1, pos2},
                             StringRiffle[
                             MapIndexed[
                                (pos1 = Position[#1, First@fieldsInLoop, 1];
                             pos2 = Position[#1, Susyno`LieGroups`conj[First@fieldsInLoop], 1];
                             If[MatchQ[pos1, {{_Integer}}] && MatchQ[pos2, {{_Integer}}],
                                 "vertexId" <> ToString@First@#2 <> "::template indices_of_field<" <> ToString@Utils`MathIndexToCPP@First@First@pos1 <> ">(indexId" <> ToString@First@#2 <> ") == " <>
                                 "vertexId" <> ToString@First@#2 <> "::template indices_of_field<" <> ToString@Utils`MathIndexToCPP@First@First@pos2 <> ">(indexId" <> ToString@First@#2 <> ")"
                             ])&, verticesForFACp]
                             , " &&\n"
                              ]
                              ] <>
                              ") {\n" <>
                           "result += " <> ampCall <> " * (1. + get_alphas(context)/Pi * " <>
                           ToString @ N[
                              Switch[
                                 TreeMasses`GetColorRepresentation@First@fieldsInLoop,
                                 T, 4/3,
                                 -T, 4/3,
                                 O, 3,
                                 _, Print["Error! Unknown color charge of scalar in 2-loop QCD corrections to H->gamma gamma"]; Quit[1]
                              ],
                              16
                           ] <> " * delta_" <> Switch[First@diagram, GetHiggsBoson[], "h", GetPseudoscalarHiggsBoson[], "Ah"] <> "AA_2loopQCD_for_squark_loop(result.m_decay, mInternal1, ren_scale));\n"
                           ] <> "}\n" <>
                           "else {\n" <>
                              TextFormatting`IndentText["result += " <> ampCall <> ";\n"] <>
                           "}\n",
                           "result += " <> ampCall <> ";\n"
                        ] (* end of scalar loop *)
                  ],
                  If[
                     GetHiggsBoson[] === First@diagram &&
                           ( (TreeMasses`IsPhoton[diagram[[2]]] && TreeMasses`IsZBoson[diagram[[3]]]) || (TreeMasses`IsPhoton[diagram[[3]]] && TreeMasses`IsZBoson[diagram[[2]]])),
                        If[
                           (* the quark loop amplitude *)
                           Length[fieldsInLoop] === 1 && ContainsAll[quarkLike, fieldsInLoop],
                           "auto temp_result = " <> ampCall <> ";\n" <>
                           "if (flexibledecay_settings.get_decay_corrections().sm > 0 &&\n" <>
                           TextFormatting`IndentText[
                              Module[{pos1, pos2},
                                 StringRiffle[
                                 MapIndexed[
                                 (pos1 = Position[#1, First@fieldsInLoop, 1];
                                 pos2 = Position[#1, SARAH`bar[First@fieldsInLoop], 1];
                                 If[MatchQ[pos1, {{_Integer}}] && MatchQ[pos2, {{_Integer}}],
                                    "vertexId" <> ToString@First@#2 <> "::template indices_of_field<" <> ToString@Utils`MathIndexToCPP@First@First@pos1 <> ">(indexId" <> ToString@First@#2 <> ") == " <>
                                    "vertexId" <> ToString@First@#2 <> "::template indices_of_field<" <> ToString@Utils`MathIndexToCPP@First@First@pos2 <> ">(indexId" <> ToString@First@#2 <> ")"
                                 ])&, verticesForFACp]," &&\n"] <>
                                 (* mPhi/mq < 0.8 *)
                                 "\n&& result.m_decay/mInternal1 < 0.8" <>
                                 (* mZ/mPhi < 0.75 *)
                                 " && " <> If[TreeMasses`IsZBoson[diagram[[2]]], "result.m_vector_1", "result.m_vector_2"] <> "/result.m_decay < 0.75\n"
                              ] <>
                              ") {\n" <>
                              (* eq. 2.57 of hep-ph/0503172 *)
                              "const double correction_S = 1 - get_alphas(context)/Pi;\n" <>
                              "temp_result.form_factor_g   = correction_S * temp_result.form_factor_g;\n" <>
                              "temp_result.form_factor_11  = correction_S * temp_result.form_factor_11;\n" <>
                              "temp_result.form_factor_12  = correction_S * temp_result.form_factor_12;\n" <>
                              "temp_result.form_factor_21  = correction_S * temp_result.form_factor_21;\n" <>
                              "temp_result.form_factor_22  = correction_S * temp_result.form_factor_22;\n"
                              (* correction_P should be 0 in mq->infinity, see eq. 2.30 of hep-ph/0503173 *)
                           ] <> "}\n" <>
                           "result += temp_result;\n",
                           "result += " <> ampCall <> ";\n"
                        ],
                        "result += " <> ampCall <> ";\n"
                  ]
            ])
     ];

      {FinitePart,

         (* diagram information *)
         "\n// topology " <> FeynArtsTopologyName[topology] <>
            "\n// internal particles in the diagram: " <>  StringRiffle[ToString@Part[#, 2]& /@Drop[fieldAssociation, 3], ", "] <> "\n" <>
            "{\n" <>
               TextFormatting`IndentText[

         (* usings for vertices *)
         cppVertices <>

         (* diagram symmetry factor *)
          "\nstatic constexpr double " <> ToString@symmetryFac <> " {" <>
             ToString @
               N[SymmetryFactorForInsertion[translation[[3]], fieldAssociation], 16] <>
         "};\n" <>

         (* color factor *)
         "\nstatic constexpr " <>
         With[{cf = CXXDiagrams`ExtractColourFactor @
                CXXDiagrams`ColorFactorForDiagram[topology, diagram]},
            If[Head[cf] === Complex,
               (* complex colour factor *)
               "std::complex<double> " <> ToString@colorFac <> " " <>
                  ToString[N[#, 16]& /@ ReIm @ cf],

               (* real color factor *)
               "double " <> ToString@colorFac <> " {" <>
                  ToString @ N[cf, 16] <> "}"
            ]
         ] <> ";\n" <>
         WrapCodeInLoop[indices, MapThread[#1 <> EvaluateVertexInLoop[#2]&, {indexChecks, indices}], functionBody]
               ] <>
         "}\n"
      }
   ];

FillOneLoopDecayAmplitudeFormFactors[decay_FSParticleDecay, modelName_, structName_, paramsStruct_] :=
    Module[{oneLoopTopAndInsertion, body = "", FinitePart = False},

       (* list of elements like {topology, insertion (diagram)} *)
       oneLoopTopAndInsertion = Flatten[With[{topo = #[[1]], diags = #[[2]]}, {topo, #}& /@ diags]& /@ GetDecayTopologiesAndDiagramsAtLoopOrder[decay, 1], 1];

       With[{ret = WrapCodeInLoopOverInternalVertices[decay, Sequence @@ #]},
         FinitePart = (ret[[1]] || FinitePart);
         body = body <> ret[[2]];
       ]& /@ oneLoopTopAndInsertion;

       {FinitePart,
         "\n// ----------------- 1-loop contributions to the amplitude -----------------\n" <>
             body
       }
    ];

(* creates `calculate_amplitude` function
   that returns a total (sumed over internal insertions) 1-loop amplitude for a given external particles *)
CreateTotalAmplitudeSpecializationDef[decay_FSParticleDecay, modelName_] :=
   Module[{initialParticle = GetInitialState[decay], finalState = GetFinalState[decay],
            fieldsNamespace = "fields",
            returnVar = "result", paramsStruct = "context", returnType = "",
            externalFieldsList, templatePars = "", args = "",
            body = ""},

           (* decay amplitude type, e.g. Decay_amplitude_FSS *)
           returnType = GetDecayAmplitudeType[decay];

           (* template arguments *)
           externalFieldsList = Join[{initialParticle}, finalState];
           templatePars = "<" <> Utils`StringJoinWithSeparator[
              CXXDiagrams`CXXNameOfField[#]& /@ externalFieldsList, ", "] <> ">";

           (* function arguments *)
           args =
              "const context_base& " <> paramsStruct <> ",\n" <>
                 Utils`StringJoinWithSeparator[
                     MapIndexed[(CreateFieldIndices[#1, fieldsNamespace] <> " const& idx_" <> ToString[First[#2]])&, externalFieldsList],
                     ",\n"
                 ];

           (* function body *)

           body = "\n// amplitude type\n";
           body = body <> returnType <> " " <> returnVar <> ";\n";

           body = body <> "\n// external particles' masses\n";
           body = body <> FillDecayAmplitudeMasses[decay, modelName, returnVar, paramsStruct];

           If[IsPossibleTreeLevelDecay[decay, True],
              body = body <> "\n" <> FillTreeLevelDecayAmplitudeFormFactors[decay, modelName, returnVar, paramsStruct] <> "\n";
             ];

           If[!IsPossibleTreeLevelDecay[decay, True] && IsPossibleOneLoopDecay[decay],
             With[{res = FillOneLoopDecayAmplitudeFormFactors[decay, modelName, returnVar, paramsStruct]},
                If[res[[1]],
                  body = body <> "\n// FormCalc's Finite variable\n";
                  body = body <>"static constexpr double Finite {1.};\n"
                ];
                body = body <>"\n// the scale of the parameters of the model (see get_decay_scale)\nconst double ren_scale {get_decay_scale(result.m_decay)};\n";
                body = body <> Last@res <> "\n";
             ]
           ];

           body = body <> "return " <> returnVar <> ";\n";

             "// " <> ToString@initialParticle <> " -> " <> ToString@finalState <> "\n" <>
                 "template<>\n" <>
                 returnType <> " CLASSNAME::" <> CreateTotalAmplitudeFunctionName[] <>
                 templatePars <>
                 "(\n" <> TextFormatting`IndentText[args <> ") const{\n"] <>
                 TextFormatting`IndentText[body] <>
                 "}\n"
   ];

GetHiggsBosonDecays[particleDecays_List] :=
    If[TreeMasses`GetHiggsBoson[] =!= Null, Select[particleDecays, (First[#] === TreeMasses`GetHiggsBoson[])&], {}];
GetPseudoscalarHiggsBosonDecays[particleDecays_List] :=
    If[TreeMasses`GetPseudoscalarHiggsBoson[] =!= Null, Select[particleDecays, (First[#] === TreeMasses`GetPseudoscalarHiggsBoson[])&], {}];

SelectDecayByFinalState[finalState_List, decays_List] :=
    Select[decays, (Sort[GetFinalState[#]] === Sort[finalState])&];

SelectDownQuarkDownQuarkFinalState[decays_List] :=
    Module[{downQuarkSymbol, result = {}},
           downQuarkSymbol = TreeMasses`GetDownQuark[1] /. field_[generation_] :> field;
           If[downQuarkSymbol =!= Null,
              result = SelectDecayByFinalState[{downQuarkSymbol, SARAH`AntiField[downQuarkSymbol]}, decays];
             ];
           result
          ];

SelectChargedLeptonChargedLeptonFinalState[decays_List] :=
    Module[{chargedLeptonSymbol, result = {}},
       chargedLeptonSymbol = TreeMasses`GetDownLepton[1] /. field_[generation_] :> field;
       If[chargedLeptonSymbol =!= Null,
          result = SelectDecayByFinalState[{chargedLeptonSymbol, SARAH`AntiField[chargedLeptonSymbol]}, decays];
       ];
       result
    ];

SelectGluonGluonFinalState[decays_List] :=
    Module[{gluonSymbol = TreeMasses`GetGluon[], result = {}},
           If[gluonSymbol =!= Null,
              result = SelectDecayByFinalState[{gluonSymbol, gluonSymbol}, decays];
             ];
           result
          ];

SelectAAFinalState[decays_List] :=
    Module[{photonSymbol = TreeMasses`GetPhoton[], result = {}},
           If[photonSymbol =!= Null,
              result = SelectDecayByFinalState[{photonSymbol, photonSymbol}, decays];
             ];
           result
          ];

SelectAZFinalState[decays_List] :=
    Module[{photonSymbol = TreeMasses`GetPhoton[], zSymbol = TreeMasses`GetZBoson[], result = {}},
           If[photonSymbol =!= Null,
              result = SelectDecayByFinalState[{photonSymbol, zSymbol}, decays];
             ];
           result
          ];
(*
SelectHiggsHiggsFinalState[decays_List] :=
    Module[{higgsSymbol = TreeMasses`GetHiggsBoson[], result = {}},
           If[higgsSymbol =!= Null,
              result = SelectDecayByFinalState[{higgsSymbol, higgsSymbol}, decays];
             ];
           result
          ];

SelectPseudoscalarHiggsHiggsFinalState[decays_List] :=
    Module[{psSymbol = TreeMasses`GetPseudoscalarHiggsBoson[], result = {}},
           If[psSymbol =!= Null,
              result = SelectDecayByFinalState[{psSymbol, psSymbol}, decays];
             ];
           result
          ];
*)

SelectUpQuarkUpQuarkFinalState[decays_List] :=
    Module[{upQuarkSymbol, result = {}},
           upQuarkSymbol = TreeMasses`GetUpQuark[1] /. field_[generation_] :> field;
           If[upQuarkSymbol =!= Null,
              result = SelectDecayByFinalState[{upQuarkSymbol, SARAH`AntiField[upQuarkSymbol]}, decays];
             ];
           result
          ];

SelectWWFinalState[decays_List] :=
    Module[{wBosonSymbol = TreeMasses`GetWBoson[], result = {}},
           If[wBosonSymbol =!= Null,
              result = SelectDecayByFinalState[{wBosonSymbol, SARAH`AntiField[wBosonSymbol]}, decays];
             ];
           result
          ];

SelectPhotonZFinalState[decays_List] :=
    Module[{zBosonSymbol = TreeMasses`GetZBoson[], photonSymbol = TreeMasses`GetPhoton[], result = {}},
           If[zBosonSymbol =!= Null && photonSymbol =!= Null,
              result = SelectDecayByFinalState[{zBosonSymbol, photonSymbol}, decays];
             ];
           result
          ];

SelectZZFinalState[decays_List] :=
    Module[{zBosonSymbol = TreeMasses`GetZBoson[], result = {}},
           If[zBosonSymbol =!= Null,
              result = SelectDecayByFinalState[{zBosonSymbol, zBosonSymbol}, decays];
             ];
           result
          ];

CreateTotalAmplitudeSpecialization[decay_FSParticleDecay, modelName_] :=
    Module[{decl = "", def = ""},
           decl = CreateTotalAmplitudeSpecializationDecl[decay, modelName];
           def = CreateTotalAmplitudeSpecializationDef[decay, modelName];
           {decl, def}
          ];

CreateTotalAmplitudeSpecializations[particleDecays_List, modelName_] :=
    Module[{specializations, vertices = {}, listing = {},
            contextsToDistribute = {"SARAH`", "Susyno`LieGroups`", "FlexibleSUSY`", "CConversion`"}},
           Print[""];
           FSFancyLine[];
           Print["Creating a C++ code for decay amplitudes..."];
           If[FlexibleSUSY`FSEnableParallelism && Utils`LaunchSubkernels["the creation of the decay amplitudes"],
              (* FlexibleSUSY`M and Susyno`LieGroups`M (from SARAH) both exist
                 on the main kernel, with both contexts on $ContextPath and
                 FlexibleSUSY` first.  The subkernels get copies of both, with
                 the same context order, so M resolves as on the main kernel,
                 but each subkernel reports General::shdw for it.  Only this
                 known clash is silenced: other General::shdw messages can
                 point to a real problem, e.g. a model symbol created in
                 Global` on a subkernel but in SARAH` on the main kernel. *)
              ParallelEvaluate[Off[Susyno`LieGroups`M::shdw, FlexibleSUSY`M::shdw], DistributedContexts->None];
              ParallelEvaluate[(BeginPackage[#];EndPackage[];)& /@ contextsToDistribute, DistributedContexts->All];
              (* ParallelMap would distribute the definitions that the decays
                 depend on itself.  Among them are SARAH's
                 InvMat[n][a__Integer] = result[[a]], defined with Set, so
                 that collecting them on the main kernel evaluates
                 result[[a]] with the symbol a and gives harmless
                 Part::pkspec1 messages (SARAH silences them when it makes
                 the definitions).  They are distributed here, with only
                 these messages silenced; Quiet around ParallelMap would
                 also hide messages from the subkernels. *)
              With[{decays = Flatten[Last /@ particleDecays, 1]},
                 Quiet[
                    DistributeDefinitions[CreateTotalAmplitudeSpecialization, decays],
                    {Part::pkspec1}
                 ]
              ];
              specializations =
                 AbsoluteTiming@ParallelMap[
                    CreateTotalAmplitudeSpecialization[#, modelName]&,
                    Flatten[Last /@ particleDecays, 1],
                    DistributedContexts -> All, Method -> "FinestGrained"
                 ];
              Needs["Parallel`Developer`"];
              Parallel`Developer`ClearDistributedDefinitions[];
              Parallel`Developer`ClearKernels[];
              CloseKernels[]
              ,
              specializations =
                 AbsoluteTiming@Map[
                    (
                       If[!MemberQ[listing, GetInitialState[#]],
                          Print["Creating C++ code for ", GetInitialState[#], " decays..."];
                          AppendTo[listing, GetInitialState[#]];
                       ];
                       CreateTotalAmplitudeSpecialization[#, modelName]
                    )&,
                    Flatten[Last /@ particleDecays, 1]
                 ]
           ];
           Print["The creation of C++ code for decays took", FSRound[First@specializations, 1], "s"];
           specializations = Last@specializations;
           specializations = Select[specializations, (# =!= {} && # =!= {"", ""})&];
           If[specializations === {},
              {"", {}},
              {Utils`StringJoinWithSeparator[specializations[[All, 1]], "\n"], specializations[[All, 2]]}
           ]
   ];

CreatePartialWidthSpecializationDecl[decay_FSParticleDecay, modelName_] :=
    Module[{initialParticle = GetInitialState[decay], finalState = GetFinalState[decay],
            fieldsList, fieldsNamespace, args},
           fieldsList = Join[{initialParticle}, finalState];
           fieldsNamespace = If[modelName != "", modelName <> "_cxx_diagrams::fields", False];
           args = "const " <> modelName <> "_cxx_diagrams::context_base&, " <>
                  Utils`StringJoinWithSeparator[("const " <> CreateFieldIndices[#, fieldsNamespace] <> "&")& /@ fieldsList, ", "];
           "template <>\n" <>
           "double " <> modelName <> "_decays::" <>
           CreateSpecializedPartialWidthCalculationName[initialParticle, finalState, fieldsNamespace] <>
           "(" <> args <> ");"
          ];

CreateIncludedPartialWidthSpecialization[decay_FSParticleDecay, modelName_] :=
    Module[{initialParticle = GetInitialState[decay], finalState = GetFinalState[decay],
            declaration = "", includeStatement = ""},
           declaration = CreatePartialWidthSpecializationDecl[decay, modelName];
           includeStatement = "#include \"decays/specializations/" <> SimplifiedName[initialParticle] <> "/decay_" <>
                              SimplifiedName[initialParticle] <> "_to_" <>
                              StringJoin[SimplifiedName[#]& /@ finalState] <>
                              ".inc\"";
           {declaration, includeStatement}
          ];

(* final states of the CP-even Higgs boson decays with hand-written
   partial widths in src/decays/specializations/H/ *)
higgsSpecializedFinalStates = {
    SelectZZFinalState,
    SelectWWFinalState,
    SelectGluonGluonFinalState,
    SelectAAFinalState,
    SelectAZFinalState,
    SelectUpQuarkUpQuarkFinalState,
    SelectDownQuarkDownQuarkFinalState,
    SelectChargedLeptonChargedLeptonFinalState
};

(* final states of the CP-odd Higgs boson decays with hand-written
   partial widths in src/decays/specializations/Ah/ *)
pseudoscalarHiggsSpecializedFinalStates = {
    SelectDownQuarkDownQuarkFinalState,
    SelectUpQuarkUpQuarkFinalState,
    SelectGluonGluonFinalState,
    SelectAAFinalState,
    SelectAZFinalState,
    SelectChargedLeptonChargedLeptonFinalState
};

(* returns {declaration, include statement} for the decay selected by
   selectFinalState, or {"", ""} if there is no such decay *)
CreateSelectedPartialWidthSpecialization[decaysList_List, selectFinalState_, modelName_] :=
    Module[{decay = selectFinalState[decaysList]},
           If[decay === {},
              {"", ""},
              CreateIncludedPartialWidthSpecialization[First[decay], modelName]
             ]
          ];

(* getParticleDecays returns {} or {{particle, decaysList}} *)
CreateParticleDecayPartialWidthSpecializations[particleDecays_List, getParticleDecays_, selectors_List, modelName_] :=
    Module[{decays = getParticleDecays[particleDecays]},
           If[decays === {},
              {},
              CreateSelectedPartialWidthSpecialization[Last[First[decays]], #, modelName]& /@ selectors
             ]
          ];

CreatePartialWidthSpecializations[particleDecays_List, modelName_] :=
    Module[{specializations},
           specializations = Join[
               CreateParticleDecayPartialWidthSpecializations[particleDecays, GetHiggsBosonDecays,
                                                              higgsSpecializedFinalStates, modelName],
               CreateParticleDecayPartialWidthSpecializations[particleDecays, GetPseudoscalarHiggsBosonDecays,
                                                              pseudoscalarHiggsSpecializedFinalStates, modelName]
           ];
           specializations = Select[specializations, (# =!= {} && # =!= {"", ""})&];
           If[specializations =!= {}, specializations = Utils`StringJoinWithSeparator[#, "\n"]& /@ Transpose[specializations]];
           specializations
          ];

CreateDecaysGetterFunctionName[particle_] :=
    "get_" <> CConversion`ToValidCSymbolString[particle] <> "_decays";

CreateDecaysGetterFunction[particle_] :=
    Module[{dim, body = ""},
           dim = TreeMasses`GetDimension[particle];
           body = "return decay_table." <> CreateDecayTableEntryGetterName[particle] <>
                  "(" <> If[dim > 1, "i", ""] <> ");";
           "const Decays_list& " <> CreateDecaysGetterFunctionName[particle] <> "(" <>
           If[dim > 1, "int i", ""] <> ") const { " <> body <> " }"
          ];

CreateDecaysGetterFunctions[particles_List] :=
    Utils`StringJoinWithSeparator[CreateDecaysGetterFunction /@ particles, "\n"];

CreateDecayTableEntryGetterName[particle_] :=
    "get_" <> CConversion`ToValidCSymbolString[particle] <> "_decays";

CreateDecayTableEntryGetterPrototype[particle_] :=
    Module[{dim},
           dim = TreeMasses`GetDimension[particle];
           "Decays_list& " <> CreateDecayTableEntryGetterName[particle] <> "(" <>
           If[dim > 1, "int", ""] <> ");"
          ];

CreateDecayTableEntryConstGetterPrototype[particle_] :=
    Module[{dim},
           dim = TreeMasses`GetDimension[particle];
           "const Decays_list& " <> CreateDecayTableEntryGetterName[particle] <> "(" <>
           If[dim > 1, "int", ""] <> ") const;"
          ];

CreateDecayTableEntryGetterFunctionBody[particle_, rows_List] :=
    Module[{i, dimWithoutGoldstones, dimWithGoldstones, idxName = "gI1", errMsg = "", body = ""},
           dimWithoutGoldstones = TreeMasses`GetDimensionWithoutGoldstones[particle];
           dimWithGoldstones = TreeMasses`GetDimension[particle];
           If[dimWithoutGoldstones != Length[rows],
              Print["Error: number of rows (", Length[rows], ") does not match size of"];
              Print["    ", particle, " multiplet."];
              Quit[1];
             ];
           If[dimWithGoldstones == 1,
              body = "return decay_table[" <> ToString[rows[[1]]] <> "];\n";
              ,
              body = "switch (" <> idxName <> ") {\n";
              For[i = dimWithGoldstones - dimWithoutGoldstones, i < dimWithGoldstones, i++,
                  body = body <> "case " <> ToString[i] <> ": return decay_table[" <> ToString[rows[[i+1 - (dimWithGoldstones - dimWithoutGoldstones)]]] <> "]; break;\n";
                 ];
              body = body <> "}\n\n";
              errMsg = "std::ostringstream sstr;\n" <>
                       "sstr << \"invalid particle index \" << std::to_string(" <> idxName <> ") << '\\n';\n\n" <>
                       "throw OutOfBoundsError(sstr.str());\n";
              body = body <> errMsg;
             ];
           body
          ];

CreateDecayTableEntryGetterFunction[particle_, rows_List, scope_:"CLASSNAME"] :=
    Module[{dim, body},
           dim = TreeMasses`GetDimension[particle];
           body = CreateDecayTableEntryGetterFunctionBody[particle, rows];
           "Decays_list& " <> scope <> If[scope != "", "::", ""] <>
           CreateDecayTableEntryGetterName[particle] <> "(" <>
           If[dim > 1, "int gI1", ""] <> ")\n{\n" <>
           TextFormatting`IndentText[body] <> "}"
          ];

CreateDecayTableEntryConstGetterFunction[particle_, rows_List, scope_:"CLASSNAME"] :=
    Module[{dim, body},
           dim = TreeMasses`GetDimension[particle];
           body = CreateDecayTableEntryGetterFunctionBody[particle, rows];
           "const Decays_list& " <> scope <> If[scope != "", "::", ""] <>
           CreateDecayTableEntryGetterName[particle] <> "(" <>
           If[dim > 1, "int gI1", ""] <> ") const\n{\n" <>
           TextFormatting`IndentText[body] <> "}"
          ];

CreateDecayTableEntryGetterFunction[particle_, row_Integer, scope_:"CLASSNAME"] :=
    CreateDecayTableEntryGetterFunction[particle, {row}, scope];

CreateDecayTableEntryConstGetterFunction[particle_, row_Integer, scope_:"CLASSNAME"] :=
    CreateDecayTableEntryConstGetterFunction[particle, {row}, scope];

CreateDecayTableGetterPrototypes[decayParticles_List] :=
    Utils`StringJoinWithSeparator[(CreateDecayTableEntryGetterPrototype[#] <> "\n" <>
                                   CreateDecayTableEntryConstGetterPrototype[#])& /@ decayParticles, "\n"];

CreateDecayTableGetterFunctions[decayParticles_List, scope_:"CLASSNAME"] :=
    Module[{dims, offsets, rowAssignments, defs = ""},
           dims = TreeMasses`GetDimensionWithoutGoldstones /@ decayParticles;
           offsets = If[Length[dims] == 1, {0}, Join[{0}, Accumulate[dims[[1;;-1]]]]];
           rowAssignments = MapIndexed[{decayParticles[[First[#2]]], Table[offsets[[First[#2]]] + i, {i, 0, #1 - 1}]}&, dims];
           defs = (CreateDecayTableEntryGetterFunction[#[[1]], #[[2]], scope] <> "\n\n" <>
                   CreateDecayTableEntryConstGetterFunction[#[[1]], #[[2]], scope])& /@ rowAssignments;
           Utils`StringJoinWithSeparator[defs, "\n"]
          ];

CreateDecayTableInitialization[decayParticles_List] :=
    Module[{i, dims, dimsWithoutGoldstones, starts, pdgCodes, initializerList = ""},
           dims = TreeMasses`GetDimension /@ decayParticles;
           dimsWithoutGoldstones = TreeMasses`GetDimensionWithoutGoldstones /@ decayParticles;
           starts = TreeMasses`GetDimensionStartSkippingGoldstones /@ decayParticles;
           pdgCodes = Parameters`GetPDGCodesForParticle /@ decayParticles;
           For[i = 1, i <= Length[decayParticles], i++,
               If[dims[[i]] != Length[pdgCodes[[i]]],
                  Print["Error: number of PDG codes does not match size of ", decayParticles[[i]], " multiplet."];
                  Quit[1];
                 ];
               If[dimsWithoutGoldstones[[i]] > 0,
                  initializerList = initializerList <> If[initializerList == "", "", ", "] <>
                                    Utils`StringJoinWithSeparator[("Decays_list(" <> ToString[#] <> ")")& /@ pdgCodes[[i, starts[[i]] ;;]], ", "];
                 ];
              ];
           ": decay_table({" <> initializerList <> "})"
          ];

End[];

EndPackage[];
