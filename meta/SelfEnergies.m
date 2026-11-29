(* ::Package:: *)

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

BeginPackage["SelfEnergies`", {"SARAH`", "TextFormatting`", "CConversion`", "TreeMasses`", "Parameters`", "Vertices`", "Utils`"}];

FSSelfEnergy::usage = "
Head representing a self energy in a format

FSSelfEnergy[{particle1[gen1], particle2[gen2]}[lor], expr]

where gen1 and gen2 are integers representing generations and lor = 1|PL|PR

The first argument can be

{particle1, particle2} for dim=1 scalar or vector multiplet
{particle1[gen1], particle2[gen2]} for dim>1 scalar or vector multiplet
{particle1, particle2}[lor] for dim=1 fermion multiplet
{particle1[gen1], particle2[gen2]}[lor] for dim>1 fermion multiplet
";

FSSelfEnergyMassEigenstates::usage="head of self-energy in mass eigenstates, see FSSelfEnergy for argument list";

FSSelfEnergyDerivative::usage="Head for derivative of self-energy w.r.t. p^2, see FSSelfEnergy for argument list";

(* symbols for derivative of loop functions w.r.t. p^2 *)
{ DB0, DF0, DG0 }

FSHeavySelfEnergy::usage="head for self-energy w/o BSM particles, see FSSelfEnergy for argument list";
FSHeavyRotatedSelfEnergy::usage="head for self-energy w/o BSM particles in mass eigenstate basis, see FSSelfEnergy for argument list";
Tadpole::usage="tadpole head";

GetField::usage="Returns field in self-energy or tadpole";

ConvertSarahSelfEnergies::usage="converts SARAH's self-energies to our
own format: SelfEnergies`FSSelfEnergy[particle, expression]";

ConvertSarahTadpoles::usage="converts SARAH's tadpoles to our own
format: SelfEnergies`Tadpole[particle, expression]";

CreateVertexExpressions::usage="creates C/C++ functions for the
given list of vertices";

CreateNPointFunctions::usage="creates C/C++ functions for the
given list of self-energies and tadpoles";

CreateSelfEnergyFunctionName::usage="creates self-energy function name
for a given field";

CreateLandauGaugeModel::usage="creates a copy of the model with the
tree-level masses and mixings in the Landau gauge";
LandauGaugeModelName::usage="name of the Landau gauge copy of the model";
CreateSelfEnergyMassEigenstateFunctionName::usage="creates function
name of the self-energy in the mass eigenstate basis for a given field";

CreateHeavySelfEnergyFunctionName::usage="creates heavy self-energy
function name for a given field";

CreateHeavyRotatedSelfEnergyFunctionName::usage="creates heavy rotated
self-energy function name for a given field";

FillArrayWithLoopTadpoles::usage="add loop tadpoles to array"

FillArrayWithTwoLoopTadpoles::usage="add two-loop tadpoles to array"

DivideTadpoleByVEV::usage="Divides each tadpole by corresponding VEV";

CreateTwoLoopTadpolesMSSM::usage="Creates function prototypes and
definitions for two-loop tadpoles in the MSSM";

CreateTwoLoopTadpolesNMSSM::usage="Creates function prototypes and
definitions for two-loop tadpoles in the NMSSM";

CreateTwoLoopSelfEnergiesSM::usage="Creates function prototypes and
definitions for 2-loop Higgs self-energies in the SM";

CreateThreeLoopSelfEnergiesSM::usage="Creates function prototypes and
definitions for 3-loop Higgs self-energies in the SM";

CreateFourLoopSelfEnergiesSM::usage="Creates function prototypes and
definitions for 4-loop Higgs self-energies in the SM";

CreateTwoLoopSelfEnergiesMSSM::usage="Creates function prototypes and
definitions for two-loop Higgs self-energies in the MSSM";

CreateTwoLoopSelfEnergiesNMSSM::usage="Creates function prototypes and
definitions for two-loop Higgs self-energies in the NMSSM";

CreateThreeLoopSelfEnergiesMSSM::usage="Creates function prototypes
and definitions for three-loop Higgs contribution in the MSSM";

CreateThreeLoopSelfEnergiesNMSSM::usage="Creates function prototypes
and definitions for three-loop Higgs contribution in the NMSSM";

CreateThreeLoopSelfEnergiesSplit::usage="Creates function prototypes and
definitions for three-loop Higgs self-energies in split-SUSY";

SelfEnergyIsSymmetric::usage = "";
CreateCouplingSymbol::usage = "";

ReplaceGhosts::usage="";

Begin["`Private`"];

NPointFunctionQ[_SelfEnergies`Tadpole]                  := True;
NPointFunctionQ[_SelfEnergies`TadpoleMassEigenstates]   := True;
NPointFunctionQ[_SelfEnergies`FSSelfEnergy]             := True;
NPointFunctionQ[_SelfEnergies`FSHeavySelfEnergy]        := True;
NPointFunctionQ[_SelfEnergies`FSHeavyRotatedSelfEnergy] := True;
NPointFunctionQ[_SelfEnergies`FSSelfEnergyMassEigenstates] := True;
NPointFunctionQ[_SelfEnergies`FSSelfEnergyDerivative]  := True;
NPointFunctionQ[_]                                      := False;

NumberOfLoops[(_[_, expr___])?NPointFunctionQ] := Length[{expr}];

SetSystemOptions[
   "DifferentiationOptions" ->
      "ExcludedFunctions"-> DeleteDuplicates[
         Append[
            OptionValue[SystemOptions[], "DifferentiationOptions"->"ExcludedFunctions"],
            SARAH`sum
         ]
   ]
];

SARAH`sum /: D[SARAH`sum[idx_, i_, j_, expr_], p2_] := SARAH`sum[idx, i, j, D[expr, p2]];

(* derivative of the 1-loop part only; 2-loop parts (3rd argument) are dropped *)
D[SelfEnergies`FSSelfEnergy[particle_, expr_, ___], mom2_] ^:= SelfEnergies`FSSelfEnergyDerivative[particle, D[expr, mom2]];

Derivative[1, 0, 0][B0][p2_, m12_, m22_] := DB0[p2, m12, m22];
Derivative[1, 0, 0][F0][p2_, m12_, m22_] := DF0[p2, m12, m22];
Derivative[1, 0, 0][G0][p2_, m12_, m22_] := DG0[p2, m12, m22];

GetExpression[selfEnergy_SelfEnergies`FSSelfEnergy] :=
    selfEnergy[[2]];

GetExpression[selfEnergy_SelfEnergies`FSSelfEnergyDerivative] :=
    selfEnergy[[2]];

GetExpression[selfEnergy_SelfEnergies`FSHeavySelfEnergy] :=
    selfEnergy[[2]];

GetExpression[s_?NPointFunctionQ, loops_:1] :=
    s[[1 + loops]];

GetExpression[tadpole_SelfEnergies`Tadpole] :=
    tadpole[[2]];

GetField[selfEnergy_SelfEnergies`FSSelfEnergy] :=
    selfEnergy[[1]];

GetField[selfEnergy_SelfEnergies`FSSelfEnergyDerivative] :=
    selfEnergy[[1]];

GetField[selfEnergy_SelfEnergies`FSHeavySelfEnergy] :=
    selfEnergy[[1]];

GetField[selfEnergy_SelfEnergies`FSHeavyRotatedSelfEnergy] :=
    selfEnergy[[1]];

GetField[tadpole_SelfEnergies`Tadpole] :=
    tadpole[[1]];

GetField[s_?NPointFunctionQ] :=
    s[[1]];

GetField[sym_] :=
    Module[{},
           Print["Error: GetField is not called with a SelfEnergies`FSSelfEnergy",
                 "or SelfEnergies`Tadpole head: ", sym];
           Quit[1];
          ];

SelfEnergyIsSymmetric[s_SelfEnergies`FSSelfEnergy] :=
    SelfEnergyIsSymmetric[GetField[s]];

SelfEnergyIsSymmetric[particle_] :=
    Length[Flatten[{FindMixingMatrixSymbolFor[particle]}]] === 1;

ExprContainsParticle[expr_, particle_List] :=
    Or @@ (ExprContainsParticle[expr,#]& /@ particle);

ExprContainsParticle[expr_, particle_] :=
    !FreeQ[expr,particle];

RemoveParticle[head_[p_,expr_], particle_] :=
    Module[{strippedExpr, a},
           strippedExpr = expr //. {
               SARAH`Cp[a__  /; ExprContainsParticle[{a},particle]][_] -> 0,
               SARAH`Cp[a__  /; ExprContainsParticle[{a},particle]] -> 0
                                   };
           head[p,strippedExpr]
          ];

RemoveSMParticles[SelfEnergies`FSSelfEnergy[p_,expr__], _] :=
    SelfEnergies`FSSelfEnergy[p,expr];

RemoveSMParticles[(h:(SelfEnergies`Tadpole | SelfEnergies`TadpoleMassEigenstates))[p_,expr__], _] :=
    h[p,expr];

ExprContainsNonOfTheseParticles[expr_, particles_List] :=
    And @@ (FreeQ[expr,#]& /@ particles);

RemoveSMParticles[head_[p_,expr_], removeGoldstones_:True, except_:{}] :=
    Module[{strippedExpr, keepParticles, a, goldstones,
            goldstonesWithoutIndex, g, i},
           keepParticles = Join[TreeMasses`GetSusyParticles[], except];
           goldstones = TreeMasses`GetSMGoldstoneBosons[];
           goldstonesWithoutIndex = goldstones /. a_[_] :> a;
           If[removeGoldstones,
              keepParticles = Complement[keepParticles, goldstonesWithoutIndex];,
              keepParticles = DeleteDuplicates[Join[keepParticles, goldstonesWithoutIndex]];
             ];
           strippedExpr = expr /. ReplaceGhosts[];
           strippedExpr = strippedExpr //. {
               SARAH`Cp[a__  /; ExprContainsNonOfTheseParticles[{a},keepParticles]][_] -> 0,
               SARAH`Cp[a__  /; ExprContainsNonOfTheseParticles[{a},keepParticles]] -> 0
                                           };
           (* remove goldstone bosons *)
           If[removeGoldstones,
              For[i = 1, i <= Length[goldstones], i++,
                  g = CConversion`GetHead[goldstones[[i]]];
                  strippedExpr = strippedExpr //.
                  SARAH`sum[idx_,_,endIdx_,expression_] /; !FreeQ[expression,g[{idx}]] :> SARAH`sum[idx,TreeMasses`GetDimensionStartSkippingSMGoldstones[g],endIdx,expression];
                 ];
             ];
           head[p,strippedExpr]
          ];

ReplaceUnrotatedFields[SelfEnergies`FSSelfEnergy[p_,expr__]] :=
    SelfEnergies`FSSelfEnergy[p,expr];

ReplaceUnrotatedFields[SelfEnergies`FSHeavySelfEnergy[p_,expr__]] :=
    SelfEnergies`FSHeavySelfEnergy[p,expr];

ReplaceUnrotatedFields[SelfEnergies`FSHeavyRotatedSelfEnergy[p_,expr__]] :=
    SelfEnergies`FSHeavyRotatedSelfEnergy[p, Sequence @@ (
        { expr } /. {
            SARAH`Cp[a__][l_] :> ReplaceUnrotatedFields[SARAH`Cp[a][l]],
            SARAH`Cp[a__]     :> ReplaceUnrotatedFields[SARAH`Cp[a]]
        }
    )];

CreateMassEigenstateReplacements[] :=
    Cases[Join[
             Flatten[SARAH`diracSubBack1 /@ SARAH`NameOfStates],
             Flatten[SARAH`diracSubBack2 /@ SARAH`NameOfStates]
          ],
          HoldPattern[Except[0] -> _]
    ];

AppendFieldIndices[lst_List, idx__] :=
    AppendFieldIndicesTo[#,idx]& /@ lst;

(* self energies *)
AppendFieldIndicesTo[{{field1_, field2_}, ex___}, idx1_, idx2_] :=
    { { AppendFieldIndexTo[field1, idx1], AppendFieldIndexTo[field2, idx2] }, ex };

(* tadpoles *)
AppendFieldIndicesTo[{field_, ex___}, idx__] :=
    { AppendFieldIndexTo[field, idx], ex };

AppendFieldIndexTo[field_, idx__] :=
    If[GetDimension[field] > 1, field[idx], field];

(* If the external field has dimension 1, remove it's indices.  For
   example in the Glu self-energy, terms appear of the form

      Cp[Glu[{gO2}], conj[Sd[{gI1}]], Fd[{gI2}]]

   Since Glu has dimension 1, the C variables Glu is a double and must
   therefore not be accessed in the form Glu(gO2).
 *)
Remove1DimensionalFieldIndices[lst_List] :=
    Module[{k, i, fields, result = lst},
           For[k = 1, k <= Length[result], k++,
               fields = GetField[result[[k]]] /. {f__}[_] :> {f};
               For[i = 1, i <= Length[fields], i++,
                   If[GetDimension[fields[[i]]] == 1,
                      (* remove indices from expressions of all loop orders *)
                      result[[k]] = MapAt[(# /. fields[[i]][{__}] :> fields[[i]])&, result[[k]], 2;;];
                     ];
                  ]
              ];
           result
          ];

(* decompose fermionic self-energies into L,R,S parts *)
SplitFermionSelfEnergies[lst_List] :=
    Module[{result = lst, k, field, exprs, fermionSE},
           (* filter out all fermionic self-energies *)
           fermionSE = Cases[result, SelfEnergies`FSSelfEnergy[_, List[__], ___]];
           result = Select[result, (Head[GetExpression[#]] =!= List)&];
           (* decompose fermionic self-energies into L,R,S parts *)
           For[k = 1, k <= Length[fermionSE], k++,
               field = GetField[fermionSE[[k]]];
               (* expressions of all loop orders, Null = not available *)
               exprs = List @@ Rest[fermionSE[[k]]] /. Null -> {Null, Null, Null};
               If[!MatchQ[exprs, {{_, _, _}..}],
                  Print["Error: self-energy of ", field, " does not have 3 parts"];
                  Continue[];
                 ];
               AppendTo[result, SelfEnergies`FSSelfEnergy[field[1]       , Sequence @@ exprs[[All,1]]]];
               AppendTo[result, SelfEnergies`FSSelfEnergy[field[SARAH`PR], Sequence @@ exprs[[All,2]]]];
               AppendTo[result, SelfEnergies`FSSelfEnergy[field[SARAH`PL], Sequence @@ exprs[[All,3]]]];
              ];
           result
          ];

ConvertSarahTadpoles[DeleteLightFieldContrubtions[tadpoles_,_,_]] :=
    ConvertSarahTadpoles[tadpoles];

ConvertSarahTadpoles[tadpoles_List, tadpolesMassEigenstates_List] :=
    Join[
        SelfEnergies`Tadpole                @@@ (AppendFieldIndices[tadpoles, SARAH`gO1]),
        SelfEnergies`TadpoleMassEigenstates @@@ (AppendFieldIndices[tadpolesMassEigenstates, SARAH`gE1])
    ] /. SARAH`Mass -> FlexibleSUSY`M;

(* In SARAH's self-energies the external index gO1 sits on the
   conjugated field in the 3-point couplings, e.g.
   Cp[hh, Su, conj[USu[{gO1}]]], but on the unconjugated field in the
   4-point (contact) couplings, e.g.
   Cp[USu[{gO1}], conj[USu[{gO2}]], conj[Su[{gI1}]], Su[{gI1}]].
   SARAH's SPheno output interchanges gO1 and gO2 in the contact
   terms; without this, the contact terms enter the self-energy matrix
   transposed, i.e. complex conjugated for complex parameters. *)
SwapExternalIndicesOfContactTerms[expr_] :=
    expr /. c:SARAH`Cp[_, _, _, _] :> (c /. {SARAH`gO1 -> SARAH`gO2, SARAH`gO2 -> SARAH`gO1});

ConvertSarahSelfEnergies[selfEnergies_List, selfEnergiesMassEigenstates_List] :=
    Module[{result, heavySE,
            tQuark = TreeMasses`GetSMTopQuarkMultiplet[],
            bQuark = TreeMasses`GetSMBottomQuarkMultiplet[]
           },
           result = Join[
               SelfEnergies`FSSelfEnergy                @@@ (AppendFieldIndices[SwapExternalIndicesOfContactTerms[selfEnergies], SARAH`gO1, SARAH`gO2]),
               SelfEnergies`FSSelfEnergyMassEigenstates @@@ (AppendFieldIndices[selfEnergiesMassEigenstates, SARAH`gE1, SARAH`gE2])
               ] /. CreateMassEigenstateReplacements[];
           result = SplitFermionSelfEnergies[result];
           result = Remove1DimensionalFieldIndices[result];
           (* Create Bottom and lepton self-energy with only SUSY
              particles and W and Z bosons in the loop *)
           heavySE = Cases[result, SelfEnergies`FSSelfEnergy[
                  {
                     p1:bQuark|bQuark[_]|(particle_[_] /; TreeMasses`IsSMChargedLepton[particle])|(particle_ /; TreeMasses`IsSMChargedLepton[particle]),
                     p2:bQuark|bQuark[_]|(particle_[_] /; TreeMasses`IsSMChargedLepton[particle])|(particle_ /; TreeMasses`IsSMChargedLepton[particle])
                  }[lor_],
                  expr__
               ] :> SelfEnergies`FSHeavyRotatedSelfEnergy[{p1, p2}[lor], expr]];
           result = Join[result,
                         ReplaceUnrotatedFields /@ (RemoveSMParticles[#,False,{SARAH`VectorZ,SARAH`VectorW,SARAH`HiggsBoson}]& /@ heavySE)];
           (* Create rotated Top self-energy with only SUSY
              particles and W, Z and photon bosons in the loop *)
           heavySE = Cases[result, SelfEnergies`FSSelfEnergy[
                  {
                     p1:tQuark|tQuark[_],
                     p2:tQuark|tQuark[_]
                  }[lor_],
                  expr__
               ] :> SelfEnergies`FSHeavyRotatedSelfEnergy[{p1, p2}[lor], expr]];
           result = Join[result,
                         ReplaceUnrotatedFields /@ (RemoveParticle[#,
                                                                   If[FlexibleSUSY`UseMSSMYukawa2Loop === True,
                                                                      {SARAH`VectorG,SARAH`Gluino},
                                                                      SARAH`VectorG
                                                                     ]
                                                                  ]& /@ heavySE)];
           (* Create unrotated Top self-energy with only SUSY
              particles and W, Z and photon bosons in the loop *)
           heavySE = Cases[result, SelfEnergies`FSSelfEnergy[
                  {
                     p1:tQuark|tQuark[_],
                     p2:tQuark|tQuark[_]
                  }[lor_],
                  expr__
               ] :> SelfEnergies`FSHeavySelfEnergy[{p1, p2}[lor], expr]];
           result = Join[result, RemoveParticle[#,
                                                If[FlexibleSUSY`UseMSSMYukawa2Loop === True,
                                                   {SARAH`VectorG,SARAH`Gluino},
                                                   SARAH`VectorG
                                                  ]
                                               ]& /@ heavySE];
           result /. SARAH`Mass -> FlexibleSUSY`M
          ];

GetParticleIndicesInCoupling[Cp[a__]] := Flatten[Cases[{a}, List[__], Infinity]];

GetParticleIndicesInCoupling[Cp[a__][_]] := GetParticleIndicesInCoupling[Cp[a]];

CreateCouplingSymbol[coupling_] :=
    Module[{symbol, indices},
           indices = GetParticleIndicesInCoupling[coupling];
           symbol = ToValidCSymbol[coupling /. a_[List[__]] :> a];
           symbol[Sequence @@ indices]
          ];

indexCount = 0;
MakeUniqueIdx[] :=
    Symbol["id" <> ToString[indexCount++]];

(* creates a C++ function that calculates a coupling
 *
 * Return: {prototypes_String, definitions_String, rules_List}
 *
 * prototypes is a string that contains all coupling function
 * prototypes.  definitions is a string that contains all coupling
 * function definitions.
 *
 * rules is a list of replacement rules of the form
 * { Cp[bar[UCha[{gO2}]], VZ, Cha[{gI2}]][PR] :>
 *   CpbarUChaVZChaPR[gO2, gI2],
 *   ...
 * }
 *)
CreateCouplingFunction[coupling_, expr_, inModelClass_] :=
    Module[{symbol, prototype = "", definition = "",
            indices = {}, body = "", cFunctionName = "", i,
            type, typeStr},
           indices = GetParticleIndicesInCoupling[coupling];
           symbol = CreateCouplingSymbol[coupling];
           cFunctionName = ToValidCSymbolString[GetHead[symbol]];
           cFunctionName = cFunctionName <> "(";
           For[i = 1, i <= Length[indices], i++,
               If[i > 1, cFunctionName = cFunctionName <> ", ";];
               cFunctionName = cFunctionName <> "int ";
               (* variable names must not be integers *)
               If[!IntegerQ[indices[[i]]] && !FreeQ[expr, indices[[i]]],
                  cFunctionName = cFunctionName <> ToValidCSymbolString[indices[[i]]];
                 ];
              ];
           cFunctionName = cFunctionName <> ")";
           If[Parameters`IsRealExpression[expr],
              type = CConversion`ScalarType[CConversion`realScalarCType];,
              type = CConversion`ScalarType[CConversion`complexScalarCType];];
           typeStr = CConversion`CreateCType[type];
           prototype = typeStr <> " " <> cFunctionName <> " const;\n";
           definition = typeStr <> " CLASSNAME::" <> cFunctionName <> " const\n{\n";
           body = If[inModelClass,
                     Parameters`CreateLocalConstRefsForInputParameters[expr, "LOCALINPUT"],
                     Parameters`CreateLocalConstRefs[expr]
                    ] <>
                  "const " <> typeStr <> " result = " <>
                  Parameters`ExpressionToString[expr] <> ";\n\n" <>
                  "return result;\n";

           body = IndentText[WrapLines[body]];
           definition = definition <> body <> "}\n";
           {prototype, definition,
            RuleDelayed @@ {Vertices`ToCpPattern[coupling], symbol}}
          ];

GetParticleList[Cp[a__]] := {a};

GetParticleList[Cp[a__][_]] := {a};

IsUnrotated[SARAH`bar[field_]] := IsUnrotated[field];

IsUnrotated[Susyno`LieGroups`conj[field_]] := IsUnrotated[field];

IsUnrotated[field_[__]] := IsUnrotated[field];

IsUnrotated[field_Symbol] := StringTake[ToString[field],1] == "U";

ToRotatedField[field_Symbol] :=
    Symbol[StringReplace[ToString[field], StartOfString ~~ "U" ~~ rest_ :> rest]];

ToRotatedField[SARAH`bar[field_]] := SARAH`bar[ToRotatedField[field]];

ToRotatedField[Susyno`LieGroups`conj[field_]] := Susyno`LieGroups`conj[ToRotatedField[field]];

ToRotatedField[field_List] := ToRotatedField /@ field;

ToRotatedField[field_[indices__]] := ToRotatedField[field][indices];

GetUnrotatedFields[coupling_] := Select[GetParticleList[coupling], IsUnrotated];

ReplaceUnrotatedFields[SARAH`Cp[p__]] :=
    Cp[Sequence @@ ToRotatedField[{p}]];

ReplaceUnrotatedFields[SARAH`Cp[p__][lorentz_]] :=
    ReplaceUnrotatedFields[Cp[p]][lorentz];

CreateVertexExpressions[vertexRules_List, inModelClass_:True] :=
    Module[{k, prototypes = "", defs = "", rules, coupling, expr,
            p, d, r, MakeIndex},
           MakeIndex[i_Integer] := MakeUniqueIdx[];
           MakeIndex[i_] := i;
           rules = Table[0, {Length[vertexRules]}];
           Utils`StartProgressBar[Dynamic[k], Length[vertexRules]];
           For[k = 1, k <= Length[vertexRules], k++,
               coupling = Vertices`ToCp[vertexRules[[k,1]]] /. p_[{idx__}] :> p[MakeIndex /@ {idx}];
               expr = vertexRules[[k,2]];
               Utils`UpdateProgressBar[k, Length[vertexRules]];
               {p,d,r} = CreateCouplingFunction[coupling, expr, inModelClass];
               prototypes = prototypes <> p;
               defs = defs <> d <> "\n";
               rules[[k]] = r;
              ];
           Utils`StopProgressBar[Length[vertexRules]];
           {prototypes, defs, Flatten[rules]}
          ];

ReplaceGhosts[states_:FlexibleSUSY`FSEigenstates] :=
    Module[{vectorBosons = {}, ghostStr, ghostSym, ghostCSym, ghosts = {}, k},
           vectorBosons = GetVectorBosons[states];
           For[k = 1, k <= Length[vectorBosons], k++,
               ghostStr = ToString[vectorBosons[[k]]];
               ghostStr = StringReplace[ghostStr, StartOfString ~~ "V" ~~ x_ :> "g" <> x];
               ghostSym = Symbol[ghostStr];
               ghostCSym = Symbol[ghostStr <> "C"];
               AppendTo[ghosts, ghostSym -> vectorBosons[[k]]];
               AppendTo[ghosts, ghostCSym -> vectorBosons[[k]]];
              ];
           Return[ghosts];
          ];

DeclareFieldIndices[field_Symbol] := "";
DeclareFieldIndices[{field1_, field2_}] := "";

DeclareFieldIndices[field_[ind1_, ind2_]] :=
    ", int " <> ToValidCSymbolString[ind1] <>
    ", int " <> ToValidCSymbolString[ind2];

DeclareFieldIndices[{field_, field_}[chirality_]] := DeclareFieldIndices[{field, field}];
DeclareFieldIndices[{field1_[ind1_], field2_[ind2_]}] :=
    ", int " <> ToValidCSymbolString[ind1] <>
    ", int " <> ToValidCSymbolString[ind2];

DeclareFieldIndices[field_[PL]] := DeclareFieldIndices[field];
DeclareFieldIndices[field_[PR]] := DeclareFieldIndices[field];
DeclareFieldIndices[field_[1]]  := DeclareFieldIndices[field];
DeclareFieldIndices[field_[ind_]] :=
    "int " <> ToValidCSymbolString[ind];

ExtractChiraility[field_[PL]]          := "_PL";
ExtractChiraility[field_[PR]]          := "_PR";
ExtractChiraility[field_[1]]           := "_1";
ExtractChiraility[field_[idx_]]        := ExtractChiraility[field];
ExtractChiraility[field_]              := "";

ExtractFieldName[field_[_]]                  := ExtractFieldName[field];
ExtractFieldName[field_Symbol]               := ToValidCSymbolString[field];
ExtractFieldName[{field1_[_], field2_[_]}]   := ExtractFieldName[{field1, field2}];
ExtractFieldName[{field_, field_}]           := ToValidCSymbolString[field];
(* Z-gamma self energy case *)
ExtractFieldName[{field1_, field2_}]         := ToValidCSymbolString[field1] <> ToValidCSymbolString[field2];
ExtractFieldName[field_] := (Print["Error: Cannot get the name of fields ", field]; Quit[1]);

CreateSelfEnergyFunctionName[field_, loops_] :=
    "self_energy_" <> ExtractFieldName[field] <> "_" <> ToString[loops] <> "loop" <> ExtractChiraility[field];

CreateSelfEnergyMassEigenstateFunctionName[field_, loops_] :=
    "self_energy_" <> ExtractFieldName[field] <> "_" <> ToString[loops] <> "loop" <> ExtractChiraility[field] <> "_mass_eigenstates";

CreateSelfEnergyDerivativeFunctionName[field_, loops_] :=
    "self_energy_" <> ExtractFieldName[field] <> "_" <> ToString[loops] <> "loop" <> ExtractChiraility[field] <> "_deriv_p2";

CreateHeavySelfEnergyFunctionName[field_, loops_] :=
    "self_energy_" <> ExtractFieldName[field] <> "_" <> ToString[loops] <> "loop" <> ExtractChiraility[field] <> "_heavy";

CreateHeavyRotatedSelfEnergyFunctionName[field_, loops_] :=
    "self_energy_" <> ExtractFieldName[field] <> "_" <> ToString[loops] <> "loop" <> ExtractChiraility[field] <> "_heavy_rotated";

CreateTadpoleFunctionName[field_, loops_] :=
    "tadpole_" <> ExtractFieldName[field] <> "_" <> ToString[loops] <> "loop" <> ExtractChiraility[field];

CreateTadpoleMassEigenstatesFunctionName[field_, loops_] :=
    "tadpole_" <> ExtractFieldName[field] <> "_" <> ToString[loops] <> "loop" <> ExtractChiraility[field]; (* <> "_mass_eigenstates";*)

CreateFunctionName[selfEnergy_SelfEnergies`FSSelfEnergy, loops_] :=
    CreateSelfEnergyFunctionName[GetField[selfEnergy], loops];

CreateFunctionName[selfEnergy_SelfEnergies`FSSelfEnergyMassEigenstates, loops_] :=
    CreateSelfEnergyMassEigenstateFunctionName[GetField[selfEnergy], loops];

CreateFunctionName[selfEnergy_SelfEnergies`FSSelfEnergyDerivative, loops_] :=
    CreateSelfEnergyDerivativeFunctionName[GetField[selfEnergy], loops];

CreateFunctionName[selfEnergy_SelfEnergies`FSHeavySelfEnergy, loops_] :=
    CreateHeavySelfEnergyFunctionName[GetField[selfEnergy], loops];

CreateFunctionName[selfEnergy_SelfEnergies`FSHeavyRotatedSelfEnergy, loops_] :=
    CreateHeavyRotatedSelfEnergyFunctionName[GetField[selfEnergy], loops];

CreateFunctionName[tadpole_SelfEnergies`Tadpole, loops_] :=
    CreateTadpoleFunctionName[GetField[tadpole], loops];

CreateFunctionName[tadpole_SelfEnergies`TadpoleMassEigenstates, loops_] :=
    CreateTadpoleMassEigenstatesFunctionName[GetField[tadpole], loops];

CreateFunctionPrototype[tadpole:(SelfEnergies`Tadpole[__] | SelfEnergies`TadpoleMassEigenstates[__]), loops_] :=
    CreateFunctionName[tadpole, loops] <>
    "(" <> DeclareFieldIndices[GetField[tadpole]] <> ") const";

CreateFunctionPrototype[selfEnergy_, loops_] :=
    CreateFunctionName[selfEnergy, loops] <>
    "(" <> CreateCType[CConversion`ScalarType[CConversion`realScalarCType]] <> " p" <> DeclareFieldIndices[GetField[selfEnergy]] <> ") const";

CreateFunctionPrototypeMatrix[s_, loops_] :=
    CreateFunctionName[s, loops] <> "(double p) const";

ExpressionToStringSequentially[expr_Plus, heads_, result_String] :=
    StringJoin[(result <> " += " <> ExpressionToString[#,heads] <> ";\n")& /@ (List @@ expr)];

ExpressionToStringSequentially[expr_, heads_, result_String] :=
    result <> " = " <> ExpressionToString[expr, heads] <> ";\n";

(* decreases literal indices in SARAH couplings *)
DecreaseLiteralCouplingIndices[expr_, num_:1] :=
    Module[{DecIdxLit},
           DecIdxLit[p_[idx_Integer]]   := p[idx - num];
           DecIdxLit[p_[{idx_Integer}]] := p[{idx - num}];
           DecIdxLit[p_]                := p;
           expr /. {
               SARAH`Cp[a__][b_] :> SARAH`Cp[Sequence @@ (DecIdxLit /@ {a})][b],
               SARAH`Cp[a__]     :> SARAH`Cp[Sequence @@ (DecIdxLit /@ {a})]
           }
          ];

CreateNPointFunction[nPointFunction_, vertexRules_List, loops_] :=
    Module[{decl, expr, prototype, body, functionName},
           expr = GetExpression[nPointFunction, loops];
           If[expr === Null, Return[{"",""}]];
           functionName = CreateFunctionPrototype[nPointFunction, loops];
           type = CConversion`CreateCType[CConversion`ScalarType[CConversion`complexScalarCType]];
           prototype = type <> " " <> functionName <> ";\n";
           decl = "\n" <> type <> " CLASSNAME::" <> functionName <> "\n{\n";
           body = type <> " result;\n\n" <>
                  ExpressionToStringSequentially[
                                     DecreaseLiteralCouplingIndices[expr] /.
                                     vertexRules /.
                                     a_[List[i__]] :> a[i] /.
                                     ReplaceGhosts[FlexibleSUSY`FSEigenstates] /.
                                     C -> 1,
                                     TreeMasses`GetParticles[], "result"]  <>
                  "\nreturn result * " <> CConversion`RValueToCFormString[CConversion`oneOver16PiSqr^loops] <> ";";
           body = IndentText[WrapLines[body]];
           decl = decl <> body <> "\n}\n";
           Return[{prototype, decl}];
          ];

(* Splits an expression into a list of {sums, body}, where sums is the
   list of index sums {idx, start, stop} and body is free of sums, such
   that expr == Total[sum over sums of body]. *)
SplitSums[expr_ /; FreeQ[expr, SARAH`sum]] := {{{}, expr}};
SplitSums[expr_Plus] := Join @@ (SplitSums /@ List @@ expr);
SplitSums[SARAH`sum[idx_, start_, stop_, ex_]] :=
    {Prepend[#[[1]], {idx, start, stop}], #[[2]]}& /@ SplitSums[ex];
SplitSums[expr_Times] :=
    {Join @@ (First /@ #), Times @@ (Last /@ #)}& /@ Tuples[SplitSums /@ List @@ expr];
SplitSums[expr_] :=
    (Print["Error: cannot split the index sums of ", expr]; Quit[1]);

IsTwoLoopFunction[f_Symbol] := StringMatchQ[SymbolName[f], RegularExpression["[A-Z]f[SFVb]+"]];
IsTwoLoopFunction[_] := False;

(* Creates the C++ code that adds the contribution of one term
   {sums, body} of a 2-loop self-energy to the matrix `result'.  The
   body is linear in the loop functions, body = Sum_k c_k(gE1,gE2) f_k.
   As in SPheno, each loop function f_k is evaluated once per set of
   internal indices (instead of once per matrix element) and only if
   its coefficient matrix c_k is non-zero. *)
CreateTwoLoopSelfEnergyTerm[{sums_List, body_}, dim_Integer, heads_] :=
    Module[{lfs, coeffs, rest, loopsBegin, loopsEnd, cs, code},
           lfs = DeleteDuplicates @ Cases[body, f_[__] /; IsTwoLoopFunction[f], {0, Infinity}];
           coeffs = (body /. Thread[lfs -> #])& /@ IdentityMatrix[Length[lfs]];
           rest = body /. Thread[lfs -> 0];
           If[rest =!= 0, AppendTo[lfs, 1]; AppendTo[coeffs, rest]];
           cs = Table["c" <> ToString[k], {k, Length[lfs]}];
           loopsBegin = StringJoin[
               Module[{i = CConversion`ToValidCSymbolString[#[[1]]]},
                      "for (int " <> i <> " = " <> Parameters`ExpressionToString[#[[2]] - 1] <>
                      "; " <> i <> " <= " <> Parameters`ExpressionToString[#[[3]] - 1] <>
                      "; ++" <> i <> ") {\n"]& /@ sums];
           loopsEnd = StringJoin[Table["}\n", {Length[sums]}]];
           code =
               StringJoin[("Eigen::Matrix<std::complex<double>," <> ToString[dim] <> "," <>
                           ToString[dim] <> "> " <> # <> ";\n")& /@ cs] <>
               "for (int gE1 = 0; gE1 < " <> ToString[dim] <> "; ++gE1) {\n" <>
               IndentText["for (int gE2 = 0; gE2 < " <> ToString[dim] <> "; ++gE2) {\n" <>
                          IndentText[StringJoin[MapThread[
                              (#1 <> "(gE1,gE2) = " <> Parameters`ExpressionToString[#2, heads] <> ";\n")&,
                              {cs, coeffs}]]] <>
                          "}\n"] <>
               "}\n" <>
               StringJoin[MapThread[
                   ("if ((" <> #1 <> ".array() != 0.).any()) {\n" <>
                    IndentText["result += " <> #1 <> If[#2 === 1, "", " * " <>
                               Parameters`ExpressionToString[#2, heads]] <> ";\n"] <>
                    "}\n")&,
                   {cs, lfs}]];
           "{\n" <> IndentText[loopsBegin <> IndentText[code] <> loopsEnd] <> "}\n"
          ];

(* Creates the matrix function of a 2-loop self-energy in the mass
   eigenstate basis.  The matrix is symmetrized, (S + S^\dagger)/2,
   because SARAH's diagram list contains diagrams with the external
   legs at different vertices in one orientation only (as in SPheno). *)
CreateTwoLoopSelfEnergyMatrix[nPointFunction_, vertexRules_List] :=
    Module[{dim, expr, functionName, type, prototype, terms, body},
           dim = GetDimension[GetField[nPointFunction] /. {a_, b_}[_] :> {a, b} /. {a_, b_} :> a];
           expr = GetExpression[nPointFunction, 2];
           If[dim == 1 || expr === Null, Return[{"", ""}]];
           expr = DecreaseLiteralCouplingIndices[expr] /.
                  vertexRules /.
                  a_[List[i__]] :> a[i] /.
                  ReplaceGhosts[FlexibleSUSY`FSEigenstates] /.
                  C -> 1;
           terms = SplitSums[expr];
           functionName = CreateFunctionPrototypeMatrix[nPointFunction, 2];
           type = CConversion`CreateCType[CConversion`MatrixType[CConversion`complexScalarCType, dim, dim]];
           prototype = type <> " " <> functionName <> ";\n";
           body = type <> " result(" <> type <> "::Zero());\n\n" <>
                  StringJoin[CreateTwoLoopSelfEnergyTerm[#, dim, TreeMasses`GetParticles[]]& /@ terms] <>
                  "\nreturn 0.5 * (result + result.adjoint()) * " <>
                  CConversion`RValueToCFormString[CConversion`oneOver16PiSqr^2] <> ";\n";
           { prototype, "\n" <> type <> " CLASSNAME::" <> functionName <> "\n{\n" <>
                        IndentText[WrapLines[body]] <> "}\n" }
          ];

CreateNPointFunctionMatrix[(SelfEnergies`Tadpole | SelfEnergies`TadpoleMassEigenstates)[__], _] := { "", "" };

(* The 2-loop expressions are not symmetric in the external indices
   (SARAH's diagram list contains diagrams with the external legs at
   different vertices in one orientation only), so the off-diagonal
   elements are averaged over both orientations, as in SPheno. *)
FillHermitianSelfEnergyMatrix[nPointFunction_, sym_String, loops_] :=
    Module[{field = GetField[nPointFunction] /. {f1_, f2_}[_] :> {f1, f2}, dim1, dim2, name, element},
           dim1 = GetDimension[field[[1]]];
           dim2 = GetDimension[field[[2]]];
           name = CreateFunctionName[nPointFunction, loops];
           element = If[loops > 1,
                        "i == k ? " <> name <> "(p, i, i) : 0.5*(" <>
                        name <> "(p, i, k) + std::conj(" <> name <> "(p, k, i)))",
                        name <> "(p, i, k)"];
           "\
for (int i = 0; i < " <> ToString[dim1] <> "; i++) {
   for (int k = i; k < " <> ToString[dim2] <> "; k++) {
      " <> sym <> "(i, k) = " <> element <> ";
   }
}

Hermitianize(" <> sym <> ");
"
          ];

FillGeneralSelfEnergyFunction[nPointFunction_, sym_String, loops_] :=
    Module[{field = GetField[nPointFunction] /. {f1_, f2_}[_] :> {f1, f2}, dim1, dim2, name},
           dim1 = GetDimension[field[[1]]];
           dim2 = GetDimension[field[[2]]];
           name = CreateFunctionName[nPointFunction, loops];
           "\
for (int i = 0; i < " <> ToString[dim1] <> "; i++) {
   for (int k = 0; k < " <> ToString[dim2] <> "; k++) {
      " <> sym <> "(i, k) = " <> name <> "(p, i, k);
   }
}
"
          ];

FillSelfEnergyMatrix[nPointFunction_, sym_String, loops_] :=
    Module[{particle = GetField[nPointFunction] /. {f1_, f2_}[_] :> {f1, f2}},
           Which[(IsScalar[particle[[1]]] || IsVector[particle[[1]]]) && SelfEnergyIsSymmetric[particle[[1]]],
                 FillHermitianSelfEnergyMatrix[nPointFunction, sym, loops],
                 True,
                 FillGeneralSelfEnergyFunction[nPointFunction, sym, loops]
                ]
          ];

CreateNPointFunctionMatrix[nPointFunction_, loops_] :=
    Module[{dim, functionName, type, prototype, def},
           dim = GetDimension[GetField[nPointFunction] /. {a_, b_}[_] :> {a, b} /. {a_, b_} :> a ];
           If[dim == 1, Return[{ "", "" }]];
           If[GetExpression[nPointFunction, loops] === Null, Return[{"",""}]];
           functionName = CreateFunctionPrototypeMatrix[nPointFunction, loops];
           type = CConversion`CreateCType[CConversion`MatrixType[CConversion`complexScalarCType, dim, dim]];
           prototype = type <> " " <> functionName <> ";\n";
           def = "
" <> type <> " CLASSNAME::" <> functionName <> "
{
   " <> type <> " self_energy;

" <> IndentText[FillSelfEnergyMatrix[nPointFunction, "self_energy", loops]] <> "
   return self_energy;
}
";
           { prototype, def }
          ];

CreateNPointFunctions[nPointFunctions_List, vertexRules_List] :=
    Module[{prototypes = "", defs = "", vertexFunctionNames = {}, prototype, def,
            relevantVertexRules, derivatives, pSq},
           (* create coupling functions for all vertices in the list *)
           Print["Converting vertex functions ..."];
           (* extract vertex rules needed for the given nPointFunctions *)
           relevantVertexRules = Cases[vertexRules, r:(Rule[a_,b_] /; !FreeQ[nPointFunctions,a]) :> r];
           {prototypes, defs, vertexFunctionNames} = CreateVertexExpressions[relevantVertexRules];
           (* creating n-point functions *)
           Print["Converting self energies ..."];
           Utils`StartProgressBar[Dynamic[k], Length[nPointFunctions]];
           For[k = 1, k <= Length[nPointFunctions], k++,
               For[loops = 1, loops <= NumberOfLoops[nPointFunctions[[k]]], loops++,
                   Utils`UpdateProgressBar[k, Length[nPointFunctions]];
                   If[loops == 2 && (FlexibleSUSY`UseHiggs2LoopSM === True || FlexibleSUSY`UseHiggs2LoopMSSM === True || FlexibleSUSY`UseHiggs2LoopNMSSM === True), Continue[]];
                   {prototype,def} = CreateNPointFunction[nPointFunctions[[k]], vertexFunctionNames, loops];
                   prototypes = prototypes <> prototype;
                   defs = defs <> def;
                   {prototype,def} = If[loops == 2 && Head[nPointFunctions[[k]]] === SelfEnergies`FSSelfEnergyMassEigenstates,
                                        CreateTwoLoopSelfEnergyMatrix[nPointFunctions[[k]], vertexFunctionNames],
                                        CreateNPointFunctionMatrix[nPointFunctions[[k]], loops]];
                   prototypes = prototypes <> prototype;
                   defs = defs <> def;
                  ];
           ];
           (* create derivatives of Higgs boson self-energies w.r.t. p^2 *)
           If[ValueQ[SARAH`HiggsBoson],
              derivatives = Cases[nPointFunctions, FSSelfEnergy[{SARAH`HiggsBoson, SARAH`HiggsBoson} | {SARAH`HiggsBoson[__], SARAH`HiggsBoson[__]}, ___]];

              (* SARAH`sum has Attribute Constant because why not!? *)
              ClearAttributes[SARAH`sum, Constant];
              derivatives = (D[#, pSq]& /@ (derivatives /. p^2->pSq)) /. pSq -> p^2;
              SetAttributes[SARAH`sum, Constant];

              Switch[Length[derivatives],
                     0, Print["Error: no Higgs boson self-energy found."],
                     1, For[loops = 1, loops <= NumberOfLoops[First[derivatives]], loops++,
                           {prototype, def} = CreateNPointFunction[First[derivatives], vertexFunctionNames, loops];
                           prototypes = prototypes <> prototype;
                           defs = defs <> def;
                           {prototype, def} = CreateNPointFunctionMatrix[First[derivatives], loops];
                           prototypes = prototypes <> prototype;
                           defs = defs <> def;
                        ],
                     _, Print["Error: multiple Higgs boson self-energies found."]
              ];
           ];
           Utils`StopProgressBar[Length[nPointFunctions]];
           {prototypes, defs}
          ];

FillArrayWithLoopTadpoles[loopLevel_, higgsAndIdx_List, arrayName_String, sign_String:"-", struct_String:""] :=
    Module[{body = "", v, field, idx, head, functionName, modelSpecifiTadpoles, isRotated, model = struct},
           modelSpecifiTadpoles = FlexibleSUSY`UseHiggs2LoopSM === True || FlexibleSUSY`UseHiggs2LoopMSSM === True || FlexibleSUSY`UseHiggs2LoopNMSSM === True;
           (* auto-generated 2-loop tadpoles are calculated in the Landau gauge *)
           If[loopLevel >= 2 && !modelSpecifiTadpoles && higgsAndIdx =!= {},
              body = CreateLandauGaugeModel[If[struct === "", "*this", StringDrop[struct, -1]]];
              model = LandauGaugeModelName <> ".";
             ];
           (* auto-generated 2-loop tadpoles of multiplets are calculated
              in the mass eigenstate basis and must be rotated to the
              gauge eigenstate basis *)
           isRotated[f_] := loopLevel >= 2 && !modelSpecifiTadpoles && TreeMasses`GetDimension[f] > 1;
           body = body <> StringJoin[RotateTadpolesToGaugeEigenstates[#, loopLevel, model]& /@
                                     Select[DeleteDuplicates[higgsAndIdx[[All,1]]], isRotated]];
           For[v = 1, v <= Length[higgsAndIdx], v++,
               field = higgsAndIdx[[v,1]];
               idx = higgsAndIdx[[v,2]];
               head = CConversion`ToValidCSymbolString[higgsAndIdx[[v,3]]];
               functionName =
	          If[loopLevel < 2 || modelSpecifiTadpoles,
		     CreateTadpoleFunctionName[field, loopLevel],
		     CreateTadpoleMassEigenstatesFunctionName[field, loopLevel]
		  ];
               If[isRotated[field],
                  body = body <> arrayName <> "[" <> ToString[v-1] <> "] " <> sign <> "= " <>
                         head <> "(" <> CreateRotatedTadpoleName[field, loopLevel] <>
                         "(" <> ToString[idx - 1] <> "));\n";
                  Continue[];
                 ];
               If[TreeMasses`GetDimension[field] == 1,
                  body = body <> arrayName <> "[" <> ToString[v-1] <> "] " <> sign <> "= " <>
                         head <> "(" <> model <> functionName <> "());\n";
                  ,
                  body = body <> arrayName <> "[" <> ToString[v-1] <> "] " <> sign <> "= " <>
                         head <> "(" <> model <> functionName <>
                         "(" <> ToString[idx - 1] <> "));\n";
                 ];
              ];
           body
          ];

LandauGaugeModelName = "model_landau_gauge";

(* Creates a copy of the model, where the tree-level masses and
   mixings are calculated in the Landau gauge.  The auto-generated
   2-loop tadpoles and self-energies must be evaluated with this copy,
   because the underlying SARAH diagrams are derived in the Landau
   gauge. *)
CreateLandauGaugeModel[model_String:"*this"] :=
    "const " <> FlexibleSUSY`FSModelName <> "_mass_eigenstates_landau_gauge " <>
    LandauGaugeModelName <> "(" <> model <> ");\n";

CreateRotatedTadpoleName[field_, loopLevel_] :=
    "tadpole_" <> ToString[loopLevel] <> "l_" <> CConversion`ToValidCSymbolString[field];

(* Creates a vector with the tadpoles of the multiplet field in the
   gauge eigenstate basis from the tadpoles in the mass eigenstate
   basis.  With field_i = Z_ij field^0_j one has

     T^0_j = dV/d(field^0_j) = Z_ij T_i
 *)
RotateTadpolesToGaugeEigenstates[field_, loopLevel_, struct_String] :=
    Module[{dimStr = ToString[TreeMasses`GetDimension[field]],
            name = CreateRotatedTadpoleName[field, loopLevel],
            functionName = CreateTadpoleMassEigenstatesFunctionName[field, loopLevel],
            Z = struct <> "get_" <> CConversion`ToValidCSymbolString[FindMixingMatrixSymbolFor[field]] <> "()",
            vectorType},
           vectorType = "Eigen::Matrix<std::complex<double>," <> dimStr <> ",1>";
           vectorType <> " " <> name <> "_mass_eigenstates;\n" <>
           "for (int i = 0; i < " <> dimStr <> "; i++) {\n" <>
           IndentText[name <> "_mass_eigenstates(i) = " <> struct <> functionName <> "(i);\n"] <>
           "}\n" <>
           "// rotate from the mass to the gauge eigenstate basis\n" <>
           "const " <> vectorType <> " " <> name <> "(" <> Z <>
           ".transpose().cast<std::complex<double>>() * " <> name <> "_mass_eigenstates);\n"
          ];

FillArrayWithTwoLoopTadpoles[higgsBoson_, arrayName_String, sign_String:"-", struct_String:""] :=
    Module[{body, v, field, functionName, dim, dimStr},
           functionName = CreateTadpoleFunctionName[higgsBoson,2];
           dim = GetDimension[higgsBoson];
           dimStr = ToString[dim];
           body = "const auto tadpole_2l(" <> struct <> functionName <> "());\n";
           For[v = 1, v <= dim, v++,
               body = body <> arrayName <> "[" <> ToString[v-1] <> "] " <> sign <> "= " <>
                      "tadpole_2l(" <> ToString[v-1] <> ");\n";
              ];
           body
          ];

DivideTadpoleByVEV[higgsAndVEV_List, arrayName_String] :=
    Module[{body = "", v, vev},
           For[v = 1, v <= Length[higgsAndVEV], v++,
               vev = higgsAndVEV[[v,3]] higgsAndVEV[[v,4]];
               If[vev === 0,
                  body = body <> arrayName <> "[" <> ToString[v-1] <> "] = 0.;\n";,
                  vev = CConversion`RValueToCFormString[vev];
                  body = body <> arrayName <> "[" <> ToString[v-1] <> "] /= " <> vev <> ";\n";
                 ];
              ];
           body
          ];

AssertFieldDimension[field_, dim_, model_] :=
    Block[{fieldDim},
          fieldDim = GetDimension[field];
          If[fieldDim =!= dim,
             Print["Error: Cannot use ", model, " two-loop routines for ",
                   field, " (multiplet size ", fieldDim, ").  Multiplet size ",
                   dim, " required!"];
             Quit[1];
            ];
         ];

GetTwoLoopTadpoleCorrections[model_String /; model === "MSSM"] :=
    Module[{g3Str, mtStr, mbStr, mtauStr,
            mTop, mBot, mTau,
            vev2Str, tanbStr, muStr, m3Str, mAStr},
           AssertFieldDimension[SARAH`HiggsBoson, 2, model];
           mTop    = TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]];
           mBot    = TreeMasses`GetMass[TreeMasses`GetDownQuark[3,True]];
           mTau    = TreeMasses`GetMass[TreeMasses`GetDownLepton[3,True]];
           mtStr   = CConversion`RValueToCFormString[mTop];
           mbStr   = CConversion`RValueToCFormString[mBot];
           mtauStr = CConversion`RValueToCFormString[mTau];
           g3Str   = CConversion`RValueToCFormString[SARAH`strongCoupling];
           vev2Str = CConversion`RValueToCFormString[SARAH`VEVSM1^2 + SARAH`VEVSM2^2];
           tanbStr = CConversion`RValueToCFormString[SARAH`VEVSM2 / SARAH`VEVSM1];
           muStr   = CConversion`RValueToCFormString[-Parameters`GetEffectiveMu[]];
           m3Str   = CConversion`RValueToCFormString[FlexibleSUSY`M[SARAH`Gluino]];
           mAStr   = TreeMasses`CallPseudoscalarHiggsMassGetterFunction[] <> "(0)";
"\
using namespace flexiblesusy::mssm_twoloophiggs;

// calculate 3rd generation sfermion masses and mixing angles
double mst_1, mst_2, theta_t;
double msb_1, msb_2, theta_b;
double mstau_1, mstau_2, theta_tau;
double msnu_1, msnu_2, theta_nu;

" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`TopSquark, "mst_1", "mst_2", "theta_t"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`BottomSquark, "msb_1", "msb_2", "theta_b"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`Selectron, "mstau_1", "mstau_2", "theta_tau"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`Sneutrino, "msnu_1", "msnu_2", "theta_nu"] <>
";

const double mst1sq = Sqr(mst_1), mst2sq = Sqr(mst_2);
const double msb1sq = Sqr(msb_1), msb2sq = Sqr(msb_2);
const double mstau1sq = Sqr(mstau_1), mstau2sq = Sqr(mstau_2);
const double msnusq = Sqr(msnu_2);
const double sxt = Sin(theta_t), cxt = Cos(theta_t);
const double sxb = Sin(theta_b), cxb = Cos(theta_b);
const double sintau = Sin(theta_tau), costau = Cos(theta_tau);
const double gs = " <> g3Str <> ";
const double rmtsq = Sqr(" <> mtStr <> ");
const double scalesq = Sqr(get_scale());
const double vev2 = " <> vev2Str <> ";
const double tanb = " <> tanbStr <> ";
const double amu = Re(" <> muStr <> ");
const double mg = " <> m3Str <> ";
const double mAsq = Sqr(" <> mAStr <> ");
const double cotbeta = 1.0 / tanb;
const double rmbsq = Sqr(" <> mbStr <> ");
const double rmtausq = Sqr(" <> mtauStr <> ");

" <> GetTadpoleVectorCType[2] <> " tadpole_2l(" <> GetTadpoleVectorCType[2] <> "::Zero());

if (HIGGS_2LOOP_CORRECTION_AT_AS) {
   tadpole_2l += tadpole_higgs_2loop_at_as_mssm(
      rmtsq, mg, mst1sq, mst2sq, sxt, cxt, scalesq,
      amu, tanb, vev2, gs);
}

if (HIGGS_2LOOP_CORRECTION_AT_AT) {
   tadpole_2l += tadpole_higgs_2loop_at_at_mssm(
      rmtsq, rmbsq, mAsq, mst1sq, mst2sq, msb1sq, msb2sq,
      sxt, cxt, sxb, cxb, scalesq, amu, tanb, vev2);
}

if (HIGGS_2LOOP_CORRECTION_AB_AS) {
   tadpole_2l += tadpole_higgs_2loop_ab_as_mssm(
      rmbsq, mg, msb1sq, msb2sq, sxb, cxb, scalesq,
      amu, cotbeta, vev2, gs);
}

if (HIGGS_2LOOP_CORRECTION_ATAU_ATAU) {
   tadpole_2l += tadpole_higgs_2loop_atau_atau_mssm(
      rmtausq, mAsq, msnusq, mstau1sq, mstau2sq, sintau,
      costau, scalesq, amu, tanb, vev2);
}

tadpole_2l(0) *= " <> CConversion`ToValidCSymbolString[SARAH`VEVSM1] <> ";
tadpole_2l(1) *= " <> CConversion`ToValidCSymbolString[SARAH`VEVSM2] <> ";

return tadpole_2l;"
          ];

GetTwoLoopTadpoleCorrections[model_String /; model === "NMSSM"] :=
    Module[{mTop, mBot, mTau,
            g3Str, mtStr, mbStr, mtauStr, lambdaStr,
            vev2Str, svevStr, tanbStr, muStr, m3Str, mA2Str},
           AssertFieldDimension[SARAH`HiggsBoson, 3, model];
           mTop    = TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]];
           mBot    = TreeMasses`GetMass[TreeMasses`GetDownQuark[3,True]];
           mTau    = TreeMasses`GetMass[TreeMasses`GetDownLepton[3,True]];
           mtStr   = CConversion`RValueToCFormString[mTop];
           mbStr   = CConversion`RValueToCFormString[mBot];
           mtauStr = CConversion`RValueToCFormString[mTau];
           g3Str   = CConversion`RValueToCFormString[SARAH`strongCoupling];
           vev2Str = CConversion`RValueToCFormString[SARAH`VEVSM1^2 + SARAH`VEVSM2^2];
           tanbStr = CConversion`RValueToCFormString[SARAH`VEVSM2 / SARAH`VEVSM1];
           muStr   = CConversion`RValueToCFormString[-Parameters`GetEffectiveMu[]];
           m3Str   = CConversion`RValueToCFormString[FlexibleSUSY`M[SARAH`Gluino]];
           mA2Str  = CConversion`RValueToCFormString[Parameters`GetEffectiveMASqr[]];
           svevStr = CConversion`RValueToCFormString[Parameters`GetParameterFromDescription["Singlet-VEV"]];
           lambdaStr = CConversion`RValueToCFormString[Parameters`GetParameterFromDescription["Singlet-Higgs-Interaction"]];
"\
using namespace flexiblesusy::mssm_twoloophiggs;
using namespace flexiblesusy::nmssm_twoloophiggs;

// calculate 3rd generation sfermion masses and mixing angles
double mst_1, mst_2, theta_t;
double msb_1, msb_2, theta_b;
double mstau_1, mstau_2, theta_tau;
double msnu_1, msnu_2, theta_nu;

" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`TopSquark, "mst_1", "mst_2", "theta_t"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`BottomSquark, "msb_1", "msb_2", "theta_b"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`Selectron, "mstau_1", "mstau_2", "theta_tau"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`Sneutrino, "msnu_1", "msnu_2", "theta_nu"] <>
";

const double mst1sq = Sqr(mst_1), mst2sq = Sqr(mst_2);
const double msb1sq = Sqr(msb_1), msb2sq = Sqr(msb_2);
const double mstau1sq = Sqr(mstau_1), mstau2sq = Sqr(mstau_2);
const double msnusq = Sqr(msnu_2);
const double sxt = Sin(theta_t), cxt = Cos(theta_t);
const double sxb = Sin(theta_b), cxb = Cos(theta_b);
const double sintau = Sin(theta_tau), costau = Cos(theta_tau);
const double gs = " <> g3Str <> ";
const double rmtsq = Sqr(" <> mtStr <> ");
const double scalesq = Sqr(get_scale());
const double vev2 = " <> vev2Str <> ";
const double tanb = " <> tanbStr <> ";
const double amu = Re(" <> muStr <> ");
const double mg = " <> m3Str <> ";
const double mAsq = " <> mA2Str <> ";
const double cotbeta = 1.0 / tanb;
const double rmbsq = Sqr(" <> mbStr <> ");
const double rmtausq = Sqr(" <> mtauStr <> ");
const double lam = Re(" <> lambdaStr <> ");
const double svev = -amu / lam; // vS/sqrt(2) with its sign, as amu = -EffectiveMu

" <> GetTadpoleVectorCType[3] <> " tadpole_2l(" <> GetTadpoleVectorCType[3] <> "::Zero());

if (HIGGS_2LOOP_CORRECTION_AT_AS) {
   tadpole_2l += tadpole_higgs_2loop_at_as_nmssm(
      rmtsq, mg, mst1sq, mst2sq, sxt, cxt, scalesq,
      amu, tanb, vev2, gs, svev);
}

if (HIGGS_2LOOP_CORRECTION_AT_AT) {
   tadpole_2l.head<2>() += tadpole_higgs_2loop_at_at_mssm(
      rmtsq, rmbsq, mAsq, mst1sq, mst2sq, msb1sq, msb2sq,
      sxt, cxt, sxb, cxb, scalesq, amu, tanb, vev2);
}

if (HIGGS_2LOOP_CORRECTION_AB_AS) {
   tadpole_2l += tadpole_higgs_2loop_ab_as_nmssm(
      rmbsq, mg, msb1sq, msb2sq, sxb, cxb, scalesq,
      amu, cotbeta, vev2, gs, svev);
}

if (HIGGS_2LOOP_CORRECTION_ATAU_ATAU) {
   tadpole_2l.head<2>() += tadpole_higgs_2loop_atau_atau_mssm(
      rmtausq, mAsq, msnusq, mstau1sq, mstau2sq, sintau,
      costau, scalesq, amu, tanb, vev2);
}

tadpole_2l(0) *= " <> CConversion`ToValidCSymbolString[SARAH`VEVSM1] <> ";
tadpole_2l(1) *= " <> CConversion`ToValidCSymbolString[SARAH`VEVSM2] <> ";
tadpole_2l(2) *= " <>  svevStr <> ";

return tadpole_2l;"
          ];

GetTwoLoopTadpoleCorrections[model_] :=
    Module[{},
           Print["Error: two-loop tadpoles for ", model, " not available"];
           ""
          ];

GetTadpoleVectorType[dim_] :=
    CConversion`VectorType[CConversion`realScalarCType, dim];

GetTadpoleVectorCType[dim_] :=
    CConversion`CreateCType[GetTadpoleVectorType[dim]];

CreateTwoLoopTadpoles[higgsBoson_, model_String] :=
    Module[{prototype, function, functionName, dim, dimStr, cType},
           dim = GetDimension[higgsBoson];
           dimStr = ToString[dim];
           functionName = CreateTadpoleFunctionName[higgsBoson,2];
           cType = GetTadpoleVectorCType[dim];
           prototype = cType <> " " <> functionName <> "() const;\n";
           body = GetTwoLoopTadpoleCorrections[model];
           function = cType <> " CLASSNAME::" <> functionName <> "() const\n{\n" <>
                      IndentText[body] <> "\n}\n";
           Return[{prototype, function}];
          ];

CreateTwoLoopTadpolesMSSM[higgsBoson_] :=
    CreateTwoLoopTadpoles[higgsBoson, "MSSM"];

CreateTwoLoopTadpolesNMSSM[higgsBoson_] :=
    CreateTwoLoopTadpoles[higgsBoson, "NMSSM"];

GetNLoopSelfEnergyCorrections[particle_ /; particle === {SARAH`HiggsBoson, SARAH`HiggsBoson},
                              model_String /; model === "SM", 2] :=
    Module[{mtStr, ytStr, mbStr, ybStr, mtauStr, ytauStr, g3Str},
           AssertFieldDimension[SARAH`HiggsBoson, 1, model];
           mtStr   = CConversion`RValueToCFormString[TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]]];
           ytStr   = CConversion`RValueToCFormString[Parameters`GetThirdGeneration[SARAH`UpYukawa]];
           mbStr   = CConversion`RValueToCFormString[TreeMasses`GetMass[TreeMasses`GetDownQuark[3,True]]];
           ybStr   = CConversion`RValueToCFormString[Parameters`GetThirdGeneration[SARAH`DownYukawa]];
           mtauStr = CConversion`RValueToCFormString[TreeMasses`GetMass[TreeMasses`GetDownLepton[3,True]]];
           ytauStr = CConversion`RValueToCFormString[Parameters`GetThirdGeneration[SARAH`ElectronYukawa]];
           g3Str   = CConversion`RValueToCFormString[SARAH`strongCoupling];
"\
using namespace flexiblesusy::sm_twoloophiggs;

const double p2 = Sqr(p);
const double mb = " <> mbStr <> ";
const double mt = " <> mtStr <> ";
const double mtau = " <> mtauStr <> ";
const double yb = " <> ybStr <> ";
const double yt = " <> ytStr <> ";
const double ytau = " <> ytauStr <> ";
const double gs = " <> g3Str <> ";
const double scale = get_scale();
double self_energy = 0.;

if (HIGGS_2LOOP_CORRECTION_AT_AT) {
   self_energy -= delta_mh_2loop_at_at_sm(p2, scale, mt, yt, mb);
}

if (HIGGS_2LOOP_CORRECTION_AT_AS) {
   self_energy -= delta_mh_2loop_at_as_sm(p2, scale, mt, yt, gs);
}

if (HIGGS_2LOOP_CORRECTION_AB_AS) {
   self_energy -= delta_mh_2loop_ab_as_sm(p2, scale, mb, yb, gs);
}

if (HIGGS_2LOOP_CORRECTION_ATAU_ATAU) {
   self_energy -= delta_mh_2loop_atau_atau_sm(p2, scale, mtau, ytau);
}

return self_energy;"
          ];

GetNLoopSelfEnergyCorrections[particle_ /; particle === {SARAH`HiggsBoson, SARAH`HiggsBoson},
                              model_String /; model === "SM", 3] :=
    Module[{mTop, mtStr, yt, ytStr, g3Str, mHiggs, mhStr},
           AssertFieldDimension[SARAH`HiggsBoson, 1, model];
           mTop    = TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]];
           mtStr   = CConversion`RValueToCFormString[mTop];
           yt      = Parameters`GetThirdGeneration[SARAH`UpYukawa];
           ytStr   = CConversion`RValueToCFormString[yt];
           g3Str   = CConversion`RValueToCFormString[SARAH`strongCoupling];
           mHiggs  = TreeMasses`GetMass[particle[[1]]];
           mhStr   = CConversion`RValueToCFormString[mHiggs];
"\
using namespace flexiblesusy::sm_threeloophiggs;

const double mt = " <> mtStr <> ";
const double yt = " <> ytStr <> ";
const double gs = " <> g3Str <> ";
const double mh = " <> mhStr <> ";
const double scale = get_scale();
double self_energy = 0.;

if (HIGGS_3LOOP_CORRECTION_AT_AT_AT) {
   self_energy -= delta_mh_3loop_at_at_at_sm(scale, mt, yt, mh);
}

if (HIGGS_3LOOP_CORRECTION_AT_AT_AS) {
   self_energy -= delta_mh_3loop_at_at_as_sm(scale, mt, yt, gs);
}

if (HIGGS_3LOOP_CORRECTION_AT_AS_AS) {
   self_energy -= delta_mh_3loop_at_as_as_sm(scale, mt, yt, gs);
}

return self_energy;"
          ];

GetNLoopSelfEnergyCorrections[particle_ /; particle === {SARAH`HiggsBoson, SARAH`HiggsBoson},
                              model_String /; model === "SM", 4] :=
    Module[{mTop, mtStr, yt, ytStr, g3Str, mHiggs, mhStr},
           AssertFieldDimension[SARAH`HiggsBoson, 1, model];
           mTop    = TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]];
           mtStr   = CConversion`RValueToCFormString[mTop];
           yt      = Parameters`GetThirdGeneration[SARAH`UpYukawa];
           ytStr   = CConversion`RValueToCFormString[yt];
           g3Str   = CConversion`RValueToCFormString[SARAH`strongCoupling];
           mHiggs  = TreeMasses`GetMass[particle[[1]]];
           mhStr   = CConversion`RValueToCFormString[mHiggs];
"\
using namespace flexiblesusy::sm_fourloophiggs;

const double mt = " <> mtStr <> ";
const double yt = " <> ytStr <> ";
const double gs = " <> g3Str <> ";
const double scale = get_scale();
double self_energy = 0.;

if (HIGGS_4LOOP_CORRECTION_AT_AS_AS_AS) {
   self_energy -= delta_mh_4loop_at_as_as_as_sm(scale, mt, yt, gs);
}

return self_energy;"
          ];

GetNLoopSelfEnergyCorrections[particle_ /; particle === {SARAH`HiggsBoson, SARAH`HiggsBoson},
                              model_String /; model === "Split", 3] :=
    Module[{mTop, mGluino, mtStr, mgStr, yt, ytStr, g3Str},
           AssertFieldDimension[SARAH`HiggsBoson, 1, model];
           mTop    = TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]];
           mtStr   = CConversion`RValueToCFormString[mTop];
           mGluino = TreeMasses`GetMass[Parameters`GetParticleFromDescription["Gluino"]];
           mgStr   = CConversion`RValueToCFormString[mGluino];
           yt      = Parameters`GetThirdGeneration[SARAH`UpYukawa];
           ytStr   = CConversion`RValueToCFormString[yt];
           g3Str   = CConversion`RValueToCFormString[SARAH`strongCoupling];
"\
using namespace flexiblesusy::splitmssm_threeloophiggs;

const double mt = " <> mtStr <> ";
const double mg = " <> mgStr <> ";
const double yt = " <> ytStr <> ";
const double gs = " <> g3Str <> ";
const double scale = get_scale();
double self_energy = 0.;

if (HIGGS_3LOOP_CORRECTION_AT_AS_AS) {
   self_energy -= delta_mh_3loop_gluino_split(scale, mt, yt, gs, mg);
}

return self_energy;"
          ];

GetNLoopSelfEnergyCorrections[particle_ /; particle === {SARAH`HiggsBoson, SARAH`HiggsBoson},
                              model_String /; model === "MSSM", 2] :=
    Module[{g3Str, mtStr, mbStr, mtauStr,
            mTop, mBot, mTau,
            vev2Str, vuStr, vdStr, tanbStr, muStr, m3Str, mAStr},
           AssertFieldDimension[SARAH`HiggsBoson, 2, model];
           mTop    = TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]];
           mBot    = TreeMasses`GetMass[TreeMasses`GetDownQuark[3,True]];
           mTau    = TreeMasses`GetMass[TreeMasses`GetDownLepton[3,True]];
           mtStr   = CConversion`RValueToCFormString[mTop];
           mbStr   = CConversion`RValueToCFormString[mBot];
           mtauStr = CConversion`RValueToCFormString[mTau];
           g3Str   = CConversion`RValueToCFormString[SARAH`strongCoupling];
           vev2Str = CConversion`RValueToCFormString[SARAH`VEVSM1^2 + SARAH`VEVSM2^2];
           vdStr   = CConversion`RValueToCFormString[SARAH`VEVSM1];
           vuStr   = CConversion`RValueToCFormString[SARAH`VEVSM2];
           tanbStr = CConversion`RValueToCFormString[SARAH`VEVSM2 / SARAH`VEVSM1];
           muStr   = CConversion`RValueToCFormString[-Parameters`GetEffectiveMu[]];
           m3Str   = CConversion`RValueToCFormString[FlexibleSUSY`M[SARAH`Gluino]];
           mAStr   = TreeMasses`CallPseudoscalarHiggsMassGetterFunction[] <> "(0)";
"\
using namespace flexiblesusy::mssm_twoloophiggs;

// calculate 3rd generation sfermion masses and mixing angles
double mst_1, mst_2, theta_t;
double msb_1, msb_2, theta_b;
double mstau_1, mstau_2, theta_tau;
double msnu_1, msnu_2, theta_nu;

" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`TopSquark, "mst_1", "mst_2", "theta_t"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`BottomSquark, "msb_1", "msb_2", "theta_b"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`Selectron, "mstau_1", "mstau_2", "theta_tau"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`Sneutrino, "msnu_1", "msnu_2", "theta_nu"] <>
";

const double mst1sq = Sqr(mst_1), mst2sq = Sqr(mst_2);
const double msb1sq = Sqr(msb_1), msb2sq = Sqr(msb_2);
const double mstau1sq = Sqr(mstau_1), mstau2sq = Sqr(mstau_2);
const double msnusq = Sqr(msnu_2);
const double sxt = Sin(theta_t), cxt = Cos(theta_t);
const double sxb = Sin(theta_b), cxb = Cos(theta_b);
const double sintau = Sin(theta_tau), costau = Cos(theta_tau);
const double gs = " <> g3Str <> ";
const double rmtsq = Sqr(" <> mtStr <> ");
const double scalesq = Sqr(get_scale());
const double vev2 = " <> vev2Str <> ";
const double tanb = " <> tanbStr <> ";
const double amu = Re(" <> muStr <> ");
const double mg = " <> m3Str <> ";
const double mAsq = Sqr(" <> mAStr <> ");
const double cotbeta = 1.0 / tanb;
const double rmbsq = Sqr(" <> mbStr <> ");
const double rmtausq = Sqr(" <> mtauStr <> ");

" <> CConversion`CreateCType[TreeMasses`GetMassMatrixType[SARAH`HiggsBoson]] <> " self_energy_2l(" <> CConversion`CreateCType[TreeMasses`GetMassMatrixType[SARAH`HiggsBoson]] <> "::Zero());

if (HIGGS_2LOOP_CORRECTION_AT_AS) {
   self_energy_2l += self_energy_higgs_2loop_at_as_mssm(
      rmtsq, mg, mst1sq, mst2sq, sxt, cxt, scalesq, amu,
      tanb, vev2, gs);
}

if (HIGGS_2LOOP_CORRECTION_AB_AS) {
   self_energy_2l += self_energy_higgs_2loop_ab_as_mssm(
      rmbsq, mg, msb1sq, msb2sq, sxb, cxb, scalesq, amu,
      cotbeta, vev2, gs);
}

if (HIGGS_2LOOP_CORRECTION_AT_AT) {
   self_energy_2l += self_energy_higgs_2loop_at_at_mssm(
      rmtsq, rmbsq, mAsq, mst1sq, mst2sq, msb1sq, msb2sq,
      sxt, cxt, sxb, cxb, scalesq, amu, tanb, vev2);
}

if (HIGGS_2LOOP_CORRECTION_ATAU_ATAU) {
   self_energy_2l += self_energy_higgs_2loop_atau_atau_mssm(
      rmtausq, mAsq, msnusq, mstau1sq, mstau2sq, sintau,
      costau, scalesq, amu, tanb, vev2);
}

return self_energy_2l;"
          ];

GetNLoopSelfEnergyCorrections[particle_ /; particle === {SARAH`PseudoScalar, SARAH`PseudoScalar},
                              model_String /; model === "MSSM", 2] :=
    Module[{g3Str, mtStr, mbStr, mtauStr,
            mTop, mBot, mTau,
            vev2Str, vuStr, vdStr, tanbStr, muStr, m3Str, mAStr},
           AssertFieldDimension[SARAH`PseudoScalar, 2, model];
           mTop    = TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]];
           mBot    = TreeMasses`GetMass[TreeMasses`GetDownQuark[3,True]];
           mTau    = TreeMasses`GetMass[TreeMasses`GetDownLepton[3,True]];
           mtStr   = CConversion`RValueToCFormString[mTop];
           mbStr   = CConversion`RValueToCFormString[mBot];
           mtauStr = CConversion`RValueToCFormString[mTau];
           g3Str   = CConversion`RValueToCFormString[SARAH`strongCoupling];
           vev2Str = CConversion`RValueToCFormString[SARAH`VEVSM1^2 + SARAH`VEVSM2^2];
           vdStr   = CConversion`RValueToCFormString[SARAH`VEVSM1];
           vuStr   = CConversion`RValueToCFormString[SARAH`VEVSM2];
           tanbStr = CConversion`RValueToCFormString[SARAH`VEVSM2 / SARAH`VEVSM1];
           muStr   = CConversion`RValueToCFormString[-Parameters`GetEffectiveMu[]];
           m3Str   = CConversion`RValueToCFormString[FlexibleSUSY`M[SARAH`Gluino]];
           mAStr   = TreeMasses`CallPseudoscalarHiggsMassGetterFunction[] <> "(0)";
"\
using namespace flexiblesusy::mssm_twoloophiggs;

// calculate 3rd generation sfermion masses and mixing angles
double mst_1, mst_2, theta_t;
double msb_1, msb_2, theta_b;
double mstau_1, mstau_2, theta_tau;
double msnu_1, msnu_2, theta_nu;

" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`TopSquark, "mst_1", "mst_2", "theta_t"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`BottomSquark, "msb_1", "msb_2", "theta_b"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`Selectron, "mstau_1", "mstau_2", "theta_tau"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`Sneutrino, "msnu_1", "msnu_2", "theta_nu"] <>
";

const double mst1sq = Sqr(mst_1), mst2sq = Sqr(mst_2);
const double msb1sq = Sqr(msb_1), msb2sq = Sqr(msb_2);
const double mstau1sq = Sqr(mstau_1), mstau2sq = Sqr(mstau_2);
const double msnusq = Sqr(msnu_2);
const double sxt = Sin(theta_t), cxt = Cos(theta_t);
const double sxb = Sin(theta_b), cxb = Cos(theta_b);
const double sintau = Sin(theta_tau), costau = Cos(theta_tau);
const double gs = " <> g3Str <> ";
const double rmtsq = Sqr(" <> mtStr <> ");
const double scalesq = Sqr(get_scale());
const double vev2 = " <> vev2Str <> ";
const double tanb = " <> tanbStr <> ";
const double amu = Re(" <> muStr <> ");
const double mg = " <> m3Str <> ";
const double mAsq = Sqr(" <> mAStr <> ");
const double cotbeta = 1.0 / tanb;
const double rmbsq = Sqr(" <> mbStr <> ");
const double rmtausq = Sqr(" <> mtauStr <> ");

" <> CConversion`CreateCType[TreeMasses`GetMassMatrixType[SARAH`PseudoScalar]] <> " self_energy_2l(" <> CConversion`CreateCType[TreeMasses`GetMassMatrixType[SARAH`PseudoScalar]] <> "::Zero());

if (HIGGS_2LOOP_CORRECTION_AT_AS) {
   self_energy_2l += self_energy_pseudoscalar_2loop_at_as_mssm(
      rmtsq, mg, mst1sq, mst2sq, sxt, cxt, scalesq, amu,
      tanb, vev2, gs);
}

if (HIGGS_2LOOP_CORRECTION_AB_AS) {
   self_energy_2l += self_energy_pseudoscalar_2loop_ab_as_mssm(
      rmbsq, mg, msb1sq, msb2sq, sxb, cxb, scalesq, amu,
      cotbeta, vev2, gs);
}

if (HIGGS_2LOOP_CORRECTION_AT_AT) {
   self_energy_2l += self_energy_pseudoscalar_2loop_at_at_mssm(
      rmtsq, rmbsq, mAsq, mst1sq, mst2sq, msb1sq, msb2sq,
      sxt, cxt, sxb, cxb, scalesq, amu, tanb, vev2);
}

if (HIGGS_2LOOP_CORRECTION_ATAU_ATAU) {
   self_energy_2l += self_energy_pseudoscalar_2loop_atau_atau_mssm(
      rmtausq, mAsq, msnusq, mstau1sq, mstau2sq, sintau,
      costau, scalesq, amu, tanb, vev2);
}

return self_energy_2l;"
          ];

GetNLoopSelfEnergyCorrections[particle_ /; particle === {SARAH`HiggsBoson, SARAH`HiggsBoson},
                              model_String /; model === "NMSSM", 2] :=
    Module[{g3Str, mtStr, mbStr, mtauStr,
            mTop, mBot, mTau,
            vev2Str, vuStr, vdStr, vsStr, tanbStr, muStr, m3Str, mA2Str,
            lambdaStr},
           AssertFieldDimension[SARAH`HiggsBoson, 3, model];
           mTop    = TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]];
           mBot    = TreeMasses`GetMass[TreeMasses`GetDownQuark[3,True]];
           mTau    = TreeMasses`GetMass[TreeMasses`GetDownLepton[3,True]];
           mtStr   = CConversion`RValueToCFormString[mTop];
           mbStr   = CConversion`RValueToCFormString[mBot];
           mtauStr = CConversion`RValueToCFormString[mTau];
           g3Str   = CConversion`RValueToCFormString[SARAH`strongCoupling];
           vev2Str = CConversion`RValueToCFormString[SARAH`VEVSM1^2 + SARAH`VEVSM2^2];
           vdStr   = CConversion`RValueToCFormString[SARAH`VEVSM1];
           vuStr   = CConversion`RValueToCFormString[SARAH`VEVSM2];
           tanbStr = CConversion`RValueToCFormString[SARAH`VEVSM2 / SARAH`VEVSM1];
           muStr   = CConversion`RValueToCFormString[-Parameters`GetEffectiveMu[]];
           m3Str   = CConversion`RValueToCFormString[FlexibleSUSY`M[SARAH`Gluino]];
           mA2Str  = CConversion`RValueToCFormString[Parameters`GetEffectiveMASqr[]];
           vsStr   = CConversion`RValueToCFormString[Parameters`GetParameterFromDescription["Singlet-VEV"]];
           lambdaStr = CConversion`RValueToCFormString[Parameters`GetParameterFromDescription["Singlet-Higgs-Interaction"]];
"\
using namespace flexiblesusy::mssm_twoloophiggs;
using namespace flexiblesusy::nmssm_twoloophiggs;

// calculate 3rd generation sfermion masses and mixing angles
double mst_1, mst_2, theta_t;
double msb_1, msb_2, theta_b;
double mstau_1, mstau_2, theta_tau;
double msnu_1, msnu_2, theta_nu;

" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`TopSquark, "mst_1", "mst_2", "theta_t"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`BottomSquark, "msb_1", "msb_2", "theta_b"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`Selectron, "mstau_1", "mstau_2", "theta_tau"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`Sneutrino, "msnu_1", "msnu_2", "theta_nu"] <>
";

const double mst1sq = Sqr(mst_1), mst2sq = Sqr(mst_2);
const double msb1sq = Sqr(msb_1), msb2sq = Sqr(msb_2);
const double mstau1sq = Sqr(mstau_1), mstau2sq = Sqr(mstau_2);
const double msnusq = Sqr(msnu_2);
const double sxt = Sin(theta_t), cxt = Cos(theta_t);
const double sxb = Sin(theta_b), cxb = Cos(theta_b);
const double sintau = Sin(theta_tau), costau = Cos(theta_tau);
const double gs = " <> g3Str <> ";
const double as = Sqr(gs) / (4.0 * Pi);
const double rmt = " <> mtStr <> ";
const double rmtsq = Sqr(rmt);
const double scalesq = Sqr(get_scale());
const double vev2 = " <> vev2Str <> ";
const double tanb = " <> tanbStr <> ";
const double amu = Re(" <> muStr <> ");
const double mg = " <> m3Str <> ";
const double mAsq = " <> mA2Str <> ";
const double cotb = 1.0 / tanb;
const double rmb = " <> mbStr <> ";
const double rmbsq = Sqr(rmb);
const double rmtausq = Sqr(" <> mtauStr <> ");
const double lam = Re(" <> lambdaStr <> ");
const double svev = -amu / lam; // vS/sqrt(2) with its sign, as amu = -EffectiveMu

" <> CConversion`CreateCType[TreeMasses`GetMassMatrixType[SARAH`HiggsBoson]] <> " self_energy_2l(" <> CConversion`CreateCType[TreeMasses`GetMassMatrixType[SARAH`HiggsBoson]] <> "::Zero());

if (HIGGS_2LOOP_CORRECTION_AT_AS) {
   self_energy_2l += self_energy_higgs_2loop_at_as_nmssm(
      rmt, mg, mst1sq, mst2sq, sxt, cxt,
      scalesq, tanb, vev2, lam, svev, as, amu);
}

if (HIGGS_2LOOP_CORRECTION_AB_AS) {
   self_energy_2l += self_energy_higgs_2loop_ab_as_nmssm(
      rmb, mg, msb1sq, msb2sq, sxb, cxb,
      scalesq, cotb, vev2, lam, svev, as, amu);
}

// Corrections as in MSSM, not corrected for NMSSM,
// should be OK for MSSM states when S state is close to decoupled

if (HIGGS_2LOOP_CORRECTION_AT_AT) {
   self_energy_2l.topLeftCorner<2,2>() += self_energy_higgs_2loop_at_at_mssm(
      rmtsq, rmbsq, mAsq, mst1sq, mst2sq, msb1sq,
      msb2sq, sxt, cxt, sxb, cxb, scalesq, amu, tanb, vev2);
}

if (HIGGS_2LOOP_CORRECTION_ATAU_ATAU) {
   self_energy_2l.topLeftCorner<2,2>() += self_energy_higgs_2loop_atau_atau_mssm(
      rmtausq, mAsq, msnusq, mstau1sq, mstau2sq, sintau,
      costau, scalesq, amu, tanb, vev2);
}

return self_energy_2l;"
          ];

GetNLoopSelfEnergyCorrections[particle_ /; particle === {SARAH`PseudoScalar, SARAH`PseudoScalar},
                              model_String /; model === "NMSSM", 2] :=
    Module[{g3Str, mtStr, mbStr, mtauStr,
            mTop, mBot, mTau,
            vev2Str, vuStr, vdStr, vsStr, tanbStr, muStr, m3Str, mA2Str,
            lambdaStr},
           AssertFieldDimension[SARAH`PseudoScalar, 3, model];
           mTop    = TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]];
           mBot    = TreeMasses`GetMass[TreeMasses`GetDownQuark[3,True]];
           mTau    = TreeMasses`GetMass[TreeMasses`GetDownLepton[3,True]];
           mtStr   = CConversion`RValueToCFormString[mTop];
           mbStr   = CConversion`RValueToCFormString[mBot];
           mtauStr = CConversion`RValueToCFormString[mTau];
           g3Str   = CConversion`RValueToCFormString[SARAH`strongCoupling];
           vev2Str = CConversion`RValueToCFormString[SARAH`VEVSM1^2 + SARAH`VEVSM2^2];
           vdStr   = CConversion`RValueToCFormString[SARAH`VEVSM1];
           vuStr   = CConversion`RValueToCFormString[SARAH`VEVSM2];
           tanbStr = CConversion`RValueToCFormString[SARAH`VEVSM2 / SARAH`VEVSM1];
           muStr   = CConversion`RValueToCFormString[-Parameters`GetEffectiveMu[]];
           m3Str   = CConversion`RValueToCFormString[FlexibleSUSY`M[SARAH`Gluino]];
           mA2Str  = CConversion`RValueToCFormString[Parameters`GetEffectiveMASqr[]];
           vsStr   = CConversion`RValueToCFormString[Parameters`GetParameterFromDescription["Singlet-VEV"]];
           lambdaStr = CConversion`RValueToCFormString[Parameters`GetParameterFromDescription["Singlet-Higgs-Interaction"]];
"\
using namespace flexiblesusy::mssm_twoloophiggs;
using namespace flexiblesusy::nmssm_twoloophiggs;

// calculate 3rd generation sfermion masses and mixing angles
double mst_1, mst_2, theta_t;
double msb_1, msb_2, theta_b;
double mstau_1, mstau_2, theta_tau;
double msnu_1, msnu_2, theta_nu;

" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`TopSquark, "mst_1", "mst_2", "theta_t"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`BottomSquark, "msb_1", "msb_2", "theta_b"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`Selectron, "mstau_1", "mstau_2", "theta_tau"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`Sneutrino, "msnu_1", "msnu_2", "theta_nu"] <>
";

const double mst1sq = Sqr(mst_1), mst2sq = Sqr(mst_2);
const double msb1sq = Sqr(msb_1), msb2sq = Sqr(msb_2);
const double mstau1sq = Sqr(mstau_1), mstau2sq = Sqr(mstau_2);
const double msnusq = Sqr(msnu_2);
const double sxt = Sin(theta_t), cxt = Cos(theta_t);
const double sxb = Sin(theta_b), cxb = Cos(theta_b);
const double sintau = Sin(theta_tau), costau = Cos(theta_tau);
const double gs = " <> g3Str <> ";
const double as = Sqr(gs) / (4.0 * Pi);
const double rmt = " <> mtStr <> ";
const double rmtsq = Sqr(rmt);
const double scalesq = Sqr(get_scale());
const double vev2 = " <> vev2Str <> ";
const double tanb = " <> tanbStr <> ";
const double amu = Re(" <> muStr <> ");
const double mg = " <> m3Str <> ";
const double mAsq = " <> mA2Str <> ";
const double cotb = 1.0 / tanb;
const double rmb = " <> mbStr <> ";
const double rmbsq = Sqr(rmb);
const double rmtausq = Sqr(" <> mtauStr <> ");
const double lam = Re(" <> lambdaStr <> ");
const double svev = -amu / lam; // vS/sqrt(2) with its sign, as amu = -EffectiveMu

" <> CConversion`CreateCType[TreeMasses`GetMassMatrixType[SARAH`PseudoScalar]] <> " self_energy_2l(" <> CConversion`CreateCType[TreeMasses`GetMassMatrixType[SARAH`PseudoScalar]] <> "::Zero());

if (HIGGS_2LOOP_CORRECTION_AT_AS) {
   self_energy_2l += self_energy_pseudoscalar_2loop_at_as_nmssm(
      rmt, mg, mst1sq, mst2sq, sxt, cxt,
      scalesq, tanb, vev2, lam, svev, as, amu);
}

if (HIGGS_2LOOP_CORRECTION_AB_AS) {
   self_energy_2l += self_energy_pseudoscalar_2loop_ab_as_nmssm(
      rmb, mg, msb1sq, msb2sq, sxb, cxb,
      scalesq, cotb, vev2, lam, svev, as, amu);
}

// Corrections as in MSSM, not corrected for NMSSM,
// should be OK for MSSM states when S state is close to decoupled

if (HIGGS_2LOOP_CORRECTION_AT_AT) {
   self_energy_2l.topLeftCorner<2,2>() += self_energy_pseudoscalar_2loop_at_at_mssm(
      rmtsq, rmbsq, mAsq, mst1sq, mst2sq, msb1sq, msb2sq,
      sxt, cxt, sxb, cxb, scalesq, amu, tanb, vev2);
}

if (HIGGS_2LOOP_CORRECTION_ATAU_ATAU) {
   self_energy_2l.topLeftCorner<2,2>() += self_energy_pseudoscalar_2loop_atau_atau_mssm(
      rmtausq, mAsq, msnusq, mstau1sq, mstau2sq, sintau,
      costau, scalesq, amu, tanb, vev2);
}

return self_energy_2l;"
          ];

(* return a/b if b != 0, otherwise return 0 *)
DivideOrReturnZeroStr[a_, b_] :=
    CConversion`RValueToCFormString[b] <> " == 0 ? 0 : " <> CConversion`RValueToCFormString[a] <> "/" <> CConversion`RValueToCFormString[b];

GetNLoopSelfEnergyCorrections[particle_ /; particle === {SARAH`HiggsBoson, SARAH`HiggsBoson},
                              model_String /; model === "MSSM", 3] :=
    Module[{g3Str, mtStr, mbStr, meStr, mTop, mBot, mTau,
            vuStr, vdStr, muStr, m3Str, mAStr,
            AtStr, AbStr, AeStr, mWStr, mZStr,
            mq2Str, md2Str, mu2Str, ml2Str, me2Str},
           AssertFieldDimension[SARAH`HiggsBoson, 2, model];
           mTop    = TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]];
           mBot    = TreeMasses`GetMass[TreeMasses`GetDownQuark[3,True]];
           mTau    = TreeMasses`GetMass[TreeMasses`GetDownLepton[3,True]];
           mtStr   = CConversion`RValueToCFormString[mTop];
           mbStr   = CConversion`RValueToCFormString[mBot];
           meStr   = CConversion`RValueToCFormString[mTau];
           g3Str   = CConversion`RValueToCFormString[SARAH`strongCoupling];
           vdStr   = CConversion`RValueToCFormString[SARAH`VEVSM1];
           vuStr   = CConversion`RValueToCFormString[SARAH`VEVSM2];
           muStr   = CConversion`RValueToCFormString[Parameters`GetEffectiveMu[]];
           m3Str   = CConversion`RValueToCFormString[FlexibleSUSY`M[SARAH`Gluino]];
           mAStr   = TreeMasses`CallPseudoscalarHiggsMassGetterFunction[] <> "(0)";
           AtStr   = DivideOrReturnZeroStr[SARAH`TrilinearUp[2,2], SARAH`UpYukawa[2,2]];
           AbStr   = DivideOrReturnZeroStr[SARAH`TrilinearDown[2,2], SARAH`DownYukawa[2,2]];
           AeStr   = DivideOrReturnZeroStr[SARAH`TrilinearLepton[2,2], SARAH`ElectronYukawa[2,2]];
           mWStr   = CConversion`RValueToCFormString[FlexibleSUSY`M[SARAH`VectorW]];
           mZStr   = CConversion`RValueToCFormString[FlexibleSUSY`M[SARAH`VectorZ]];
           mq2Str  = CConversion`RValueToCFormString[SARAH`SoftSquark];
           mu2Str  = CConversion`RValueToCFormString[SARAH`SoftUp];
           md2Str  = CConversion`RValueToCFormString[SARAH`SoftDown];
           ml2Str  = CConversion`RValueToCFormString[SARAH`SoftLeftLepton];
           me2Str  = CConversion`RValueToCFormString[SARAH`SoftRightLepton];
CConversion`CreateCType[TreeMasses`GetMassMatrixType[SARAH`HiggsBoson]] <> " self_energy_3l(" <> CConversion`CreateCType[TreeMasses`GetMassMatrixType[SARAH`HiggsBoson]] <> "::Zero());

#ifdef ENABLE_HIMALAYA
// calculate 3rd generation sfermion masses and mixing angles
double mst_1, mst_2, theta_t;
double msb_1, msb_2, theta_b;

" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`TopSquark, "mst_1", "mst_2", "theta_t"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`BottomSquark, "msb_1", "msb_2", "theta_b"] <>
";

himalaya::Parameters pars;
pars.scale = get_scale();
pars.mu = Re(" <> muStr <> ");
pars.g3 = " <> g3Str <> ";
pars.vd = " <> vdStr <> ";
pars.vu = " <> vuStr <> ";
pars.mq2 = Re(" <> mq2Str <> ");
pars.md2 = Re(" <> md2Str <> ");
pars.mu2 = Re(" <> mu2Str <> ");
pars.MG = " <> m3Str <> ";
pars.MW = " <> mWStr <> ";
pars.MZ = " <> mZStr <> ";
pars.Mt = " <> mtStr <> ";
pars.Mb = " <> mbStr <> ";
pars.MA = " <> mAStr <> ";
pars.MSt << mst_1, mst_2;
pars.MSb << msb_1, msb_2;
pars.s2t = Sin(2*theta_t);
pars.s2b = Sin(2*theta_b);

#if Himalaya_VERSION_MAJOR < 2
   pars.At = Re(" <> AtStr <> ");
   pars.Ab = Re(" <> AbStr <> ");
#else
   pars.Au(2,2) = Re(" <> AtStr <> ");
   pars.Ad(2,2) = Re(" <> AbStr <> ");
   pars.Ae(2,2) = Re(" <> AeStr <> ");
   pars.ml2 = Re(" <> ml2Str <> ");
   pars.me2 = Re(" <> me2Str <> ");
   pars.Mtau = " <> meStr <> ";
#endif

try {
   const auto ren_scheme = HIGGS_3LOOP_SCHEME;
   const bool verbose = false;
   himalaya::HierarchyCalculator hc(pars, verbose);

   if (HIGGS_3LOOP_CORRECTION_AT_AS_AS) {
#if Himalaya_VERSION_MAJOR < 2
      const auto hier = hc.calculateDMh3L(false, ren_scheme);
#else
      const auto hier = hc.calculateDMh3L(false);
#endif

      // calculate the 3-loop corrections
      self_energy_3l += - hier.getDMh(3);

#if Himalaya_VERSION_MAJOR < 2
      if (ren_scheme) {
         // calculate shift DR -> MDR
         self_energy_3l += - hier.getDRToMDRShift();
      }
#else
      if (ren_scheme == 1) {
         // calculate shift DR' -> MDR'
         self_energy_3l += - hier.getDMhDRbarPrimeToMDRbarPrimeShift();
      } else if (ren_scheme == 2) {
         // calculate shift DR' -> H3m
         self_energy_3l += - hier.getDMhDRbarPrimeToH3mShift();
      }
#endif
   }

   if (HIGGS_3LOOP_CORRECTION_AB_AS_AS) {
#if Himalaya_VERSION_MAJOR < 2
      const auto hier = hc.calculateDMh3L(true, ren_scheme);
#else
      const auto hier = hc.calculateDMh3L(true);
#endif

      // calculate the 3-loop corrections
      self_energy_3l += - hier.getDMh(3);

#if Himalaya_VERSION_MAJOR < 2
      if (ren_scheme) {
         // calculate the shift DR -> MDR
         self_energy_3l += - hier.getDRToMDRShift();
      }
#else
      if (ren_scheme == 1) {
         // calculate shift DR' -> MDR'
         self_energy_3l += - hier.getDMhDRbarPrimeToMDRbarPrimeShift();
      } else if (ren_scheme == 2) {
         // calculate shift DR' -> H3m
         self_energy_3l += - hier.getDMhDRbarPrimeToH3mShift();
      }
#endif
   }
} catch (const std::exception& e) {
   VERBOSE_MSG(e.what());
   VERBOSE_MSG(pars);
   throw HimalayaError(e.what());
}
#else // ENABLE_HIMALAYA
throw HimalayaError(\"The 3-loop corrections to Mh require Himalaya 1.0 \"
                    \"(or higher), but FlexibleSUSY has not been \"
                    \"configured with Himalaya!\");
#endif // ENABLE_HIMALAYA

return self_energy_3l;"
          ];

GetNLoopSelfEnergyCorrections[particle_ /; particle === {SARAH`HiggsBoson, SARAH`HiggsBoson},
                              model_String /; model === "NMSSM", 3] :=
    Module[{g3Str, mtStr, mbStr, meStr, mTop, mBot, mTau,
            vuStr, vdStr, muStr, m3Str, mA2Str,
            AtStr, AbStr, AeStr, mWStr, mZStr,
            mq2Str, md2Str, mu2Str, ml2Str, me2Str,
            mssm2LSelfEnergyType = CConversion`CreateCType[CConversion`MatrixType[CConversion`realScalarCType, 2, 2]],
            nmssm2LSelfEnergyType = CConversion`CreateCType[TreeMasses`GetMassMatrixType[SARAH`HiggsBoson]]
           },
           AssertFieldDimension[SARAH`HiggsBoson, 3, model];
           mTop    = TreeMasses`GetMass[TreeMasses`GetUpQuark[3,True]];
           mBot    = TreeMasses`GetMass[TreeMasses`GetDownQuark[3,True]];
           mTau    = TreeMasses`GetMass[TreeMasses`GetDownLepton[3,True]];
           mtStr   = CConversion`RValueToCFormString[mTop];
           mbStr   = CConversion`RValueToCFormString[mBot];
           meStr   = CConversion`RValueToCFormString[mTau];
           g3Str   = CConversion`RValueToCFormString[SARAH`strongCoupling];
           vdStr   = CConversion`RValueToCFormString[SARAH`VEVSM1];
           vuStr   = CConversion`RValueToCFormString[SARAH`VEVSM2];
           muStr   = CConversion`RValueToCFormString[Parameters`GetEffectiveMu[]];
           m3Str   = CConversion`RValueToCFormString[FlexibleSUSY`M[SARAH`Gluino]];
           mA2Str  = CConversion`RValueToCFormString[Parameters`GetEffectiveMASqr[]];
           AtStr   = DivideOrReturnZeroStr[SARAH`TrilinearUp[2,2], SARAH`UpYukawa[2,2]];
           AbStr   = DivideOrReturnZeroStr[SARAH`TrilinearDown[2,2], SARAH`DownYukawa[2,2]];
           AeStr   = DivideOrReturnZeroStr[SARAH`TrilinearLepton[2,2], SARAH`ElectronYukawa[2,2]];
           mWStr   = CConversion`RValueToCFormString[FlexibleSUSY`M[SARAH`VectorW]];
           mZStr   = CConversion`RValueToCFormString[FlexibleSUSY`M[SARAH`VectorZ]];
           mq2Str  = CConversion`RValueToCFormString[SARAH`SoftSquark];
           mu2Str  = CConversion`RValueToCFormString[SARAH`SoftUp];
           md2Str  = CConversion`RValueToCFormString[SARAH`SoftDown];
           ml2Str  = CConversion`RValueToCFormString[SARAH`SoftLeftLepton];
           me2Str  = CConversion`RValueToCFormString[SARAH`SoftRightLepton];
"// MSSM 2x2 3-loop self-energy
" <>
mssm2LSelfEnergyType <> " self_energy_3l_mssm(" <> mssm2LSelfEnergyType <> "::Zero());

#ifdef ENABLE_HIMALAYA
// calculate 3rd generation sfermion masses and mixing angles
double mst_1, mst_2, theta_t;
double msb_1, msb_2, theta_b;

" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`TopSquark, "mst_1", "mst_2", "theta_t"] <>
";
" <> TreeMasses`CallGenerationHelperFunctionName[3, SARAH`BottomSquark, "msb_1", "msb_2", "theta_b"] <>
";

himalaya::Parameters pars;
pars.scale = get_scale();
pars.mu = Re(" <> muStr <> ");
pars.g3 = " <> g3Str <> ";
pars.vd = " <> vdStr <> ";
pars.vu = " <> vuStr <> ";
pars.mq2 = Re(" <> mq2Str <> ");
pars.md2 = Re(" <> md2Str <> ");
pars.mu2 = Re(" <> mu2Str <> ");
pars.MG = " <> m3Str <> ";
pars.MW = " <> mWStr <> ";
pars.MZ = " <> mZStr <> ";
pars.Mt = " <> mtStr <> ";
pars.Mb = " <> mbStr <> ";
pars.MA = Re(Sqrt(" <> mA2Str <> "));
pars.MSt << mst_1, mst_2;
pars.MSb << msb_1, msb_2;
pars.s2t = Sin(2*theta_t);
pars.s2b = Sin(2*theta_b);

#if Himalaya_VERSION_MAJOR < 2
   pars.At = Re(" <> AtStr <> ");
   pars.Ab = Re(" <> AbStr <> ");
#else
   pars.Au(2,2) = Re(" <> AtStr <> ");
   pars.Ad(2,2) = Re(" <> AbStr <> ");
   pars.Ae(2,2) = Re(" <> AeStr <> ");
   pars.ml2 = Re(" <> ml2Str <> ");
   pars.me2 = Re(" <> me2Str <> ");
   pars.Mtau = " <> meStr <> ";
#endif

try {
   const auto ren_scheme = HIGGS_3LOOP_SCHEME;
   const bool verbose = false;
   himalaya::HierarchyCalculator hc(pars, verbose);

   if (HIGGS_3LOOP_CORRECTION_AT_AS_AS) {
#if Himalaya_VERSION_MAJOR < 2
      const auto hier = hc.calculateDMh3L(false, ren_scheme);
#else
      const auto hier = hc.calculateDMh3L(false);
#endif

      // calculate the 3-loop corrections
      self_energy_3l_mssm += - hier.getDMh(3);

#if Himalaya_VERSION_MAJOR < 2
      if (ren_scheme) {
         // calculate shift DR -> MDR
         self_energy_3l_mssm += - hier.getDRToMDRShift();
      }
#else
      if (ren_scheme == 1) {
         // calculate shift DR' -> MDR'
         self_energy_3l_mssm += - hier.getDMhDRbarPrimeToMDRbarPrimeShift();
      } else if (ren_scheme == 2) {
         // calculate shift DR' -> H3m
         self_energy_3l_mssm += - hier.getDMhDRbarPrimeToH3mShift();
      }
#endif
   }

   if (HIGGS_3LOOP_CORRECTION_AB_AS_AS) {
#if Himalaya_VERSION_MAJOR < 2
      const auto hier = hc.calculateDMh3L(true, ren_scheme);
#else
      const auto hier = hc.calculateDMh3L(true);
#endif

      // calculate the 3-loop corrections
      self_energy_3l_mssm += - hier.getDMh(3);

#if Himalaya_VERSION_MAJOR < 2
      if (ren_scheme) {
         // calculate the shift DR -> MDR
         self_energy_3l_mssm += - hier.getDRToMDRShift();
      }
#else
      if (ren_scheme == 1) {
         // calculate shift DR' -> MDR'
         self_energy_3l_mssm += - hier.getDMhDRbarPrimeToMDRbarPrimeShift();
      } else if (ren_scheme == 2) {
         // calculate shift DR' -> H3m
         self_energy_3l_mssm += - hier.getDMhDRbarPrimeToH3mShift();
      }
#endif
   }
} catch (const std::exception& e) {
   VERBOSE_MSG(e.what());
   VERBOSE_MSG(pars);
   throw HimalayaError(e.what());
}
#else // ENABLE_HIMALAYA
throw HimalayaError(\"The 3-loop corrections to Mh require Himalaya 1.0 \"
                    \"(or higher), but FlexibleSUSY has not been \"
                    \"configured with Himalaya!\");
#endif // ENABLE_HIMALAYA

// create NMSSM 3x3 self-energy matrix from MSSM 2x2 one
" <>
nmssm2LSelfEnergyType <> " self_energy_3l(" <> nmssm2LSelfEnergyType <> "::Zero());
self_energy_3l.topLeftCorner<2,2>() += self_energy_3l_mssm;

return self_energy_3l;"
          ];

GetNLoopSelfEnergyCorrections[particle_, model_, loop_] :=
    Module[{},
           Print["Error: ", loop,"-loop self-energy corrections not available for ",
                 particle, " in the ", model];
           ""
          ];

CreateNLoopSelfEnergy[particle_, model_String, loop_, args_String] :=
    Module[{prototype, function, functionName, dim, dimStr, cType},
           dim = Parameters`NumberOfIndependentEntriesOfSymmetricMatrix[GetDimension[particle[[1]]]];
           dimStr = ToString[dim];
           functionName = CreateSelfEnergyFunctionName[particle,loop];
           cType = CConversion`CreateCType[TreeMasses`GetMassMatrixType[particle[[1]]]];
           prototype = cType <> " " <> functionName <> "(" <> args <> ") const;\n";
           body = GetNLoopSelfEnergyCorrections[particle, model, loop];
           function = cType <> " CLASSNAME::" <> functionName <> "(" <> args <> ") const\n{\n" <>
                      IndentText[body] <> "\n}\n";
           Return[{prototype, function}];
          ];

CreateNLoopSelfEnergies[particles_List, model_String, loop_, args_String:""] :=
    Module[{prototype = "", function = "", i, p, f},
           For[i = 1, i <= Length[particles], i++,
               {p, f} = CreateNLoopSelfEnergy[particles[[i]], model, loop, args];
               prototype = prototype <> p;
               function = function <> f <> "\n";
              ];
           Return[{prototype, function}];
          ];

CreateTwoLoopSelfEnergiesSM[particles_List] :=
    CreateNLoopSelfEnergies[particles, "SM", 2, "double p"];

CreateThreeLoopSelfEnergiesSM[particles_List] :=
    CreateNLoopSelfEnergies[particles, "SM", 3];

CreateFourLoopSelfEnergiesSM[particles_List] :=
    CreateNLoopSelfEnergies[particles, "SM", 4];

CreateTwoLoopSelfEnergiesMSSM[particles_List] :=
    CreateNLoopSelfEnergies[particles, "MSSM", 2];

CreateTwoLoopSelfEnergiesNMSSM[particles_List] :=
    CreateNLoopSelfEnergies[particles, "NMSSM", 2];

CreateThreeLoopSelfEnergiesMSSM[particles_List] :=
    CreateNLoopSelfEnergies[particles, "MSSM", 3];

CreateThreeLoopSelfEnergiesNMSSM[particles_List] :=
    CreateNLoopSelfEnergies[particles, "NMSSM", 3];

CreateThreeLoopSelfEnergiesSplit[particles_List] :=
    CreateNLoopSelfEnergies[particles, "Split", 3];

End[];

EndPackage[];
