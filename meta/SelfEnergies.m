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

CreateEffPotNPointFunctions::usage="Creates the 1-loop tadpoles and
self-energies of the CP-even and CP-odd Higgs bosons in the effective
potential approximation (zero external momentum) with signed squared
masses of the scalars, for the Landau gauge model class.  They are used
for the 2-loop shifts of the consistent solution of the EWSB eqs.
Returns {prototypes, definitions, tadpole array filling}.";

CreateFreezeGoldstoneMasses::usage="Creates C++ code which sets the
masses of Goldstone bosons, which are massless in a reference model, to
exactly zero.";

CreateConsistentShiftFunctions::usage="Creates the symbolic 2-loop
shifts of the 1-loop tadpoles and Higgs self-energies (zero momentum,
gaugeless Landau gauge model) for the consistent solution of the EWSB
eqs.: the explicit dependence of the couplings plus mass insertions on
the internal lines (rules R1-R5 of the derivation).  Arguments: the
n-point functions, vertex rules, Higgs to EWSB eq. association, mass
matrices of the Landau gauge model and the EWSB output parameters.
Returns an association with the C++ code; \"Available\" is False if the
shifts cannot be created symbolically (the numerical shifts are used
then).";

CreateEWSBJacobian::usage="Creates the C++ definition of the Jacobian
of the tree-level EWSB eqs. w.r.t. the EWSB output parameters,
ewsb_jacobian().  Arguments: all EWSB eqs., the linearly independent
ones and the EWSB output parameters.  Returns {available, definition}.";

C0EffPot::usage="C0 at zero external momenta for signed squared masses,
the divided difference of B0 at zero momentum in one argument";

ConsistentShiftDerivative::usage="marker in a coupling Cp[] for its
derivative along the direction of the 2-loop shift";

A0EffPot::usage="A0 at zero momentum for a signed squared mass";
B0EffPot::usage="B0 at zero momentum for signed squared masses";
B1EffPot::usage="B1 at zero momentum for signed squared masses";
B00EffPot::usage="B00 at zero momentum for signed squared masses";
B22EffPot::usage="B22 at zero momentum for signed squared masses";
F0EffPot::usage="F0 at zero momentum for signed squared masses";
G0EffPot::usage="G0 at zero momentum for signed squared masses";
H0EffPot::usage="H0 at zero momentum for signed squared masses";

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

(* ===================================================================
   1-loop tadpoles and self-energies of the Higgs bosons in the
   effective potential approximation for the consistent solution of
   the EWSB eqs. [1609.06977, 1706.05372]

   The 2-loop shifts of the consistent EWSB solution are derivatives of
   the 1-loop tadpoles and Higgs self-energies at zero momentum in the
   gaugeless limit, evaluated with the masses of the Landau gauge copy
   of the model.  There, scalars can be tachyonic (e.g. the Goldstone
   bosons in SUSY models), so the functions are evaluated with the
   signed squared masses, and the real parts of the analytically
   continued loop functions are taken, as in SARAH/SPheno (J0, BB in
   2LPoleFunctions.f90).
   =================================================================== *)

EffPotFieldMatchQ[field_, p_] := MatchQ[field, p | p[__] | {p, p} | {p[__], p[__]}];

EffPotLoopFunctionRules = {
    SARAH`A0[x_]         :> SelfEnergies`A0EffPot[x],
    SARAH`B0[_, x_, y_]  :> SelfEnergies`B0EffPot[x, y],
    SARAH`B1[_, x_, y_]  :> SelfEnergies`B1EffPot[x, y],
    SARAH`B00[_, x_, y_] :> SelfEnergies`B00EffPot[x, y],
    SARAH`B22[_, x_, y_] :> SelfEnergies`B22EffPot[x, y],
    SARAH`F0[_, x_, y_]  :> SelfEnergies`F0EffPot[x, y],
    SARAH`G0[_, x_, y_]  :> SelfEnergies`G0EffPot[x, y],
    SARAH`H0[_, x_, y_]  :> SelfEnergies`H0EffPot[x, y]
};

(* converts a 1-loop expression to the effective potential
   approximation: zero momentum, loop functions at zero momentum and
   signed squared masses of the scalars *)
ToEffPotExpression[expr_] :=
    Module[{result},
           result = expr /. EffPotLoopFunctionRules /. SARAH`p -> 0 /.
                    SARAH`Mass2[f_] /; TreeMasses`IsScalar[f] :> CConversion`SignedSqr[FlexibleSUSY`M[f]];
           Utils`AssertOrQuit[
               FreeQ[result, SARAH`A0 | SARAH`B0 | SARAH`B1 | SARAH`B00 | SARAH`B11 | SARAH`B22 |
                             SARAH`F0 | SARAH`G0 | SARAH`H0 | SARAH`p],
               CreateEffPotNPointFunctions::unknown,
               Union[Cases[result, (h:(SARAH`A0 | SARAH`B0 | SARAH`B1 | SARAH`B00 | SARAH`B11 |
                                       SARAH`B22 | SARAH`F0 | SARAH`G0 | SARAH`H0))[__] :> h, {0, Infinity}]]];
           result
          ];

CreateEffPotNPointFunctions::unknown =
    "Cannot convert the 1-loop functions `1` to the effective potential approximation.";

ToEffPotNPointFunction[h_[field_, expr_, ___]] := h[field, ToEffPotExpression[expr]];

RenameToEffPot[str_String] :=
    StringReplace[str, RegularExpression["(tadpole|self_energy)_([A-Za-z0-9]+)_1loop\\("] -> "$1_$2_1loop_effpot("];

(* creates the function which fills the self-energy matrix of the
   field p in the effective potential approximation *)
CreateEffPotSelfEnergyMatrixFunction[p_, selfEnergies_List, name_String, suffix_String:"_effpot"] :=
    Module[{se = Select[selfEnergies, EffPotFieldMatchQ[GetField[#], p]&], dim, fn, body},
           If[se === {},
              Return["Eigen::MatrixXd CLASSNAME::" <> name <> "() const\n{\n   return Eigen::MatrixXd(0, 0);\n}\n"]];
           dim = TreeMasses`GetDimension[p];
           fn = CreateSelfEnergyFunctionName[p, 1] <> suffix;
           body = "Eigen::MatrixXd se(" <> ToString[dim] <> ", " <> ToString[dim] <> ");\n\n" <>
                  If[dim == 1,
                     "se(0,0) = Re(" <> fn <> "(0.));\n",
                     "for (int i = 0; i < " <> ToString[dim] <> "; i++) {\n" <>
                     "   for (int k = 0; k < " <> ToString[dim] <> "; k++) {\n" <>
                     "      se(i,k) = Re(" <> fn <> "(0., i, k));\n" <>
                     "   }\n" <>
                     "}\n"
                    ] <>
                  "\nreturn 0.5 * (se + se.transpose());\n";
           "Eigen::MatrixXd CLASSNAME::" <> name <> "() const\n{\n" <> IndentText[body] <> "}\n"
          ];

CreateEffPotNPointFunctions[nPointFunctions_List, vertexRules_List, higgsAndIdx_List] :=
    Module[{higgs = SARAH`HiggsBoson, pseudo = If[ValueQ[SARAH`PseudoScalar], SARAH`PseudoScalar, Null],
            tadpoles, seHiggs, sePseudo, relevant, relevantVertexRules, vertexFunctionNames,
            prototypes = "", definitions = "", proto, def, fillTadpoles},
           tadpoles = Select[nPointFunctions, (Head[#] === SelfEnergies`Tadpole && EffPotFieldMatchQ[GetField[#], higgs])&];
           seHiggs  = Select[nPointFunctions, (Head[#] === SelfEnergies`FSSelfEnergy && EffPotFieldMatchQ[GetField[#], higgs])&];
           sePseudo = If[pseudo === Null, {},
                         Select[nPointFunctions, (Head[#] === SelfEnergies`FSSelfEnergy && EffPotFieldMatchQ[GetField[#], pseudo])&]];
           relevant = ToEffPotNPointFunction /@ Join[tadpoles, seHiggs, sePseudo];
           relevantVertexRules = Cases[vertexRules, r:(Rule[a_,b_] /; !FreeQ[relevant,a]) :> r];
           vertexFunctionNames = CreateVertexExpressions[relevantVertexRules][[3]];
           Do[
               {proto, def} = CreateNPointFunction[nPF, vertexFunctionNames, 1];
               prototypes = prototypes <> RenameToEffPot[proto];
               definitions = definitions <> RenameToEffPot[def];
               , {nPF, relevant}];
           prototypes = prototypes <> "\n";
           definitions = definitions <> "\n" <>
                         CreateEffPotSelfEnergyMatrixFunction[higgs, relevant, "self_energy_hh_1loop_effpot_matrix"] <> "\n" <>
                         If[pseudo === Null,
                            "Eigen::MatrixXd CLASSNAME::self_energy_Ah_1loop_effpot_matrix() const\n{\n   return Eigen::MatrixXd(0, 0);\n}\n",
                            CreateEffPotSelfEnergyMatrixFunction[pseudo, relevant, "self_energy_Ah_1loop_effpot_matrix"]];
           fillTadpoles = RenameToEffPot[FillArrayWithLoopTadpoles[1, higgsAndIdx, "tadpole", "+", ""]];
           {prototypes, definitions, fillTadpoles}
          ];

Utils`MakeUnknownInputDefinition[CreateEffPotNPointFunctions];

CreateFreezeGoldstoneMasses[] :=
    Module[{goldstones = DeleteDuplicates[TreeMasses`GetGoldstoneBosons[] /. {Susyno`LieGroups`conj -> Identity, SARAH`bar -> Identity}],
            freeze},
           (* exactly zero: the loop functions treat only |m^2| < 1e-15 q2
              as zero, so frozen Goldstone bosons with rounding-level
              masses above that would make the frozen block not
              invariant under rotations within it *)
           freeze[(g_)[{idx_Integer}]] :=
               Module[{m = CConversion`ToValidCSymbolString[FlexibleSUSY`M[g]] <> "(" <> ToString[idx - 1] <> ")"},
                      "if (std::abs(SignedSqr(reference." <> m <> ")) < threshold) {\n" <>
                      "   " <> m <> " = 0.;\n}\n"];
           freeze[g_Symbol] :=
               Module[{m = CConversion`ToValidCSymbolString[FlexibleSUSY`M[g]]},
                      "if (std::abs(SignedSqr(reference." <> m <> ")) < threshold) {\n" <>
                      "   " <> m <> " = 0.;\n}\n"];
           freeze[g_] := (Print["Warning: cannot handle Goldstone boson ", g]; "");
           If[goldstones === {}, "(void)threshold;\n", StringJoin[freeze /@ goldstones]]
          ];

(* ===================================================================
   Symbolic 2-loop shifts of the 1-loop tadpoles and Higgs
   self-energies for the consistent solution of the EWSB eqs.

   The shift of a 1-loop quantity X (zero momentum, gaugeless Landau
   gauge model) along the change dx of the EWSB output parameters is

      dX = (explicit dependence of the couplings at fixed mixing)
         + sum over internal lines (mass insertions),

   where a mass insertion of the rotated shift matrix dM' between two
   mass eigenstates contains the change of the masses (diagonal) and
   of the mixing matrices (off-diagonal) of the line.  At zero momentum
   all loop functions are divided differences of A0 and x A0, so an
   insertion adds the two masses of the line to the divided difference:
   A0[x,y] = B0(0;x,y), A0[x,y,z] = C0(0,0,0;x,y,z),
   (xA0)[x,y] = -G0(0;x,y)/2, (xA0)[x,y,z] = x C0(x,y,z) + B0(y,z).
   The rules (R1-R5) are derived and checked numerically in
   analysis/consistent_ewsb/shift_derivation/insertion_rules.md:

   - scalar line: dM' = Z dM2 Z^+, the end where the field appears
     unconjugated (after conjugation of the coupling) is the row index;
   - fermion line: insertion d(a,b) P_L + conj(d(b,a)) P_R with the
     shift matrix d in the orientation of the left-handed coupling
     Cp[bar[F_b], F_a][PL] (bar index first), d(b,a) = (U^* dM V^+)_{ab}
     for fs_svd(M, m, U, V) and (N^* dM N^+)_{ab} for Majorana fermions.

   The shift matrices are stored in members ShiftM<field> of the
   Landau gauge class and the components of dx in members
   ShiftDx<parameter>, see set_consistent_shift_direction().
   =================================================================== *)

ConsistentShiftMatrixName[field_] :=
    "ShiftM" <> CConversion`ToValidCSymbolString[field];

ConsistentShiftMatrixSymbol[field_] :=
    Symbol["SelfEnergies`" <> ConsistentShiftMatrixName[field]];

ConsistentShiftMatrixElement[field_, Null, Null] := ConsistentShiftMatrixSymbol[field];
ConsistentShiftMatrixElement[field_, i_, j_] := ConsistentShiftMatrixSymbol[field][i, j];

(* EWSB output parameters

   Each EWSB output parameter x_i is one real direction dx_i.  It
   changes a model parameter or a single entry of one (with explicit
   indices, as in the EWSB eqs. and the mass matrices of FlexibleSUSY,
   which count from 0), called the base q of the output:

   - q (real q): dq = dx,
   - Re[q], Im[q] (complex q): dq = dx_Re + I dx_Im,
   - q (complex q): the EWSB solution fixes the modulus at fixed phase,
     q = phase |q| (free phase), so dq = q/|q| dx.

   The direction is stored in the members ShiftDx<output> of the Landau
   gauge class. *)

ConsistentShiftOutputBase[(Re | Im)[q_]] := q;
ConsistentShiftOutputBase[q_] := q;

(* parameter of a base: the parameter itself or the head of an entry *)
ConsistentShiftBaseParameter[(p:(_Symbol | _[_Symbol]))[__Integer]] := p;
ConsistentShiftBaseParameter[p_] := p;

ConsistentShiftEntryQ[(_Symbol | _[_Symbol])[__Integer]] := True;
ConsistentShiftEntryQ[_] := False;

ConsistentShiftBaseQ[q_] :=
    MatchQ[q, (_Symbol | _[_Symbol]) | (_Symbol | _[_Symbol])[__Integer]] &&
    Parameters`IsModelParameter[ConsistentShiftBaseParameter[q]];

ConsistentShiftRealBaseQ[q_] := Parameters`IsRealParameter[ConsistentShiftBaseParameter[q]];

ConsistentShiftOutputType[Re[q_]] := If[ConsistentShiftRealBaseQ[q], "Real", "Re"];
ConsistentShiftOutputType[Im[q_]] := If[ConsistentShiftRealBaseQ[q], $Failed, "Im"];
ConsistentShiftOutputType[q_]     := If[ConsistentShiftRealBaseQ[q], "Real", "Modulus"];

ConsistentShiftOutputSupportedQ[o_] :=
    ConsistentShiftBaseQ[ConsistentShiftOutputBase[o]] && ConsistentShiftOutputType[o] =!= $Failed;

ConsistentShiftDxName[(h:(Re | Im))[q_]] := ToString[h] <> ConsistentShiftDxName[q];
ConsistentShiftDxName[q:(_Symbol | _[_Symbol])[idx__Integer]] :=
    CConversion`ToValidCSymbolString[ConsistentShiftBaseParameter[q]] <> StringJoin[("Idx" <> ToString[#])& /@ {idx}];
ConsistentShiftDxName[q_] := CConversion`ToValidCSymbolString[q];

ConsistentShiftDxSymbol[o_] := Symbol["SelfEnergies`ShiftDx" <> ConsistentShiftDxName[o]];

(* entry q of an indexed parameter with its literal indices counted
   from indexOffset (the indices of the outputs count from 0) *)
ConsistentShiftEntry[q_, indexOffset_Integer] :=
    If[ConsistentShiftEntryQ[q] && indexOffset =!= 0,
       ConsistentShiftBaseParameter[q] @@ (List @@ q + indexOffset), q];

(* change of each base along the direction: association with the base
   (indices from 0), the base with indices from indexOffset ("Entry"),
   whether it is real, and the changes of q, conj[q], Re[q] and Im[q] *)
ConsistentShiftBaseDirections[outputs_List, indexOffset_Integer] :=
    Module[{bases = DeleteDuplicates[ConsistentShiftOutputBase /@ outputs]},
           Function[q,
               Module[{os = Select[outputs, ConsistentShiftOutputBase[#] === q&], dRe = 0, dIm = 0, dMod = 0,
                       e = ConsistentShiftEntry[q, indexOffset]},
                      Do[Switch[ConsistentShiftOutputType[o],
                                "Real" | "Re", dRe += ConsistentShiftDxSymbol[o],
                                "Im",          dIm += ConsistentShiftDxSymbol[o],
                                "Modulus",     dMod += ConsistentShiftDxSymbol[o]], {o, os}];
                      If[ConsistentShiftRealBaseQ[q],
                         <|"Base" -> q, "Entry" -> e, "Real" -> True, "D" -> dRe, "DConj" -> dRe, "DRe" -> dRe, "DIm" -> 0|>,
                         <|"Base" -> q, "Entry" -> e, "Real" -> False,
                           "D"     -> dRe + I dIm + e/Abs[e] dMod,
                           "DConj" -> dRe - I dIm + Susyno`LieGroups`conj[e]/Abs[e] dMod,
                           "DRe"   -> dRe + Re[e]/Abs[e] dMod,
                           "DIm"   -> dIm + Im[e]/Abs[e] dMod|>]
                     ]
           ] /@ bases
          ];

(* replacement rules q -> q + eps dq for the base q of one direction;
   the conjugate, real and imaginary parts are replaced as a whole *)
ConsistentShiftBaseRules[q_, dir_Association, eps_] :=
    If[dir["Real"],
       {Susyno`LieGroups`conj[q] -> q + eps dir["D"],
        SARAH`Conj[q] -> q + eps dir["D"],
        Conjugate[q] -> q + eps dir["D"],
        Re[q] -> q + eps dir["D"],
        Im[q] -> 0,
        q -> q + eps dir["D"]},
       {Susyno`LieGroups`conj[q] -> Susyno`LieGroups`conj[q] + eps dir["DConj"],
        SARAH`Conj[q] -> Susyno`LieGroups`conj[q] + eps dir["DConj"],
        Conjugate[q] -> Susyno`LieGroups`conj[q] + eps dir["DConj"],
        Re[q] -> Re[q] + eps dir["DRe"],
        Im[q] -> Im[q] + eps dir["DIm"],
        q -> q + eps dir["D"]}
      ];

(* rules for the entries p[i,...] of the indexed parameter p with a
   symbolic index (vertices, whose literal indices count from 1): the
   change is sum_k Delta[i, k] dq_k over the entries k of the outputs
   (indices from 1) *)
ConsistentShiftSymbolicIndexRules[p_, dirs_List, eps_] :=
    Module[{entries = Select[dirs, ConsistentShiftBaseParameter[#["Base"]] === p&], delta, sym},
           delta[idx_List, dir_] := Times @@ MapThread[SARAH`Delta, {idx, List @@ dir["Entry"]}];
           sym[key_, idx_List] := Plus @@ (delta[idx, #] #[key]& /@ entries);
           {Susyno`LieGroups`conj[p[i__]] /; !VectorQ[{i}, IntegerQ] :>
                Susyno`LieGroups`conj[p[i]] + eps sym["DConj", {i}],
            SARAH`Conj[p[i__]] /; !VectorQ[{i}, IntegerQ] :>
                Susyno`LieGroups`conj[p[i]] + eps sym["DConj", {i}],
            Conjugate[p[i__]] /; !VectorQ[{i}, IntegerQ] :>
                Susyno`LieGroups`conj[p[i]] + eps sym["DConj", {i}],
            Re[p[i__]] /; !VectorQ[{i}, IntegerQ] :> Re[p[i]] + eps sym["DRe", {i}],
            Im[p[i__]] /; !VectorQ[{i}, IntegerQ] :> Im[p[i]] + eps sym["DIm", {i}],
            p[i__] /; !VectorQ[{i}, IntegerQ] :> p[i] + eps sym["D", {i}]}
          ];

(* derivative d/deps of expr at eps = 0 for real eps; conj, Re and Im
   are real-linear, the modulus and argument are differentiated
   explicitly, and the sign is piecewise constant.  Unsupported
   dependencies give ConsistentShiftUnsupported[...]. *)
ConsistentShiftD[expr_, eps_Symbol] :=
    Module[{d, at0},
           at0[x_] := x /. eps -> 0;
           (* the rules are tried in this order *)
           d[x_] := Replace[x, {
               y_List :> d /@ y,
               y_ /; FreeQ[y, eps] :> 0,
               y_ /; y === eps :> 1,
               y_Plus :> d /@ y,
               y_Times :> With[{f = List @@ y},
                               Sum[d[f[[k]]] (Times @@ at0[Delete[f, k]]), {k, Length[f]}]],
               Power[b_, n_ /; FreeQ[n, eps]] :> n at0[b]^(n - 1) d[b],
               Power[b_, n_] :> at0[b]^at0[n] (d[n] Log[at0[b]] + at0[n] d[b]/at0[b]),
               (h:(Susyno`LieGroups`conj | SARAH`Conj | Re | Im))[z_] :> h[d[z]],
               Conjugate[z_] :> Susyno`LieGroups`conj[d[z]],
               Abs[z_] :> Re[Susyno`LieGroups`conj[at0[z]] d[z]]/Abs[at0[z]],
               Arg[z_] :> Im[Susyno`LieGroups`conj[at0[z]] d[z]]/Abs[at0[z]]^2,
               Sign[_] :> 0,
               SARAH`sum[j_, a_, b_, z_] :> SARAH`sum[j, a, b, d[z]],
               (* holomorphic functions of one argument (Log, Sin, ...) *)
               (f_Symbol)[z_] :> Derivative[1][f][at0[z]] d[z],
               y_ :> ConsistentShiftUnsupported[y]
           }];
           d[expr]
          ];

(* Derivative of expr along the direction dx of the EWSB output
   parameters, with the mixing matrices held fixed.  The explicit
   indices of expr count from indexOffset: 0 in the EWSB eqs. and mass
   matrices, 1 in the vertices (SARAH convention, also with symbolic
   indices in SARAH sums or of external fields).  Returns $Failed if the
   derivative cannot be taken. *)
ConsistentShiftAlongDirection[expr_, outputs_List, indexOffset_Integer:0] :=
    Module[{eps, dirs, rules, protected, result, bases, indexed, prepared = expr},
           dirs = ConsistentShiftBaseDirections[outputs, indexOffset];
           bases = #["Base"]& /@ dirs;
           indexed = DeleteDuplicates[ConsistentShiftBaseParameter /@ Select[bases, ConsistentShiftEntryQ]];
           (* composite parameters which contain a base but are none,
              e.g. T[Kappa] for the output Kappa or B[Mu] for Mu, are
              kept as they are: the identity rules come first and stop
              the replacement from descending into them *)
           protected = Select[Join[Parameters`GetModelParameters[], Parameters`GetExtraParameters[]],
                              !AtomQ[#] && !MemberQ[bases, #] && !MemberQ[indexed, #] &&
                              !FreeQ[#, Alternatives @@ Join[Select[bases, !ConsistentShiftEntryQ[#]&], indexed]]&];
           If[indexed =!= {},
              (* SARAH sums over the indexed parameters are expanded, so
                 that their entries carry literal indices *)
              prepared = prepared //. SARAH`sum[j_, a_Integer, b_Integer, x_] /; !FreeQ[x, Alternatives @@ indexed] :>
                                       Sum[x, {j, a, b}];
              (* an indexed parameter used as a whole (without indices)
                 or, in the EWSB eqs. and mass matrices, with symbolic
                 indices is not supported *)
              If[!FreeQ[prepared /. (Alternatives @@ protected) -> 0 /. (Alternatives @@ indexed)[__] -> 0,
                        Alternatives @@ indexed] ||
                 (indexOffset === 0 && !FreeQ[prepared, (Alternatives @@ indexed)[i__] /; !VectorQ[{i}, IntegerQ]]),
                 Return[$Failed]];
             ];
           rules = Join @@ (ConsistentShiftBaseRules[#["Entry"], #, eps]& /@ dirs);
           If[indexOffset =!= 0,
              rules = Join[rules, Join @@ (ConsistentShiftSymbolicIndexRules[#, dirs, eps]& /@ indexed)]];
           rules = Join[(# -> #)& /@ protected, rules];
           result = ConsistentShiftD[prepared /. rules, eps];
           If[!FreeQ[result, Derivative | eps | ConsistentShiftUnsupported], $Failed, result]
          ];

(* pattern of the parameters on which an expression depends through
   the EWSB output parameters *)
ConsistentShiftDependencePattern[outputs_List] :=
    Alternatives @@ DeleteDuplicates[
        (If[ConsistentShiftEntryQ[#], ConsistentShiftBaseParameter[#], #]&) /@
        (ConsistentShiftOutputBase /@ outputs)];

ConsistentShiftDerivativeCp[SARAH`Cp[args__][l_]] := SARAH`Cp[SelfEnergies`ConsistentShiftDerivative, args][l];
ConsistentShiftDerivativeCp[SARAH`Cp[args__]] := SARAH`Cp[SelfEnergies`ConsistentShiftDerivative, args];
ConsistentShiftDerivativeCp[Susyno`LieGroups`conj[c_]] := Susyno`LieGroups`conj[ConsistentShiftDerivativeCp[c]];

ConsistentShiftCouplingQ[_SARAH`Cp | _SARAH`Cp[_] | Susyno`LieGroups`conj[_SARAH`Cp | _SARAH`Cp[_]]] := True;
ConsistentShiftCouplingQ[_] := False;

(* coupling without conjugation and its argument list *)
ConsistentShiftCouplingCore[Susyno`LieGroups`conj[c_]] := c;
ConsistentShiftCouplingCore[c_] := c;
ConsistentShiftCouplingArgs[SARAH`Cp[args__][_]] := {args};
ConsistentShiftCouplingArgs[SARAH`Cp[args__]] := {args};

ConsistentShiftReplaceCouplingArg[c_, pos_Integer, new_] :=
    Module[{conjQ = MatchQ[c, HoldPattern[Susyno`LieGroups`conj[_]]], core, res},
           core = ConsistentShiftCouplingCore[c];
           res = If[MatchQ[core, SARAH`Cp[__][_]],
                    (SARAH`Cp @@ ReplacePart[ConsistentShiftCouplingArgs[core], pos -> new])[core[[1]]],
                    SARAH`Cp @@ ReplacePart[ConsistentShiftCouplingArgs[core], pos -> new]];
           If[conjQ, Susyno`LieGroups`conj[res], res]
          ];

(* internal line {field, index} of a loop function argument *)
ConsistentShiftLine[CConversion`SignedSqr[FlexibleSUSY`M[f_]]] := ConsistentShiftLine[f];
ConsistentShiftLine[SARAH`Mass2[f_]] := ConsistentShiftLine[f];
ConsistentShiftLine[FlexibleSUSY`M[f_]^2] := ConsistentShiftLine[f];
ConsistentShiftLine[f_[{i_}]] := {f, i};
ConsistentShiftLine[f_Symbol] := {f, Null};
ConsistentShiftLine[_] := $Failed;

ConsistentShiftTarget[{f_, Null}] := f;
ConsistentShiftTarget[{f_, i_}] := f[{i}];

ConsistentShiftWithIndex[{f_, Null}, _] := f;
ConsistentShiftWithIndex[{f_, _}, j_] := f[{j}];

ConsistentShiftMass[line_] := FlexibleSUSY`M[ConsistentShiftTarget[line]];
ConsistentShiftMass2[line:{f_, _}] :=
    If[TreeMasses`IsScalar[f],
       CConversion`SignedSqr[FlexibleSUSY`M[ConsistentShiftTarget[line]]],
       SARAH`Mass2[ConsistentShiftTarget[line]]];

ConsistentShiftIndexCounter = 0;
ConsistentShiftNewIndex[] := Symbol["SelfEnergies`gS" <> ToString[++ConsistentShiftIndexCounter]];

(* occurrences {factor position, argument position, effectively
   conjugated, barred} of the line in the couplings of a monomial *)
ConsistentShiftOccurrences[factors_List, line_] :=
    Module[{target = ConsistentShiftTarget[line], occ = {}, k, p, c, args, conjQ},
           For[k = 1, k <= Length[factors], k++,
               c = factors[[k]];
               If[!ConsistentShiftCouplingQ[c], Continue[]];
               conjQ = MatchQ[c, HoldPattern[Susyno`LieGroups`conj[_]]];
               args = ConsistentShiftCouplingArgs[ConsistentShiftCouplingCore[c]];
               For[p = 1, p <= Length[args], p++,
                   Which[args[[p]] === target,
                         AppendTo[occ, {k, p, conjQ, False}],
                         args[[p]] === Susyno`LieGroups`conj[target],
                         AppendTo[occ, {k, p, !conjQ, False}],
                         args[[p]] === SARAH`bar[target],
                         AppendTo[occ, {k, p, conjQ, True}]
                        ];
                  ];
              ];
           occ
          ];

(* replaces the index of the occurrence occ of the line by j *)
ConsistentShiftReindex[factors_List, occ_, line_, j_] :=
    Module[{k = occ[[1]], p = occ[[2]], c, arg},
           c = factors[[k]];
           arg = ConsistentShiftCouplingArgs[ConsistentShiftCouplingCore[c]][[p]];
           ReplacePart[factors, k -> ConsistentShiftReplaceCouplingArg[c, p,
               arg /. ConsistentShiftTarget[line] -> ConsistentShiftWithIndex[line, j]]]
          ];

ConsistentShiftAppendSum[sums_List, {_, Null}, _] := sums;
ConsistentShiftAppendSum[sums_List, {f_, _}, j_] := Append[sums, {j, 1, TreeMasses`GetDimension[f]}];

(* R1-R3: mass insertion on the scalar line in slot `slot' of the loop
   function at position lfPos *)
ConsistentShiftScalarInsertion[{sums_List, factors_List}, lfPos_Integer, slot_Integer, line_] :=
    Module[{occ, newIdx, chosen, kept, fac = factors, lf, xi, xj, newLf, weight, i = line[[2]]},
           newIdx = If[i === Null, Null, ConsistentShiftNewIndex[]];
           (* one-dimensional fields carry no index (and may run on both
              lines of a diagram): the insertion only changes the loop
              function and adds the 1x1 shift *)
           If[i =!= Null,
              occ = ConsistentShiftOccurrences[factors, line];
              If[Length[occ] =!= 2, Return[$Failed]];
              (* the effectively conjugated end gets the new index *)
              chosen = If[Count[occ[[All,3]], True] === 1, First[Select[occ, #[[3]]&]], occ[[2]]];
              fac = ConsistentShiftReindex[fac, chosen, line, newIdx];
             ];
           lf = fac[[lfPos]];
           xi = lf[[slot]];
           xj = If[i === Null, xi, xi /. ConsistentShiftTarget[line] -> ConsistentShiftWithIndex[line, newIdx]];
           newLf = Which[
               Head[lf] === SelfEnergies`A0EffPot,
               SelfEnergies`B0EffPot[xi, xj],
               Head[lf] === SelfEnergies`B0EffPot,
               SelfEnergies`C0EffPot @@ Insert[List @@ lf, xj, slot + 1],
               True, Return[$Failed]
           ];
           fac = ReplacePart[fac, lfPos -> newLf];
           weight = ConsistentShiftMatrixElement[line[[1]], i, newIdx];
           {ConsistentShiftAppendSum[sums, line, newIdx], (Times @@ fac) weight}
          ];

(* R4: mass insertion in the fermion tadpole
   kappa m_a A0(x_a) Cp[..., bar[F_a], F_a][X] *)
ConsistentShiftFermionTadpole[{sums_List, factors_List}, lfPos_Integer, line_] :=
    Module[{mPos, cPos, occ, barOcc, fac, newIdx, i = line[[2]], c, chir, rest,
            ma, mb, xa, xb, lineB, d, db},
           mPos = Flatten[Position[factors, ConsistentShiftMass[line], {1}]];
           cPos = Flatten[Position[factors, _?ConsistentShiftCouplingQ, {1}, Heads -> False]];
           If[Length[mPos] =!= 1 || Length[cPos] =!= 1, Return[$Failed]];
           c = factors[[First[cPos]]];
           If[!MatchQ[c, SARAH`Cp[__][SARAH`PL | SARAH`PR]], Return[$Failed]];
           chir = c[[1]];
           occ = ConsistentShiftOccurrences[factors, line];
           If[Length[occ] =!= 2, Return[$Failed]];
           (* bar end: the barred occurrence (Dirac) or the first one (Majorana) *)
           barOcc = If[Count[occ[[All,4]], True] === 1, First[Select[occ, #[[4]]&]], occ[[1]]];
           newIdx = If[i === Null, Null, ConsistentShiftNewIndex[]];
           fac = If[i === Null, factors, ConsistentShiftReindex[factors, barOcc, line, newIdx]];
           c = fac[[First[cPos]]];
           rest = Times @@ Delete[fac, List /@ Join[{lfPos}, mPos, cPos]];
           lineB = If[i === Null, line, {line[[1]], newIdx}];
           ma = ConsistentShiftMass[line];   mb = ConsistentShiftMass[lineB];
           xa = ConsistentShiftMass2[line];  xb = ConsistentShiftMass2[lineB];
           (* d = delta_{ab} = d(bar a, field b), db = conj(d(bar b, field a)),
              with a = field index (i), b = bar index (new) *)
           d  = ConsistentShiftMatrixElement[line[[1]], i, newIdx];
           db = Susyno`LieGroups`conj[ConsistentShiftMatrixElement[line[[1]], newIdx, i]];
           {ConsistentShiftAppendSum[sums, line, newIdx],
            rest c If[chir === SARAH`PL,
                      d  ma mb SelfEnergies`B0EffPot[xa, xb] - db SelfEnergies`G0EffPot[xa, xb]/2,
                      db ma mb SelfEnergies`B0EffPot[xa, xb] - d  SelfEnergies`G0EffPot[xa, xb]/2]}
          ];

(* T3 structure of the FFS self-energy with one insertion, for the trace
   chiralities {s1, s2} of the two vertices (L or R), masses
   {m1, m2, m3} = (inserted line before/after the insertion, other line),
   squared masses {x1, x2, x3} and insertion d P_L + db P_R *)
ConsistentShiftT3[{s1_, s2_}, {m1_, m2_, m3_}, {x1_, x2_, x3_}, d_, db_] :=
    Module[{X3 = x1 SelfEnergies`C0EffPot[x1, x2, x3] + SelfEnergies`B0EffPot[x2, x3],
            C3 = SelfEnergies`C0EffPot[x1, x2, x3]},
           Switch[{s1, s2},
                  {"L", "R"}, 2 (m1 d + m2 db) X3,
                  {"R", "L"}, 2 (m2 d + m1 db) X3,
                  {"L", "L"}, 2 (m3 db X3 + m1 m2 m3 d C3),
                  {"R", "R"}, 2 (m3 d X3 + m1 m2 m3 db C3)]
          ];

(* R5: mass insertions in the FFS self-energy monomials
   kappa G0(x_b, x_a) Cp1[X] conj[Cp2[Y]]  or
   kappa m_b m_a B0(x_b, x_a) Cp1[X] conj[Cp2[Y]],
   vertex 1: Cp1 = Cp[..., bar[F1_b], F2_a], vertex 2: conj of Cp2 *)
ConsistentShiftFermionSelfEnergy[{sums_List, factors_List}, lfPos_Integer, shifted_List] :=
    Module[{lf = factors[[lfPos]], type, c1Pos, c2Pos, c1, c2, args1, ferm, barLine, fieldLine,
            occBar, occField, mPos, rest, lambda, X, Y, result = {}, newIdx, fac, d, db,
            lineN, s1, s2},
           type = Head[lf];
           c1Pos = Flatten[Position[factors, SARAH`Cp[__][SARAH`PL | SARAH`PR], {1}, Heads -> False]];
           c2Pos = Flatten[Position[factors, Susyno`LieGroups`conj[SARAH`Cp[__][SARAH`PL | SARAH`PR]], {1}, Heads -> False]];
           If[Length[c1Pos] =!= 1 || Length[c2Pos] =!= 1, Return[$Failed]];
           c1 = factors[[First[c1Pos]]];  c2 = factors[[First[c2Pos]]];
           X = c1[[1]];  Y = c2[[1, 1]];
           args1 = ConsistentShiftCouplingArgs[c1];
           ferm = Select[args1, TreeMasses`IsFermion];
           If[Length[ferm] =!= 2, Return[$Failed]];
           (* bar line: barred field (Dirac) or the first one (Majorana) *)
           If[MatchQ[ferm[[1]], HoldPattern[SARAH`bar[_]]] || !MatchQ[ferm[[2]], HoldPattern[SARAH`bar[_]]],
              barLine = ConsistentShiftLine[ferm[[1]] /. SARAH`bar[f_] :> f];
              fieldLine = ConsistentShiftLine[ferm[[2]] /. SARAH`bar[f_] :> f],
              barLine = ConsistentShiftLine[ferm[[2]] /. SARAH`bar[f_] :> f];
              fieldLine = ConsistentShiftLine[ferm[[1]] /. SARAH`bar[f_] :> f]
             ];
           If[barLine === $Failed || fieldLine === $Failed, Return[$Failed]];
           mPos = Which[
               type =!= SelfEnergies`B0EffPot, {},
               (* the same one-dimensional fermion on both lines: m^2 *)
               barLine === fieldLine,
               Flatten[Position[factors, ConsistentShiftMass[barLine]^2, {1}]],
               True,
               Join[Flatten[Position[factors, ConsistentShiftMass[barLine], {1}]],
                    Flatten[Position[factors, ConsistentShiftMass[fieldLine], {1}]]]];
           If[type === SelfEnergies`B0EffPot && Length[DeleteDuplicates[mPos]] =!= If[barLine === fieldLine, 1, 2],
              Return[$Failed]];
           rest = Times @@ Delete[factors, List /@ Join[{lfPos, First[c1Pos], First[c2Pos]}, mPos]];
           lambda = If[type === SelfEnergies`G0EffPot, -rest, rest/2];
           (* occurrence positions of the two lines in the couplings: the
              bar line is the first fermion argument of the pair in both
              couplings, the field line the second *)
           occBar   = Select[ConsistentShiftOccurrences[factors, barLine],   MemberQ[{First[c1Pos], First[c2Pos]}, #[[1]]]&];
           occField = Select[ConsistentShiftOccurrences[factors, fieldLine], MemberQ[{First[c1Pos], First[c2Pos]}, #[[1]]]&];
           (* the same indexed line on both sides does not occur in SARAH's diagrams *)
           If[barLine === fieldLine && barLine[[2]] =!= Null, Return[$Failed]];
           If[(barLine[[2]] =!= Null && Length[occBar] =!= 2) ||
              (fieldLine[[2]] =!= Null && Length[occField] =!= 2), Return[$Failed]];
           (* field line insertion: from a (vertex 1) to a' (vertex 2) *)
           If[MemberQ[shifted, fieldLine[[1]]],
              newIdx = If[fieldLine[[2]] === Null, Null, ConsistentShiftNewIndex[]];
              fac = If[newIdx === Null, factors,
                       ConsistentShiftReindex[factors, First[Select[occField, #[[1]] === First[c2Pos]&]], fieldLine, newIdx]];
              lineN = If[newIdx === Null, fieldLine, {fieldLine[[1]], newIdx}];
              d  = ConsistentShiftMatrixElement[fieldLine[[1]], fieldLine[[2]], newIdx];
              db = Susyno`LieGroups`conj[ConsistentShiftMatrixElement[fieldLine[[1]], newIdx, fieldLine[[2]]]];
              s1 = If[X === SARAH`PL, "L", "R"];
              s2 = If[Y === SARAH`PL, "R", "L"];
              AppendTo[result,
                 {ConsistentShiftAppendSum[sums, fieldLine, newIdx],
                  lambda fac[[First[c1Pos]]] fac[[First[c2Pos]]] *
                  ConsistentShiftT3[{s1, s2},
                     {ConsistentShiftMass[fieldLine], ConsistentShiftMass[lineN], ConsistentShiftMass[barLine]},
                     {ConsistentShiftMass2[fieldLine], ConsistentShiftMass2[lineN], ConsistentShiftMass2[barLine]},
                     d, db]}];
             ];
           (* bar line insertion: from d (vertex 2) to e (vertex 1) *)
           If[MemberQ[shifted, barLine[[1]]],
              newIdx = If[barLine[[2]] === Null, Null, ConsistentShiftNewIndex[]];
              fac = If[newIdx === Null, factors,
                       ConsistentShiftReindex[factors, First[Select[occBar, #[[1]] === First[c1Pos]&]], barLine, newIdx]];
              lineN = If[newIdx === Null, barLine, {barLine[[1]], newIdx}];
              d  = ConsistentShiftMatrixElement[barLine[[1]], barLine[[2]], newIdx];
              db = Susyno`LieGroups`conj[ConsistentShiftMatrixElement[barLine[[1]], newIdx, barLine[[2]]]];
              s1 = If[Y === SARAH`PR, "L", "R"];
              s2 = If[X === SARAH`PL, "L", "R"];
              AppendTo[result,
                 {ConsistentShiftAppendSum[sums, barLine, newIdx],
                  lambda fac[[First[c1Pos]]] fac[[First[c2Pos]]] *
                  ConsistentShiftT3[{s1, s2},
                     {ConsistentShiftMass[barLine], ConsistentShiftMass[lineN], ConsistentShiftMass[fieldLine]},
                     {ConsistentShiftMass2[barLine], ConsistentShiftMass2[lineN], ConsistentShiftMass2[fieldLine]},
                     d, db]}];
             ];
           result
          ];

ConsistentShiftLoopFunctionQ[f_] :=
    MatchQ[f, (SelfEnergies`A0EffPot | SelfEnergies`B0EffPot | SelfEnergies`B1EffPot |
               SelfEnergies`B00EffPot | SelfEnergies`B22EffPot | SelfEnergies`F0EffPot |
               SelfEnergies`G0EffPot | SelfEnergies`H0EffPot)[__]];

ConsistentShiftFieldSymbols[c_?ConsistentShiftCouplingQ] :=
    ConsistentShiftCouplingArgs[ConsistentShiftCouplingCore[c]] /.
        {Susyno`LieGroups`conj[f_] :> f, SARAH`bar[f_] :> f} /. f_[{__}] :> f;

ConsistentShiftVectorOrGhostQ[fields_List] :=
    Or @@ ((TreeMasses`IsVector[#] || TreeMasses`IsGhost[#])& /@ Select[fields, MatchQ[#, _Symbol]&]);

(* shift of one monomial {sums, body}; returns a list of {sums, body}
   or $Failed *)
ConsistentShiftMonomial[{sums_List, mono_}, shifted_List, dependentCps_List] :=
    Module[{factors = If[Head[mono] === Times, List @@ mono, {mono}], lfPos, lf, lines,
            result = {}, k, ins},
           (* powers of couplings, as Cp[...]^2 for a real one-dimensional
              external field, are split into repeated factors, so that the
              ghost/vector test and the product rule see each coupling *)
           factors = Join @@ (Replace[#, {Power[c_?ConsistentShiftCouplingQ, n_Integer /; n > 0] :> ConstantArray[c, n],
                                          x_ :> {x}}]& /@ factors);
           (* diagrams with vector bosons or ghosts vanish in the gaugeless limit *)
           If[ConsistentShiftVectorOrGhostQ[Join @@ (ConsistentShiftFieldSymbols /@ Select[factors, ConsistentShiftCouplingQ])],
              Return[{}]];
           (* explicit dependence of the couplings (product rule) *)
           For[k = 1, k <= Length[factors], k++,
               (* the vertex rules have pattern left-hand sides *)
               If[ConsistentShiftCouplingQ[factors[[k]]] && dependentCps =!= {} &&
                  MatchQ[ConsistentShiftCouplingCore[factors[[k]]], Alternatives @@ dependentCps],
                  AppendTo[result, {sums, Times @@ ReplacePart[factors, k -> ConsistentShiftDerivativeCp[factors[[k]]]]}]
                 ];
              ];
           lfPos = Flatten[Position[factors, _?ConsistentShiftLoopFunctionQ, {1}, Heads -> False]];
           If[Length[lfPos] =!= 1, Return[$Failed]];
           lfPos = First[lfPos];
           lf = factors[[lfPos]];
           lines = ConsistentShiftLine /@ (List @@ lf);
           If[MemberQ[lines, $Failed], Return[$Failed]];
           Which[
               (* scalar lines: tadpole (SSS), SSSS and SSS self-energies *)
               And @@ (TreeMasses`IsScalar[#[[1]]]& /@ lines) &&
               MatchQ[Head[lf], SelfEnergies`A0EffPot | SelfEnergies`B0EffPot],
               For[k = 1, k <= Length[lines], k++,
                   If[MemberQ[shifted, lines[[k,1]]],
                      ins = ConsistentShiftScalarInsertion[{sums, factors}, lfPos, k, lines[[k]]];
                      If[ins === $Failed, Return[$Failed, Module]];
                      AppendTo[result, ins];
                     ];
                  ],
               (* fermion tadpole *)
               Length[lines] === 1 && TreeMasses`IsFermion[lines[[1,1]]] && Head[lf] === SelfEnergies`A0EffPot,
               If[MemberQ[shifted, lines[[1,1]]],
                  ins = ConsistentShiftFermionTadpole[{sums, factors}, lfPos, lines[[1]]];
                  If[ins === $Failed, Return[$Failed]];
                  AppendTo[result, ins];
                 ],
               (* FFS self-energy *)
               Length[lines] === 2 && And @@ (TreeMasses`IsFermion[#[[1]]]& /@ lines) &&
               MatchQ[Head[lf], SelfEnergies`G0EffPot | SelfEnergies`B0EffPot],
               If[MemberQ[shifted, lines[[1,1]]] || MemberQ[shifted, lines[[2,1]]],
                  ins = ConsistentShiftFermionSelfEnergy[{sums, factors}, lfPos, shifted];
                  If[ins === $Failed, Return[$Failed]];
                  result = Join[result, ins];
                 ],
               True,
               Return[$Failed]
           ];
           result
          ];

ConsistentShiftNestSums[{sums_List, body_}] :=
    Fold[SARAH`sum[#2[[1]], #2[[2]], #2[[3]], #1]&, body, Reverse[sums]];

(* shift of a 1-loop expression in the effective potential approximation *)
ConsistentShiftExpression[expr_, shifted_List, dependentCps_List] :=
    Module[{terms, monomials, shifts},
           terms = SplitSums[expr];
           monomials = Join @@ ((Function[t, {t[[1]], #}& /@
                                    If[Head[#] === Plus, List @@ #, {#}]&[Expand[t[[2]]]]]) /@ terms);
           shifts = ConsistentShiftMonomial[#, shifted, dependentCps]& /@ monomials;
           If[MemberQ[shifts, $Failed],
              Print["   unsupported diagram for the symbolic 2-loop shifts: ",
                    InputForm[First[Pick[monomials, (# === $Failed)& /@ shifts]][[2]]]];
              Return[$Failed]];
           Total[ConsistentShiftNestSums /@ (Join @@ shifts)]
          ];

(* Dirac fermion F with the mixing {U, V} (U^* M V^dagger = diag): True if
   the left-handed Weyl component of F is the second basis of the mass
   matrix (rotated by V), False if it is the first one (rotated by U),
   from DEFINITION[...][DiracSpinors] (F -> {left, conj[right]}) and
   DEFINITION[...][MatterSector] ({bases, {{w1, U}, {w2, V}}}); $Failed
   if the definitions do not determine it.  Examples: MSSM Cha ->
   {Lm, conj[Lp]} with {{Lm, UM}, {Lp, UP}} (False), MRSSM Cha1 ->
   {Lp1, conj[Lm1]} with {{Lm1, UM1}, {Lp1, UP1}} (True). *)
ConsistentShiftDiracLeftIsSecondQ[field_, {u_, v_}] :=
    Module[{dirac, matter, left},
           dirac = SARAH`DEFINITION[FlexibleSUSY`FSEigenstates][SARAH`DiracSpinors];
           matter = SARAH`DEFINITION[FlexibleSUSY`FSEigenstates][SARAH`MatterSector];
           If[!ListQ[dirac] || !ListQ[matter], Return[$Failed]];
           left = Cases[dirac, (Rule | RuleDelayed)[field, {l_, _}] :> l];
           matter = Cases[matter, {_, {{w1_, u}, {w2_, v}}} :> {w1, w2}];
           If[Length[left] =!= 1 || Length[matter] =!= 1, Return[$Failed]];
           left = First[left];
           Which[left === matter[[1,1]], False,
                 left === matter[[1,2]], True,
                 True, $Failed]
          ];
ConsistentShiftDiracLeftIsSecondQ[___] := $Failed;

(* mixing of a mass matrix: {} (none), Z (scalars, Majorana) or {U, V} (Dirac) *)
ConsistentShiftRotationCode[field_, mixing_, dim_Integer] :=
    Module[{name = ConsistentShiftMatrixName[field], fieldStr = CConversion`ToValidCSymbolString[field],
            mtype = "Eigen::Matrix<std::complex<double>," <> ToString[dim] <> "," <> ToString[dim] <> ">"},
           "{\n" <> IndentText[
               "const auto dm = get_shift_mass_matrix_" <> fieldStr <> "();\n" <>
               Which[
                   dim == 1,
                   name <> " = dm;\n",
                   TreeMasses`IsScalar[field] && Head[mixing] === Symbol,
                   "const " <> mtype <> " Z = get_" <> CConversion`ToValidCSymbolString[mixing] <>
                   "().template cast<std::complex<double> >();\n" <>
                   name <> " = Z * dm * Z.adjoint();\n",
                   TreeMasses`IsFermion[field] && Head[mixing] === List && Length[mixing] === 2 &&
                   BooleanQ[ConsistentShiftDiracLeftIsSecondQ[field, mixing]],
                   "const " <> mtype <> " U = get_" <> CConversion`ToValidCSymbolString[mixing[[1]]] <>
                   "().template cast<std::complex<double> >();\n" <>
                   "const " <> mtype <> " V = get_" <> CConversion`ToValidCSymbolString[mixing[[2]]] <>
                   "().template cast<std::complex<double> >();\n" <>
                   If[ConsistentShiftDiracLeftIsSecondQ[field, mixing],
                      "// orientation of the left-handed coupling: (bar, field);\n" <>
                      "// the left-handed component is rotated by " <>
                      CConversion`ToValidCSymbolString[mixing[[2]]] <> "\n" <>
                      name <> " = U.conjugate() * dm * V.adjoint();\n",
                      "// orientation of the left-handed coupling: (bar, field);\n" <>
                      "// the left-handed component is rotated by " <>
                      CConversion`ToValidCSymbolString[mixing[[1]]] <> "\n" <>
                      name <> " = (U.conjugate() * dm * V.adjoint()).transpose();\n"],
                   TreeMasses`IsFermion[field] && Head[mixing] === Symbol,
                   "const " <> mtype <> " N = get_" <> CConversion`ToValidCSymbolString[mixing] <>
                   "().template cast<std::complex<double> >();\n" <>
                   name <> " = N.conjugate() * dm * N.adjoint();\n",
                   True, Return[$Failed]
               ]] <> "}\n"
          ];

(* zeros the shift matrices within the blocks of massless (frozen)
   Goldstone bosons, as freeze_goldstone_masses() *)
ConsistentShiftFreezeCode[field_, goldstones_List] :=
    Module[{name = ConsistentShiftMatrixName[field], fieldStr = CConversion`ToValidCSymbolString[field],
            idx = Cases[goldstones, field[{i_Integer}] :> i - 1], n},
           n = Length[idx];
           Which[
               MemberQ[goldstones, field],
               "if (std::abs(SignedSqr(M" <> fieldStr <> ")) < threshold) {\n   " <> name <> " = 0.;\n}\n",
               n > 0,
               "{\n" <> IndentText[
                   "const std::array<int," <> ToString[n] <> "> goldstones{" <>
                   StringRiffle[ToString /@ idx, ", "] <> "};\n" <>
                   "std::array<bool," <> ToString[n] <> "> frozen{};\n" <>
                   "for (int k = 0; k < " <> ToString[n] <> "; k++) {\n" <>
                   "   frozen[k] = std::abs(SignedSqr(M" <> fieldStr <> "(goldstones[k]))) < threshold;\n}\n" <>
                   "for (int k = 0; k < " <> ToString[n] <> "; k++) {\n" <>
                   "   for (int l = 0; l < " <> ToString[n] <> "; l++) {\n" <>
                   "      if (frozen[k] && frozen[l]) {\n" <>
                   "         " <> name <> "(goldstones[k], goldstones[l]) = 0.;\n" <>
                   "      }\n   }\n}\n"] <> "}\n",
               True, ""
           ]
          ];

ConsistentShiftMassMatrixFunction::dim =
    "Shift of the mass matrix of the one-dimensional field `1` is not a scalar: `2`";

ConsistentShiftMassMatrixFunction[field_, dmm_, dim_Integer] :=
    Module[{matrix = dmm, fieldStr = CConversion`ToValidCSymbolString[field], type, body, i, k},
           matrix = TreeMasses`StripGenerators[matrix, {SARAH`ct1, SARAH`ct2, SARAH`ct3, SARAH`ct4}];
           (* the mass matrix of a one-dimensional field is x, {x} or {{x}} *)
           If[dim == 1, While[ListQ[matrix] && Length[matrix] == 1, matrix = First[matrix]]];
           Utils`AssertOrQuit[dim > 1 || !ListQ[matrix], ConsistentShiftMassMatrixFunction::dim,
                              ToString[field], InputForm[matrix]];
           type = If[dim == 1, "std::complex<double>",
                     "Eigen::Matrix<std::complex<double>," <> ToString[dim] <> "," <> ToString[dim] <> ">"];
           body = Parameters`CreateLocalConstRefsForInputParameters[matrix, "LOCALINPUT"] <> "\n" <>
                  type <> " dm" <> If[dim == 1, ";\n", "(" <> type <> "::Zero());\n"];
           If[dim == 1,
              body = body <> "dm = " <> CConversion`RValueToCFormString[matrix] <> ";\n",
              For[i = 1, i <= dim, i++,
                  For[k = 1, k <= dim, k++,
                      If[matrix[[i,k]] =!= 0,
                         body = body <> "dm(" <> ToString[i-1] <> "," <> ToString[k-1] <> ") = " <>
                                CConversion`RValueToCFormString[matrix[[i,k]]] <> ";\n"];
                     ];
                 ];
             ];
           body = body <> "\nreturn dm;\n";
           {type <> " get_shift_mass_matrix_" <> fieldStr <> "() const;\n",
            type <> " CLASSNAME::get_shift_mass_matrix_" <> fieldStr <> "() const\n{\n" <>
            IndentText[WrapLines[body]] <> "}\n\n"}
          ];

ConsistentShiftsUnavailable[reason_String] :=
    (If[FlexibleSUSY`UseHiggs2Loop === True,
        Print["Note: the 2-loop shifts of the consistent EWSB solution are calculated numerically: ", reason]];
     <|"Available" -> False, "Prototypes" -> "", "Members" -> "",
       "Functions" -> "Eigen::MatrixXd CLASSNAME::self_energy_hh_1loop_shift_matrix() const\n{\n   return Eigen::MatrixXd(0, 0);\n}\n\n" <>
                      "Eigen::MatrixXd CLASSNAME::self_energy_Ah_1loop_shift_matrix() const\n{\n   return Eigen::MatrixXd(0, 0);\n}\n",
       "SetDirection" -> "(void)dx;\n", "FillTadpoles" -> ""|>);

CreateConsistentShiftFunctions[nPointFunctions_List, vertexRules_List, higgsAndIdx_List,
                               massMatrices_List, outputs_List] :=
    Module[{higgs = SARAH`HiggsBoson, pseudo = If[ValueQ[SARAH`PseudoScalar], SARAH`PseudoScalar, Null],
            relevant, relevantVertexRules, dependentRules, dependentCps, derivVertexFunctions,
            vertexFunctionNames, shiftedMatrices = {}, shifted, nPF, shiftNPFs = {}, mm, field, mixing, dim,
            dmm, prototypes = "", definitions = "", members = "", setDirection = "", proto, def, code,
            goldstones, fillTadpoles, seHiggs, sePseudo, i, dependence},
           If[FlexibleSUSY`UseHiggs2Loop =!= True,
              Return[ConsistentShiftsUnavailable["no auto-generated 2-loop Higgs mass corrections"]]];
           If[!(And @@ (ConsistentShiftOutputSupportedQ /@ outputs)),
              Return[ConsistentShiftsUnavailable["EWSB output parameters " <> ToString[InputForm[outputs]] <>
                                                 " (model parameters, their entries, or their real or imaginary parts are supported)"]]];
           (* with EWSB substitutions, the outputs change other parameters *)
           If[FlexibleSUSY`EWSBSubstitutions =!= {},
              Return[ConsistentShiftsUnavailable["EWSB substitutions"]]];
           dependence = ConsistentShiftDependencePattern[outputs];
           relevant = Select[nPointFunctions,
                             (Head[#] === SelfEnergies`Tadpole && EffPotFieldMatchQ[GetField[#], higgs]) ||
                             (Head[#] === SelfEnergies`FSSelfEnergy && EffPotFieldMatchQ[GetField[#], higgs]) ||
                             (pseudo =!= Null && Head[#] === SelfEnergies`FSSelfEnergy && EffPotFieldMatchQ[GetField[#], pseudo])&];
           relevant = ToEffPotNPointFunction /@ relevant;
           relevantVertexRules = Cases[vertexRules, r:(Rule[a_,b_] /; !FreeQ[relevant,a]) :> r];
           (* explicit derivatives of the couplings which depend on the EWSB output parameters *)
           dependentRules = Select[relevantVertexRules, !FreeQ[#[[2]], dependence]&];
           (* the vertices have SARAH's indices, counted from 1 *)
           dependentRules = (ConsistentShiftDerivativeCp[#[[1]]] -> ConsistentShiftAlongDirection[#[[2]], outputs, 1])& /@ dependentRules;
           If[MemberQ[dependentRules[[All,2]], $Failed],
              Return[ConsistentShiftsUnavailable["derivative of a coupling"]]];
           dependentRules = Select[dependentRules, #[[2]] =!= 0&];
           dependentCps = dependentRules[[All,1]] /. SARAH`Cp[SelfEnergies`ConsistentShiftDerivative, args__] :> SARAH`Cp[args];
           (* shift matrices of the scalar and fermion fields whose mass matrices depend on the outputs *)
           For[i = 1, i <= Length[massMatrices], i++,
               mm = TreeMasses`GetMassMatrix[massMatrices[[i]]];
               field = TreeMasses`GetMassEigenstate[massMatrices[[i]]];
               mixing = TreeMasses`GetMixingMatrixSymbol[massMatrices[[i]]];
               If[!(TreeMasses`IsScalar[field] || TreeMasses`IsFermion[field]) || FreeQ[mm, dependence],
                  Continue[]];
               (* the mass matrices have indices counted from 0 *)
               dmm = ConsistentShiftAlongDirection[mm, outputs, 0];
               If[dmm === $Failed, Return[ConsistentShiftsUnavailable["derivative of the mass matrix of " <> ToString[field]], Module]];
               If[Union[Flatten[{dmm}] /. 0. -> 0] === {0}, Continue[]];
               dim = TreeMasses`GetDimension[field];
               If[dim > 1 && (mixing === Null || mixing === {}),
                  Return[ConsistentShiftsUnavailable["unmixed field " <> ToString[field]], Module]];
               AppendTo[shiftedMatrices, {field, mixing, dmm, dim}];
              ];
           shifted = shiftedMatrices[[All,1]];
           (* shifted n-point functions *)
           For[i = 1, i <= Length[relevant], i++,
               nPF = relevant[[i]];
               code = ConsistentShiftExpression[GetExpression[nPF], shifted, dependentCps];
               If[code === $Failed,
                  Return[ConsistentShiftsUnavailable["unsupported diagram in " <> ToString[GetField[nPF]]], Module]];
               AppendTo[shiftNPFs, Head[nPF][GetField[nPF], code]];
              ];
           (* coupling functions *)
           derivVertexFunctions = CreateVertexExpressions[dependentRules];
           vertexFunctionNames = Join[CreateVertexExpressions[relevantVertexRules][[3]], derivVertexFunctions[[3]]];
           prototypes = derivVertexFunctions[[1]];
           definitions = derivVertexFunctions[[2]];
           Do[
               {proto, def} = CreateNPointFunction[n, vertexFunctionNames, 1];
               prototypes = prototypes <> RenameToShift[proto];
               definitions = definitions <> RenameToShift[def];
               , {n, shiftNPFs}];
           (* shift matrices *)
           goldstones = DeleteDuplicates[TreeMasses`GetGoldstoneBosons[] /.
                                         {Susyno`LieGroups`conj -> Identity, SARAH`bar -> Identity}];
           setDirection = StringJoin[(CConversion`ToValidCSymbolString[ConsistentShiftDxSymbol[outputs[[#]]]] <>
                                      " = dx(" <> ToString[# - 1] <> ");\n")& /@ Range[Length[outputs]]] <> "\n";
           members = StringJoin[("double " <> CConversion`ToValidCSymbolString[ConsistentShiftDxSymbol[#]] <> "{};\n")& /@ outputs];
           Do[
               {field, mixing, dmm, dim} = sm;
               {proto, def} = ConsistentShiftMassMatrixFunction[field, dmm, dim];
               prototypes = prototypes <> proto;
               definitions = definitions <> def;
               members = members <>
                         If[dim == 1, "std::complex<double> ",
                            "Eigen::Matrix<std::complex<double>," <> ToString[dim] <> "," <> ToString[dim] <> "> "] <>
                         ConsistentShiftMatrixName[field] <> "{};\n";
               code = ConsistentShiftRotationCode[field, mixing, dim];
               If[code === $Failed, Return[ConsistentShiftsUnavailable["mixing of " <> ToString[field]], Module]];
               setDirection = setDirection <> code <> ConsistentShiftFreezeCode[field, goldstones];
               , {sm, shiftedMatrices}];
           fillTadpoles = RenameToShift[FillArrayWithLoopTadpoles[1, higgsAndIdx, "tadpole", "+", ""]];
           seHiggs = CreateEffPotSelfEnergyMatrixFunction[higgs, shiftNPFs, "self_energy_hh_1loop_shift_matrix", "_shift"];
           sePseudo = If[pseudo === Null,
                         "Eigen::MatrixXd CLASSNAME::self_energy_Ah_1loop_shift_matrix() const\n{\n   return Eigen::MatrixXd(0, 0);\n}\n",
                         CreateEffPotSelfEnergyMatrixFunction[pseudo, shiftNPFs, "self_energy_Ah_1loop_shift_matrix", "_shift"]];
           Print["   symbolic 2-loop shifts: ", Length[shifted], " shifted fields ", shifted, ", ",
                 Length[dependentRules], " coupling derivatives"];
           <|"Available" -> True,
             "Prototypes" -> prototypes,
             "Functions" -> definitions <> "\n" <> seHiggs <> "\n" <> sePseudo,
             "Members" -> members,
             "SetDirection" -> setDirection,
             "FillTadpoles" -> fillTadpoles|>
          ];

Utils`MakeUnknownInputDefinition[CreateConsistentShiftFunctions];

RenameToShift[str_String] :=
    StringReplace[str, RegularExpression["(tadpole|self_energy)_([A-Za-z0-9]+)_1loop\\("] -> "$1_$2_1loop_shift("];

(* Jacobian of the tree-level EWSB eqs. w.r.t. the EWSB output
   parameters, J(i,j) = d eq_i / d x_j, which gives the direction of
   the 2-loop shifts, dx = J^-1 t (the tree-level EWSB eqs. with loop
   tadpoles t read eq(x) = t).

   If there are fewer outputs than EWSB eqs. (e.g. the CP-odd eqs. of
   CP-violating models, of which one is linearly dependent), the rows
   of the linearly independent eqs., which the tree-level EWSB solution
   solves, contain the derivatives w.r.t. the outputs (columns 0 to
   number of outputs - 1), and each row of a linearly dependent eq. a 1
   in one of the remaining columns.  Then dx = J^-1 t contains the
   change of the outputs from the independent eqs. and in the remaining
   entries the tadpoles of the dependent ones (not used).

   ewsbEquations: all EWSB eqs. (with tadpole[i], i counted from 1),
   independentEquations: the linearly independent ones, outputs: the
   EWSB output parameters (indices counted from 0) *)
CreateEWSBJacobian[ewsbEquations_List, independentEquations_List, outputs_List] :=
    Module[{n = Length[ewsbEquations], nOut = Length[outputs], eqs, body = "", i, j, d, type,
            dxs, rows, dependentRows, unavailable, entry},
           type = "Eigen::Matrix<double," <> ToString[n] <> "," <> ToString[n] <> ">";
           unavailable = {False, type <> " CLASSNAME::ewsb_jacobian() const\n{\n   return " <> type <> "::Zero();\n}\n"};
           (* row of each independent eq.: index of its tadpole *)
           rows = Cases[#, FlexibleSUSY`tadpole[k_Integer] :> k - 1, {0, Infinity}]& /@ independentEquations;
           If[n == 0 || nOut =!= Length[independentEquations] || !MatchQ[rows, {{_Integer}..}] ||
              FlexibleSUSY`EWSBSubstitutions =!= {} ||
              !(And @@ (ConsistentShiftOutputSupportedQ /@ outputs)),
              Return[unavailable]];
           rows = Flatten[rows];
           dependentRows = Complement[Range[0, n - 1], rows];
           If[!DuplicateFreeQ[rows] || Length[dependentRows] =!= n - nOut || Max[rows] >= n,
              Return[unavailable]];
           eqs = independentEquations /. FlexibleSUSY`tadpole[_] -> 0;
           dxs = ConsistentShiftDxSymbol /@ outputs;
           For[i = 1, i <= nOut, i++,
               (* the EWSB eqs. have indices counted from 0 *)
               d = ConsistentShiftAlongDirection[eqs[[i]], outputs, 0];
               If[d === $Failed, Return[unavailable, Module]];
               For[j = 1, j <= nOut, j++,
                   (* the derivative is real-linear in the directions *)
                   entry = d /. Thread[dxs -> UnitVector[nOut, j]];
                   If[entry =!= 0,
                      body = body <> "jac(" <> ToString[rows[[i]]] <> "," <> ToString[j-1] <> ") = " <>
                             CConversion`CastTo[CConversion`RValueToCFormString[entry],
                                 CConversion`ScalarType[CConversion`realScalarCType]] <> ";\n"];
                  ];
              ];
           If[dependentRows =!= {},
              body = body <> "\n// linearly dependent EWSB eqs.\n" <>
                     StringJoin[MapIndexed[("jac(" <> ToString[#1] <> "," <> ToString[nOut + First[#2] - 1] <> ") = 1.;\n")&,
                                           dependentRows]]];
           {True,
            type <> " CLASSNAME::ewsb_jacobian() const\n{\n" <>
            IndentText[WrapLines[
                Parameters`CreateLocalConstRefsForInputParameters[eqs, "LOCALINPUT"] <> "\n" <>
                type <> " jac(" <> type <> "::Zero());\n\n" <> body <> "\nreturn jac;\n"]] <>
            "}\n"}
          ];

Utils`MakeUnknownInputDefinition[CreateEWSBJacobian];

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
