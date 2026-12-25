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

TabulateCalls::usage="TabulateCalls[terms, couplingHeads, ext, fixed]
converts the terms (simplified with Parameters`SimplifyForCConversion)
to C++ strings in which the loop functions and the couplings
(couplingHeads) are replaced by look-ups in tables, which are calculated
once.  ext = {\"gO1\" -> {lo, hi}, ...} gives the ranges of the external
indices that the tables run over; fixed = {\"gO1\", ...} are indices
that are fixed (function arguments), which the tables don't run over.
Each term evaluates to the same value, to the last bit, as without the
tables.  Returns {table definitions (C++), {term strings}}.";
CreateVertexExpressions::usage="creates C/C++ functions for the
given list of vertices";

CreateNPointFunctions::usage="creates C/C++ functions for the
given list of self-energies and tadpoles";

CreateSelfEnergyFunctionName::usage="creates self-energy function name
for a given field";

CreateHeavySelfEnergyFunctionName::usage="creates heavy self-energy
function name for a given field";

CreateHeavyRotatedSelfEnergyFunctionName::usage="creates heavy rotated
self-energy function name for a given field";

CalcSARAHLoopCorrections::usage = "CalcSARAHLoopCorrections[eigenstates]
calls SARAH`CalcLoopCorrections[eigenstates] with the 1-loop self-energy
diagrams of complex external fields corrected by
FixDiagramsOfComplexField.";

FixDiagramsOfComplexField::usage = "FixDiagramsOfComplexField[x, diagrams]
corrects SARAH's list of 1-loop self-energy diagrams with two 3-point
vertices (SARAH`ThreeParticleVertex2[x]) for a complex external field x:
it adds the diagrams SARAH drops as complex conjugates of others, and sets
the symmetry factor to 1/2 if the two fields at the vertex are identical
and 1 otherwise.  A self-conjugate x is returned unchanged.";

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

(* SARAH (checked with 4.15.5) lists the 1-loop self-energy diagrams with
   two 3-point vertices in ThreeParticleVertex2[x] as
   {f1, f2, Cp[conj[x], f1, f2], type, colour factor, symmetry factor}.
   Two of its rules are right only for a self-conjugate external field x,
   whose result SARAH doubles later (AddLoopScalar, AddLoopVector):

   1. It drops a diagram whose vertex is the complex conjugate of one
      listed before.  For a complex x the conjugate of Cp[conj[x], x, Y]
      is Cp[x, conj[x], conj[Y]], which is the vertex of the separate
      diagram Cp[conj[x], x, conj[Y]] if Y is complex.  Example: the
      self-energy of the stop in the MRSSM has the loop of (Su, Rh) but
      not the one of (Su, conj[Rh]), which is the only one for the
      right-handed stop.

   2. Its symmetry factor (CalculateSymmetryFactor) is 1/2 for the
      fields {conj[F], F} and 1/2 or 1/4 for self-conjugate fields.  For a
      complex x it must be 1/2 if f1 and f2 are identical (e.g. hh, hh or
      Chi, Chi at the vertex) and 1 otherwise.  Example: the sfermion
      loops of the self-energy of the complex neutral R-Higgs of the
      MRSSM got an extra 1/2. *)

StripDiagramIndices[expr_] := expr /. f_[{__Symbol}] :> f;

DiagramVertexKey[diagram_List] :=
    Sort[List @@ StripDiagramIndices[diagram[[3]]]];

DiagramSymmetryFactor[f1_, f2_] := If[f1 === f2, 1/2, 1];

FixDiagramSymmetryFactor[diagram:{_, _, _SARAH`Cp, _, _, _}] :=
    ReplacePart[diagram, 6 -> DiagramSymmetryFactor[diagram[[1]], diagram[[2]]]];

FixDiagramSymmetryFactor[diagram_] := diagram;

(* field with indices, f, conjugated; plain is f without indices *)
ConjugateIndexedField[f_, plain_] :=
    If[MatchQ[f, _Susyno`LieGroups`conj | _SARAH`bar],
       First[f],
       Head[SARAH`AntiField[plain]][f]
      ];

(* the diagram that SARAH drops as complex conjugate of diagram (rule 1
   above), with the field in the loop at position pos (1 or 2) of the
   vertex conjugated, or Nothing *)
ConjugateDiagramPartner[x_, diagram:{_, _, _SARAH`Cp, _, _, _}, pos_Integer] :=
    Module[{other = 3 - pos, partner},
           If[diagram[[pos]] =!= x || SARAH`AntiField[diagram[[other]]] === diagram[[other]],
              Return[Nothing]];
           partner = ReplacePart[diagram, {
               other -> SARAH`AntiField[diagram[[other]]],
               {3, other + 1} -> ConjugateIndexedField[diagram[[3, other + 1]], diagram[[other]]]}];
           FixDiagramSymmetryFactor[partner]
          ];

ConjugateDiagramPartner[_, _, _] := Nothing;

FixDiagramsOfComplexField[x_, diagrams_] :=
    Module[{fixed, keys, partners},
           If[!ListQ[diagrams] || SARAH`AntiField[x] === x, Return[diagrams]];
           fixed = FixDiagramSymmetryFactor /@ diagrams;
           keys = DiagramVertexKey /@ fixed;
           partners = Join @@ ({ConjugateDiagramPartner[x, #, 1],
                                ConjugateDiagramPartner[x, #, 2]}& /@ fixed);
           partners = DeleteDuplicatesBy[partners, DiagramVertexKey];
           partners = Select[partners, !MemberQ[keys, DiagramVertexKey[#]]&];
           Join[fixed, partners]
          ];

CalcSARAHLoopCorrections[eigenstates_] :=
    Module[{sarahDiagrams},
           If[DownValues[SARAH`ThreeParticleVertex2] === {},
              Print["Warning: SARAH`ThreeParticleVertex2 is not defined in this SARAH version,",
                    " so the 1-loop self-energies of complex fields may lack diagrams."];
              Return[SARAH`CalcLoopCorrections[eigenstates]]];
           DownValues[sarahDiagrams] =
               DownValues[SARAH`ThreeParticleVertex2] /.
                   HoldPattern[SARAH`ThreeParticleVertex2] -> sarahDiagrams;
           Block[{SARAH`ThreeParticleVertex2},
                 SARAH`ThreeParticleVertex2[x_] :=
                     FixDiagramsOfComplexField[x, sarahDiagrams[x]];
                 SARAH`CalcLoopCorrections[eigenstates]
                ]
          ];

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

D[SelfEnergies`FSSelfEnergy[particle_, expr_], mom2_] ^:= SelfEnergies`FSSelfEnergyDerivative[particle, D[expr, mom2]];

Derivative[1, 0, 0][B0][p2_, m12_, m22_] := DB0[p2, m12, m22];
Derivative[1, 0, 0][F0][p2_, m12_, m22_] := DF0[p2, m12, m22];
Derivative[1, 0, 0][G0][p2_, m12_, m22_] := DG0[p2, m12, m22];

GetExpression[selfEnergy_SelfEnergies`FSSelfEnergy] :=
    selfEnergy[[2]];

GetExpression[selfEnergy_SelfEnergies`FSSelfEnergyDerivative] :=
    selfEnergy[[2]];

GetExpression[selfEnergy_SelfEnergies`FSHeavySelfEnergy] :=
    selfEnergy[[2]];

GetExpression[selfEnergy_SelfEnergies`FSHeavyRotatedSelfEnergy] :=
    selfEnergy[[2]];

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

RemoveSMParticles[SelfEnergies`Tadpole[p_,expr__], _] :=
    SelfEnergies`Tadpole[p,expr];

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
    Module[{k, field, result = lst},
           For[k = 1, k <= Length[result], k++,
               field = GetField[result[[k]]];
               (* self energies or tadpoles *)
               If[ListQ[field],
                  If[GetDimension[field[[1]]] > 1,
                     result[[k,1,1]] = field[[1]][(List@idx)[[1]]];
                  ];
                  If[GetDimension[field[[2]]] > 1,
                     result[[k,1,2]] = field[[2]][(List@idx)[[2]]];
                  ],
                  If[GetDimension[field] > 1,
                     result[[k,1]] = field[idx];
                  ]
               ]
           ];
           result
          ];

(* If the external field has dimension 1, remove it's indices.  For
   example in the Glu self-energy, terms appear of the form

      Cp[Glu[{gO2}], conj[Sd[{gI1}]], Fd[{gI2}]]

   Since Glu has dimension 1, the C variables Glu is a double and must
   therefore not be accessed in the form Glu(gO2).
 *)
Remove1DimensionalFieldIndices[lst_List] :=
    Module[{i, k, fields, result = lst},
           For[k = 1, k <= Length[result], k++,
               fields = GetField[result[[k]]] /. {f__}[_] :> {f};
               For[i = 1, i <= Length[fields], i++,
                   If[GetDimension[fields[[i]]] == 1,
                      result[[k,2]] = result[[k,2]] /. fields[[i]][{__}] :> fields[[i]];
                     ];
                  ]
              ];
           result
          ];

(* decompose fermionic self-energies into L,R,S parts *)
SplitFermionSelfEnergies[lst_List] :=
    Module[{result = lst, k, field, expr, fermionSE},
           (* filter out all fermionic self-energies *)
           fermionSE = Cases[result, SelfEnergies`FSSelfEnergy[_, List[__]]];
           result = Select[result, (Head[GetExpression[#]] =!= List)&];
           (* decompose fermionic self-energies into L,R,S parts *)
           For[k = 1, k <= Length[fermionSE], k++,
               field = GetField[fermionSE[[k]]];
               expr = GetExpression[fermionSE[[k]]];
               If[Length[expr] != 3,
                  Print["Error: self-energy of ", field, " does not have 3 parts"];
                  Continue[];
                 ];
               AppendTo[result, SelfEnergies`FSSelfEnergy[field[1]       , expr[[1]]]];
               AppendTo[result, SelfEnergies`FSSelfEnergy[field[SARAH`PR], expr[[2]]]];
               AppendTo[result, SelfEnergies`FSSelfEnergy[field[SARAH`PL], expr[[3]]]];
              ];
           result
          ];

ConvertSarahTadpoles[DeleteLightFieldContrubtions[tadpoles_,_,_]] :=
    ConvertSarahTadpoles[tadpoles];

ConvertSarahTadpoles[tadpoles_List] :=
    Module[{result},
           result = (SelfEnergies`Tadpole @@@ tadpoles) /. CreateMassEigenstateReplacements[];
           result = CheckColorPlaceholders[result, "tadpoles"];
           result = AppendFieldIndices[result, SARAH`gO1];
           result /. SARAH`Mass -> FlexibleSUSY`M
          ];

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

(* SARAH can't compute the colour factor of a contact (4-point) term
   when a colour index occurs more than twice among its fields, as in
   the gluon self-energy with coloured scalars in the loop
   (VG VG conj[S] S): CalculateColorFactor4 in SARAH's
   Package/processes.m then returns the placeholder 999, e.g.
   999*sum[gI1, 1, 6, A0[Mass2[Sd[{gI1}]]]*Cp[VG, VG, conj[Sd[{gI1}]], Sd[{gI1}]]],
   or 999/2 for a real scalar.  Replace it by SARAH's symbol for an
   unresolved colour factor, C: as for the scalar self-energies, the
   vertex of such a coupling is then contracted over the internal colour
   indices (Vertices`Private`ResolveColorFactor), and C is set to 1.  This
   gives the colour factor Tr[{T^a, T^a}] of the seagull diagram, which
   makes the gluon self-energy transverse (Pi_VG(0) = 0). *)
ReplaceUnresolvedContactColorFactors[expr_] :=
    expr /. Times[n:(_Integer|_Rational), rest__] /;
             Numerator[n] === 999 && !FreeQ[{rest}, SARAH`Cp[_, _, _, _]] :>
             n/999 C Times[rest];

(* SARAH writes the number 999 for a colour factor it couldn't compute:
   CalculateColorFactor4 for contact terms (replaced above), and
   ChargeFactor (Package/processes.m) for a 3-point loop without a
   shared colour index.  A placeholder left after the conversion would
   enter the generated code as a factor 999, so stop instead. *)
ColorPlaceholderQ[n:(_Integer|_Rational)] := Abs[Numerator[n]] === 999;
ColorPlaceholderQ[_] := False;

CheckColorPlaceholders[expr_, what_String] :=
    Module[{left = Cases[expr, (SelfEnergies`FSSelfEnergy|SelfEnergies`Tadpole)[f_, e__] /;
                                  !FreeQ[{e}, _?ColorPlaceholderQ] :> f]},
           Utils`AssertOrQuit[left === {}, CheckColorPlaceholders::left, what, left];
           expr
          ];

CheckColorPlaceholders::left = "The `1` of `2` contain SARAH's \
placeholder 999 for a colour factor it couldn't compute.  FlexibleSUSY \
can't resolve it; please report the model at \
https://github.com/FlexibleSUSY/FlexibleSUSY/issues.";

(* true if field is a field for which test gives True, or such a field
   with indices *)
IsFieldWithOrWithoutIndices[field_, test_] :=
    TrueQ[test[field]] || MatchQ[field, f_[_] /; TrueQ[test[f]]];

(* the fermion self-energies of the fields that pass fieldTest (both
   external fields), with the given head, to which removeLight is applied *)
HeavySelfEnergies[selfEnergies_List, fieldTest_, head_, removeLight_] :=
    removeLight /@ Cases[selfEnergies,
                         SelfEnergies`FSSelfEnergy[{p1_, p2_}[lor_], expr__] /;
                            IsFieldWithOrWithoutIndices[p1, fieldTest] &&
                            IsFieldWithOrWithoutIndices[p2, fieldTest] :>
                            head[{p1, p2}[lor], expr]];

ConvertSarahSelfEnergies[selfEnergies_List] :=
    Module[{result, noGluon, isBottomOrLepton, isTop,
            tQuark = TreeMasses`GetSMTopQuarkMultiplet[],
            bQuark = TreeMasses`GetSMBottomQuarkMultiplet[]
           },
           result = (SelfEnergies`FSSelfEnergy @@@ selfEnergies) /. CreateMassEigenstateReplacements[];
           result = ReplaceUnresolvedContactColorFactors[result];
           result = CheckColorPlaceholders[result, "self-energies"];
           result = SwapExternalIndicesOfContactTerms[result];
           result = AppendFieldIndices[result, SARAH`gO1, SARAH`gO2];
           result = SplitFermionSelfEnergies[result];
           result = Remove1DimensionalFieldIndices[result];
           (* the heavy self-energies of the SM fermions, from which the
              low-scale thresholds of their masses are calculated:
              bottom and charged leptons with the BSM particles, W, Z, Higgs
              and Goldstone bosons in the loop; top without the gluon (and
              without the gluino if the MSSM 2-loop corrections are used),
              in the rotated and the unrotated basis *)
           noGluon = If[FlexibleSUSY`UseMSSMYukawa2Loop === True,
                        {SARAH`VectorG, SARAH`Gluino},
                        SARAH`VectorG];
           isBottomOrLepton = (# === bQuark || TreeMasses`IsSMChargedLepton[#])&;
           isTop = (# === tQuark)&;
           result = Join[
               result,
               HeavySelfEnergies[result, isBottomOrLepton, SelfEnergies`FSHeavyRotatedSelfEnergy,
                                 ReplaceUnrotatedFields[RemoveSMParticles[#, False, {SARAH`VectorZ, SARAH`VectorW, SARAH`HiggsBoson}]]&],
               HeavySelfEnergies[result, isTop, SelfEnergies`FSHeavyRotatedSelfEnergy,
                                 ReplaceUnrotatedFields[RemoveParticle[#, noGluon]]&],
               HeavySelfEnergies[result, isTop, SelfEnergies`FSHeavySelfEnergy,
                                 RemoveParticle[#, noGluon]&]
           ];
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
                     Parameters`CreateLocalConstRefsNoCopy[expr]
                    ] <> "\n" <>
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

CreateSelfEnergyDerivativeFunctionName[field_, loops_] :=
    "self_energy_" <> ExtractFieldName[field] <> "_" <> ToString[loops] <> "loop" <> ExtractChiraility[field] <> "_deriv_p2";

CreateHeavySelfEnergyFunctionName[field_, loops_] :=
    "self_energy_" <> ExtractFieldName[field] <> "_" <> ToString[loops] <> "loop" <> ExtractChiraility[field] <> "_heavy";

CreateHeavyRotatedSelfEnergyFunctionName[field_, loops_] :=
    "self_energy_" <> ExtractFieldName[field] <> "_" <> ToString[loops] <> "loop" <> ExtractChiraility[field] <> "_heavy_rotated";

CreateTadpoleFunctionName[field_, loops_] :=
    "tadpole_" <> ExtractFieldName[field] <> "_" <> ToString[loops] <> "loop" <> ExtractChiraility[field];

CreateFunctionName[selfEnergy_SelfEnergies`FSSelfEnergy, loops_] :=
    CreateSelfEnergyFunctionName[GetField[selfEnergy], loops];

CreateFunctionName[selfEnergy_SelfEnergies`FSSelfEnergyDerivative, loops_] :=
    CreateSelfEnergyDerivativeFunctionName[GetField[selfEnergy], loops];

CreateFunctionName[selfEnergy_SelfEnergies`FSHeavySelfEnergy, loops_] :=
    CreateHeavySelfEnergyFunctionName[GetField[selfEnergy], loops];

CreateFunctionName[selfEnergy_SelfEnergies`FSHeavyRotatedSelfEnergy, loops_] :=
    CreateHeavyRotatedSelfEnergyFunctionName[GetField[selfEnergy], loops];

CreateFunctionName[tadpole_SelfEnergies`Tadpole, loops_] :=
    CreateTadpoleFunctionName[GetField[tadpole], loops];

CreateFunctionPrototype[tadpole_SelfEnergies`Tadpole, loops_] :=
    CreateFunctionName[tadpole, loops] <>
    "(" <> DeclareFieldIndices[GetField[tadpole]] <> ") const";

CreateFunctionPrototype[selfEnergy_, loops_] :=
    CreateFunctionName[selfEnergy, loops] <>
    "(" <> CreateCType[CConversion`ScalarType[CConversion`realScalarCType]] <> " p" <> DeclareFieldIndices[GetField[selfEnergy]] <> ") const";

CreateFunctionPrototypeMatrix[s_, loops_] :=
    CreateFunctionName[s, loops] <> "(double p) const";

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

(* The terms of a self-energy or tadpole, simplified as ExpressionToString does.
   Returns {isSum, terms}, where isSum is True if the expression is a sum, whose
   terms are then written one by one. *)
SimplifiedNPointFunctionTerms[nPointFunction_, vertexRules_List] :=
    Module[{expr, terms},
           expr = DecreaseLiteralCouplingIndices[GetExpression[nPointFunction]] /.
                  vertexRules /.
                  a_[List[i__]] :> a[i] /.
                  ReplaceGhosts[FlexibleSUSY`FSEigenstates] /.
                  C -> 1;
           terms = If[Head[expr] === Plus, List @@ expr, {expr}];
           {Head[expr] === Plus,
            Parameters`SimplifyForCConversion[#, TreeMasses`GetParticles[]]& /@ terms}
          ];

(* the statements that add the terms (as C++ strings) to the variable result *)
AddTermsToResult[True, termStrs_List] :=
    StringJoin[("result += " <> # <> ";\n")& /@ termStrs];

AddTermsToResult[False, {termStr_String}] :=
    "result = " <> termStr <> ";\n";

AddTermsToResult[args___] :=
    (Print["Error: AddTermsToResult: unexpected arguments: ", {args}]; Quit[1]);

CreateNPointFunction[nPointFunction_, vertexRules_List] :=
    CreateNPointFunction[nPointFunction, SimplifiedNPointFunctionTerms[nPointFunction, vertexRules]];

CreateNPointFunction[nPointFunction_, {isSum_, terms_List}] :=
    Module[{decl, prototype, body, functionName, type},
           functionName = CreateFunctionPrototype[nPointFunction, 1];
           type = CConversion`CreateCType[CConversion`ScalarType[CConversion`complexScalarCType]];
           prototype = type <> " " <> functionName <> ";\n";
           decl = "\n" <> type <> " CLASSNAME::" <> functionName <> "\n{\n";
           body = type <> " result;\n\n" <>
                  AddTermsToResult[isSum, CConversion`RValueToCFormString /@ terms] <>
                  "\nreturn result * oneOver16PiSqr;";
           body = IndentText[WrapLines[body]];
           decl = decl <> body <> "\n}\n";
           Return[{prototype, decl}];
          ];

(* Loop functions whose values are stored in tables in the self-energy
   matrices.  Masses are not stored, as they are cheap to access. *)
$loopFunctionsInTables = {"A0", "B0", "B1", "B00", "B11", "B22", "F0", "G0", "H0",
                          "DB0", "DB1", "DB00", "DB11", "DB22", "DF0", "DG0", "DH0",
                          "C0", "D0", "D27"};

IsTabulatedCall[h_Symbol[___], couplingHeads_List] :=
    MemberQ[couplingHeads, h] || MemberQ[$loopFunctionsInTables, SymbolName[h]];

IsTabulatedCall[___] := False;

IsIndexSymbol[s_Symbol] :=
    StringMatchQ[SymbolName[s], ("gI" | "gO") ~~ DigitCharacter..];

IsIndexSymbol[_] := False;

(* indices that the tables run over: summation and external indices,
   but not the fixed ones (function arguments) *)
TableIndices[expr_, fixed_List] :=
    DeleteDuplicates @ Cases[expr, s_Symbol /; IsIndexSymbol[s] && !MemberQ[fixed, SymbolName[s]], {0, Infinity}];

(* replaces each complete occurrence of the C++ call `call' in `str' by `lookup' *)
ReplaceCallInString[str_String, call_String, lookup_String] :=
    StringDrop[
        StringReplace[" " <> str,
                      (b:Except[WordCharacter | "_"]) ~~ call :> b <> lookup],
        1];

(* The tables of loop functions and vertices of one term of a
   self-energy matrix.

   tables is an association {expression, bounds} -> table name, which
   is extended by the tables of this term.  ext are the rules
   {"gO1" -> {0, dim1 - 1}, "gO2" -> {0, dim2 - 1}} for the external
   indices, given by name, as SARAH's expressions don't use the
   symbols of a fixed context.  fixed are the names of fixed indices
   (function arguments), which the tables don't run over.

   Returns {tables, the term's C++ string with the calls replaced by
   table look-ups}. *)
TabulateCallsInTerm[term_, termStr_String, ext_List, fixed_List, couplingHeads_List, tables_Association,
                    tabulateTwoExternal_:False] :=
    Module[{newTables = tables, str = termStr, extSyms, sums, ranges,
            calls, call, callStr, vars, extVars, toNorm, normCall, normVars,
            actualVars, key, lookup},
           extSyms = Select[TableIndices[term, fixed], MemberQ[First /@ ext, SymbolName[#]]&];
           sums = Cases[term, FlexibleSUSY`SUM[i_, lo_, hi_, _] :> {i, lo, hi}, {0, Infinity}];
           (* summation indices with integer bounds, each summed over once *)
           ranges = Association[
               (First[#] -> Rest[#])& /@ Select[sums,
                   (IntegerQ[#[[2]]] && IntegerQ[#[[3]]] && Count[sums[[All, 1]], #[[1]]] === 1)&]];
           ranges = Join[ranges, Association[(# -> (SymbolName[#] /. ext))& /@ extSyms]];
           calls = DeleteDuplicates @ Cases[term, c_ /; IsTabulatedCall[c, couplingHeads], {0, Infinity}];
           (* replace longer calls first, in case a call contains another one *)
           calls = SortBy[{CConversion`RValueToCFormString[#], #}& /@ calls, -StringLength[First[#]]&];
           Do[
               {callStr, call} = c;
               vars = TableIndices[call, fixed];
               extVars = Intersection[vars, extSyms];
               (* calls that depend on both external indices are evaluated for each element,
                  unless tabulateTwoExternal is True *)
               If[(Length[extVars] > 1 && !tabulateTwoExternal) || !And @@ (KeyExistsQ[ranges, #]& /@ vars) ||
                  StringFreeQ[str, callStr], Continue[]];
               (* a call with gO2 uses the same table as the same call with gO1 *)
               toNorm = If[Length[extVars] =!= 1, {},
                           {First[extVars] -> Symbol[Context[Evaluate[First[extVars]]] <> First[First[ext]]]}];
               normCall = call /. toNorm;
               normVars = Sort[vars /. toNorm];
               actualVars = normVars /. (Reverse /@ toNorm);
               key = {normCall, ranges /@ actualVars};
               If[!KeyExistsQ[newTables, key],
                  newTables[key] = "tab" <> ToString[Length[newTables] + 1];
                 ];
               lookup = newTables[key] <>
                        If[actualVars === {}, "",
                           "(" <> StringRiffle[CConversion`RValueToCFormString /@ actualVars, ","] <> ")"];
               str = ReplaceCallInString[str, callStr, lookup];
               , {c, calls}];
           {newTables, str}
          ];

(* C++ definition of a table *)
CreateTableDefinition[{call_, {}} -> name_String, _List] :=
    "const auto " <> name <> " = " <> CConversion`RValueToCFormString[call] <> ";\n";

CreateTableDefinition[{call_, bounds_List} -> name_String, fixed_List] :=
    Module[{vars = Sort @ TableIndices[call, fixed]},
           "const auto " <> name <> " = make_index_table<" <>
           StringRiffle[ToString /@ Flatten[bounds], ", "] <> ">([&](" <>
           StringRiffle[("int " <> CConversion`RValueToCFormString[#])& /@ vars, ", "] <>
           ") { return " <> CConversion`RValueToCFormString[call] <> "; });\n"
          ];

TabulateCalls[terms_List, couplingHeads_List, ext_List, fixed_List] :=
    Module[{tables = Association[], termStrs, str},
           termStrs = Table[
               {tables, str} = TabulateCallsInTerm[terms[[i]], CConversion`RValueToCFormString[terms[[i]]],
                                                   ext, fixed, couplingHeads, tables];
               str, {i, Length[terms]}];
           {StringJoin[CreateTableDefinition[#, fixed]& /@ Normal[tables]], termStrs}
          ];

CreateNPointFunctionMatrix[_SelfEnergies`Tadpole, ___] := { "", "" };

(* Creates the function that returns the whole self-energy matrix.
   It evaluates each term as the function of one element does, but
   the loop functions and the vertices that depend on at most one
   external index are calculated once and stored in tables, instead
   of once for each element.  The results are the same to the last
   bit. *)
(* whether a tabulated call depends on the momentum p *)
DependsOnMomentumQ[call_] :=
    StringContainsQ[CConversion`RValueToCFormString[call], RegularExpression["\\bp\\b"]];

CreateNPointFunctionMatrix[nPointFunction_, {isSum_, terms_List}, couplingHeads_List] :=
    Module[{fields, dim1, dim2, name, type, prototype, def,
            ext, tables = Association[], str, termStrs, hermitian, fill,
            tableList, indep, dep, indepNames, couplingsDef, implDef, wrapperDef},
           fields = GetField[nPointFunction] /. {f1_, f2_}[_] :> {f1, f2};
           If[!ListQ[fields], fields = {fields, fields}];
           {dim1, dim2} = GetDimension /@ fields;
           If[dim1 == 1, Return[{ "", "" }]];
           Utils`AssertOrQuit[dim1 == dim2, CreateNPointFunctionMatrix::dims, fields, dim1, dim2];
           ext = {"gO1" -> {0, dim1 - 1}, "gO2" -> {0, dim2 - 1}};
           termStrs = Table[
               {tables, str} = TabulateCallsInTerm[terms[[i]], CConversion`RValueToCFormString[terms[[i]]],
                                                   ext, {}, couplingHeads, tables, True];
               str, {i, Length[terms]}];
           (* the tables that don't depend on the momentum (couplings, A0)
              are calculated once by name_couplings(), so that a pole mass
              iteration over the momentum can reuse them *)
           tableList = Normal[tables];
           indep = Select[tableList, !DependsOnMomentumQ[#[[1, 1]]]&];
           dep = Select[tableList, DependsOnMomentumQ[#[[1, 1]]]&];
           indepNames = Last /@ indep;
           hermitian = (IsScalar[fields[[1]]] || IsVector[fields[[1]]]) && SelfEnergyIsSymmetric[fields[[1]]];
           name = CreateFunctionName[nPointFunction, 1];
           type = CConversion`CreateCType[CConversion`MatrixType[CConversion`complexScalarCType, dim1, dim1]];
           prototype = type <> " " <> name <> "(double p) const;\n" <>
                       "auto " <> name <> "_couplings() const;\n" <>
                       "template <class Couplings>\n" <>
                       type <> " " <> name <> "(double p, const Couplings&) const;\n";
           fill = "for (int gO1 = 0; gO1 < " <> ToString[dim1] <> "; gO1++) {\n" <>
                  "   for (int gO2 = " <> If[hermitian, "gO1", "0"] <> "; gO2 < " <> ToString[dim2] <> "; gO2++) {\n" <>
                  IndentText[IndentText[
                      "std::complex<double> result;\n\n" <>
                      AddTermsToResult[isSum, termStrs] <>
                      "\nself_energy(gO1, gO2) = result * oneOver16PiSqr;"]] <> "\n" <>
                  "   }\n}\n" <>
                  If[hermitian, "\nHermitianize(self_energy);\n", ""];
           couplingsDef =
               "\n/// momentum-independent tables of " <> name <> "(p)\n" <>
               "auto CLASSNAME::" <> name <> "_couplings() const\n{\n" <>
               IndentText[WrapLines[
                   StringJoin[StringReplace[CreateTableDefinition[#, {}], StartOfString ~~ "const auto " -> "auto "]& /@ indep] <>
                   If[indep =!= {}, "\n", ""] <>
                   "return std::make_tuple(" <> StringRiffle[("std::move(" <> # <> ")")& /@ indepNames, ", "] <> ");"]] <>
               "\n}\n";
           implDef =
               "\n/// " <> name <> "(p) with the tables of " <> name <> "_couplings()\n" <>
               "template <class Couplings>\n" <>
               type <> " CLASSNAME::" <> name <> "(double p, const Couplings&" <>
               If[indep =!= {}, " couplings", ""] <> ") const\n{\n" <>
               IndentText[WrapLines[
                   type <> " self_energy;\n\n" <>
                   If[indep =!= {}, "const auto& [" <> StringRiffle[indepNames, ", "] <> "] = couplings;\n", ""] <>
                   StringJoin[CreateTableDefinition[#, {}]& /@ dep] <>
                   "\n" <> fill <>
                   "\nreturn self_energy;"]] <>
               "\n}\n";
           wrapperDef =
               "\n" <> type <> " CLASSNAME::" <> name <> "(double p) const\n{\n" <>
               IndentText["return " <> name <> "(p, " <> name <> "_couplings());"] <>
               "\n}\n";
           def = couplingsDef <> implDef <> wrapperDef;
           { prototype, def }
          ];

CreateNPointFunctionMatrix::dims = "Self-energy matrix of `1` is not square: `2` x `3`.";

Utils`MakeUnknownInputDefinition[CreateNPointFunctionMatrix];
Utils`MakeUnknownInputDefinition[TabulateCallsInTerm];
Utils`MakeUnknownInputDefinition[TabulateCalls];

CreateNPointFunctions[nPointFunctions_List, vertexRules_List] :=
    Module[{prototypes = "", defs = "", vertexFunctionNames = {}, prototype, def,
            relevantVertexRules, derivatives, pSq, terms, couplingHeads, k},
           (* create coupling functions for all vertices in the list *)
           Print["Converting vertex functions ..."];
           (* extract vertex rules needed for the given nPointFunctions *)
           relevantVertexRules = Cases[vertexRules, r:(Rule[a_,b_] /; !FreeQ[nPointFunctions,a]) :> r];
           {prototypes, defs, vertexFunctionNames} = CreateVertexExpressions[relevantVertexRules];
           couplingHeads = DeleteDuplicates @ Cases[vertexFunctionNames, (Rule | RuleDelayed)[_, h_Symbol[___]] :> h];
           (* creating n-point functions *)
           Print["Converting self energies ..."];
           Utils`StartProgressBar[Dynamic[k], Length[nPointFunctions]];
           For[k = 1, k <= Length[nPointFunctions], k++,
               Utils`UpdateProgressBar[k, Length[nPointFunctions]];
               terms = SimplifiedNPointFunctionTerms[nPointFunctions[[k]], vertexFunctionNames];
               {prototype,def} = CreateNPointFunction[nPointFunctions[[k]], terms];
               prototypes = prototypes <> prototype;
               defs = defs <> def;
               {prototype,def} = CreateNPointFunctionMatrix[nPointFunctions[[k]], terms, couplingHeads];
               prototypes = prototypes <> prototype;
               defs = defs <> def;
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
                     1, terms = SimplifiedNPointFunctionTerms[First[derivatives], vertexFunctionNames];
                        {prototype, def} = CreateNPointFunction[First[derivatives], terms];
                        prototypes = prototypes <> prototype;
                        defs = defs <> def;
                        {prototype, def} = CreateNPointFunctionMatrix[First[derivatives], terms, couplingHeads];
                        prototypes = prototypes <> prototype;
                        defs = defs <> def;,
                     _, Print["Error: multiple Higgs boson self-energies found."]
              ];
           ];
           Utils`StopProgressBar[Length[nPointFunctions]];
           {prototypes, defs}
          ];

FillArrayWithLoopTadpoles[loopLevel_, higgsAndIdx_List, arrayName_String, sign_String:"-", struct_String:""] :=
    Module[{body = "", v, field, idx, head, functionName},
           For[v = 1, v <= Length[higgsAndIdx], v++,
               field = higgsAndIdx[[v,1]];
               idx = higgsAndIdx[[v,2]];
               head = CConversion`ToValidCSymbolString[higgsAndIdx[[v,3]]];
               functionName = CreateTadpoleFunctionName[field, loopLevel];
               If[TreeMasses`GetDimension[field] == 1,
                  body = body <> arrayName <> "[" <> ToString[v-1] <> "] " <> sign <> "= " <>
                         head <> "(" <> struct <> functionName <> "());\n";
                  ,
                  body = body <> arrayName <> "[" <> ToString[v-1] <> "] " <> sign <> "= " <>
                         head <> "(" <> struct <> functionName <>
                         "(" <> ToString[idx - 1] <> "));\n";
                 ];
              ];
           body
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
           m3Str   = TreeMasses`CallSignedGluinoMass[];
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
            vev2Str, tanbStr, muStr, m3Str, mA2Str},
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
           m3Str   = TreeMasses`CallSignedGluinoMass[];
           mA2Str  = CConversion`RValueToCFormString[Parameters`GetEffectiveMASqr[]];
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
const double svev = -amu / lam; // mu_eff/lambda (= vS/sqrt(2) with its sign in the Z3 NMSSM), as amu = -EffectiveMu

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
// The routines use the singlet VEV svev = mu_eff/lambda, which differs from
// vS/sqrt(2) if mu_eff contains other terms (e.g. mu + lambda vS/sqrt(2) in
// the SMSSM). The potential depends on S only through mu_eff, so
// dV/dvS = sqrt(2) svev * tadpole_2l(2) holds with this svev.
tadpole_2l(2) *= std::sqrt(2.) * svev;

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
    Module[{prototype, function, functionName, dim, dimStr, cType, body},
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
           m3Str   = TreeMasses`CallSignedGluinoMass[];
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
           m3Str   = TreeMasses`CallSignedGluinoMass[];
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
           m3Str   = TreeMasses`CallSignedGluinoMass[];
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
const double svev = -amu / lam; // mu_eff/lambda (= vS/sqrt(2) with its sign in the Z3 NMSSM), as amu = -EffectiveMu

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
           m3Str   = TreeMasses`CallSignedGluinoMass[];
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
const double svev = -amu / lam; // mu_eff/lambda (= vS/sqrt(2) with its sign in the Z3 NMSSM), as amu = -EffectiveMu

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
           m3Str   = TreeMasses`CallSignedGluinoMass[];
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

make_gluino_mass_positive(pars);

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
           m3Str   = TreeMasses`CallSignedGluinoMass[];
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

make_gluino_mass_positive(pars);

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
    Module[{prototype, function, functionName, dim, dimStr, cType, body},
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
