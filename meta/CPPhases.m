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

(* Number of physical CP-violating phases of (a part of) a Lagrangian.

   SARAH's flag SA`CPViolationHiggsSector only says whether the neutral
   Higgs states are one set of mixed states (complex VEVs) or separate
   CP-even and CP-odd states.  It doesn't say whether the Lagrangian
   violates CP.  This package counts the phases that can't be removed by
   field redefinitions:

   At a random point with real parameters (a CP-conserving point), the
   imaginary parts of the complex parameters shift the coefficients of
   the field monomials by Jy, the real parts by Jx, and the
   infinitesimal unitary rotations among multiplets with identical gauge
   quantum numbers and Lorentz type (generations included) by G.  The
   number of physical phases is

      rank[Jy | Jx | G] - rank[Jx | G],

   where Jy is restricted to the imaginary directions that keep the
   Lagrangian hermitian.  All shifts are taken as real vectors (real
   and imaginary parts), so coefficients that are imaginary in the
   chosen field basis (e.g. a Pauli matrix sigma_2) are allowed.

   A count of zero proves that CP is conserved for all parameter values.
   A count n > 0 means CP is violated for generic values.  Limits: a
   multiplet isn't rotated into the conjugate of another one (e.g.
   Hd <-> eps conj(Hu)), so the count can only be too high; spontaneous CP
   violation (complex VEVs at the minimum) and generalized CP symmetries
   aren't taken into account. *)

BeginPackage["CPPhases`", {"SARAH`", "Parameters`", "Utils`"}];

CountPhysicalPhases::usage = "CountPhysicalPhases[poly, realQ, families]
counts the physical CP phases of a Lagrangian given as a list of
{monomial, coefficient} pairs.  Monomials are products of field atoms
and their conjugates (Susyno`LieGroups`conj); coefficients contain the
parameters, their conjugates, numbers and SARAH`Sig.  realQ[p] is True
for parameters (base names, without indices) that are real.  families
is a list of field families, each a list of members, each member an
Association <|\"atoms\" -> <|key -> atom, ...|>|>: members of one family
can be rotated into each other, atoms with the same key correspond.
Returns an Association with the keys \"phases\", \"complex\" (complex
parameters found), \"monomials\" and \"imaginaryDirections\".";

PolynomialFromExpression::usage = "PolynomialFromExpression[expr, fields]
splits an expanded expression into a list of {monomial, coefficient}
pairs, where the monomial contains the factors whose head is in the
list fields (or their conjugates).";

SARAHLagrangianPolynomial::usage = "SARAHLagrangianPolynomial[lag, keep]
turns a part of SARAH's gauge-eigenstate Lagrangian (LagSSSS[GaugeES],
LagFFS[GaugeES]) into a list of {monomial, coefficient} pairs, with all
index sums written out.  Only terms whose fields all satisfy keep[name]
are used.";

RemoveFieldPhases::usage = "RemoveFieldPhases[lag, phases] sets the
phases of fields, given as E^(I eta) or as a symbol, to 1 in lag.";

SARAHFieldFamilies::usage = "SARAHFieldFamilies[keep] returns the field
families of the SARAH model for CountPhysicalPhases: multiplets (and,
in SUSY models, the scalar and the fermion components separately) with
identical type and gauge quantum numbers, and each gaugino on its own.
Only multiplets whose components all satisfy keep[name] are used.";

CountHiggsPotentialPhases::usage = "CountHiggsPotentialPhases[eigenstates]
counts the physical phases of the scalar potential of the multiplets
that get a VEV (SARAH`DEFINITION[eigenstates][SARAH`VEVs]).";

CheckHiggsSectorCP::usage = "CheckHiggsSectorCP[eigenstates] warns
when SARAH treats the CP-even and CP-odd Higgs states separately
(SA`CPViolationHiggsSector is not True) but the tree-level potential
of the VEV multiplets has a physical CP phase, which is then dropped.";

Begin["`Private`"];

(* ---------- model information from SARAH ---------- *)

SUSYModelQ[] := SARAH`SupersymmetricModel === True;

ColourGroupPosition[] :=
    First[FirstPosition[SARAH`Gauge[[All, 2]], SARAH`SU[3], {None}]];

GaugeCharges[f_List] := f[[4 ;; 3 + Length[SARAH`Gauge]]];

PrefixName[HoldPattern[Susyno`LieGroups`conj[c_]], p_String] := Susyno`LieGroups`conj[PrefixName[c, p]];
PrefixName[c_Symbol, p_String] := Symbol[p <> SymbolName[c]];

StripConj[HoldPattern[Susyno`LieGroups`conj[c_]]] := c;
StripConj[c_] := c;

(* matter multiplets: {components (possibly conj[...]), generations, type, gauge charges} *)
MatterMultiplets[] :=
    If[SUSYModelQ[],
       Join @@ ({{PrefixName[#, "S"]& /@ Flatten[{#[[3]]}], #[[2]], SARAH`S, GaugeCharges[#]},
                 {PrefixName[#, "F"]& /@ Flatten[{#[[3]]}], #[[2]], SARAH`F, GaugeCharges[#]}}& /@ SARAH`SuperFields),
       {Flatten[{#[[1]]}], #[[2]], Last[#], GaugeCharges[#]}& /@ SARAH`Fields
    ];

AdjointDimension[SARAH`U[1]] := 1;
AdjointDimension[SARAH`SU[n_]] := n^2 - 1;
AdjointDimension[_] := 1;

(* gauginos: {name, adjoint dimension} *)
GauginoFields[] :=
    If[SUSYModelQ[],
       {Symbol["f" <> SymbolName[#[[1]]]], AdjointDimension[#[[2]]]}& /@ SARAH`Gauge,
       {}];

(* index ranges of each component field: {generations if > 1, colour if coloured} *)
FieldIndexRanges[] :=
    Module[{res = <||>, cpos = ColourGroupPosition[]},
           Do[With[{ranges = Join[If[m[[2]] > 1, {m[[2]]}, {}],
                                  If[cpos =!= None && Abs[m[[4, cpos]]] =!= 1, {Abs[m[[4, cpos]]]}, {}]]},
                   (res[StripConj[#]] = ranges)& /@ m[[1]]],
              {m, MatterMultiplets[]}];
           (res[#[[1]]] = If[#[[2]] > 1, {#[[2]]}, {}])& /@ GauginoFields[];
           res
          ];

(* ---------- index expansion of SARAH's Lagrangian ---------- *)

FieldHead[f_Symbol[_List]] := f;
FieldHead[f_Symbol] := f;
FieldHead[HoldPattern[Susyno`LieGroups`conj[f_]]] := FieldHead[f];
FieldHead[Power[f_, _]] := FieldHead[f];
FieldHead[_] := None;

(* remove the Weyl spinor indices of fermions: f[1], f[{gen}][2] *)
StripSpinorIndex[expr_, fields_List] :=
    expr /. {(f_Symbol /; MemberQ[fields, f])[_Integer] :> f,
             (f_Symbol[l_List] /; MemberQ[fields, f])[_Integer] :> f[l]};

TermFactors[t_Times] := List @@ t;
TermFactors[t_] := {t};

(* write out the explicit sums sum[i, a, b] *)
ExpandSums[term_, ranges_Association] :=
    Module[{fac = TermFactors[term], sums, rest},
           sums = Cases[fac, SARAH`sum[i_, a_, b_] :> {i, a, b}];
           rest = Times @@ DeleteCases[fac, _SARAH`sum];
           Flatten[ResolveFreeIndices[#, ranges]& /@ If[sums === {}, {rest}, Flatten[Table[rest, Evaluate[Sequence @@ sums]]]]]
          ];

(* Kronecker deltas, then the implicit sums over indices that are left in field index lists *)
ResolveFreeIndices[t0_, ranges_Association] :=
    Module[{t = t0, d, occ, free},
           While[(d = FirstCase[t, SARAH`Delta[a_, b_] /; !(IntegerQ[a] && IntegerQ[b]), None, {0, Infinity}]) =!= None,
                 t = Which[
                     IntegerQ[d[[1]]], (t /. d -> 1) /. d[[2]] -> d[[1]],
                     True            , (t /. d -> 1) /. d[[1]] -> d[[2]]
                 ]];
           t = t /. SARAH`Delta[a_Integer, b_Integer] :> KroneckerDelta[a, b];
           If[t === 0, Return[{}]];
           occ = Cases[t, (f_Symbol /; KeyExistsQ[ranges, f])[l_List] :> Transpose[{l, ranges[f]}], {0, Infinity}];
           occ = Select[Flatten[occ, 1], !IntegerQ[First[#]]&];
           free = DeleteDuplicates[occ[[All, 1]]];
           If[free === {}, Return[{t}]];
           Flatten[Table[t, Evaluate[Sequence @@ ({#, 1, Max[Cases[occ, {#, r_} :> r]]}& /@ free)]]]
          ];

IsFieldFactor[f_, fields_List] := MemberQ[fields, FieldHead[f]];

PolynomialFromExpression[expr_, fields_List] :=
    Module[{terms = Expand[expr]},
           terms = If[Head[terms] === Plus, List @@ terms, {terms}];
           SplitTerm[#, fields]& /@ DeleteCases[terms, 0]
          ];

SplitTerm[t_, fields_List] :=
    Module[{fac = TermFactors[t], fs},
           fs = Select[fac, IsFieldFactor[#, fields]&];
           {Times @@ fs, Times @@ Complement[fac, fs]}
          ];

(* rules that set a phase to 1, in all its powers and in the conjugate:
   the Lagrangian contains E^(-I eta) and E^(2 I eta) besides E^(I eta) *)
FieldPhaseRules[HoldPattern[Power[E, x_]]] :=
    With[{vars = Alternatives @@ Variables[x]},
         {HoldPattern[Power[E, y_]] /; !FreeQ[y, vars] :> 1}];
FieldPhaseRules[p_] := {HoldPattern[Susyno`LieGroups`conj[p]] -> 1, p -> 1};

RemoveFieldPhases[lag_, phases_List] := lag /. Flatten[FieldPhaseRules /@ phases];

SARAHLagrangianPolynomial[lag_, keep_:(True&)] :=
    Module[{ranges = FieldIndexRanges[], fields, phases, terms},
           fields = Keys[ranges];
           (* phases of fields (DEFINITION[GaugeES][Phases]) are a convention *)
           phases = SARAH`DEFINITION[SARAH`GaugeES][SARAH`Phases];
           terms = Expand[RemoveFieldPhases[lag, If[ListQ[phases], phases[[All, 2]], {}]]];
           terms = If[Head[terms] === Plus, List @@ terms, {terms}];
           terms = Select[terms, And @@ (keep /@ DeleteCases[FieldHead /@ Select[TermFactors[#], IsFieldFactor[#, fields]&], None])&];
           terms = StripSpinorIndex[terms, fields];
           terms = Flatten[ExpandSums[#, ranges]& /@ terms];
           SplitTerm[#, fields]& /@ DeleteCases[terms, 0]
          ];

(* ---------- field families ---------- *)

(* atoms of one member (multiplet comps, generation g): {component, gauge indices} -> atom *)
MemberAtoms[comps_List, g_Integer, ngen_Integer, ranges_Association] :=
    Association[Flatten[Table[
        With[{x = StripConj[comps[[k]]], conjQ = Head[comps[[k]]] === Susyno`LieGroups`conj},
             With[{r = ranges[x]},
                  Table[{k, idx} -> If[conjQ, Susyno`LieGroups`conj, Identity][
                            If[r === {}, x, x[Join[If[ngen > 1, {g}, {}], idx]]]],
                        {idx, Tuples[Range /@ If[ngen > 1, Rest[r], r]]}]]],
        {k, Length[comps]}], 1]];

SARAHFieldFamilies[keep_:(True&)] :=
    Module[{ranges = FieldIndexRanges[], real, ms, groups},
           real = If[ListQ[SARAH`RealScalars], SARAH`RealScalars, {}];
           ms = Select[MatterMultiplets[],
                       (And @@ (keep /@ StripConj /@ #[[1]])) && FreeQ[real, Alternatives @@ (StripConj /@ #[[1]])]&];
           groups = GatherBy[ms, {#[[3]], #[[4]]}&];
           Join[
               Table[Flatten[Table[<|"atoms" -> MemberAtoms[m[[1]], g, m[[2]], ranges]|>, {m, grp}, {g, m[[2]]}], 1],
                     {grp, groups}],
               Table[{<|"atoms" -> Association[Table[{1, {i}} -> If[gg[[2]] > 1, gg[[1]][{i}], gg[[1]]], {i, gg[[2]]}]]|>},
                     {gg, Select[GauginoFields[], keep[First[#]]&]}]
           ]
          ];

(* ---------- the count ---------- *)

ToVar[HoldPattern[Susyno`LieGroups`conj[f_]]] := cpCV[f];
ToVar[f_] := cpV[f];

ConjVar[cpV[f_]] := cpCV[f];
ConjVar[cpCV[f_]] := cpV[f];

VarMonomial[m_] := Times @@ (Replace[TermFactors[m], {Power[b_, n_] :> Power[ToVar[b], n], b_ :> ToVar[b]}, {1}]);

ConjMonomial[m_] := m /. {cpV[f_] :> cpCV[f], cpCV[f_] :> cpV[f]};

ParameterAtoms[c_] := DeleteDuplicates[Flatten[ParameterAtom /@ TermFactors[c]]];
ParameterAtom[Power[b_, _]] := ParameterAtom[b];
ParameterAtom[HoldPattern[Susyno`LieGroups`conj[b_]]] := ParameterAtom[b];
ParameterAtom[_?NumericQ] := {};
ParameterAtom[_SARAH`Sig | _SARAH`Lam | _KroneckerDelta] := {};
ParameterAtom[x_] := {x};

BaseName[p_[__Integer]] := p;
BaseName[p_] := p;

MatrixRankTol[{}, _] := 0;
MatrixRankTol[m_, tol_] := MatrixRank[Chop[m, tol], Tolerance -> tol];

Realify[rows_List] := Join[Re[#], Im[#]]& /@ rows;

(* Hermiticity relations visible in the Lagrangian: SARAH writes e.g. a soft mass matrix as
   m2[i,j] conj[S_i] S_j with independent entries m2[i,j] and m2[j,i].  When the coefficients of a
   monomial and of its conjugate are n p and conj[n] q with parameter atoms p =!= q, q = conj[p];
   when q === p, or when a self-conjugate monomial has the coefficient n p, p is real.
   Returns {rules replacing q by conj[p], list of parameters that are real}. *)
HermiticityRelations[grouped_Association] :=
    Module[{single, rules = {}, real = {}, seen = <||>},
           single[c_] := Replace[c, {n_?NumericQ p_ /; ParameterAtom[p] === {p} :> {n, p},
                                     p_ /; ParameterAtom[p] === {p} :> {1, p}, _ -> None}];
           KeyValueMap[
               Function[{m, c},
                  With[{mc = ConjMonomial[m], s = single[c]},
                       Which[
                           s === None, Null,
                           mc === m, AppendTo[real, s[[2]]],
                           KeyExistsQ[grouped, mc] && !KeyExistsQ[seen, mc],
                           With[{t = single[grouped[mc]]},
                                If[t =!= None && t[[1]] == Conjugate[s[[1]]],
                                   If[t[[2]] === s[[2]],
                                      AppendTo[real, s[[2]]],
                                      AppendTo[rules, Sort[{s[[2]], t[[2]]}]]]]],
                           True, Null];
                       seen[m] = True]],
               grouped];
           rules = DeleteDuplicates[rules];
           (* keep one rule per atom, without chains *)
           rules = DeleteDuplicatesBy[rules, Last];
           rules = Select[rules, FreeQ[rules[[All, 2]], First[#]]&];
           {Flatten[{HoldPattern[Susyno`LieGroups`conj[#[[2]]]] -> #[[1]], #[[2]] -> Susyno`LieGroups`conj[#[[1]]]}& /@ rules],
            DeleteDuplicates[real]}
          ];

CountPhysicalPhases[poly0_List, realQ0_, families_List, prec_:40] :=
    Module[{poly = poly0, herm, params, cplx, vals, xs, ys, rules, zero, grouped, mons, coeffs, c0, Jx, Jy,
            shifts, allMons, pad, Gm, rRef, rAll, tol = 10^(-prec/2)},
           herm = HermiticityRelations[GroupBy[poly, (VarMonomial[First[#]]&) -> Last, Total]];
           poly = {First[#], Last[#] /. herm[[1]]}& /@ poly;
           params = DeleteDuplicates[Flatten[ParameterAtoms /@ poly[[All, 2]]]];
           cplx = Select[params, !(realQ0[BaseName[#]] || MemberQ[herm[[2]], #])&];
           vals = BlockRandom[
               SeedRandom[1];
               AssociationThread[params -> RandomReal[{1/2, 3/2}, Length[params], WorkingPrecision -> prec]]];
           xs = Table[Unique["x"], {Length[params]}];
           ys = Table[Unique["y"], {Length[cplx]}];
           rules = Flatten @ MapThread[
               Function[{p, xp},
                  With[{j = First[FirstPosition[cplx, p, {0}, {1}]]},
                       If[j > 0,
                          {HoldPattern[Susyno`LieGroups`conj[p]] -> vals[p] + xp - I ys[[j]], p -> vals[p] + xp + I ys[[j]]},
                          {HoldPattern[Susyno`LieGroups`conj[p]] -> vals[p] + xp, p -> vals[p] + xp}]]],
               {params, xs}];
           grouped = GroupBy[poly, (VarMonomial[First[#]]&) -> Last, Total];
           mons = Keys[grouped];
           coeffs = N[Values[grouped] /. rules /. SARAH`Sig[a_, b_, c_] :> PauliMatrix[a][[b, c]], prec];
           zero = Thread[Join[xs, ys] -> 0];
           c0 = Chop[coeffs /. zero, tol];
           Jx = Chop[Table[D[coeffs, xx] /. zero, {xx, xs}], tol];
           Jy = Chop[Table[D[coeffs, yy] /. zero, {yy, ys}], tol];
           (* hermiticity: the shift of the conjugate monomial is the conjugate shift *)
           If[ys =!= {},
              Module[{pos = PositionIndex[mons], cons, k},
                     cons = Table[With[{mc = ConjMonomial[mons[[i]]]},
                                       If[KeyExistsQ[pos, mc],
                                          Jy[[All, First[pos[mc]]]] - Conjugate[Jy[[All, i]]],
                                          Jy[[All, i]]]],
                                  {i, Length[mons]}];
                     cons = DeleteCases[Chop[Join[Re[cons], Im[cons]], tol], {0 ..}];
                     k = If[cons === {}, IdentityMatrix[Length[ys]], NullSpace[cons, Tolerance -> tol]];
                     Jy = If[k === {}, {}, Chop[k . Jy, tol]];
              ]];
           shifts = Flatten[GeneratorShifts[Total[mons c0], #]& /@ families, 1];
           allMons = DeleteDuplicates[Join[mons, Flatten[Keys /@ shifts]]];
           pad[rows_] := Join[#, ConstantArray[0, Length[allMons] - Length[mons]]]& /@ rows;
           Gm = Lookup[#, allMons, 0]& /@ shifts;
           rRef = MatrixRankTol[Realify[Join[pad[Jx], Gm]], tol];
           rAll = MatrixRankTol[Realify[Join[pad[Jy], pad[Jx], Gm]], tol];
           <|"phases" -> rAll - rRef, "complex" -> cplx, "monomials" -> Length[allMons],
             "imaginaryDirections" -> Length[Jy]|>
          ];

(* coefficient shifts (monomial -> shift) of the generators of U(n) of one family:
   i (E_ab + E_ba), i E_aa and E_ab - E_ba *)
GeneratorShifts[L0_, family_List] :=
    Module[{n = Length[family], vars, dL0},
           (* derivatives of L0 by each atom of the family and its conjugate, computed once *)
           vars = DeleteDuplicates[Flatten[{ToVar[#], ConjVar[ToVar[#]]}& /@ Flatten[Values[#["atoms"]]& /@ family]]];
           dL0 = AssociationMap[D[L0, #]&, vars];
           Join[Flatten[Table[GeneratorShift[dL0, family, {{a, b, I}, {b, a, I}}], {a, n}, {b, a + 1, n}], 1],
                Table[GeneratorShift[dL0, family, {{a, a, I}}], {a, n}],
                Flatten[Table[GeneratorShift[dL0, family, {{a, b, 1}, {b, a, -1}}], {a, n}, {b, a + 1, n}], 1]]];

(* delta Phi_a = c Phi_b for each {a, b, c}, and delta conj[Phi_a] = conj[c] conj[Phi_b] *)
GeneratorShift[dL0_Association, family_List, entries_List] :=
    Module[{dL},
           dL = Expand @ Total @ Flatten @ Table[
               With[{ma = family[[entry[[1]]]]["atoms"], mb = family[[entry[[2]]]]["atoms"], c = entry[[3]]},
                    Table[With[{fa = ToVar[ma[k]], fb = ToVar[mb[k]]},
                               c fb dL0[fa] + Conjugate[c] ConjVar[fb] dL0[ConjVar[fa]]],
                          {k, Keys[ma]}]],
               {entry, entries}];
           Association[Select[Normal[GroupBy[If[Head[dL] === Plus, List @@ dL, {dL}],
                                             (Times @@ Select[TermFactors[#], !NumericQ[#]&]&) ->
                                             (Times @@ Select[TermFactors[#], NumericQ]&), Total]],
                              Abs[Last[#]] > 0&]]
          ];

(* ---------- Higgs sector ---------- *)

VEVComponents[eigenstates_] :=
    Module[{vevs = SARAH`DEFINITION[eigenstates][SARAH`VEVs]},
           If[!ListQ[vevs], Return[{}]];
           Flatten[Select[(StripConj /@ First[#])& /@ MatterMultiplets[], IntersectingQ[#, vevs[[All, 1]]]&]]
          ];

CountHiggsPotentialPhases[eigenstates_] :=
    Module[{keep = VEVComponents[eigenstates], inVEVMultiplet, poly},
           If[keep === {}, Return[<|"phases" -> 0, "complex" -> {}|>]];
           inVEVMultiplet = MemberQ[keep, #]&;
           poly = SARAHLagrangianPolynomial[SARAH`LagSSSS[SARAH`GaugeES], inVEVMultiplet];
           CountPhysicalPhases[poly, Parameters`IsRealParameter, SARAHFieldFamilies[inVEVMultiplet]]
          ];

CheckHiggsSectorCP[eigenstates_] :=
    Module[{res},
           If[SA`CPViolationHiggsSector === True, Return[True]];
           res = CountHiggsPotentialPhases[eigenstates];
           If[res["phases"] > 0,
              Utils`FSFancyWarning[
                  "The tree-level potential of the Higgs multiplets has ", res["phases"],
                  " physical CP-violating phase(s) (complex parameters: ", InputForm[res["complex"]], "),",
                  " but SARAH treats the CP-even and CP-odd Higgs states separately",
                  " (SA`CPViolationHiggsSector is False), so this CP violation is dropped",
                  " in the Higgs masses, mixings and decays.  Use a SARAH model with a",
                  " CP-violating Higgs sector (a phase of a VEV field in",
                  " DEFINITION[GaugeES][Phases], as in MSSM/CPV), or make these parameters real."];
              Return[False]
           ];
           True
          ];

End[];

EndPackage[];
