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

(* Tests the dipole (A2L, A2R) and monopole (A1L, A1R) form factors of the six FFV diagram classes in
   test/FFV_form_factors_analytic.m, whose forms for massless external fermions are the formulas of
   templates/FFV_form_factors.cpp.in:

   1. the Passarino-Veltman forms XA2LPV, XA2RPV (full external masses) against the diagrams calculated with Package-X
      (test/FFV_form_factors_PackageX.m, written by test/make_FFV_form_factors_PackageX.m): exactly proportional, with the same
      factor for every coupling structure of a class;
   2. the simplified forms XA2L, XA2R against the PV forms with massless external fermions in the loop functions, where
      the C functions are calculated from their Feynman parameter integrals (no Package-X needed);
   3. the monopoles XA1L, XA1R against the slope dF1/dq^2 at q^2 = 0 calculated with Package-X, with the ratio that
      follows from the dipole's (the template multiplies A1 and A2 by the same prefactor);
   4. the special values of the loop functions OneLoopFunctionA ... N at 0, 1 and infinity against the limits. *)

Needs["TestSuite`", "TestSuite.m"];

Get[FileNameJoin[{"test", "FFV_form_factors_analytic.m"}]];
packageX = Get[FileNameJoin[{"test", "FFV_form_factors_PackageX.m"}]];

(* class -> {PV A2L, PV A2R, simplified A2L, simplified A2R, has a Goldstone boson, sign of the ratio to Package-X,
   A1L, A1R} *)
classes = {
   "SSF" -> {SSFA2LPV, SSFA2RPV, SSFA2L, SSFA2R, False, -1, SSFA1L, SSFA1R},
   "FFS" -> {FFSA2LPV, FFSA2RPV, FFSA2L, FFSA2R, False, 1, FFSA1L, FFSA1R},
   "VVF" -> {VVFA2LPV, VVFA2RPV, VVFA2L, VVFA2R, False, 1, VVFA1L, VVFA1R},
   "FFV" -> {FFVA2LPV, FFVA2RPV, FFVA2L, FFVA2R, False, -1, FFVA1L, FFVA1R},
   "VSF" -> {VSFA2LPV, VSFA2RPV, VSFA2L, VSFA2R, True, 1, VSFA1L, VSFA1R},
   "SVF" -> {SVFA2LPV, SVFA2RPV, SVFA2L, SVFA2R, True, 1, SVFA1L, SVFA1R}
};

couplings = {iL oL, iL oR, iR oL, iR oR};

(* arguments: masses, then (incoming left, outgoing left, incoming right, outgoing right) *)
args[c_, mi_, mj_, mF_, mB_, mG_] :=
   If[(c /. classes)[[5]], {mi, mj, mF, mB, mG, iL, oL, iR, oR}, {mi, mj, mF, mB, iL, oL, iR, oR}];

(* The space-time dimension is a local variable dim of the functions, Dim in the Package-X reference; some functions
   call the couplings (iL[]). *)
cleanSymbols[e_] :=
   e /. {s_Symbol /; StringMatchQ[SymbolName[s], "dim$" ~~ __] :> Dim} /. {iL[] -> iL, oL[] -> oL, iR[] -> iR, oR[] -> oR};

(* With symbolic masses the functions return the unevaluated If of their special cases: take the general branch. *)
generalBranch[e_] :=
   cleanSymbols[e /. If[_, _, y_] :> RuleCondition[ReleaseHold[Hold[y] /. Hold[CompoundExpression[x_, Null]] :> Hold[x]]] /.
      Return[x_] :> x];

Print["Testing the PV forms against Package-X ..."];

Do[
   With[{f = c /. classes, ref = packageX[c]},
      Do[
         Module[{pv = generalBranch[f[[k]] @@ args[c, mi, mj, mF, mB, mG]], diff},
            diff = Collect[Expand[ref[[k]] - f[[6]] I mj/(2 mB^2) pv], _PVC, Simplify];
            If[!TestEquality[diff, 0], Print["   in ", c, If[k == 1, " A2L", " A2R"]]]
         ],
         {k, 1, 2}]
   ],
   {c, Keys[classes]}];

Print["Testing the simplified forms against the PV forms for massless external fermions ..."];

(* Package-X's C_{0 n1 n2} at zero external momenta, denominators {k, m0}, {k + p1, m1}, {k + p2, m2} *)
cZero[n1_, n2_, m0_, m1_, m2_] := cZero[n1, n2, m0, m1, m2] =
   (-1)^(n1 + n2 + 1) NIntegrate[x^n1 y^n2/(m0^2 + x (m1^2 - m0^2) + y (m2^2 - m0^2)), {x, 0, 1}, {y, 0, 1 - x},
      PrecisionGoal -> 12];

zeroMomenta = PVC[0, n1_, n2_, _, _, _, m0_, m1_, m2_] :> cZero[n1, n2, m0, m1, m2];

(* exact masses, so that the special values of the loop functions at r = 1 and r = s are used *)
massPoints = {
   {mF -> 3/10, mB -> 11/10, mG -> 7/10},
   {mF -> 5/2, mB -> 9/10, mG -> 8/5},
   {mF -> 1, mB -> 1, mG -> 3},      (* mF = mB *)
   {mF -> 1/2, mB -> 2, mG -> 2},    (* mB = mG *)
   {mF -> 2, mB -> 2, mG -> 2}       (* all equal *)
};

Do[
   With[{f = c /. classes},
      Do[
         Module[{masses = {mi, mj, mF, mB, mG} /. {mi -> 37/100, mj -> 1} /. pt, pv, simple},
            pv = cleanSymbols[f[[k]] @@ args[c, Sequence @@ masses]] /. Dim -> 4 /. zeroMomenta;
            simple = cleanSymbols[f[[k + 2]] @@ args[c, Sequence @@ masses]];
            If[!And @@ TestCloseRel[N[Coefficient[Expand[simple], #] & /@ couplings],
                                    N[Coefficient[Expand[pv], #] & /@ couplings], 10^-9],
               Print["   in ", c, If[k == 1, " A2L", " A2R"], " at ", pt, ", couplings ", couplings]]
         ],
         (* OneLoopFunctionN[x, y] is 0/0 at x = 1 != y (removable), so VSF and SVF skip mF = mB != mG *)
         {k, 1, 2}, {pt, If[f[[5]], Delete[massPoints, 3], massPoints]}]
   ],
   {c, Keys[classes]}];

Print["Testing the monopoles against Package-X ..."];

(* Package-X's sigma^{mu nu} (p2 - p1)_nu coefficient is c i mj/(2 mB^2) A2 (c = sign in classes); with the same
   prefactor for A1 and A2 in the template, its gamma^mu slope must be -c/(2 mB^2) A1 for every class. Numerically, as
   the closed forms differ by logarithm identities; generic masses, as OneLoopFunctionO is 0/0 at mF = mB or mB = mG. *)
monopolePoints = {
   {mF -> 3/10, mB -> 11/10, mG -> 7/10},
   {mF -> 5/2, mB -> 9/10, mG -> 8/5},
   {mF -> 1/20, mB -> 2, mG -> 3}
};

Do[
   With[{f = c /. classes},
      Do[
         Module[{masses = {0, 0, mF, mB, mG} /. pt, monopole, reference},
            monopole = f[[k + 6]] @@ args[c, Sequence @@ masses];
            reference = -2 mB^2/f[[6]] packageX[c][[k + 2]] /. pt;
            If[!And @@ TestCloseRel[N[Coefficient[Expand[monopole], #] & /@ couplings, 20],
                                    N[Coefficient[Expand[reference], #] & /@ couplings, 20], 10^-12],
               Print["   in ", c, If[k == 1, " A1L", " A1R"], " at ", pt, ", couplings ", couplings]]
         ],
         {k, 1, 2}, {pt, monopolePoints}]
   ],
   {c, Keys[classes]}];

(* the template's limit x -> 0 of FO, and FO(x, 1) *)
TestEquality[Simplify[Limit[OneLoopFunctionO[x, w], x -> 0], w > 0],
             Simplify[6 ((1 + w) Log[w] - 2 (w - 1))/(w - 1)^3, w > 0]];
TestEquality[Simplify[Limit[OneLoopFunctionO[x, w], w -> 1], x > 0],
             Simplify[(1 - 6 x + 3 x^2 + 2 x^3 - 6 x^2 Log[x])/(1 - x)^4, x > 0]];

Print["Testing the special values of the loop functions ..."];

Do[
   With[{f = Symbol["OneLoopFunction" <> l]},
      Do[
         If[Head[f[x0]] =!= f,
            If[!TestEquality[Limit[f[x], x -> x0, Direction -> "FromAbove"], f[x0]],
               Print["   in OneLoopFunction", l, "[", x0, "]"]]],
         {x0, {0, 1, Infinity}}]
   ],
   {l, {"A", "B", "C", "D", "E", "F", "H", "I", "J", "K", "L", "M"}}];

(* N at x = y: the If branch against the limit of the general formula *)
nGeneral[x_, y_] := y/(y - 1) (x (x - y)^2 Log[x] + (x - 1) ((x - y) (y - 1) - x (x - 1) Log[x/y]))/((1 - x)^2 (x - y)^2);

Do[TestCloseRel[N[OneLoopFunctionN[x0, x0], 20], N[Limit[nGeneral[x0, y], y -> x0], 20], 10^-15], {x0, {1/10, 3, 7/2}}];
TestEquality[Limit[Limit[nGeneral[x, y], y -> x], x -> 0], OneLoopFunctionN[0, 0]];
TestEquality[Limit[Limit[nGeneral[x, y], y -> x], x -> 1], OneLoopFunctionN[1, 1]];

PrintTestSummary[];
