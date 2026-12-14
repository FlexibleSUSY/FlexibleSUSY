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

(* Tests of the derivatives along the EWSB output parameters used by
   the symbolic 2-loop shifts of the consistent EWSB solution
   (SelfEnergies`CreateConsistentShiftFunctions): the derivatives are
   compared with central finite differences at random rational points
   (high precision). *)

Needs["TestSuite`", "TestSuite.m"];
Needs["SelfEnergies`", "SelfEnergies.m"];

conj = Susyno`LieGroups`conj;
ShiftD = SelfEnergies`Private`ConsistentShiftD;
AlongDirection = SelfEnergies`Private`ConsistentShiftAlongDirection;
DxSymbol = SelfEnergies`Private`ConsistentShiftDxSymbol;

seed = 1729384615;
SeedRandom[seed];
Print["random seed: ", seed];

(* random rational with numerator and denominator in [10000, 100000] *)
rndR[] := RandomChoice[{-1, 1}] RandomInteger[{10000, 100000}]/RandomInteger[{10000, 100000}];
rndC[] := rndR[] + I rndR[];

(* numerical value: conj is the complex conjugate *)
toNum[expr_, vals_List] := expr /. vals /. conj -> Conjugate;

(* central finite difference of f(eps) at eps = 0 (error of order
   h^2 = 10^-80) *)
finiteDifference[expr_, eps_, vals_List] :=
    Module[{h = 10^-40, f},
           f[x_] := toNum[expr /. eps -> x, vals];
           N[(f[h] - f[-h])/(2 h), 40]
          ];

testCloseDerivative[expr_, eps_, vals_List, msg_String] :=
    Module[{deriv = N[toNum[ShiftD[expr, eps], vals], 40], ref = finiteDifference[expr, eps, vals]},
           TestEquality[FreeQ[deriv, SelfEnergies`Private`ConsistentShiftUnsupported], True, msg];
           TestCloseRel[Abs[deriv - ref] + 1, 1, 10^-25];
          ];

Print["testing ConsistentShiftD[] ..."];

Module[{vals = {q -> rndC[], r -> rndC[], dq -> rndC[], dr -> rndC[], x -> rndR[], dx -> rndR[]},
        Q, R, X},
       Q = q + eps dq; R = r + eps dr; X = x + eps dx;
       testCloseDerivative[Abs[Q]^3 + Abs[Q R], eps, vals, "Abs"];
       testCloseDerivative[Arg[Q], eps, vals, "Arg"];
       testCloseDerivative[Re[Q^2 (conj[r] + eps conj[dr])] + Im[Q], eps, vals, "Re, Im, conj"];
       testCloseDerivative[Sign[X] Q + Abs[X], eps, vals, "Sign, Abs of a real argument"];
       testCloseDerivative[Log[Q] + Sqrt[R] + Exp[eps dq] + Sin[Q R], eps, vals, "holomorphic functions"];
       testCloseDerivative[Q^(2 + eps) + 2^X, eps, vals, "exponent"];
       testCloseDerivative[conj[Q]/Abs[R] + Conjugate[R] Q, eps, vals, "conjugates"];
       TestEquality[Dimensions[ShiftD[{{Abs[Q], 1}, {x, R}}, eps]], {2, 2}];
      ];

TestEquality[ShiftD[SARAH`sum[j, 1, 3, p[j] (1 + eps)], eps], SARAH`sum[j, 1, 3, p[j]]];
TestEquality[ShiftD[{{x, y}, {y, z}}, eps], {{0, 0}, {0, 0}}];
TestEquality[FreeQ[ShiftD[foo[eps, x], eps], SelfEnergies`Private`ConsistentShiftUnsupported], False];

Print["testing ConsistentShiftAlongDirection[] ..."];

(* model parameters: Mu, BMu complex; Kappa, mlHd2 (3-vector) real *)
Parameters`SetModelParameters[{\[Mu], B[\[Mu]], \[Kappa], T[\[Kappa]], mlHd2, Yv, T[Yv]}];
Parameters`AddRealParameter[{\[Kappa], T[\[Kappa]], mlHd2}];

outputs = {Re[B[\[Mu]]], Im[B[\[Mu]]], \[Mu], \[Kappa], mlHd2[0], mlHd2[2]};
dxs = DxSymbol /@ outputs;

TestEquality[And @@ (SelfEnergies`Private`ConsistentShiftOutputSupportedQ /@ outputs), True];
TestEquality[SelfEnergies`Private`ConsistentShiftOutputSupportedQ[Im[\[Kappa]]], False];
TestEquality[SelfEnergies`Private`ConsistentShiftOutputSupportedQ[foo], False];
TestEquality[Length[DeleteDuplicates[dxs]], Length[outputs]];

Module[{vals, dirVals, expr, shifted, deriv, ref, b0, mu0, k0, m0, m1, m2, tk, dRe, dIm, dMu, dK, d0, d2},
       {b0, mu0} = {rndC[], rndC[]};
       {k0, m0, m1, m2, tk} = Table[rndR[], {5}];
       {dRe, dIm, dMu, dK, d0, d2} = Table[rndR[], {6}];
       vals = {B[\[Mu]] -> b0, \[Mu] -> mu0, \[Kappa] -> k0, T[\[Kappa]] -> tk,
               mlHd2[0] -> m0, mlHd2[1] -> m1, mlHd2[2] -> m2};
       dirVals = Thread[dxs -> {dRe, dIm, dMu, dK, d0, d2}];
       (* EWSB eqs. and mass matrices: indices counted from 0; T[Kappa]
          and B[Mu] are not changed by Kappa and Mu, respectively *)
       expr = B[\[Mu]] conj[B[\[Mu]]] + Abs[\[Mu]]^2 + \[Mu] conj[B[\[Mu]]] + Re[\[Mu]] Im[B[\[Mu]]] +
              \[Kappa] T[\[Kappa]] + \[Kappa]^2 conj[\[Kappa]] + mlHd2[0] mlHd2[1] + mlHd2[2]^2 +
              Arg[B[\[Mu]]] + Abs[\[Kappa]] + Sqrt[mlHd2[0]^2 + Abs[\[Mu]]];
       deriv = AlongDirection[expr, outputs, 0];
       TestEquality[deriv =!= $Failed, True];
       (* reference: shift the bases (T[Kappa] stays unchanged) *)
       shifted = expr /. {T[\[Kappa]] -> tkProtected} /. {B[\[Mu]] -> B[\[Mu]] + eps (dRe + I dIm),
                          \[Mu] -> \[Mu] + eps \[Mu]/Abs[\[Mu]] dMu,
                          \[Kappa] -> \[Kappa] + eps dK,
                          mlHd2[0] -> mlHd2[0] + eps d0,
                          mlHd2[2] -> mlHd2[2] + eps d2} /. tkProtected -> T[\[Kappa]];
       ref = finiteDifference[shifted, eps, vals];
       TestCloseRel[Abs[N[toNum[deriv /. dirVals, vals], 40] - ref] + 1, 1, 10^-25];
       (* the derivative is real-linear in the directions (Jacobian) *)
       TestCloseRel[Abs[N[toNum[Sum[dirVals[[k,2]] (deriv /. Thread[dxs -> UnitVector[Length[dxs], k]]),
                                    {k, Length[dxs]}], vals], 40] - ref] + 1, 1, 10^-25];
      ];

(* vertices: SARAH's indices counted from 1, sums and external indices *)
Module[{deriv, expected},
       deriv = AlongDirection[SARAH`sum[j, 1, 3, mlHd2[j] x[j]] + mlHd2[1] + 2 mlHd2[gt1], outputs, 1];
       expected = DxSymbol[mlHd2[0]] x[1] + DxSymbol[mlHd2[2]] x[3] + DxSymbol[mlHd2[0]] +
                  2 (SARAH`Delta[gt1, 1] DxSymbol[mlHd2[0]] + SARAH`Delta[gt1, 3] DxSymbol[mlHd2[2]]);
       TestEquality[Expand[deriv - expected], 0];
      ];

(* unsupported: indexed output parameter used as a whole, symbolic
   index in the mass matrices, function of several arguments *)
TestEquality[AlongDirection[MatMul[mlHd2, v], outputs, 0], $Failed];
TestEquality[AlongDirection[mlHd2[j] x[j], outputs, 0], $Failed];
TestEquality[AlongDirection[foo[\[Kappa], x], outputs, 0], $Failed];

PrintTestSummary[];
