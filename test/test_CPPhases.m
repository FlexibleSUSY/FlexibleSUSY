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

(* Tests of the count of physical CP-violating phases with hand-written
   Lagrangians: 2HDM potentials, MSSM- and NMSSM-like Higgs potentials,
   and quark Yukawa couplings (the CKM phase). *)

Needs["SARAH`"];
Needs["TestSuite`", "TestSuite.m"];
Needs["CPPhases`", "CPPhases.m"];

cj = Susyno`LieGroups`conj;

(* hermitian conjugate: conjugate every atom (fields and parameters) *)
HC[expr_, atoms_List] :=
    Expand[expr] /. Join[(HoldPattern[cj[#]] -> #)& /@ atoms, (# -> cj[#])& /@ atoms, {Complex[a_, b_] :> Complex[a, -b]}];

member[comps_List] := <|"atoms" -> AssociationThread[Range[Length[comps]] -> comps]|>;

count[lag_, fields_, realPars_, families_] :=
    CountPhysicalPhases[PolynomialFromExpression[lag, fields], MemberQ[realPars, #]&, families]["phases"];

(* ===== 2HDM with two doublets of hypercharge 1/2 ===== *)

Print["testing the 2HDM potential ..."];

h12 = cj[H1p] H2p + cj[H10] H20;
h21 = cj[H2p] H1p + cj[H20] H10;
n1 = cj[H1p] H1p + cj[H10] H10;
n2 = cj[H2p] H2p + cj[H20] H20;
thdmFields = {H1p, H10, H2p, H20};
thdmFamilies = {{member[{H1p, H10}], member[{H2p, H20}]}};
thdmReal = {m11, m22, l1, l2, l3, l4};

VTHDM[l6_, l7_] := m11 n1 + m22 n2 - (m12 h12 + cj[m12] h21) + l1/2 n1^2 + l2/2 n2^2 + l3 n1 n2 + l4 h12 h21 +
    (l5/2 h12^2 + cj[l5]/2 h21^2) + (l6 n1 h12 + cj[l6] n1 h21) + (l7 n2 h12 + cj[l7] n2 h21);

(* softly broken Z2: one phase, arg(m12^2 conj(l5)) *)
TestEquality[count[-VTHDM[0, 0], thdmFields, thdmReal, thdmFamilies], 1];
(* a phase of m12 or l5 alone can be removed *)
TestEquality[count[-VTHDM[0, 0] /. l5 -> 0, thdmFields, thdmReal, thdmFamilies], 0];
TestEquality[count[-VTHDM[0, 0] /. m12 -> 0, thdmFields, thdmReal, thdmFamilies], 0];
(* real parameters: no phase *)
TestEquality[count[-VTHDM[0, 0], thdmFields, Join[thdmReal, {m12, l5}], thdmFamilies], 0];
(* general 2HDM: 4 complex parameters, 2 rotations of the U(2) Higgs basis (without hypercharge) *)
TestEquality[count[-VTHDM[l6, l7], thdmFields, thdmReal, thdmFamilies], 2];
(* phases of fields are conventions: a phase of H2, E^(I eta) or a symbol, doesn't change the count *)
withPhase[ph_, cph_] := Expand[-VTHDM[l6, l7] /. {cj[f:(H2p | H20)] :> cph cj[f], f:(H2p | H20) :> ph f}];
TestEquality[Expand[RemoveFieldPhases[withPhase[E^(I eta), E^(-I eta)], {E^(I eta)}] + VTHDM[l6, l7]], 0];
TestEquality[Expand[RemoveFieldPhases[withPhase[phaseH2, cj[phaseH2]], {phaseH2}] + VTHDM[l6, l7]], 0];
TestEquality[count[RemoveFieldPhases[withPhase[E^(I eta), E^(-I eta)], {E^(I eta), E^(I eta)}],
                   thdmFields, thdmReal, thdmFamilies], 2];
(* without the U(2) rotations among H1 and H2 only one phase would be removed *)
TestEquality[count[-VTHDM[l6, l7], thdmFields, thdmReal, {{member[{H1p, H10}]}, {member[{H2p, H20}]}}], 3];

(* ===== MSSM- and NMSSM-like Higgs potentials ===== *)

Print["testing MSSM- and NMSSM-like Higgs potentials ..."];

hdhu = Hd0 Hu0 - Hdm Hup;
chdhu = HC[hdhu, {Hd0, Hu0, Hdm, Hup}];
nd = cj[Hd0] Hd0 + cj[Hdm] Hdm;
nu = cj[Hup] Hup + cj[Hu0] Hu0;
VMSSM = mHd2 nd + mHu2 nu + (B hdhu + cj[B] chdhu) + g^2/8 (nu - nd)^2;
mssmFields = {Hd0, Hdm, Hup, Hu0};
mssmFamilies = {{member[{Hd0, Hdm}]}, {member[{Hup, Hu0}]}};

(* complex B: no physical phase at tree level *)
TestEquality[count[-VMSSM, mssmFields, {mHd2, mHu2, g}, mssmFamilies], 0];

(* Z3 NMSSM: |lambda Hd.Hu + kappa S^2|^2 + soft terms *)
VNMSSM = mHd2 nd + mHu2 nu + mS2 cj[S] S + g^2/8 (nu - nd)^2 +
    Expand[(lam hdhu + kap S^2) (cj[lam] chdhu + cj[kap] cj[S]^2)] + lam cj[lam] cj[S] S (nd + nu) +
    (Tlam S hdhu + cj[Tlam] cj[S] chdhu) + (Tkap/3 S^3 + cj[Tkap]/3 cj[S]^3);
nmssmFields = {Hd0, Hdm, Hup, Hu0, S};
nmssmFamilies = Append[mssmFamilies, {member[{S}]}];

(* one tree-level phase combination *)
TestEquality[count[-VNMSSM, nmssmFields, {mHd2, mHu2, mS2, g}, nmssmFamilies], 1];
TestEquality[count[-VNMSSM, nmssmFields, {mHd2, mHu2, mS2, g, lam, kap, Tlam, Tkap}, nmssmFamilies], 0];

(* ===== quark Yukawa couplings ===== *)

Print["testing quark Yukawa couplings ..."];

(* n generations of Q = (uL, dL), uR, dR and one Higgs doublet (Hp, H0) *)
Yukawas[n_] :=
    Module[{l = Sum[Yd[i, j] dR[{i}] (H0 dL[{j}] + Hp uL[{j}]) + Yu[i, j] uR[{i}] (cj[H0] uL[{j}] - cj[Hp] dL[{j}]),
                    {i, n}, {j, n}],
            atoms = Join[{Hp, H0}, Flatten[Table[{uL[{i}], dL[{i}], uR[{i}], dR[{i}]}, {i, n}]],
                         Flatten[Table[{Yd[i, j], Yu[i, j]}, {i, n}, {j, n}]]]},
           l + HC[l, atoms]];
YukawaFamilies[n_] := {
    Table[member[{uL[{i}], dL[{i}]}], {i, n}],
    Table[member[{uR[{i}]}], {i, n}],
    Table[member[{dR[{i}]}], {i, n}],
    {member[{Hp, H0}]}};
yukawaFields[n_] := Join[{Hp, H0, uL, dL, uR, dR}];

(* one CKM phase with 3 generations, none with 2 *)
TestEquality[count[Yukawas[3], yukawaFields[3], {}, YukawaFamilies[3]], 1];
TestEquality[count[Yukawas[2], yukawaFields[2], {}, YukawaFamilies[2]], 0];
(* (n-1)(n-2)/2 phases with n generations *)
TestEquality[count[Yukawas[4], yukawaFields[4], {}, YukawaFamilies[4]], 3];

PrintTestSummary[];
